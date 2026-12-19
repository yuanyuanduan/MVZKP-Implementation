#pragma once

#include "emp-tool/emp-tool.h"
#include "emp-ot/emp-ot.h"
#include "emp-zk/emp-zk-arith/ostriple.h"
#include "emp-zk/emp-zk.h"
#include "emp-agmpc/netmp.h"
#include "emp-agmpc/helper.h"
#include "prog_vole.h"
#include "f2.h"
#include <cstdint>
#include <vector>

using namespace std;

// MV-sVOLE via PCG with tags in F_{p^2} (r = 2).
// Two ProgVOLE instances per verifier pair with independent Delta0/Delta1.
// The two components obtain different masks u0 != u1; the sender reconciles
// them by broadcasting delta = u0 - u1 during preprocessing, and each verifier
// locally adjusts k1 <- k1 + delta * Delta1, so that both components
// authenticate the same u := u0 without any extra online communication.
template<int nP>
class MVVOLEarith { public:
	ProgVOLE<NetIO> * vole0[nP+1];
	ProgVOLE<NetIO> * vole1[nP+1];
	NetIOMP<nP> *io;
	ThreadPool * pool;
	int party;
	PRG prg;
	uint64_t Delta0, Delta1;
	Hash hash;
	bool is_setup = false;
	block fixed_seed;
	block fixed_seed2;

	MVVOLEarith(NetIOMP<nP>* io, ThreadPool * pool, int party) {
		this->io = io;
		this->pool = pool;
		this->party = party;

		Delta0 = (uint64_t)0;
		Delta1 = (uint64_t)0;

		PRG prg_tmp;
		prg_tmp.random_block(&fixed_seed, 1);
		prg_tmp.random_block(&fixed_seed2, 1);

		if (party == 1){
			for(int i = 2; i <= nP; ++i){
				// acts as VOLE sender (obtains u0, m0 and u1, m1)
				vole0[i] = new ProgVOLE<NetIO>(2, 1, &io->get(i, false), fixed_seed);
				vole0[i]->setup_with_seed();
				vole1[i] = new ProgVOLE<NetIO>(2, 1, &io->get(i, false), fixed_seed2);
				vole1[i]->setup_with_seed();
			}
		}
		else{
			// act as VOLE receiver (obtains k0 under Delta0 and k1 under Delta1)
			__uint128_t t;
			prg.random_data(&t, sizeof(__uint128_t));
			t = t & ((__uint128_t)0xFFFFFFFFFFFFFFFFLL);
			Delta0 = mod((uint64_t)t);
			prg.random_data(&t, sizeof(__uint128_t));
			t = t & ((__uint128_t)0xFFFFFFFFFFFFFFFFLL);
			Delta1 = mod((uint64_t)t);

			vole0[1] = new ProgVOLE<NetIO>(1, 1, &io->get(1, false), fixed_seed);
			vole0[1]->setup_with_seed(Delta0);
			vole1[1] = new ProgVOLE<NetIO>(1, 1, &io->get(1, false), fixed_seed2);
			vole1[1]->setup_with_seed(Delta1);
		}
	}

	~MVVOLEarith() {
		if (party == 1){
			for (int i=2; i <= nP; ++i){
				delete vole0[i];
				delete vole1[i];
			}
		}
		else{
			delete vole0[1];
			delete vole1[1];
		}
	}

	// output0[i] = u0 || m0, output1[i] = u1 || m1 (per element).
	// After the extension, the sender broadcasts delta = u0 - u1 per verifier;
	// each verifier adjusts k1 <- k1 + delta * Delta1 so that k1 = u0*Delta1 + m1.
	void computeVOLE_semi(__uint128_t * output0[nP+1], __uint128_t * output1[nP+1], int length){
		if (party == 1){
			vector<future<void>> res;
			res.reserve((size_t)(nP - 1));
			for (int i = 2; i<=nP; ++i){
				int party2 = i;
				// sequential within a pair: avoid interleaving on the shared channel
				res.push_back(pool->enqueue([this, output0, output1, length, party2]() {
					vole0[party2]->extend_with_seed(output0[party2], length);
					vole1[party2]->extend_with_seed(output1[party2], length);
				}));
			}
			joinNclean(res);

			// delta correction: reconcile u1 to u0 per verifier
			vector<future<void>> resd;
			for (int i = 2; i<=nP; ++i){
				int party2 = i;
				resd.push_back(pool->enqueue([this, output0, output1, length, party2]() {
					uint64_t * delta = new uint64_t[length];
					for (int j = 0; j < length; ++j) {
						uint64_t u0 = HIGH64(output0[party2][j]);
						uint64_t u1 = HIGH64(output1[party2][j]);
						delta[j] = add_mod(u0, (u1 == 0) ? 0 : (PR - u1));
					}
					io->send_data(party2, delta, length * sizeof(uint64_t));
					io->flush(party2);
					delete[] delta;
				}));
			}
			joinNclean(resd);
		}
		else{
			vole0[1]->extend_with_seed(output0[1], length);
			vole1[1]->extend_with_seed(output1[1], length);

			uint64_t * delta = new uint64_t[length];
			io->recv_data(1, delta, length * sizeof(uint64_t));
			for (int j = 0; j < length; ++j) {
				// the implementation uses k = m - u*Delta; reconcile u1 to u0:
				// k1' = k1 + (u1 - u0)*Delta1 = k1 - delta*Delta1
				uint64_t k1 = LOW64(output1[1][j]);
				uint64_t nd = (delta[j] == 0) ? 0 : (PR - delta[j]);
				uint64_t adj = mult_mod(nd, Delta1);
				k1 = add_mod(k1, adj);
				output1[1][j] = k1; // only the low 64 bits (key) are used
			}
			delete[] delta;
		}
		io->flush();
		io->sync();
	}

	// consistency check for a single tag component; usource provides the
	// authenticated values to bind (component 1 binds the reconciled u0).
	void consistency_check_component(__uint128_t * output[nP+1], __uint128_t * usource[nP+1], int length, uint64_t Delta){
		block seed = sampleRandom(io, &prg, pool, party);
		vector<uint64_t> s((size_t)length);
		PRG prg2(&seed);
		prg2.random_data(s.data(), (int)(s.size() * sizeof(uint64_t)));
		for(int i = 0; i < length; ++i){
			s[i] = mod(s[i]);
		}

		uint64_t u;
		uint64_t tmpM[nP+1];

		if(party == 1){
			u = 0;
			for(int i = 2; i <= nP; ++i){
				tmpM[i] = 0;
			}

			uint64_t tmpu, tmpm;
			for (int i = 0; i < length; ++i){
				const uint64_t si = s[i];
				const uint64_t v2 = HIGH64(usource[2][i]);
				tmpu = mult_mod(si, v2);
				u = add_mod(u, tmpu);

				for(int j = 2; j <= nP; ++j){
					tmpm = mult_mod(LOW64(output[j][i]), si);
					tmpM[j] = add_mod(tmpM[j], tmpm);
				}
			}
			vector<future<void>> res2;
			res2.reserve((size_t)(nP - 1));
			for (int i = 2; i<=nP; ++i){
				int party2 = i;
				res2.push_back(pool->enqueue([this, u, tmpM, party2]() {
					io->send_data(party2, &u, sizeof(uint64_t));
					io->send_data(party2, &tmpM[party2], sizeof(uint64_t));
					io->flush(party2);
				}));
			}
			joinNclean(res2);
		}
		else{
			uint64_t check_key = 0;
			int i = 0;
			for (; i + 1 < length; i += 2) {
				uint64_t a[2] = { mod((uint64_t)output[1][i]), mod((uint64_t)output[1][i + 1]) };
				uint64_t b[2] = { s[i], s[i + 1] };
				uint64_t r[2];
				mult_mod_bch2(r, a, b);
				check_key = add_mod(check_key, add_mod(r[0], r[1]));
			}
			for (; i < length; ++i) {
				uint64_t tmpk = mod((uint64_t)output[1][i]);
				tmpk = mult_mod(s[i], tmpk);
				check_key = add_mod(check_key, tmpk);
			}

			uint64_t uu, tmpM1;
			io->recv_data(1, &uu, sizeof(uint64_t));
			io->recv_data(1, &tmpM1, sizeof(uint64_t));

			uint64_t check_mac = mult_mod(uu, Delta);
			check_mac = add_mod(check_mac, check_key);

			if (check_mac != tmpM1)
				cout << "Consistency check for MV-sVOLE fails! party=" << party
				     << " u=" << uu << " tmpM=" << tmpM1 << " check_mac=" << check_mac << " key=" << check_key << endl;
		}
	}

	// malicious security: semi-honest VOLE (with delta reconciliation) plus one
	// consistency check per tag component.
	void computeVOLE_mal(__uint128_t * output0[nP+1], __uint128_t * output1[nP+1], int length){
		computeVOLE_semi(output0, output1, length);
		consistency_check_component(output0, output0, length, Delta0);
		consistency_check_component(output1, output0, length, Delta1);
	}

	/* debug functions */
	void debug_VOLE(__uint128_t * output0[nP+1], __uint128_t * output1[nP+1], int length){
		if (party == 1){
			for(int i = 0; i < length; ++i){
				uint64_t value_baseline =  HIGH64(output0[2][i]);
				for(int j = 3; j <= nP; ++j){
					uint64_t value_to_compare = HIGH64(output0[j][i]);
					if(value_baseline != value_to_compare){
						cout << "Inconsistent values!" << endl;
					}
				}
			}

			for(int i = 2; i <= nP; ++i){
				io->send_data(i, output0[i], length * sizeof(__uint128_t));
				io->send_data(i, output1[i], length * sizeof(__uint128_t));
			}
		}
		else{
			__uint128_t * recv_output = new __uint128_t[length];
			__uint128_t * recv_output1 = new __uint128_t[length];
			io->recv_data(1, recv_output, length * sizeof(__uint128_t));
			io->recv_data(1, recv_output1, length * sizeof(__uint128_t));
			for(int i = 0; i < length; ++i){
				__uint128_t tmp = mod((__uint128_t)Delta0 * HIGH64(recv_output[i]), pr);
				tmp = mod(tmp + output0[1][i], pr);
				if(tmp != (recv_output[i] & 0xFFFFFFFFFFFFFFFFLL)){
					cout << "VOLE fails (component 0)" << endl;
				}
				__uint128_t tmp1 = mod((__uint128_t)Delta1 * HIGH64(recv_output[i]), pr);
				tmp1 = mod(tmp1 + output1[1][i], pr);
				if(tmp1 != (recv_output1[i] & 0xFFFFFFFFFFFFFFFFLL)){
					cout << "VOLE fails (component 1)" << endl;
				}
			}
			delete[] recv_output;
			delete[] recv_output1;
		}
	}
};

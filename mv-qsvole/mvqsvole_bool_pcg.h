#pragma once

#include "emp-tool/emp-tool.h"
#include "emp-ot/emp-ot.h"
#include "emp-agmpc/netmp.h"
#include "emp-agmpc/helper.h"
#include "emp-tool/utils/block.h"
#include "emp-tool/circuits/circuit_file.h"
#include "emp-tool/utils/f2k.h"
#include <vector>
#include <cstring>

using namespace std;
using namespace emp;

// mv-qsvole over binary field via ProgFerretCOT (PCG-style)
template<int nP>
class MVSVOLEBOOL_PCG { public:
	FerretCOT<NetIO> * ferret[nP+1];
	NetIOMP<nP> *io;
	ThreadPool * pool;
	int party;
	PRG prg;
	block Delta;
	Hash hash;
	int ssp;
	GaloisFieldPacking pack;
    block fixed_seed;

	MVSVOLEBOOL_PCG(NetIOMP<nP>* io, ThreadPool * pool, int party, int ssp = 40) {
		this->io = io;
		this->pool = pool;
		this->party = party;
    	this->ssp = ssp;

       

		if (party == 1){
			for(int i = 2; i <= nP; ++i){
				// acts as COT receiver
				ferret[i] = new FerretCOT<NetIO>(2,1,&io->get(i, false), true);
			}
		}
		else{
			// act as COT sender
			ferret[1] = new FerretCOT<NetIO>(1,1, &io->get(1, false), true);
            Delta = ferret[1]->Delta;
		}


	}
	~MVSVOLEBOOL_PCG() {
		if (party == 1){
			for (int i=2; i <= nP; ++i){
				delete ferret[i];
			}
		}
		else{
			delete ferret[1];
		}
	}
	
	void computeVOLE_semi(block * output[nP+1], bool* data, int length) {

		if (party == 1){
            // acts as COT receiver

            prg.random_bool(data, length);

			vector<future<void>> res;
			for (int i = 2; i<=nP; ++i){
				int party2 = i;
				res.push_back(pool->enqueue([this, output, data, length, party2]() {
					ferret[party2]->recv_cot(output[party2], data, length);
					io->flush(party2);
				}));
			}
			joinNclean(res);
        
		}
		else{
            // acts as COT sender
			ferret[1]->send_cot(output[1], length);

            // ferret[1]->rcot(output[1], length);
			io->flush(1);

		}
		
	}

    void computeVOLE_mal(block * output[nP+1], bool* data, int length){

        computeVOLE_semi(output, data, length);

        // Extension-field consistency check (paper Section 3.3): a single
        // challenge s \in (F_{2^128})^{payload} plus 128 padding positions
        // gives 2^{-128} soundness, replacing the previous ssp-fold
        // base-field repetition.
        const int pad = 128;
        const int payload = length - pad;

        block coin = sampleRandom(io, &prg, pool, party);
        block * s = new block[payload];
        PRG prg2(&coin);
        prg2.random_block(s, payload);

        if (party == 1){
            // x = s^T u_a + b^T u_b, sent to all verifiers
            block x = zero_block;
            for (int i = 0; i < payload; ++i)
                if (data[i])
                    x = x ^ s[i];
            uint64_t ch[2] = {0, 0};
            for (int j = 0; j < 2; ++j) {
                if (data[payload + 64 * j + 63]) ch[j] = 1; else ch[j] = 0;
                for (int k = 62; k >= 0; --k) {
                    ch[j] <<= 1;
                    if (data[payload + 64 * j + k]) ch[j]++;
                }
            }
            x = x ^ makeBlock(ch[1], ch[0]);

            // w^{(t)} = s^T m_a^{(t)} + b^T m_b^{(t)} for each verifier
            vector<future<void>> res;
            for (int i = 2; i <= nP; ++i) {
                int party2 = i;
                res.push_back(pool->enqueue([this, output, s, payload, party2, x]() {
                    block acc = zero_block;
                    for (int j = 0; j < payload; ++j) {
                        block t;
                        gfmul(s[j], output[party2][j], &t);
                        acc = acc ^ t;
                    }
                    block mb;
                    pack.packing(&mb, output[party2] + payload);
                    block w = acc ^ mb;
                    io->send_data(party2, &x, sizeof(block));
                    io->send_data(party2, &w, sizeof(block));
                    io->flush(party2);
                }));
            }
            joinNclean(res);
        }
        else{
            // v^{(t)} = s^T k_a^{(t)} + b^T k_b^{(t)}; check v = x * Delta + w
            block v = zero_block;
            for (int j = 0; j < payload; ++j) {
                block t;
                gfmul(s[j], output[1][j], &t);
                v = v ^ t;
            }
            block kb;
            pack.packing(&kb, output[1] + payload);
            v = v ^ kb;

            block x, w;
            io->recv_data(1, &x, sizeof(block));
            io->recv_data(1, &w, sizeof(block));

            block tmp;
            gfmul(x, Delta, &tmp);
            tmp = tmp ^ w;
            if (!cmpBlock(&tmp, &v, 1))
                cout << "Consistency checks for mv-qsvole fail" << endl;
        }

        delete[] s;
    }

    /* debug function*/
    void debug_check(block * output[nP+1], bool* data, int length){
        if(party == 1){
            for(int i = 2; i <= nP; ++i){
                io->send_data(i, output[i], length*sizeof(block));
                io->send_data(i, data, length*sizeof(bool));
            }
        }
        else{
            block * recv_mac = new block[length];
            io->recv_data(1, recv_mac, length*sizeof(block));
            io->recv_data(1, data, length*sizeof(bool));

            for(int i = 0; i < length; ++i){
                block tmp = recv_mac[i];
                if(data[i])
                    tmp = tmp ^ Delta;
                if(!cmpBlock(&tmp, &output[1][i], 1))
                    cout << "sVOLE fails!" << endl;
            }
        }
    }
	
};

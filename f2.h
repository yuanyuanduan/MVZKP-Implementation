#pragma once
#include "emp-zk/emp-vole/utility.h"
#include <cstdint>

using namespace emp;

// Quadratic extension F_{p^2} with p = 2^61-1 (PR), X^2 = -1 (PR == 3 mod 4).
// An element a is represented as a.v0 + a.v1 * X.
struct F2 {
	uint64_t v0, v1;
};

static inline F2 f2_add(F2 a, F2 b) {
	return {add_mod(a.v0, b.v0), add_mod(a.v1, b.v1)};
}

static inline F2 f2_neg(F2 a) {
	return {(a.v0 == 0) ? 0 : (PR - a.v0), (a.v1 == 0) ? 0 : (PR - a.v1)};
}

static inline F2 f2_sub(F2 a, F2 b) {
	return f2_add(a, f2_neg(b));
}

static inline F2 f2_mul(F2 a, F2 b) {
	uint64_t a0b0 = mult_mod(a.v0, b.v0);
	uint64_t a1b1 = mult_mod(a.v1, b.v1);
	uint64_t a0b1 = mult_mod(a.v0, b.v1);
	uint64_t a1b0 = mult_mod(a.v1, b.v0);
	uint64_t r0 = add_mod(a0b0, (a1b1 == 0) ? 0 : (PR - a1b1)); // a0b0 - a1b1
	uint64_t r1 = add_mod(a0b1, a1b0);
	return {r0, r1};
}

// scalar s in F_p times an F_{p^2} element
static inline F2 f2_scal(uint64_t s, F2 a) {
	return {mult_mod(s, a.v0), mult_mod(s, a.v1)};
}

static inline bool f2_eq(F2 a, F2 b) {
	return a.v0 == b.v0 && a.v1 == b.v1;
}

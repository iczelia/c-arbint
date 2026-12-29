/*  Copyright (C) 2026 Kamila Szewczyk

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU Affero General Public License as published
    by the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Affero General Public License for more details.

    You should have received a copy of the GNU Affero General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.  */

#define _POSIX_C_SOURCE 200809L
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "arbint.h"

static double now(void) {
  struct timespec t;
  clock_gettime(CLOCK_MONOTONIC, &t);
  return (double) t.tv_sec * 1e9 + (double) t.tv_nsec;
}

#define CALIB(it, ...) do { long k_;  double t0_; \
  for (it = 1;; it *= 2) { t0_ = now();  for (k_ = 0; k_ < it; k_++) { __VA_ARGS__; } \
    if (now() - t0_ > 2e6) break; } } while (0)

#define TIMEN(best, it, ...) do { long k_;  double t0_ = now(), d_; \
  for (k_ = 0; k_ < (it); k_++) { __VA_ARGS__; } \
  d_ = (now() - t0_) / (double) (it);  if (d_ < (best)) (best) = d_; } while (0)

static const char * only;
static double geo_sum;
static int geo_n;

static void report(const char * op, long n, double ta, double tg) {
  printf("%-10s %8ld %14.1f %14.1f %7.2f%s\n", op, n, ta, tg, tg / ta, tg / ta < 1 ? "  <--" : "");
  fflush(stdout);
  geo_sum += __builtin_log(tg / ta);
  geo_n++;
}

static int want(const char * name) {
  size_t k;
  if (!only) return 1;
  k = strlen(only);
  if (k && only[k - 1] == '*') return !strncmp(only, name, k - 1);
  return !strcmp(only, name);
}

#define OP(name, arb, gmp) do { if (want(name)) { \
  double ta_ = 1e300, tg_ = 1e300;  long it_;  int rep_; \
  CALIB(it_, arb); \
  for (rep_ = 0; rep_ < 7; rep_++) { TIMEN(ta_, it_, arb);  TIMEN(tg_, it_, gmp); } \
  report(name, n, ta_, tg_); } } while (0)

static void to_mpz(mpz_t m, az_srcptr a) {
  mpz_import(m, az_size(a), -1, sizeof (az_limb), 0, 0, az_limbs(a));
  if (az_sgn(a) < 0) mpz_neg(m, m);
}

volatile uint64_t sink;

#define ROTMAX 4096
#define Fj(n, ...) for (j = 0; j < (n); j++) { __VA_ARGS__; }
static az_t ra[ROTMAX], rb[ROTMAX];
static mpz_t RA[ROTMAX], RB[ROTMAX];
static aq_t qa[ROTMAX], qb[ROTMAX];
static mpq_t QA[ROTMAX], QB[ROTMAX];
static int ROT;

static void to_mpq(mpq_ptr m, aq_srcptr a) {
  to_mpz(mpq_numref(m), aq_numref(a));  to_mpz(mpq_denref(m), aq_denref(a));
}

static void rand_q(aq_ptr q, az_rand_t * g, long n, long d) {
  az_urandomb(aq_numref(q), g, (size_t) n * 64);  az_setbit(aq_numref(q), (size_t) n * 64 - 1);
  az_urandomb(aq_denref(q), g, (size_t) d * 64);  az_setbit(aq_denref(q), (size_t) d * 64 - 1);
  aq_canonicalize(q);
}

static void bench_q(long n, az_rand_t * g) {
  int j, rot = (int) (n >= 4096 ? 16 : n >= 256 ? 64 : n >= 16 ? 1024 : ROTMAX);
  aq_t r, s;
  mpq_t R, S;
  char * str = malloc((size_t) n * 50 + 10);
  aq_inits(r, s, NULL);  mpq_inits(R, S, NULL);
  ROT = rot;
  Fj(rot,
    aq_init(qa[j]);  aq_init(qb[j]);  mpq_init(QA[j]);  mpq_init(QB[j]);
    rand_q(qa[j], g, n, n);  rand_q(qb[j], g, n, n);
    to_mpq(QA[j], qa[j]);  to_mpq(QB[j], qb[j]));
#define QA_ qa[k_ % ROT]
#define QB_ qb[k_ % ROT]
#define GQA_ QA[k_ % ROT]
#define GQB_ QB[k_ % ROT]
  OP("q_add", aq_add(r, QA_, QB_), mpq_add(R, GQA_, GQB_));
  OP("q_sub", aq_sub(r, QA_, QB_), mpq_sub(R, GQA_, GQB_));
  OP("q_mul", aq_mul(r, QA_, QB_), mpq_mul(R, GQA_, GQB_));
  OP("q_div", aq_div(r, QA_, QB_), mpq_div(R, GQA_, GQB_));
  OP("q_sqr", aq_mul(r, QA_, QA_), mpq_mul(R, GQA_, GQA_));
  OP("q_cmp", sink += (uint64_t) aq_cmp(QA_, QB_), sink += (uint64_t) mpq_cmp(GQA_, GQB_));
  OP("q_equal", sink += (uint64_t) aq_equal(QA_, QB_), sink += (uint64_t) mpq_equal(GQA_, GQB_));
  OP("q_cmp_z", sink += (uint64_t) aq_cmp_z(QA_, aq_numref(QB_)), sink += (uint64_t) mpq_cmp_z(GQA_, mpq_numref(GQB_)));
  OP("q_cmp_u64", sink += (uint64_t) aq_cmp_u64(QA_, 12345, 678), sink += (uint64_t) mpq_cmp_ui(GQA_, 12345, 678));
  OP("q_get_d", sink += aq_get_d(QA_) > 1, sink += mpq_get_d(GQA_) > 1);
  OP("q_inv", aq_inv(r, QA_), mpq_inv(R, GQA_));
  OP("q_add_z", aq_add_z(r, QA_, aq_numref(QB_)), (mpq_set_z(S, mpq_numref(GQB_)), mpq_add(R, GQA_, S)));
  OP("q_mul_z", aq_mul_z(r, QA_, aq_numref(QB_)), (mpq_set_z(S, mpq_numref(GQB_)), mpq_mul(R, GQA_, S)));
  OP("q_mul_2exp", aq_mul_2exp(r, QA_, 77), mpq_mul_2exp(R, GQA_, 77));
  Fj(rot, az_set(aq_denref(qb[j]), aq_denref(qa[j]));  aq_canonicalize(qb[j]);  to_mpq(QB[j], qb[j]));
  OP("q_add_eqd", aq_add(r, QA_, QB_), mpq_add(R, GQA_, GQB_));
  Fj(rot, az_set_u64(aq_denref(qb[j]), 1);  to_mpq(QB[j], qb[j]));
  OP("q_add_int", aq_add(r, QA_, QB_), mpq_add(R, GQA_, GQB_));
  OP("q_mul_int", aq_mul(r, QA_, QB_), mpq_mul(R, GQA_, GQB_));
  Fj(rot,
    az_mul(aq_numref(qb[j]), aq_numref(qa[j]), aq_numref(qa[j]));
    az_mul(aq_denref(qb[j]), aq_denref(qa[j]), aq_numref(qa[j]));
    to_mpq(QB[j], qb[j]));
  OP("q_canon", (aq_set(r, QB_), aq_canonicalize(r)), (mpq_set(R, GQB_), mpq_canonicalize(R)));
  if (n <= 10000) {
    OP("q_get_str", aq_get_str(str, 10, QA_), mpq_get_str(str, 10, GQA_));
    aq_get_str(str, 10, qa[0]);
    OP("q_set_str", aq_set_str(r, str, 10), (mpq_set_str(R, str, 10), mpq_canonicalize(R)));
  }
  Fj(rot, aq_clear(qa[j]);  aq_clear(qb[j]);  mpq_clear(QA[j]);  mpq_clear(QB[j]));
  aq_clears(r, s, NULL);  mpq_clears(R, S, NULL);
  free(str);
}

int main(int argc, char ** argv) {
  static const long ns[] = { 1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 100, 200, 500,
                             1000, 3000, 10000, 30000, 100000, 300000, 1000000 };
  long maxn = argc > 2 ? atol(argv[2]) : 100000;
  size_t i;
  az_rand_t g;
  only = argc > 1 && strcmp(argv[1], "all") ? argv[1] : NULL;
  az_rand_init(&g, 42);
  printf("%-10s %8s %14s %14s %7s\n", "op", "limbs", "arbint ns", "gmp ns", "ratio");
  for (i = 0; i < sizeof ns / sizeof *ns && ns[i] <= maxn; i++) {
    long n = ns[i];
    az_t a, b, c, d, e, r, q, s;
    mpz_t A, B, C, D, E, R, Q, S;
    char * str = malloc((size_t) n * 20 + 10);
    uint64_t u = UINT64_C(0x123456789abcdef);
    az_inits(a, b, c, d, e, r, q, s, NULL);
    mpz_inits(A, B, C, D, E, R, Q, S, NULL);
    az_urandomb(a, &g, (size_t) n * 64);  az_setbit(a, (size_t) n * 64 - 1);
    az_urandomb(b, &g, (size_t) n * 64);  az_setbit(b, (size_t) n * 64 - 1);  az_setbit(b, 0);
    az_mul(c, a, b);  az_set(e, c);  az_add(c, c, a);
    az_urandomb(d, &g, (size_t) (n / 3 + 1) * 64);  az_setbit(d, 0);
    to_mpz(A, a);  to_mpz(B, b);  to_mpz(C, c);  to_mpz(D, d);  to_mpz(E, e);
    OP("add", az_add(r, a, b), mpz_add(R, A, B));
    OP("sub", az_sub(r, a, b), mpz_sub(R, A, B));
    OP("mul", az_mul(r, a, b), mpz_mul(R, A, B));
    OP("mul3:1", az_mul(r, a, d), mpz_mul(R, A, D));
    OP("sqr", az_sqr(r, a), mpz_mul(R, A, A));
    OP("mul_1", az_mul_u64(r, a, u), mpz_mul_ui(R, A, u));
    OP("addmul_1", az_addmul_u64(r, a, u), mpz_addmul_ui(R, A, u));
    az_set(r, a);  mpz_set(R, A);
    OP("shl", az_mul_2exp(r, a, 13), mpz_mul_2exp(R, A, 13));
    OP("div", az_tdiv_qr(q, r, c, b), mpz_tdiv_qr(Q, R, C, B));
    OP("div3:1", az_tdiv_qr(q, r, a, d), mpz_tdiv_qr(Q, R, A, D));
    OP("div_q", az_tdiv_q(q, c, b), mpz_tdiv_q(Q, C, B));
    OP("fdiv_q3:1", az_fdiv_q(q, a, d), mpz_fdiv_q(Q, A, D));
    OP("divexact", az_divexact(q, e, b), mpz_divexact(Q, E, B));
    OP("div_1", az_tdiv_q_u64(r, a, u), mpz_tdiv_q_ui(R, A, u));
    OP("mod_1", sink += az_tdiv_u64(a, u), sink += mpz_tdiv_ui(A, u));
    OP("div_1n", az_tdiv_q_u64(r, a, ~u), mpz_tdiv_q_ui(R, A, ~u));
    OP("mod_1n", sink += az_tdiv_u64(a, ~u), sink += mpz_tdiv_ui(A, ~u));
    ROT = (int) (n >= 4096 ? 16 : n >= 256 ? 64 : n >= 16 ? 1024 : ROTMAX);
    { int j;
      Fj(ROT,
        az_init(ra[j]);  az_init(rb[j]);  mpz_init(RA[j]);  mpz_init(RB[j]);
        az_urandomb(ra[j], &g, (size_t) n * 64);  az_setbit(ra[j], (size_t) n * 64 - 1);
        az_urandomb(rb[j], &g, (size_t) n * 64);  az_setbit(rb[j], (size_t) n * 64 - 1);  az_setbit(rb[j], 0);
        to_mpz(RA[j], ra[j]);  to_mpz(RB[j], rb[j]));
    }
#define RA_ ra[k_ % ROT]
#define RB_ rb[k_ % ROT]
#define GA_ RA[k_ % ROT]
#define GB_ RB[k_ % ROT]
    if (n <= 100000) {
      OP("gcd", az_gcd(r, RA_, RB_), mpz_gcd(R, GA_, GB_));
      OP("sqrt", az_sqrt(r, a), mpz_sqrt(R, A));
      OP("get_str", az_get_str(str, 10, a), mpz_get_str(str, 10, A));
      az_get_str(str, 10, a);
      OP("set_str", az_set_str(r, str, 10), mpz_set_str(R, str, 10));
    }
    if (n <= 10000) OP("gcdext", az_gcdext(r, q, s, RA_, RB_), mpz_gcdext(R, Q, S, GA_, GB_));
    if (n <= 10000) OP("kronecker", sink += (uint64_t) az_kronecker(RA_, RB_), sink += (uint64_t) mpz_kronecker(GA_, GB_));
    if (n <= 1000) OP("invert", az_invert(r, RA_, RB_), mpz_invert(R, GA_, GB_));
    if (n <= 64) OP("powm", az_powm(r, RA_, RA_, RB_), mpz_powm(R, GA_, GA_, GB_));
    if (n <= 16) OP("nextprime", az_nextprime(r, RA_), mpz_nextprime(R, GA_));
    { az_t w1, w2, h, nb, na;
      mpz_t W1, W2, H, NB, NA;
      az_inits(w1, w2, h, nb, na, NULL);  mpz_inits(W1, W2, H, NB, NA, NULL);
      az_urandomb(w1, &g, 64);  az_setbit(w1, 63);  az_setbit(w1, 0);
      az_urandomb(w2, &g, 128);  az_setbit(w2, 127);  az_setbit(w2, 0);
      az_urandomb(h, &g, (size_t) (n / 2 + 1) * 64);  az_setbit(h, (size_t) (n / 2 + 1) * 64 - 1);
      az_neg(nb, b);  az_neg(na, a);
      to_mpz(W1, w1);  to_mpz(W2, w2);  to_mpz(H, h);  to_mpz(NB, nb);  to_mpz(NA, na);
      OP("mul_z1", az_mul(r, a, w1), mpz_mul(R, A, W1));
      OP("mul_z2", az_mul(r, a, w2), mpz_mul(R, A, W2));
      OP("mul2:1", az_mul(r, a, h), mpz_mul(R, A, H));
      OP("add_z1", az_add(r, a, w1), mpz_add(R, A, W1));
      OP("sub_z1", az_sub(r, a, w1), mpz_sub(R, A, W1));
      OP("add_neg", az_add(r, a, nb), mpz_add(R, A, NB));
      az_set(r, a);  mpz_set(R, A);
      OP("addmul_z1", az_addmul(r, a, w1), mpz_addmul(R, A, W1));
      OP("div_z1", az_tdiv_q(q, a, w1), mpz_tdiv_q(Q, A, W1));
      OP("mod_z1", az_tdiv_r(r, a, w1), mpz_tdiv_r(R, A, W1));
      OP("div_z2", az_tdiv_q(q, a, w2), mpz_tdiv_q(Q, A, W2));
      OP("gcd_z1", az_gcd(r, RA_, w1), mpz_gcd(R, GA_, W1));
      OP("shr", az_tdiv_q_2exp(r, a, 13), mpz_tdiv_q_2exp(R, A, 13));
      OP("fshr_neg", az_fdiv_q_2exp(r, na, 13), mpz_fdiv_q_2exp(R, NA, 13));
      OP("cmp", sink += (uint64_t) az_cmp(a, b), sink += (uint64_t) mpz_cmp(A, B));
      OP("and", az_and(r, a, b), mpz_and(R, A, B));
      OP("xor", az_xor(r, a, b), mpz_xor(R, A, B));
      OP("and_neg", az_and(r, a, nb), mpz_and(R, A, NB));
      OP("ior", az_ior(r, a, b), mpz_ior(R, A, B));
      OP("com", az_com(r, a), mpz_com(R, A));
      OP("add_u64", az_add_u64(r, a, u), mpz_add_ui(R, A, u));
      OP("sub_u64", az_sub_u64(r, a, u), mpz_sub_ui(R, A, u));
      OP("cmp_u64", sink += (uint64_t) az_cmp_u64(w1, u), sink += (uint64_t) mpz_cmp_ui(W1, u));
      OP("cmpabs", sink += (uint64_t) az_cmpabs(a, nb), sink += (uint64_t) mpz_cmpabs(A, NB));
      az_set(r, a);  mpz_set(R, A);
      OP("submul_z1", az_submul(r, a, w1), mpz_submul(R, A, W1));
      az_set(r, a);  mpz_set(R, A);
      OP("submul2:1", az_submul(r, a, h), mpz_submul(R, A, H));
      az_mul_u64(s, a, u);  to_mpz(S, s);
      OP("divexact_1", az_divexact_u64(q, s, u), mpz_divexact_ui(Q, S, u));
      { az_t d16;  mpz_t D16;
        az_init(d16);  mpz_init(D16);
        az_urandomb(d16, &g, 16 * 64);  az_setbit(d16, 16 * 64 - 1);  to_mpz(D16, d16);
        az_mul(s, a, w2);  to_mpz(S, s);
        OP("divexact_z2", az_divexact(q, s, w2), mpz_divexact(Q, S, W2));
        az_mul(s, a, d16);  to_mpz(S, s);
        OP("divexact_16", az_divexact(q, s, d16), mpz_divexact(Q, S, D16));
        az_mul(s, a, h);  to_mpz(S, s);
        OP("divexact2:1", az_divexact(q, s, h), mpz_divexact(Q, S, H));
        az_clear(d16);  mpz_clear(D16);
      }
      OP("divisible", sink += (uint64_t) az_divisible_p(e, b), sink += (uint64_t) mpz_divisible_p(E, B));
      OP("congruent", sink += (uint64_t) az_congruent_p(c, a, b), sink += (uint64_t) mpz_congruent_p(C, A, B));
      OP("tdiv_r2exp", az_tdiv_r_2exp(r, a, (uint64_t) n * 64 - 13), mpz_tdiv_r_2exp(R, A, (mp_bitcnt_t) n * 64 - 13));
      OP("fdiv_r2exp-", az_fdiv_r_2exp(r, na, (uint64_t) n * 64 - 13), mpz_fdiv_r_2exp(R, NA, (mp_bitcnt_t) n * 64 - 13));
      OP("cdiv_q2exp", az_cdiv_q_2exp(q, a, 13), mpz_cdiv_q_2exp(Q, A, 13));
      OP("popcount", sink += az_popcount(a), sink += mpz_popcount(A));
      OP("hamdist", sink += az_hamdist(a, b), sink += mpz_hamdist(A, B));
      OP("scan1", sink += az_scan1(a, (size_t) n * 32), sink += mpz_scan1(A, (mp_bitcnt_t) n * 32));
      OP("sizeinbase", sink += az_sizeinbase(a, 10), sink += mpz_sizeinbase(A, 10));
      OP("get_d", sink += az_get_d(a) > 1, sink += mpz_get_d(A) > 1);
      OP("export", az_export(str, NULL, -1, 8, 0, 0, a), mpz_export(str, NULL, -1, 8, 0, 0, A));
      OP("import", az_import(r, (size_t) n, -1, 8, 0, 0, str), mpz_import(R, (size_t) n, -1, 8, 0, 0, str));
      OP("sqrtrem", az_sqrtrem(r, s, a), mpz_sqrtrem(R, S, A));
      if (n <= 30000) OP("root3", az_root(r, a, 3), mpz_root(R, A, 3));
      OP("perfsq", sink += (uint64_t) az_perfect_square_p(a), sink += (uint64_t) mpz_perfect_square_p(A));
      az_sqr(s, a);  to_mpz(S, s);
      OP("perfsq_y", sink += (uint64_t) az_perfect_square_p(s), sink += (uint64_t) mpz_perfect_square_p(S));
      if (n <= 1000) OP("perfpow", sink += (uint64_t) az_perfect_power_p(a), sink += (uint64_t) mpz_perfect_power_p(A));
      if (n <= 3000) OP("pow_u64", az_pow_u64(r, a, 7), mpz_pow_ui(R, A, 7));
      if (n <= 1000) OP("powm_u64", az_powm_u64(r, RA_, 65537, RB_), mpz_powm_ui(R, GA_, 65537, GB_));
      if (n <= 64) OP("prime_p", sink += (uint64_t) az_probab_prime_p(RA_, 25), sink += (uint64_t) mpz_probab_prime_p(GA_, 25));
      if (n <= 10000) OP("lcm", az_lcm(r, RA_, RB_), mpz_lcm(R, GA_, GB_));
      { az_t t3;  mpz_t T3;
        az_init(t3);  mpz_init(T3);  az_set_u64(t3, 3);  mpz_set_ui(T3, 3);
        az_pow_u64(s, t3, 40);  az_mul(s, s, a);  to_mpz(S, s);
        OP("remove", sink += az_remove(r, s, t3), sink += mpz_remove(R, S, T3));
        az_clear(t3);  mpz_clear(T3);
      }
      az_clears(w1, w2, h, nb, na, NULL);  mpz_clears(W1, W2, H, NB, NA, NULL);
    }
    { int j;
      Fj(ROT, az_clear(ra[j]);  az_clear(rb[j]);  mpz_clear(RA[j]);  mpz_clear(RB[j]));
    }
    if (n <= 30000) {
      unsigned long k = (unsigned long) n * 40;
      OP("fac", az_fac_u64(r, k), mpz_fac_ui(R, k));
      OP("fib", az_fib_u64(r, (uint64_t) n * 90), mpz_fib_ui(R, (unsigned long) n * 90));
      OP("bin", az_bin_uu(r, k, k / 3), mpz_bin_uiui(R, k, k / 3));
      OP("2fac", az_2fac_u64(r, k), mpz_2fac_ui(R, k));
      OP("mfac5", az_mfac_u64(r, k, 5), mpz_mfac_uiui(R, k, 5));
      OP("primorial", az_primorial_u64(r, k), mpz_primorial_ui(R, k));
      OP("lucnum", az_lucnum_u64(r, (uint64_t) n * 90), mpz_lucnum_ui(R, (unsigned long) n * 90));
      OP("bin_big", az_bin_u64(r, a, 20), mpz_bin_ui(R, A, 20));
      OP("mfac5_c", az_mfac_u64(r, k + 1, 5), mpz_mfac_uiui(R, k + 1, 5));
      if (n <= 1000) {
        az_t x2;  mpz_t X2;
        az_init(x2);  mpz_init(X2);
        az_urandomb(x2, &g, 128);  az_setbit(x2, 127);  to_mpz(X2, x2);
        OP("bin_k", az_bin_u64(r, x2, 4 * (uint64_t) n), mpz_bin_ui(R, X2, 4 * (unsigned long) n));
        az_clear(x2);  mpz_clear(X2);
      }
    }
    if (n <= 30000) bench_q(n, &g);
    az_clears(a, b, c, d, e, r, q, s, NULL);
    mpz_clears(A, B, C, D, E, R, Q, S, NULL);
    free(str);
  }
  if (geo_n) printf("geometric mean ratio %.3f over %d\n", __builtin_exp(geo_sum / geo_n), geo_n);
  return 0;
}

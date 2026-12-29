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

#include "t_harness.h"
#include <gmp.h>
#include <math.h>

static void to_mpz(mpz_t m, az_srcptr a) {
  mpz_import(m, az_size(a), -1, sizeof (az_limb), 0, 0, az_limbs(a));
  if (az_sgn(a) < 0) mpz_neg(m, m);
}

static void set_u64(mpz_ptr m, uint64_t v) { mpz_import(m, 1, -1, sizeof v, 0, 0, &v); }

static void set_i64(mpz_ptr m, int64_t v) {
  set_u64(m, v < 0 ? -(uint64_t) v : (uint64_t) v);
  if (v < 0) mpz_neg(m, m);
}

static uint64_t low64(mpz_srcptr m) {
  uint64_t v = mpz_getlimbn(m, 0);
  if (GMP_LIMB_BITS == 32) v |= (uint64_t) mpz_getlimbn(m, 1) << 16 << 16;
  return v;
}

static int fits64(mpz_srcptr m) { return mpz_sizeinbase(m, 2) <= 64; }

static int same(az_srcptr a, mpz_srcptr m) {
  size_t n = az_size(a);
  if (az_sgn(a) != mpz_sgn(m) || n != mpz_size(m)) return 0;
  return !n || !memcmp(az_limbs(a), mpz_limbs_read(m), n * sizeof (az_limb));
}

static void from_mpz(az_ptr a, mpz_srcptr m) {
  char * s = mpz_get_str(NULL, 16, m);
  az_set_str(a, s, 16);
  free(s);
}

static void show(const char * what, az_srcptr a, mpz_srcptr m) {
  char * s = az_get_str(NULL, 16, a), * t = mpz_get_str(NULL, 16, m);
  fprintf(stderr, "  %s: arbint %.160s\n", what, s);
  fprintf(stderr, "  %s: gmp    %.160s\n", what, t);
  free(s);  free(t);
}

#define SAME(a, m, ...) do { t_count++;  if (!same((a), (m))) { t_fail++; \
  if (t_fail < 2000) { fprintf(stderr, "%s:%d: mismatch: ", __FILE__, __LINE__); \
  fprintf(stderr, __VA_ARGS__);  fputc('\n', stderr); \
  if (t_fail < 20) show("result", (a), (m)); } } } while (0)

static az_rand_t g;
static size_t big;

static void to_mpq(mpq_ptr m, aq_srcptr a) {
  to_mpz(mpq_numref(m), aq_numref(a));  to_mpz(mpq_denref(m), aq_denref(a));
}

static int sameq(aq_srcptr a, mpq_srcptr m) {
  return same(aq_numref(a), mpq_numref(m)) && same(aq_denref(a), mpq_denref(m));
}

static void showq(aq_srcptr a, mpq_srcptr m) {
  show("num", aq_numref(a), mpq_numref(m));
  show("den", aq_denref(a), mpq_denref(m));
}

#define SAMEQ(a, m, ...) do { t_count++;  if (!sameq((a), (m))) { t_fail++; \
  if (t_fail < 2000) { fprintf(stderr, "%s:%d: mismatch: ", __FILE__, __LINE__); \
  fprintf(stderr, __VA_ARGS__);  fputc('\n', stderr); \
  if (t_fail < 20) showq((a), (m)); } } } while (0)

static int sgn(int c) { return (c > 0) - (c < 0); }

static void rand_q(aq_ptr q, az_ptr f, size_t nl, size_t dl) {
  uint64_t x = az_rand_u64(&g);
  t_rand(aq_numref(q), &g, nl, 1);
  if (x % 7 == 0) az_set_u64(aq_denref(q), 1);
  else {
    do t_rand(aq_denref(q), &g, dl, 0); while (!az_sgn(aq_denref(q)));
  }
  if ((x >> 8) % 3 == 0) {
    t_rand(f, &g, 1 + (x >> 16) % 4, 0);
    if (az_sgn(f)) { az_mul(aq_numref(q), aq_numref(q), f);  az_mul(aq_denref(q), aq_denref(q), f); }
  }
  aq_canonicalize(q);
}

static void test_q(uint64_t iters) {
  aq_t a, b, c, x;
  az_t f, z;
  mpq_t A, B, C, X;
  mpz_t Z, F;
  uint64_t it;
  aq_inits(a, b, c, x, NULL);  az_inits(f, z, NULL);
  mpq_inits(A, B, C, X, NULL);  mpz_inits(Z, F, NULL);
  for (it = 0; it < iters; it++) {
    uint64_t u = az_rand_u64(&g), v = az_rand_u64(&g);
    size_t m = (u & 3) == 0 ? 1 : (u & 3) == 1 ? 1 + v % 4 : (u & 3) == 2 ? t_size(&g, big / 4) : 1 + v % 12;
    size_t an = 1 + az_rand_u64(&g) % m, ad = 1 + az_rand_u64(&g) % m;
    size_t bn = 1 + az_rand_u64(&g) % m, bd = 1 + az_rand_u64(&g) % m;
    int k = (int) (v % 9);
    rand_q(a, f, an, ad);  rand_q(b, f, bn, bd);
    if (k == 1) { az_set(aq_denref(b), aq_denref(a));  aq_canonicalize(b); }
    if (k == 2) { az_mul(aq_denref(b), aq_denref(b), aq_denref(a));  aq_canonicalize(b); }
    if (k == 3) { az_set(aq_numref(b), aq_numref(a));  az_add_u64(aq_denref(b), aq_denref(a), v >> 60);  aq_canonicalize(b); }
    if (k == 4) aq_set(b, a);
    if (k == 5) aq_neg(b, a);
    to_mpq(A, a);  to_mpq(B, b);
    CHECK(mpz_cmp_ui(mpq_denref(A), 0) > 0);
    mpq_set(C, A);  mpq_canonicalize(C);  CHECK(mpq_equal(A, C));
    aq_add(x, a, b);  mpq_add(X, A, B);  SAMEQ(x, X, "q add %zu/%zu %zu/%zu k%d", an, ad, bn, bd, k);
    aq_sub(x, a, b);  mpq_sub(X, A, B);  SAMEQ(x, X, "q sub %zu/%zu %zu/%zu k%d", an, ad, bn, bd, k);
    aq_mul(x, a, b);  mpq_mul(X, A, B);  SAMEQ(x, X, "q mul %zu/%zu %zu/%zu k%d", an, ad, bn, bd, k);
    aq_set(c, a);  aq_add(c, c, b);  mpq_add(X, A, B);  SAMEQ(c, X, "q add alias a");
    aq_set(c, b);  aq_sub(c, a, c);  mpq_sub(X, A, B);  SAMEQ(c, X, "q sub alias b");
    aq_set(c, a);  aq_mul(c, b, c);  mpq_mul(X, A, B);  SAMEQ(c, X, "q mul alias b");
    aq_set(c, a);  aq_add(c, c, c);  mpq_add(X, A, A);  SAMEQ(c, X, "q add self");
    aq_set(c, a);  aq_sub(c, c, c);  CHECK(aq_sgn(c) == 0 && az_cmp_u64(aq_denref(c), 1) == 0);
    aq_set(c, a);  aq_mul(c, c, c);  mpq_mul(X, A, A);  SAMEQ(c, X, "q mul self");
    aq_sqr(x, b);  mpq_mul(X, B, B);  SAMEQ(x, X, "q sqr");
    if (aq_sgn(b)) {
      aq_div(x, a, b);  mpq_div(X, A, B);  SAMEQ(x, X, "q div %zu/%zu %zu/%zu k%d", an, ad, bn, bd, k);
      aq_set(c, b);  aq_div(c, a, c);  SAMEQ(c, X, "q div alias b");
      aq_set(c, a);  aq_div(c, c, b);  SAMEQ(c, X, "q div alias a");
      aq_inv(x, b);  mpq_inv(X, B);  SAMEQ(x, X, "q inv");
      aq_set(c, b);  aq_inv(c, c);  SAMEQ(c, X, "q inv alias");
      az_set(z, aq_numref(b));  aq_div_z(x, a, z);  mpq_set_z(C, mpq_numref(B));  mpq_div(X, A, C);
      SAMEQ(x, X, "q div_z");
    }
    aq_neg(x, a);  mpq_neg(X, A);  SAMEQ(x, X, "q neg");
    aq_abs(x, a);  mpq_abs(X, A);  SAMEQ(x, X, "q abs");
    CHECK_MSG(aq_cmp(a, b) == sgn(mpq_cmp(A, B)), "q cmp %zu/%zu %zu/%zu k%d", an, ad, bn, bd, k);
    CHECK(aq_cmp(b, a) == sgn(mpq_cmp(B, A)));
    { mpq_t P, Q2;
      mpq_inits(P, Q2, NULL);
      mpq_abs(P, A);  mpq_abs(Q2, B);
      CHECK_MSG(aq_cmpabs(a, b) == sgn(mpq_cmp(P, Q2)), "q cmpabs");
      mpq_clears(P, Q2, NULL);
    }
    CHECK(aq_equal(a, b) == mpq_equal(A, B));
    t_rand(z, &g, 1 + v % (m + 1), 1);  to_mpz(Z, z);
    if (k == 6) { az_fdiv_q(z, aq_numref(a), aq_denref(a));  to_mpz(Z, z); }
    CHECK_MSG(aq_cmp_z(a, z) == sgn(mpq_cmp_z(A, Z)), "q cmp_z");
    aq_add_z(x, a, z);  mpq_set_z(C, Z);  mpq_add(X, A, C);  SAMEQ(x, X, "q add_z");
    aq_sub_z(x, a, z);  mpq_sub(X, A, C);  SAMEQ(x, X, "q sub_z");
    aq_mul_z(x, a, z);  mpq_mul(X, A, C);  SAMEQ(x, X, "q mul_z");
    aq_set(c, a);  aq_add_z(c, c, aq_numref(c));  mpq_set_z(C, mpq_numref(A));  mpq_add(X, A, C);
    SAMEQ(c, X, "q add_z alias");
    { int64_t s = (int64_t) u >> (v % 64);
      aq_mul_i64(x, a, s);  az_set_i64(z, s);  to_mpz(Z, z);  mpq_set_z(C, Z);  mpq_mul(X, A, C);
      SAMEQ(x, X, "q mul_i64");
    }
    { unsigned long n = (unsigned long) (u >> (v % 64)), d = (unsigned long) (v >> (u % 64)) | 1;
      long sn = (long) u >> (v % 64);
      CHECK_MSG(aq_cmp_u64(a, n, d) == sgn(mpq_cmp_ui(A, n, d)), "q cmp_u64");
      CHECK_MSG(aq_cmp_i64(a, sn, d) == sgn(mpq_cmp_si(A, sn, d)), "q cmp_i64");
      aq_set_u64(x, n, d);  mpq_set_ui(X, n, d);  mpq_canonicalize(X);  SAMEQ(x, X, "q set_u64");
      aq_set_i64(x, sn, d);  mpq_set_si(X, sn, d);  mpq_canonicalize(X);  SAMEQ(x, X, "q set_i64");
    }
    aq_mul_2exp(x, a, v % 200);  mpq_mul_2exp(X, A, v % 200);  SAMEQ(x, X, "q mul_2exp");
    aq_div_2exp(x, a, v % 200);  mpq_div_2exp(X, A, v % 200);  SAMEQ(x, X, "q div_2exp");
    aq_set(c, a);  aq_div_2exp(c, c, v % 200);  SAMEQ(c, X, "q div_2exp alias");
    { double d = aq_get_d(a), e = mpq_get_d(A);
      CHECK_MSG(d == e, "q get_d %zu/%zu %.17g %.17g", an, ad, d, e);
      if (isfinite(e)) { aq_set_d(x, e);  mpq_set_d(X, e);  SAMEQ(x, X, "q set_d"); }
      e = ldexp((double) ((int64_t) u >> 11), (int) (v % 2000) - 1100);
      aq_set_d(x, e);  mpq_set_d(X, e);  SAMEQ(x, X, "q set_d small/large");
      CHECK_MSG(aq_get_d(x) == e, "q get_d roundtrip %.17g", e);
    }
    aq_floor(z, a);  mpz_fdiv_q(Z, mpq_numref(A), mpq_denref(A));  SAME(z, Z, "q floor");
    aq_ceil(z, a);  mpz_cdiv_q(Z, mpq_numref(A), mpq_denref(A));  SAME(z, Z, "q ceil");
    aq_trunc(z, a);  mpz_tdiv_q(Z, mpq_numref(A), mpq_denref(A));  SAME(z, Z, "q trunc");
    if (m < 40) {
      int base = 2 + (int) (v % 61);
      char * s = aq_get_str(NULL, base, a), * t = mpq_get_str(NULL, base, A);
      CHECK_MSG(!strcmp(s, t), "q get_str base %d", base);
      CHECK(aq_set_str(x, t, base) == 0 && aq_equal(x, a));
      free(s);  free(t);
    }
    if (m < 8) {
      int e = (int) (v % 7) - 3;
      if (e >= 0 || aq_sgn(a)) {
        aq_pow_i64(x, a, e);
        mpq_set_ui(X, 1, 1);
        { int i;
          for (i = 0; i < (e < 0 ? -e : e); i++) mpq_mul(X, X, A);
          if (e < 0) mpq_inv(X, X);
        }
        SAMEQ(x, X, "q pow %d", e);
      }
    }
    aq_set(c, b);  aq_addmul(c, a, b);  mpq_mul(X, A, B);  mpq_add(X, B, X);  SAMEQ(c, X, "q addmul");
    aq_set(c, b);  aq_submul(c, a, b);  mpq_mul(X, A, B);  mpq_sub(X, B, X);  SAMEQ(c, X, "q submul");
    az_mul(z, aq_numref(a), f);  az_mul(f, aq_denref(a), f);
    if (az_sgn(f)) {
      if (v & 1) az_neg(f, f);
      to_mpz(mpq_numref(X), z);  to_mpz(mpq_denref(X), f);  mpq_canonicalize(X);
      aq_set_zz(x, z, f);  SAMEQ(x, X, "q set_zz");
    }
  }
  { unsigned i, j;
    for (i = 1; i <= 128; i++)
      for (j = 1; j <= 128; j++) {
        az_set_u64(z, 1);  az_mul_2exp(z, z, i);  az_sub_u64(z, z, i % 3);
        az_set_u64(f, 1);  az_mul_2exp(f, f, j - 1);  az_add_u64(f, f, j % 5 ? 1 : 0);
        aq_set_zz(x, z, f);  to_mpq(X, x);
        CHECK_MSG(aq_get_d(x) == mpq_get_d(X), "q get_d %u/%u bits", i, j);
      }
  }
  { static const uint64_t m[] = {
      3, 5, (UINT64_C(1) << 53) - 1, (UINT64_C(1) << 53) + 1,
      (UINT64_C(1) << 54) - 1, UINT64_C(0x1fffffffffffff) * 3
    };
    unsigned i, j, t;
    for (i = 0; i < sizeof m / sizeof *m; i++)
      for (j = 100; j <= 700; j += 150)
        for (t = 0; t < 4; t++) {
          az_set_u64(f, 1);  az_mul_2exp(f, f, j);  az_add_u64(f, f, 2 * t + 1);
          az_mul_u64(z, f, m[i]);
          if (t & 1) az_add_u64(z, z, 1);  else az_sub_u64(z, z, 1);
          if (t & 2) az_mul_2exp(z, z, j / 3);
          aq_set_zz(x, z, f);  to_mpq(X, x);
          CHECK_MSG(aq_get_d(x) == mpq_get_d(X), "q get_d near %u", i);
          aq_inv(x, x);  to_mpq(X, x);
          CHECK_MSG(aq_get_d(x) == mpq_get_d(X), "q get_d near inv %u", i);
        }
  }
  CHECK(aq_set_str(x, "12/0", 10) == -1);
  CHECK(aq_set_str(x, "-12/-18", 10) == 0 && aq_cmp_i64(x, 2, 3) == 0);
  aq_clears(a, b, c, x, NULL);  az_clears(f, z, NULL);
  mpq_clears(A, B, C, X, NULL);  mpz_clears(Z, F, NULL);
}

int main(void) {
  uint64_t seed = t_env("ARB_SEED", 1), iters = t_env("ARB_ITERS", 3000), it;
  az_t a, b, c, d, q, r, x, y;
  mpz_t A, B, C, D, Q, R, X, Y, U, T;
  big = (size_t) t_env("ARB_BIG", 3000);
  az_rand_init(&g, seed);
  az_inits(a, b, c, d, q, r, x, y, NULL);
  mpz_inits(A, B, C, D, Q, R, X, Y, U, T, NULL);
  for (it = 0; it < iters; it++) {
    size_t an = t_size(&g, big), bn = t_size(&g, big);
    uint64_t u = az_rand_u64(&g), u2 = az_rand_u64(&g);
    unsigned k = (unsigned) (az_rand_u64(&g) % 300);
    if (u2 & 1) u >>= (u2 >> 1) % 64;
    t_rand(a, &g, an, 1);  t_rand(b, &g, bn, 1);  t_rand(c, &g, 1 + an % 8, 1);
    to_mpz(A, a);  to_mpz(B, b);  to_mpz(C, c);  set_u64(U, u);

    az_add(x, a, b);  mpz_add(X, A, B);  SAME(x, X, "add %zu %zu", an, bn);
    az_sub(x, a, b);  mpz_sub(X, A, B);  SAME(x, X, "sub");
    az_set(x, a);  az_add(x, x, x);  mpz_add(X, A, A);  SAME(x, X, "add aliased");
    az_set(x, a);  az_sub(x, b, x);  mpz_sub(X, B, A);  SAME(x, X, "sub aliased");
    az_mul(x, a, b);  mpz_mul(X, A, B);  SAME(x, X, "mul %zu %zu", an, bn);
    az_set(x, a);  az_mul(x, x, b);  SAME(x, X, "mul aliased");
    az_set(x, a);  az_mul(x, x, x);  mpz_mul(X, A, A);  SAME(x, X, "mul self %zu", an);
    az_sqr(x, b);  mpz_mul(X, B, B);  SAME(x, X, "sqr %zu", bn);
    az_set(x, c);  az_addmul(x, a, b);  mpz_set(X, C);  mpz_addmul(X, A, B);  SAME(x, X, "addmul");
    az_set(x, c);  az_submul(x, a, b);  mpz_set(X, C);  mpz_submul(X, A, B);  SAME(x, X, "submul");
    az_set(x, b);  az_addmul_u64(x, a, u);  mpz_set(X, B);  mpz_addmul(X, A, U);  SAME(x, X, "addmul_u64");
    az_set(x, b);  az_submul_u64(x, a, u);  mpz_set(X, B);  mpz_submul(X, A, U);  SAME(x, X, "submul_u64");
    az_mul_u64(x, a, u);  mpz_mul(X, A, U);  SAME(x, X, "mul_u64");
    az_add_u64(x, a, u);  mpz_add(X, A, U);  SAME(x, X, "add_u64");
    az_sub_u64(x, a, u);  mpz_sub(X, A, U);  SAME(x, X, "sub_u64");
    az_u64_sub(x, u, a);  mpz_sub(X, U, A);  SAME(x, X, "u64_sub");
    az_mul_2exp(x, a, k);  mpz_mul_2exp(X, A, k);  SAME(x, X, "mul_2exp %u", k);
    az_set(x, a);  az_mul_2exp(x, x, k);  SAME(x, X, "mul_2exp aliased");
    az_neg(x, a);  mpz_neg(X, A);  SAME(x, X, "neg");
    CHECK(az_cmp(a, b) == (mpz_cmp(A, B) > 0) - (mpz_cmp(A, B) < 0));
    CHECK(az_cmpabs(a, b) == (mpz_cmpabs(A, B) > 0) - (mpz_cmpabs(A, B) < 0));
    CHECK(az_cmp_u64(a, u) == (mpz_cmp(A, U) > 0) - (mpz_cmp(A, U) < 0));
    { double v = mpz_get_d(A), w[5];
      int j;
      w[0] = v;  w[1] = nextafter(v, HUGE_VAL);  w[2] = nextafter(v, -HUGE_VAL);  w[3] = v + 0.5;
      w[4] = ldexp((double) (int64_t) u, (int) (u2 % 200) - 70);
      for (j = 0; j < 5; j++) {
        int c1 = az_cmp_d(a, w[j]), c2 = mpz_cmp_d(A, w[j]);
        CHECK_MSG((c1 > 0) - (c1 < 0) == (c2 > 0) - (c2 < 0), "cmp_d %zu", an);
        if (isfinite(w[j])) { az_set_d(x, w[j]);  mpz_set_d(X, w[j]);  SAME(x, X, "set_d"); }
      }
    }
    az_mul_i64(x, a, (int64_t) u);  set_i64(X, (int64_t) u);  mpz_mul(X, A, X);  SAME(x, X, "mul_i64");
    if (u) { az_lcm_u64(x, a, u);  mpz_lcm(X, A, U);  SAME(x, X, "lcm_u64"); }
    { mpz_t lo, hi;
      mpz_inits(lo, hi, NULL);
      set_i64(lo, INT64_MIN);  set_i64(hi, INT64_MAX);
      CHECK(az_fits_i64(a) == (mpz_cmp(A, lo) >= 0 && mpz_cmp(A, hi) <= 0));
      CHECK(az_fits_u64(a) == (mpz_sgn(A) >= 0 && mpz_sizeinbase(A, 2) <= 64));
      mpz_clears(lo, hi, NULL);
    }
    CHECK(az_get_u64(a) == low64(A) * (mpz_sgn(A) < 0 ? -1ull : 1ull) || az_size(a) == 0);
    CHECK_MSG(az_get_d(a) == mpz_get_d(A), "get_d %zu", an);

    if (az_sgn(b)) {
      az_tdiv_qr(q, r, a, b);  mpz_tdiv_qr(Q, R, A, B);
      SAME(q, Q, "tdiv q %zu %zu", an, bn);  SAME(r, R, "tdiv r %zu %zu", an, bn);
      az_fdiv_qr(q, r, a, b);  mpz_fdiv_qr(Q, R, A, B);  SAME(q, Q, "fdiv q");  SAME(r, R, "fdiv r");
      az_cdiv_qr(q, r, a, b);  mpz_cdiv_qr(Q, R, A, B);  SAME(q, Q, "cdiv q");  SAME(r, R, "cdiv r");
      az_set(x, a);  az_tdiv_q(x, x, b);  mpz_tdiv_q(X, A, B);  SAME(x, X, "tdiv_q aliased");
      az_set(x, b);  az_fdiv_r(x, a, x);  mpz_fdiv_r(X, A, B);  SAME(x, X, "fdiv_r aliased");
      az_mod(x, a, b);  mpz_mod(X, A, B);  SAME(x, X, "mod");
      az_set(x, b);  az_mod(x, a, x);  SAME(x, X, "mod aliased");
      az_set(x, b);  az_tdiv_r(x, a, x);  mpz_tdiv_r(X, A, B);  SAME(x, X, "tdiv_r aliased");
      az_set(x, a);  az_cdiv_r(x, x, b);  mpz_cdiv_r(X, A, B);  SAME(x, X, "cdiv_r aliased");
      az_fdiv_q(x, a, b);  mpz_fdiv_q(X, A, B);  SAME(x, X, "fdiv_q %zu %zu", an, bn);
      az_cdiv_q(x, a, b);  mpz_cdiv_q(X, A, B);  SAME(x, X, "cdiv_q %zu %zu", an, bn);
      az_mul(y, b, c);  az_add_u64(y, y, u2 & 3);  if (u2 & 4) az_sub_u64(y, y, u2 & 7);
      if (u2 & 8) az_add(y, y, b);
      if (u2 & 16) az_sub(y, y, b);
      to_mpz(Y, y);
      az_tdiv_q(x, y, b);  mpz_tdiv_q(X, Y, B);  SAME(x, X, "tdiv_q short %zu", bn);
      az_fdiv_q(x, y, b);  mpz_fdiv_q(X, Y, B);  SAME(x, X, "fdiv_q short %zu", bn);
      az_cdiv_q(x, y, b);  mpz_cdiv_q(X, Y, B);  SAME(x, X, "cdiv_q short %zu", bn);
      az_mul(x, a, b);  az_divexact(y, x, b);  SAME(y, A, "divexact");
      CHECK(az_divisible_p(x, b));
      CHECK(az_divisible_p(a, b) == mpz_divisible_p(A, B));
      if (az_sgn(c)) {
        az_mul_2exp(d, c, 64 * (1 + u2 % 3));  az_mul(x, a, d);  az_divexact(x, x, d);
        SAME(x, A, "divexact in place by c B^k");
      }
      CHECK(az_congruent_p(a, c, b) == mpz_congruent_p(A, C, B));
    }
    if (u) {
      uint64_t r1, r2;
      r1 = az_tdiv_qr_u64(q, r, a, u);  mpz_tdiv_qr(Q, R, A, U);  r2 = low64(R);
      CHECK(r1 == r2);  SAME(q, Q, "tdiv_qr_u64");  SAME(r, R, "tdiv_qr_u64 r");
      r1 = az_fdiv_qr_u64(q, r, a, u);  mpz_fdiv_qr(Q, R, A, U);  r2 = low64(R);
      CHECK(r1 == r2);  SAME(q, Q, "fdiv_qr_u64");  SAME(r, R, "fdiv_qr_u64 r");
      r1 = az_cdiv_q_u64(q, a, u);  mpz_cdiv_qr(Q, T, A, U);  r2 = low64(T);
      CHECK(r1 == r2);  SAME(q, Q, "cdiv_q_u64");
      mpz_tdiv_r(T, A, U);  CHECK(az_tdiv_u64(a, u) == low64(T));
      mpz_fdiv_r(T, A, U);  CHECK(az_fdiv_u64(a, u) == low64(T));
      CHECK(az_divisible_u64_p(a, u) == mpz_divisible_p(A, U));
      az_mul_u64(x, a, u);  az_divexact_u64(y, x, u);  SAME(y, A, "divexact_u64");
    }
    az_tdiv_q_2exp(x, a, k);  mpz_tdiv_q_2exp(X, A, k);  SAME(x, X, "tdiv_q_2exp");
    az_fdiv_q_2exp(x, a, k);  mpz_fdiv_q_2exp(X, A, k);  SAME(x, X, "fdiv_q_2exp");
    az_cdiv_q_2exp(x, a, k);  mpz_cdiv_q_2exp(X, A, k);  SAME(x, X, "cdiv_q_2exp");
    az_tdiv_r_2exp(x, a, k);  mpz_tdiv_r_2exp(X, A, k);  SAME(x, X, "tdiv_r_2exp");
    az_fdiv_r_2exp(x, a, k);  mpz_fdiv_r_2exp(X, A, k);  SAME(x, X, "fdiv_r_2exp");
    CHECK(az_divisible_2exp_p(a, k) == mpz_divisible_2exp_p(A, k));

    az_abs(x, a);  mpz_abs(X, A);
    az_sqrtrem(q, r, x);  mpz_sqrtrem(Q, R, X);  SAME(q, Q, "sqrt %zu", an);  SAME(r, R, "sqrtrem");
    az_sqr(y, q);  mpz_mul(Y, Q, Q);
    CHECK(az_perfect_square_p(y) && az_perfect_square_p(x) == mpz_perfect_square_p(X));
    if (an < 40) {
      uint64_t kk = 2 + az_rand_u64(&g) % 7;
      int e1, e2;
      e1 = az_root(q, a, kk | (az_sgn(a) < 0));  e2 = mpz_root(Q, A, kk | (az_sgn(a) < 0));
      SAME(q, Q, "root %llu", (unsigned long long) kk);  CHECK(!e1 == !e2);
      az_rootrem(q, r, x, kk);  mpz_rootrem(Q, R, X, kk);  SAME(q, Q, "rootrem");  SAME(r, R, "rootrem r");
      CHECK(az_perfect_power_p(a) == mpz_perfect_power_p(A));
      az_pow_u64(y, a, kk);
      CHECK(az_perfect_power_p(y));
    }

    az_gcd(x, a, b);  mpz_gcd(X, A, B);  SAME(x, X, "gcd %zu %zu", an, bn);
    az_mul(y, a, c);  az_mul(d, b, c);  to_mpz(Y, y);  to_mpz(D, d);
    az_gcd(x, y, d);  mpz_gcd(X, Y, D);  SAME(x, X, "gcd common");
    az_gcdext(x, q, r, a, b);  mpz_gcdext(X, Q, R, A, B);
    SAME(x, X, "gcdext g %zu %zu", an, bn);  SAME(q, Q, "gcdext s");  SAME(r, R, "gcdext t");
    az_lcm(x, a, b);  mpz_lcm(X, A, B);  SAME(x, X, "lcm");
    { uint64_t g1 = az_gcd_u64(x, a, u), g2;
      mpz_gcd(X, A, U);  g2 = fits64(X) ? low64(X) : 0;
      CHECK(g1 == g2);  SAME(x, X, "gcd_u64");
    }
    if (az_sgn(b)) {
      int i1 = az_invert(x, a, b), i2 = mpz_invert(X, A, B);
      CHECK(!i1 == !i2);
      if (i1 && i2) SAME(x, X, "invert");
    }
    CHECK(az_kronecker(a, b) == mpz_kronecker(A, B));
    if (an <= 30 && bn <= 30 && az_sgn(b)) {
      az_abs(y, b);  az_add_u64(y, y, 1);  mpz_abs(Y, B);  mpz_add_ui(Y, Y, 1);
      az_abs(d, c);  to_mpz(D, d);
      az_powm(x, a, d, y);  mpz_powm(X, A, D, Y);  SAME(x, X, "powm %zu %zu", an, bn);
      az_powm_u64(x, a, u, y);  mpz_powm(X, A, U, Y);  SAME(x, X, "powm_u64");
    }
    { az_set_u64(y, u | 1 | (u2 & 1 ? 1ull << 63 : 0));
      if (u2 & 2) { az_mul_2exp(y, y, 64);  az_add_u64(y, y, az_rand_u64(&g) | 1); }
      to_mpz(Y, y);
      az_abs(d, c);  to_mpz(D, d);
      az_powm(x, a, d, y);  mpz_powm(X, A, D, Y);  SAME(x, X, "powm small");
      az_mod(q, a, y);  to_mpz(Q, q);
      az_powm(x, q, d, y);  mpz_powm(X, Q, D, Y);  SAME(x, X, "powm small reduced");
      az_powm_u64(x, q, u2, y);  set_u64(T, u2);  mpz_powm(X, Q, T, Y);  SAME(x, X, "powm_u64 small");
      az_set_u64(q, 2);  mpz_set_ui(Q, 2);
      az_powm(x, q, d, y);  mpz_powm(X, Q, D, Y);  SAME(x, X, "powm small base 2");
      if (az_sgn(b) && bn <= 30) { az_powm(x, q, d, b);  mpz_powm(X, Q, D, B);  SAME(x, X, "powm base 2"); }
    }
    if (an <= 8) {
      CHECK_MSG(!az_probab_prime_p(a, 25) == !mpz_probab_prime_p(A, 25), "prime");
      if (an <= 4) {
        int p1, p2;
        az_nextprime(x, a);  mpz_nextprime(X, A);  SAME(x, X, "nextprime");
        p1 = az_prevprime(x, a);  p2 = mpz_prevprime(X, A);
        CHECK(!p1 == !p2);
        if (p1 && p2) SAME(x, X, "prevprime %zu", an);
      }
    }
    if (it % 64 == 0) {
      size_t mn = 30 + (size_t) (az_rand_u64(&g) % 500);
      az_urandomb(y, &g, mn * AZ_LIMB_BITS);  az_setbit(y, mn * AZ_LIMB_BITS - 1);  az_setbit(y, 0);
      if (u2 & 1) az_clrbit(y, 0);
      to_mpz(Y, y);
      az_powm_u64(x, a, u, y);  mpz_powm(X, A, U, Y);  SAME(x, X, "powm_u64 %zu", mn);
      az_abs(d, c);  az_mul_2exp(d, d, 3);  az_add_u64(d, d, 5);  to_mpz(D, d);
      if (mn < 200) { az_powm(x, a, d, y);  mpz_powm(X, A, D, Y);  SAME(x, X, "powm %zu", mn); }
      az_set(x, y);  az_powm_u64(x, x, u, x);  mpz_powm(X, Y, U, Y);  SAME(x, X, "powm_u64 of m");
    }
    if (it % 4 == 0) {
      size_t mn = 3 + (size_t) (az_rand_u64(&g) % (it % 64 ? 40 : 300));
      unsigned long cc = u2 % 3 ? 1 + (unsigned long) (u2 >> 33) : 1;
      uint64_t kb = mn * AZ_LIMB_BITS - (u2 & 4 ? 0 : 1 + (u2 >> 3) % (AZ_LIMB_BITS - 1));
      if (u2 & 8) cc |= 1;
      az_set_u64(y, 0);  az_setbit(y, kb);  az_sub_u64(y, y, cc);  to_mpz(Y, y);
      az_urandomb(q, &g, (az_rand_u64(&g) % (2 * kb)) + 1);
      if (u & 1) az_neg(q, q);
      to_mpz(Q, q);
      az_mod(x, q, y);  mpz_mod(X, Q, Y);  SAME(x, X, "mod 2^%llu - %lu", (unsigned long long) kb, cc);
      az_tdiv_r(x, q, y);  mpz_tdiv_r(X, Q, Y);  SAME(x, X, "tdiv_r 2^k - c");
      az_neg(r, y);  az_fdiv_r(x, q, r);  mpz_neg(R, Y);  mpz_fdiv_r(X, Q, R);  SAME(x, X, "fdiv_r -(2^k - c)");
      az_set(x, q);  az_cdiv_r(x, x, y);  mpz_cdiv_r(X, Q, Y);  SAME(x, X, "cdiv_r 2^k - c aliased");
      az_set(x, y);  az_mod(x, q, x);  mpz_mod(X, Q, Y);  SAME(x, X, "mod 2^k - c, r = d");
      az_powm_u64(x, a, u, y);  mpz_powm(X, A, U, Y);  SAME(x, X, "powm_u64 2^%llu - %lu", (unsigned long long) kb, cc);
      if (mn < 60) {
        az_abs(d, c);  az_add_u64(d, d, 1);  to_mpz(D, d);
        az_powm(x, q, d, y);  mpz_powm(X, Q, D, Y);  SAME(x, X, "powm 2^%llu - %lu", (unsigned long long) kb, cc);
      }
      if (mn < 20) {
        az_sub_u64(d, y, 1);  to_mpz(D, d);
        az_set_u64(x, 3);  az_powm(x, x, d, y);  mpz_set_ui(X, 3);  mpz_powm(X, X, D, Y);  SAME(x, X, "powm 3^(m - 1)");
      }
    }
    if (az_cmpabs_u64(c, 1) > 0 && an < 100) {
      uint64_t m1, m2;
      az_pow_u64(y, c, 1 + u % 9);  az_mul(y, y, a);  to_mpz(Y, y);
      m1 = az_remove(x, y, c);  m2 = mpz_remove(X, Y, C);
      CHECK(m1 == m2);  SAME(x, X, "remove");
    }

    az_and(x, a, b);  mpz_and(X, A, B);  SAME(x, X, "and");
    az_ior(x, a, b);  mpz_ior(X, A, B);  SAME(x, X, "ior");
    az_xor(x, a, b);  mpz_xor(X, A, B);  SAME(x, X, "xor");
    az_com(x, a);  mpz_com(X, A);  SAME(x, X, "com");
    CHECK(az_popcount(a) == (az_sgn(a) < 0 ? SIZE_MAX : mpz_popcount(A)));
    CHECK((az_sgn(a) < 0) != (az_sgn(b) < 0) || az_hamdist(a, b) == mpz_hamdist(A, B));
    CHECK(az_scan0(a, k) == (mpz_scan0(A, k) == ~0ul ? SIZE_MAX : mpz_scan0(A, k)));
    CHECK(az_scan1(a, k) == (mpz_scan1(A, k) == ~0ul ? SIZE_MAX : mpz_scan1(A, k)));
    CHECK(az_tstbit(a, k) == mpz_tstbit(A, k));
    az_set(x, a);  az_setbit(x, k);  mpz_set(X, A);  mpz_setbit(X, k);  SAME(x, X, "setbit");
    az_set(x, a);  az_clrbit(x, k);  mpz_set(X, A);  mpz_clrbit(X, k);  SAME(x, X, "clrbit");
    az_set(x, a);  az_combit(x, k);  mpz_set(X, A);  mpz_combit(X, k);  SAME(x, X, "combit");
    CHECK(az_nbits(a) == (az_sgn(a) ? mpz_sizeinbase(A, 2) : 0));

    { static const int bases[] = { 2, 3, 7, 8, 10, 16, 36, 62, -16 };
      int base = bases[it % 9];
      char * s1 = az_get_str(NULL, base, a), * s2 = mpz_get_str(NULL, base, A);
      size_t sz1 = az_sizeinbase(a, base), len = strlen(s2) - (mpz_sgn(A) < 0);
      CHECK_MSG(!strcmp(s1, s2), "get_str base %d size %zu", base, an);
      CHECK_MSG(sz1 >= len && sz1 <= len + 1, "sizeinbase %d: %zu vs %zu", base, sz1, len);
      CHECK(az_set_str(x, s2, base < 0 ? -base : base) == 0);
      SAME(x, A, "set_str base %d", base);
      free(s1);  free(s2);
    }
    { size_t cnt = 0, size = 1 + az_rand_u64(&g) % 9, nails = az_rand_u64(&g) % 5;
      int order = az_rand_u64(&g) & 1 ? 1 : -1, endian = (int) (az_rand_u64(&g) % 3) - 1;
      void * p1 = az_export(NULL, &cnt, order, size, endian, nails, a);
      size_t cnt2 = 0;
      void * p2 = mpz_export(NULL, &cnt2, order, size, endian, nails, A);
      CHECK(cnt == cnt2 && (!cnt || !memcmp(p1, p2, cnt * size)));
      az_import(x, cnt, order, size, endian, nails, p1);
      mpz_abs(X, A);
      SAME(x, X, "import");
      if (p1) free(p1);
      if (p2) free(p2);
    }
  }

  for (it = 0; it < 300; it++) {
    unsigned long n = (unsigned long) (az_rand_u64(&g) % (it < 250 ? 200 : it < 296 ? 5000 : 300000)), m = 1 + n % 7;
    unsigned long kk = (unsigned long) (az_rand_u64(&g) % (n + 2));
    az_fac_u64(x, n);  mpz_fac_ui(X, n);  SAME(x, X, "fac %lu", n);
    az_2fac_u64(x, n);  mpz_2fac_ui(X, n);  SAME(x, X, "2fac %lu", n);
    az_mfac_u64(x, n, m);  mpz_mfac_uiui(X, n, m);  SAME(x, X, "mfac %lu %lu", n, m);
    az_primorial_u64(x, n);  mpz_primorial_ui(X, n);  SAME(x, X, "primorial %lu", n);
    az_bin_uu(x, n, kk);  mpz_bin_uiui(X, n, kk);  SAME(x, X, "bin %lu %lu", n, kk);
    az_set_i64(y, -(int64_t) n);  mpz_set_si(Y, -(long) n);
    az_bin_u64(x, y, kk % 30);  mpz_bin_ui(X, Y, kk % 30);  SAME(x, X, "bin neg");
    az_fib_u64(x, n * 7);  mpz_fib_ui(X, n * 7);  SAME(x, X, "fib %lu", n * 7);
    az_fib2_u64(x, y, n);  mpz_fib2_ui(X, Y, n);  SAME(x, X, "fib2");  SAME(y, Y, "fib2 1");
    az_lucnum_u64(x, n);  mpz_lucnum_ui(X, n);  SAME(x, X, "lucnum");
    az_lucnum2_u64(x, y, n);  mpz_lucnum2_ui(X, Y, n);  SAME(x, X, "lucnum2");  SAME(y, Y, "lucnum2 1");
    az_u64_pow_u64(x, n, kk % 300);  mpz_ui_pow_ui(X, n, kk % 300);  SAME(x, X, "ui_pow_ui");
  }
  { static const char * const pseudo[] = {
      "2047", "3215031751", "2152302898747", "3474749660383", "341550071728321",
      "3825123056546413051", "318665857834031151167461", "3317044064679887385961981",
      "561", "41041", "825265", "321197185", "5394826801", "232250619601",
      "9746347772161", "1436697831295441", "60977817398996785", "7156857700403137441",
      "1791562810662585767521", "87674969936234821377601", "6553130926752006031481761",
      "18446744073709551557", "18446744073709551629", "18446744073709551653",
      "340282366920938463463374607431768211297", "340282366920938463463374607431768211507"
    };
    uint64_t v;
    size_t i;
    for (v = 0; v < 30000; v += 1 + (v > 3000) * 6) {
      az_set_u64(a, v);  mpz_set_ui(A, v);
      CHECK_MSG(!az_probab_prime_p(a, 25) == !mpz_probab_prime_p(A, 25), "prime %llu", (unsigned long long) v);
      az_nextprime(x, a);  mpz_nextprime(X, A);  SAME(x, X, "nextprime %llu", (unsigned long long) v);
    }
    for (v = 0; v < 400; v++) {
      az_set_u64(a, UINT64_MAX - v);  to_mpz(A, a);
      CHECK_MSG(!az_probab_prime_p(a, 25) == !mpz_probab_prime_p(A, 25), "prime B - %llu", (unsigned long long) v);
      az_nextprime(x, a);  mpz_nextprime(X, A);  SAME(x, X, "nextprime B - %llu", (unsigned long long) v);
      az_add_u64(a, a, 2 * v + 1);  to_mpz(A, a);
      CHECK_MSG(!az_probab_prime_p(a, 25) == !mpz_probab_prime_p(A, 25), "prime B + %llu", (unsigned long long) v);
    }
    for (i = 0; i < sizeof pseudo / sizeof *pseudo; i++) {
      az_set_str(a, pseudo[i], 10);  mpz_set_str(A, pseudo[i], 10);
      CHECK_MSG(!az_probab_prime_p(a, 25) == !mpz_probab_prime_p(A, 25), "prime %s", pseudo[i]);
      az_nextprime(x, a);  mpz_nextprime(X, A);  SAME(x, X, "nextprime %s", pseudo[i]);
    }
    for (it = 0; it < iters / 10 + 20; it++) {
      size_t n1 = 1 + (size_t) (az_rand_u64(&g) % 16), n2 = 1 + (size_t) (az_rand_u64(&g) % 8);
      t_rand(a, &g, n1, 0);  to_mpz(A, a);  mpz_nextprime(A, A);
      t_rand(b, &g, n2, 0);  to_mpz(B, b);  mpz_nextprime(B, B);
      mpz_mul(C, A, B);
      from_mpz(c, C);
      CHECK_MSG(!az_probab_prime_p(c, 25), "semiprime %zu %zu", n1, n2);
      from_mpz(a, A);
      CHECK_MSG(az_probab_prime_p(a, 25), "prime of %zu limbs", n1);
      az_nextprime(x, c);  mpz_nextprime(X, C);  SAME(x, X, "nextprime of semiprime");
    }
  }
  { unsigned long n, kk;
    for (n = 0; n < 400; n++) {
      az_fac_u64(x, n);  mpz_fac_ui(X, n);  SAME(x, X, "fac %lu", n);
      az_fib_u64(x, n);  mpz_fib_ui(X, n);  SAME(x, X, "fib %lu", n);
    }
    for (n = 0; n < 80; n++)
      for (kk = 0; kk <= n + 1; kk++) { az_bin_uu(x, n, kk);  mpz_bin_uiui(X, n, kk);  SAME(x, X, "bin %lu %lu", n, kk); }
    for (n = 80; n < 4000; n += 37)
      for (kk = 0; kk <= n; kk += 1 + kk / 3) { az_bin_uu(x, n, kk);  mpz_bin_uiui(X, n, kk);  SAME(x, X, "bin %lu %lu", n, kk); }
  }
  { static const size_t far[] = { 200, 257, 400, 701, 1200, 2500 };
    size_t n, nb = sizeof far / sizeof far[0], j;
    for (n = 1; n < 130 + nb; n++) {
      size_t m = n < 130 ? n : far[n - 130];
      for (j = 0; j < 12; j++) {
        if (j < 4) { t_rand(a, &g, m, 0);  az_abs(a, a); }
        else {
          t_rand(b, &g, (m + 1) / 2, 0);  az_abs(b, b);
          if (j & 1) az_tdiv_q_2exp(b, b, az_rand_u64(&g) % 64);
          az_sqr(a, b);
          if (j % 3 == 0 && az_sgn(a)) az_sub_u64(a, a, 1);
          else if (j % 3 == 1) { az_add(a, a, b);  az_add(a, a, b); }
        }
        to_mpz(A, a);
        az_sqrt(x, a);  mpz_sqrt(X, A);  SAME(x, X, "sqrt root %zu %zu", m, j);
        az_set(y, a);  az_sqrt(y, y);  SAME(y, X, "sqrt root aliased %zu", m);
        az_sqrtrem(q, r, a);  mpz_sqrtrem(Q, R, A);  SAME(q, Q, "sqrtrem %zu", m);  SAME(r, R, "sqrtrem r %zu %zu", m, j);
        CHECK(az_perfect_square_p(a) == mpz_perfect_square_p(A));
      }
    }
  }
  { size_t dl, ql, j;
    for (dl = 2; dl <= 90; dl += 1 + dl / 8)
      for (ql = 1; ql <= 200; ql += 1 + ql / 3)
        for (j = 0; j < 6; j++) {
          az_urandomb(b, &g, dl * 64 - (j & 1 ? az_rand_u64(&g) % 64 : 0));  az_setbit(b, dl * 64 - 70);
          az_urandomb(c, &g, ql * 64);
          az_mul(y, b, c);
          if (j == 1) az_add_u64(y, y, 1);
          else if (j == 2 && az_sgn(y)) az_sub_u64(y, y, 1);
          else if (j == 3) { az_add(y, y, b);  az_sub_u64(y, y, 1); }
          else if (j == 4) { az_sub(y, y, b);  az_add_u64(y, y, 1);  az_abs(y, y); }
          if (j == 5) az_neg(y, y);
          to_mpz(Y, y);  to_mpz(B, b);
          az_tdiv_q(x, y, b);  mpz_tdiv_q(X, Y, B);  SAME(x, X, "tdiv_q %zu %zu %zu", dl, ql, j);
          az_fdiv_q(x, y, b);  mpz_fdiv_q(X, Y, B);  SAME(x, X, "fdiv_q %zu %zu %zu", dl, ql, j);
          az_cdiv_q(x, y, b);  mpz_cdiv_q(X, Y, B);  SAME(x, X, "cdiv_q %zu %zu %zu", dl, ql, j);
        }
  }
  { static const char * odd[] = { "", "-", "0", "-0", "  12", "1 2", "- 1", "0x", "0b", "0x 1",
      " -12 3", "1 ", "18446744073709551616", "99999999999999999999", NULL };
    char sb[200];
    size_t len, v, i;
    for (len = 1; len <= 175; len++)
      for (v = 0; v < 12; v++) {
        size_t k = 0;
        if (v % 4 == 1) sb[k++] = '-';
        for (i = 0; i < len; i++) sb[k++] = (char) ('0' + (v == 2 ? 9 : v == 3 && i < len / 2 ? 0 : az_rand_u64(&g) % 10));
        sb[k] = 0;
        if (v == 5) sb[az_rand_u64(&g) % k] = "x .:/a\t"[az_rand_u64(&g) % 7];
        if (v == 7 && k > 2) sb[1 + az_rand_u64(&g) % (k - 2)] = ' ';
        t_count++;
        if (az_set_str(x, sb, 10) != mpz_set_str(X, sb, 10)) { t_fail++;  fprintf(stderr, "set_str rc [%s]\n", sb); }
        else if (mpz_set_str(X, sb, 10) == 0) SAME(x, X, "set_str [%s]", sb);
      }
    for (i = 0; odd[i]; i++) {
      int b0 = az_set_str(x, odd[i], 0), m0 = mpz_set_str(X, odd[i], 0);
      t_count++;
      if (b0 != m0) { t_fail++;  fprintf(stderr, "set_str base 0 rc [%s]\n", odd[i]); }
      else if (!m0) SAME(x, X, "set_str base 0 [%s]", odd[i]);
    }
  }
  { static const size_t dls[] = { 1000, 1700, 2600, 4100, 9000 };
    static const double qls[] = { 0.3, 0.5, 0.9, 1.0, 2.6 };
    size_t i, k, j;
    for (i = 0; i < sizeof dls / sizeof * dls; i++)
      for (k = 0; k < sizeof qls / sizeof * qls; k++)
        for (j = 0; j < 4; j++) {
          size_t dl = dls[i], ql = (size_t) (dl * qls[k]) + j;
          az_urandomb(b, &g, dl * 64);  az_setbit(b, dl * 64 - 1);
          if (j == 3) {
            az_set_u64(y, 1);  az_mul_2exp(y, y, 64 * 40);  az_sub_u64(y, y, 1);
            az_mul_2exp(y, y, (dl - 40) * 64);  az_ior(b, b, y);
          }
          if (j & 1) az_tdiv_q_2exp(b, b, az_rand_u64(&g) % 64);
          az_urandomb(c, &g, ql * 64);
          az_mul(y, b, c);
          if (j == 1) az_add_u64(y, y, 1);
          else if (j == 2) { az_add(y, y, b);  az_sub_u64(y, y, 1); }
          to_mpz(Y, y);  to_mpz(B, b);
          az_tdiv_qr(q, r, y, b);  mpz_tdiv_qr(Q, R, Y, B);
          SAME(q, Q, "big tdiv_qr q %zu %zu %zu", dl, ql, j);  SAME(r, R, "big tdiv_qr r %zu %zu %zu", dl, ql, j);
          az_neg(y, y);  mpz_neg(Y, Y);
          az_fdiv_q(x, y, b);  mpz_fdiv_q(X, Y, B);  SAME(x, X, "big fdiv_q %zu %zu %zu", dl, ql, j);
          az_neg(y, y);  mpz_neg(Y, Y);
          az_tdiv_q(x, y, b);  mpz_tdiv_q(X, Y, B);  SAME(x, X, "big tdiv_q %zu %zu %zu", dl, ql, j);
          az_sqrt(x, y);  mpz_sqrt(X, Y);  SAME(x, X, "big sqrt %zu %zu", dl, ql);
        }
  }
  az_clears(a, b, c, d, q, r, x, y, NULL);
  mpz_clears(A, B, C, D, Q, R, X, Y, U, T, NULL);
  test_q(iters * 4);
  return t_finish("t_gmp");
}

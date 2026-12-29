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

static int is(az_srcptr a, const char * s) {
  char * t = az_get_str(NULL, 10, a);
  int ok = !strcmp(t, s);
  if (!ok) fprintf(stderr, "  got %s want %s\n", t, s);
  free(t);
  return ok;
}

#define T_P0 100003

static const char * const T_CONST[7] = {
  "1069028584064966747859680373161870783300",
  "924983374546220337150911035843336795079",
  "235865763225513294137944142764154484399",
  "783529105480883066805338482703447369891",
  "409038768180800056427241407891448561435",
  "311686940404767856629855130214743593158",
  "196416312676536866355339930139014384470"
};

static uint64_t pm(uint64_t b, uint64_t e, uint64_t p) {
  uint64_t r = 1;
  for (b %= p; e; e >>= 1, b = b * b % p) if (e & 1) r = r * b % p;
  return r;
}

static uint64_t qmod(aq_srcptr q, uint64_t p) {
  return az_fdiv_u64(aq_numref(q), p) *
         pm(az_fdiv_u64(aq_denref(q), p), p - 2, p) % p;
}

static int bern_ok(uint64_t n, uint64_t p) {
  return n % (p - 1) && pm(2, n, p) != 1;
}

static uint64_t bern_mod(uint64_t n, uint64_t p) {
  uint64_t s = 0, x, r = pm(2, n - 1, p);
  for (x = (p + 1) / 2; x < p; x++) s += pm(x, n - 1, p);
  return n % p * r % p * (s % p) % p * pm((2 * r + p - 1) % p, p - 2, p) % p;
}

static uint64_t euler_mod(uint64_t n, uint64_t p) {
  uint64_t s = 0, j;
  for (j = 0; j < p; j++)
    s += j & 1 ? p - pm(2 * j + 1, n, p) : pm(2 * j + 1, n, p);
  return s % p;
}

static void t_bern(void) {
  static const uint64_t big[] = { 6000, 6002, 7000, 10000, 24000, 40000 };
  aq_t b[121], s, t;
  az_t c, d;
  uint64_t m, k, p;
  aq_inits(s, t, NULL);  az_inits(c, d, NULL);
  for (m = 0; m <= 120; m++) { aq_init(b[m]);  aq_bernoulli_u64(b[m], m); }
  CHECK(aq_cmp_u64(b[0], 1, 1) == 0);
  for (m = 1; m < 120; m++) {
    aq_set_u64(s, 0, 1);
    for (k = 0; k <= m; k++) {
      az_bin_uu(c, m + 1, k);  aq_set_z(t, c);
      aq_mul(t, t, b[k]);  aq_add(s, s, t);
    }
    CHECK_MSG(aq_sgn(s) == 0, "bernoulli recurrence at %u", (unsigned) m);
  }
  for (k = 0; k < sizeof big / sizeof *big; k++) {
    m = big[k];
    aq_bernoulli_u64(s, m);
    CHECK(aq_sgn(s) == (m % 4 ? 1 : -1));
    az_set_u64(c, 1);
    for (p = 1; p <= m; p++)
      if (m % p == 0) {
        az_set_u64(d, p + 1);
        if (az_probab_prime_p(d, 20)) az_mul(c, c, d);
      }
    CHECK_MSG(az_cmp(aq_denref(s), c) == 0, "bernoulli denominator at %u",
              (unsigned) m);
    for (p = T_P0; p < T_P0 + 60; p += 2) {
      az_set_u64(d, p);
      if (!az_probab_prime_p(d, 20) || !bern_ok(m, p)) continue;
      CHECK_MSG(qmod(s, p) == bern_mod(m, p), "bernoulli %u mod %u",
                (unsigned) m, (unsigned) p);
    }
  }
  for (m = 0; m <= 120; m++) aq_clear(b[m]);
  aq_clears(s, t, NULL);  az_clears(c, d, NULL);
}

static void t_euler(void) {
  static const uint64_t big[] = { 3500, 4000, 9000, 30000 };
  az_t e[101], s, t;
  uint64_t m, k, p;
  az_inits(s, t, NULL);
  for (m = 0; m <= 100; m++) { az_init(e[m]);  az_euler_u64(e[m], m); }
  for (m = 2; m <= 100; m += 2) {
    az_set_u64(s, 0);
    for (k = 0; k <= m; k++) {
      az_bin_uu(t, m, k);  az_mul(t, t, e[k]);  az_add(s, s, t);
    }
    CHECK_MSG(az_sgn(s) == 0, "euler recurrence at %u", (unsigned) m);
  }
  for (k = 0; k < sizeof big / sizeof *big; k++) {
    m = big[k];
    az_euler_u64(s, m);
    CHECK(az_sgn(s) == (m % 4 ? -1 : 1));
    for (p = T_P0; p < T_P0 + 40; p += 2) {
      az_set_u64(t, p);
      if (!az_probab_prime_p(t, 20)) continue;
      CHECK_MSG(az_fdiv_u64(s, p) == euler_mod(m, p), "euler %u mod %u",
                (unsigned) m, (unsigned) p);
    }
  }
  for (m = 0; m <= 100; m++) az_clear(e[m]);
  az_clears(s, t, NULL);
}

#define T_STN 130

static uint64_t s1_mod(uint64_t n, uint64_t k, uint64_t p) {
  uint64_t * c = calloc(k + 1, sizeof *c), i, t, r;
  c[0] = 1;
  for (i = 0; i < n; i++)
    for (t = (i + 1 < k ? i + 1 : k) + 1; t-- > 0;)
      c[t] = ((t ? c[t - 1] : 0) + p - i % p * c[t] % p) % p;
  r = c[k];
  free(c);
  return r;
}

static uint64_t s2_mod(uint64_t n, uint64_t k, uint64_t p) {
  uint64_t s = 0, c = 1, f = 1, j;
  for (j = 1; j <= k; j++) f = f * j % p;
  for (j = 0; j <= k; j++) {
    if (j) c = c * ((k - j + 1) % p) % p * pm(j, p - 2, p) % p;
    s += (k - j) & 1 ? p - c * pm(j, n, p) % p : c * pm(j, n, p) % p;
  }
  return s % p * pm(f, p - 2, p) % p;
}

static void t_stir(void) {
  static const uint64_t big[][2] = {
    { 3000, 1000 }, { 3000, 7 }, { 1000, 900 }, { 1000, 333 },
    { 10000, 3333 }, { 2000, 150 }, { 500, 2 }, { 700, 40 }
  };
  az_t a[2][T_STN + 1], b[2][T_STN + 1], s, t, u;
  uint64_t n, k, p, i;
  int c = 0;
  az_inits(s, t, u, NULL);
  for (k = 0; k <= T_STN; k++) {
    az_inits(a[0][k], a[1][k], b[0][k], b[1][k], NULL);
  }
  az_set_u64(a[0][0], 1);  az_set_u64(b[0][0], 1);
  for (n = 1; n <= T_STN; n++, c ^= 1) {
    az_set_u64(u, 0);
    for (k = 0; k <= n; k++) {
      az_mul_u64(a[!c][k], a[c][k], n - 1);  az_neg(a[!c][k], a[!c][k]);
      az_mul_u64(b[!c][k], b[c][k], k);
      if (k) {
        az_add(a[!c][k], a[!c][k], a[c][k - 1]);
        az_add(b[!c][k], b[!c][k], b[c][k - 1]);
      }
      az_stirling1_u64(s, n, k);
      CHECK_MSG(az_cmp(s, a[!c][k]) == 0, "s(%u, %u)", (unsigned) n,
                (unsigned) k);
      az_stirling2_u64(s, n, k);
      CHECK_MSG(az_cmp(s, b[!c][k]) == 0, "S(%u, %u)", (unsigned) n,
                (unsigned) k);
      az_add(u, u, s);
    }
    if (n < T_STN) {
      az_set_u64(a[!c][n + 1], 0);  az_set_u64(b[!c][n + 1], 0);
    }
    az_bell_u64(s, n);
    CHECK_MSG(az_cmp(s, u) == 0, "bell %u", (unsigned) n);
  }
  for (i = 0; i < sizeof big / sizeof *big; i++) {
    n = big[i][0];  k = big[i][1];
    az_stirling1_u64(s, n, k);  az_stirling2_u64(t, n, k);
    for (p = T_P0; p < T_P0 + 30; p += 2) {
      az_set_u64(u, p);
      if (!az_probab_prime_p(u, 20)) continue;
      CHECK_MSG(az_fdiv_u64(s, p) == s1_mod(n, k, p), "s(%u, %u) mod %u",
                (unsigned) n, (unsigned) k, (unsigned) p);
      CHECK_MSG(az_fdiv_u64(t, p) == s2_mod(n, k, p), "S(%u, %u) mod %u",
                (unsigned) n, (unsigned) k, (unsigned) p);
    }
  }
  for (n = 50; n <= 3000; n = n * 4 + 1) {
    p = 1009;
    az_bell_u64(s, n);  az_bell_u64(t, n + 1);  az_bell_u64(u, n + p);
    az_add(s, s, t);  az_sub(s, s, u);
    CHECK_MSG(az_fdiv_u64(s, p) == 0, "bell %u touchard", (unsigned) n);
  }
  for (k = 0; k <= T_STN; k++) {
    az_clears(a[0][k], a[1][k], b[0][k], b[1][k], NULL);
  }
  az_clears(s, t, u, NULL);
}

static void t_harm(void) {
  static const uint64_t big[] = { 47, 1000, 54321 };
  aq_t h, s, t;
  uint64_t n, k;
  aq_inits(h, s, t, NULL);
  aq_set_u64(s, 0, 1);
  for (n = 1; n <= 200; n++) {
    aq_set_u64(t, 1, n);  aq_add(s, s, t);  aq_harmonic_u64(h, n);
    CHECK_MSG(aq_cmp(h, s) == 0, "harmonic %u", (unsigned) n);
  }
  for (k = 0; k < sizeof big / sizeof *big; k++) {
    n = big[k];
    aq_harmonic_u64(h, n);  aq_harmonic_u64(s, n - 1);
    aq_sub(h, h, s);
    CHECK_MSG(aq_cmp_u64(h, 1, n) == 0, "harmonic step %u", (unsigned) n);
  }
  aq_clears(h, s, t, NULL);
}

static void t_const(void) {
  static void (* const f[7])(az_ptr, uint64_t) = {
    az_const_pi, az_const_e, az_const_log2, az_const_log10, az_const_zeta3,
    az_const_catalan, az_const_euler
  };
  static const uint64_t bs[] = { 1, 64, 4000, 4096, 4100, 9000, 70000 };
  az_t a, b;
  int i;
  size_t j;
  az_inits(a, b, NULL);
  for (i = 0; i < 7; i++) {
    f[i](a, 128);
    CHECK_MSG(is(a, T_CONST[i]), "constant %d", i);
    for (j = 0; j < sizeof bs / sizeof *bs; j++) {
      f[i](a, bs[j]);  f[i](b, bs[j] + 77);  az_tdiv_q_2exp(b, b, 77);
      CHECK_MSG(az_cmp(a, b) == 0, "constant %d at %u bits", i,
                (unsigned) bs[j]);
    }
  }
  az_clears(a, b, NULL);
}

static void ded_brute(aq_ptr r, long h, long k) {
  long i, x = 0, m;
  for (i = 1; i < k; i++) {
    m = ((h * i) % k + k) % k;
    if (m) x += (2 * i - k) * (2 * m - k);
  }
  aq_set_i64(r, x, (uint64_t) (4 * k * k));
}

static void t_ded(void) {
  static const size_t sizes[] = { 1, 2, 5, 40, 150, 700 };
  az_rand_t g;
  az_t h, k, u, v;
  aq_t s, t, w;
  long a, b;
  size_t i, j;
  az_rand_init(&g, 31);
  az_inits(h, k, u, v, NULL);  aq_inits(s, t, w, NULL);
  for (b = 1; b <= 60; b++)
    for (a = -70; a <= 70; a++) {
      az_set_i64(h, a);  az_set_i64(k, b);
      aq_dedekind_sum(s, h, k);  ded_brute(t, a, b);
      CHECK_MSG(aq_equal(s, t), "dedekind sum s(%ld, %ld)", a, b);
    }
  az_set_u64(h, 3);  az_set_i64(k, -5);  aq_dedekind_sum(s, h, k);
  CHECK(aq_sgn(s) == 0);
  for (i = 0; i < sizeof sizes / sizeof *sizes; i++)
    for (j = 0; j < 6; j++) {
      do {
        az_urandomb(h, &g, sizes[i] * 64);
        az_urandomb(k, &g, sizes[i] * 64 - j * 7);
        az_gcd(u, h, k);
      } while (!az_sgn(h) || !az_sgn(k));
      az_divexact(h, h, u);  az_divexact(k, k, u);
      aq_dedekind_sum(s, h, k);  aq_dedekind_sum(t, k, h);  aq_add(s, s, t);
      az_mul(u, h, h);  az_addmul(u, k, k);  az_add_u64(u, u, 1);
      az_mul(v, h, k);  az_mul_u64(v, v, 12);
      aq_set_zz(w, u, v);  aq_set_i64(t, 1, 4);  aq_sub(w, w, t);
      CHECK_MSG(aq_equal(s, w), "dedekind reciprocity at %u limbs",
                (unsigned) sizes[i]);
      aq_dedekind_sum(s, h, k);
      az_neg(u, h);  aq_dedekind_sum(t, u, k);  aq_neg(t, t);
      CHECK_MSG(aq_equal(s, t), "dedekind sum odd at %u limbs",
                (unsigned) sizes[i]);
      az_addmul_u64(u, k, 9);  aq_dedekind_sum(t, u, k);  aq_neg(t, t);
      CHECK_MSG(aq_equal(s, t), "dedekind sum periodic at %u limbs",
                (unsigned) sizes[i]);
      az_mul_u64(u, h, 6);  az_mul_u64(v, k, 6);  aq_dedekind_sum(t, u, v);
      CHECK_MSG(aq_equal(s, t), "dedekind sum scaled at %u limbs",
                (unsigned) sizes[i]);
    }
  az_clears(h, k, u, v, NULL);  aq_clears(s, t, w, NULL);
}

int main(void) {
  az_t a, b, c;
  az_inits(a, b, c, NULL);
  CHECK(az_set_str(a, "123456789012345678901234567890", 10) == 0);
  CHECK(is(a, "123456789012345678901234567890"));
  CHECK(az_set_str(b, "-0x1f", 0) == 0);
  CHECK(is(b, "-31"));
  CHECK(az_set_str(b, "12a", 10) == -1);
  az_mul(c, a, a);
  CHECK(is(c, "15241578753238836750495351562536198787501905199875019052100"));
  az_fac_u64(c, 30);
  CHECK(is(c, "265252859812191058636308480000000"));
  az_fib_u64(c, 100);
  CHECK(is(c, "354224848179261915075"));
  az_set_u64(a, 2);  az_pow_u64(c, a, 100);
  CHECK(is(c, "1267650600228229401496703205376"));
  az_sub_u64(c, c, 1);  az_set_u64(b, 3);
  CHECK(az_tdiv_u64(c, 3) == 0);
  az_set_str(a, "170141183460469231731687303715884105727", 10);
  CHECK(az_probab_prime_p(a, 25) == 1);
  az_sqrt(c, a);
  CHECK(is(c, "13043817825332782212"));
  az_clears(a, b, c, NULL);
  t_bern();  t_euler();  t_harm();  t_const();  t_ded();  t_stir();
  return t_finish("t_z");
}

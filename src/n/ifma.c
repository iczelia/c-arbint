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

#include "n/n.h"
#include <immintrin.h>

#if LB == 64

#define M52 UINT64_C(0xFFFFFFFFFFFFF)
#define PAD 32

typedef __m512i V;

static const u64 in_w[16] =
    { 0, 0, 1, 2, 3, 4, 4, 5, 6, 7, 8, 8, 9, 10, 11, 12 };
static const u64 in_o[16] =
    { 0, 52, 40, 28, 16, 4, 56, 44, 32, 20, 8, 60, 48, 36, 24, 12 };

static const u64 out_p[16] =
    { 0, 1, 2, 3, 4, 6, 7, 8, 9, 11, 12, 13, 14, 15, 15, 15 };
static const u64 out_o[16] =
    { 0, 12, 24, 36, 48, 8, 20, 32, 44, 4, 16, 28, 40, 0, 0, 0 };

void an_to52(u64 * d, clp a, sz n);
void an_from52(lp r, const u64 * d, sz n);

void an_to52(u64 * d, clp a, sz n) {
  V w0 = _mm512_loadu_si512(in_w), w1 = _mm512_loadu_si512(in_w + 8);
  V o0 = _mm512_loadu_si512(in_o), o1 = _mm512_loadu_si512(in_o + 8);
  V one = _mm512_set1_epi64(1), m = _mm512_set1_epi64((long long) M52);
  sz i;
  for (i = 0; i < n; i += 13, d += 16) {
    sz left = n - i;
    __mmask8 k0 = left >= 8 ? 0xFF : (__mmask8) ((1u << left) - 1);
    __mmask8 k1 = left >= 16 ? 0xFF : left <= 8 ? 0 :
        (__mmask8) ((1u << (left - 8)) - 1);
    V lo = _mm512_maskz_loadu_epi64(k0, a + i),
  hi = _mm512_maskz_loadu_epi64(k1, a + i + 8);
    V x0 = _mm512_permutex2var_epi64(lo, w0, hi);
    V y0 = _mm512_permutex2var_epi64(lo, _mm512_add_epi64(w0, one), hi);
    V x1 = _mm512_permutex2var_epi64(lo, w1, hi);
    V y1 = _mm512_permutex2var_epi64(lo, _mm512_add_epi64(w1, one), hi);
    _mm512_storeu_si512(d, _mm512_and_si512(_mm512_shrdv_epi64(x0, y0, o0), m));
    _mm512_storeu_si512(d + 8,
                        _mm512_and_si512(_mm512_shrdv_epi64(x1, y1, o1), m));
  }
}

void an_from52(lp r, const u64 * d, sz n) {
  V p0 = _mm512_loadu_si512(out_p), p1 = _mm512_loadu_si512(out_p + 8);
  V o0 = _mm512_loadu_si512(out_o), o1 = _mm512_loadu_si512(out_o + 8);
  V one = _mm512_set1_epi64(1), two = _mm512_set1_epi64(2);
  V c52 = _mm512_set1_epi64(52), c104 = _mm512_set1_epi64(104);
  sz i;
  for (i = 0; i < n; i += 13, d += 16) {
    sz left = n - i;
    __mmask8 k0 = left >= 8 ? 0xFF : (__mmask8) ((1u << left) - 1);
    __mmask8 k1 = left >= 13 ? 0x1F : left <= 8 ? 0 :
        (__mmask8) ((1u << (left - 8)) - 1);
    V lo = _mm512_loadu_si512(d), hi = _mm512_loadu_si512(d + 8);
    V a0 = _mm512_permutex2var_epi64(lo, p0, hi);
    V b0 = _mm512_permutex2var_epi64(lo, _mm512_add_epi64(p0, one), hi);
    V c0 = _mm512_permutex2var_epi64(
        lo, _mm512_min_epu64(_mm512_add_epi64(p0, two), _mm512_set1_epi64(15)),
        hi);
    V a1 = _mm512_permutex2var_epi64(lo, p1, hi);
    V b1 = _mm512_permutex2var_epi64(
        lo, _mm512_min_epu64(_mm512_add_epi64(p1, one), _mm512_set1_epi64(15)),
        hi);
    V c1 = _mm512_permutex2var_epi64(
        lo, _mm512_min_epu64(_mm512_add_epi64(p1, two), _mm512_set1_epi64(15)),
        hi);
    V r0 = _mm512_or_si512(
        _mm512_or_si512(_mm512_srlv_epi64(a0, o0),
                        _mm512_sllv_epi64(b0, _mm512_sub_epi64(c52, o0))),
        _mm512_sllv_epi64(c0, _mm512_sub_epi64(c104, o0)));
    V r1 = _mm512_or_si512(
        _mm512_or_si512(_mm512_srlv_epi64(a1, o1),
                        _mm512_sllv_epi64(b1, _mm512_sub_epi64(c52, o1))),
        _mm512_sllv_epi64(c1, _mm512_sub_epi64(c104, o1)));
    _mm512_mask_storeu_epi64(r + i, k0, r0);
    _mm512_mask_storeu_epi64(r + i + 8, k1, r1);
  }
}

static INLINE V norm(V l, V h, V * hp, V * cp, V * over) {
  V m = _mm512_set1_epi64((long long) M52);
  V v = _mm512_add_epi64(l, _mm512_alignr_epi64(h, *hp, 7));
  V c = _mm512_srli_epi64(v, 52), t;
  t = _mm512_add_epi64(_mm512_and_si512(v, m), _mm512_alignr_epi64(c, *cp, 7));
  *hp = h;  *cp = c;
  *over = _mm512_or_si512(*over, t);
  return t;
}

static void fixup(u64 * D, sz n, V over) {
  u64 c = 0;
  sz i;
  if (!_mm512_test_epi64_mask(over, _mm512_set1_epi64((long long) ~M52)))
    return;
  Fi(n, u64 t = D[i] + c;  D[i] = t & M52;  c = t >> 52);
}

static void mul52(u64 * D, const u64 * A, sz na, const u64 * B, sz nb) {
  sz nd = na + nb, k, j;
  V hp = _mm512_setzero_si512(), cp = hp, over = hp;
  for (k = 0; k < nd; k += 32) {
    V l0 = _mm512_setzero_si512(), l1 = l0, l2 = l0, l3 = l0;
    V h0 = l0, h1 = l0, h2 = l0, h3 = l0;
    sz j0 = k + 1 > na ? k + 1 - na : 0, j1 = MIN(nb, k + 32);
    const u64 * w = A + k - j0;
    for (j = j0; j < j1; j++, w--) {
      V b = _mm512_set1_epi64((long long) B[j]);
      V x0 = _mm512_loadu_si512(w), x1 = _mm512_loadu_si512(w + 8);
      V x2 = _mm512_loadu_si512(w + 16), x3 = _mm512_loadu_si512(w + 24);
      l0 = _mm512_madd52lo_epu64(l0, x0, b);
      h0 = _mm512_madd52hi_epu64(h0, x0, b);
      l1 = _mm512_madd52lo_epu64(l1, x1, b);
      h1 = _mm512_madd52hi_epu64(h1, x1, b);
      l2 = _mm512_madd52lo_epu64(l2, x2, b);
      h2 = _mm512_madd52hi_epu64(h2, x2, b);
      l3 = _mm512_madd52lo_epu64(l3, x3, b);
      h3 = _mm512_madd52hi_epu64(h3, x3, b);
    }
    _mm512_storeu_si512(D + k, norm(l0, h0, &hp, &cp, &over));
    _mm512_storeu_si512(D + k + 8, norm(l1, h1, &hp, &cp, &over));
    _mm512_storeu_si512(D + k + 16, norm(l2, h2, &hp, &cp, &over));
    _mm512_storeu_si512(D + k + 24, norm(l3, h3, &hp, &cp, &over));
  }
  fixup(D, k, over);
}

static INLINE __mmask8 above(sz p, sz j) {
  sd s = (sd) (2 * j) - (sd) p + 1;
  if (s <= 0) return 0xFF;
  if (s >= 8) return 0;
  return (__mmask8) (0xFF << s);
}

static void sqr52(u64 * D, const u64 * A, sz na) {
  sz nd = 2 * na, k, j;
  V hp = _mm512_setzero_si512(), cp = hp, over = hp;
  for (k = 0; k < nd; k += 32) {
    V l0 = _mm512_setzero_si512(), l1 = l0, l2 = l0, l3 = l0;
    V h0 = l0, h1 = l0, h2 = l0, h3 = l0;
    sz j0 = k + 1 > na ? k + 1 - na : 0, j1 = MIN(na, (k + 32) / 2),
   jf = MIN(j1, (k + 1) / 2);
    const u64 * w = A + k - j0;
    for (j = j0; j < jf; j++, w--) {
      V b = _mm512_set1_epi64((long long) A[j]);
      V x0 = _mm512_loadu_si512(w), x1 = _mm512_loadu_si512(w + 8);
      V x2 = _mm512_loadu_si512(w + 16), x3 = _mm512_loadu_si512(w + 24);
      l0 = _mm512_madd52lo_epu64(l0, x0, b);
      h0 = _mm512_madd52hi_epu64(h0, x0, b);
      l1 = _mm512_madd52lo_epu64(l1, x1, b);
      h1 = _mm512_madd52hi_epu64(h1, x1, b);
      l2 = _mm512_madd52lo_epu64(l2, x2, b);
      h2 = _mm512_madd52hi_epu64(h2, x2, b);
      l3 = _mm512_madd52lo_epu64(l3, x3, b);
      h3 = _mm512_madd52hi_epu64(h3, x3, b);
    }
    for (j = MAX(j0, jf); j < j1; j++, w--) {
      V b = _mm512_set1_epi64((long long) A[j]);
      __mmask8 m0 = above(k, j), m1 = above(k + 8, j), m2 = above(k + 16, j),
         m3 = above(k + 24, j);
      V x0 = _mm512_loadu_si512(w), x1 = _mm512_loadu_si512(w + 8);
      V x2 = _mm512_loadu_si512(w + 16), x3 = _mm512_loadu_si512(w + 24);
      l0 = _mm512_mask_madd52lo_epu64(l0, m0, x0, b);
      h0 = _mm512_mask_madd52hi_epu64(h0, m0, x0, b);
      l1 = _mm512_mask_madd52lo_epu64(l1, m1, x1, b);
      h1 = _mm512_mask_madd52hi_epu64(h1, m1, x1, b);
      l2 = _mm512_mask_madd52lo_epu64(l2, m2, x2, b);
      h2 = _mm512_mask_madd52hi_epu64(h2, m2, x2, b);
      l3 = _mm512_mask_madd52lo_epu64(l3, m3, x3, b);
      h3 = _mm512_mask_madd52hi_epu64(h3, m3, x3, b);
    }
#define DIAG(l, h, off) do { \
      V x_ = _mm512_maskz_expandloadu_epi64(0x55, A + (k + (off)) / 2); \
      l = _mm512_add_epi64(l, l);  h = _mm512_add_epi64(h, h); \
      l = _mm512_madd52lo_epu64(l, x_, x_); \
      h = _mm512_madd52hi_epu64(h, x_, x_); } while (0)
    DIAG(l0, h0, 0);  DIAG(l1, h1, 8);  DIAG(l2, h2, 16);  DIAG(l3, h3, 24);
#undef DIAG
    _mm512_storeu_si512(D + k, norm(l0, h0, &hp, &cp, &over));
    _mm512_storeu_si512(D + k + 8, norm(l1, h1, &hp, &cp, &over));
    _mm512_storeu_si512(D + k + 16, norm(l2, h2, &hp, &cp, &over));
    _mm512_storeu_si512(D + k + 24, norm(l3, h3, &hp, &cp, &over));
  }
  fixup(D, k, over);
}

static sz digits(sz n) { return (n * 64 + 51) / 52; }

static u64 * pad52(clp a, sz n, sz * nd) {
  sz d = digits(n), r16 = (d + 15) & ~(sz) 15,
   tot = (PAD + MAX(r16, d + PAD) + 23) & ~(sz) 7;
  u64 * p = (u64 *) TMP_LIMBS(tot), * q;
  V z = _mm512_setzero_si512();
  _mm512_storeu_si512(p, z);  _mm512_storeu_si512(p + 8, z);
  _mm512_storeu_si512(p + 16, z);  _mm512_storeu_si512(p + 24, z);
  an_to52(p + PAD, a, n);
  for (q = p + PAD + r16; q < p + tot; q += 8) _mm512_storeu_si512(q, z);
  *nd = d;
  return p + PAD;
}

void an_mul_bc_ifma(lp r, clp a, sz an, clp b, sz bn) {
  sz na, nb, nd;
  u64 * A, * B, * D;
  TMP_DECL;
  TMP_MARK;
  A = pad52(a, an, &na);
  B = pad52(b, bn, &nb);
  nd = ((na + nb + 31) & ~(sz) 31) + 32;
  D = (u64 *) TMP_LIMBS(nd);
  _mm512_storeu_si512(D + nd - 32, _mm512_setzero_si512());
  _mm512_storeu_si512(D + nd - 24, _mm512_setzero_si512());
  _mm512_storeu_si512(D + nd - 16, _mm512_setzero_si512());
  _mm512_storeu_si512(D + nd - 8, _mm512_setzero_si512());
  mul52(D, A, na, B, nb);
  an_from52(r, D, an + bn);
  TMP_FREE;
}

void an_sqr_bc_ifma(lp r, clp a, sz n) {
  sz na, nd;
  u64 * A, * D;
  TMP_DECL;
  TMP_MARK;
  A = pad52(a, n, &na);
  nd = ((2 * na + 31) & ~(sz) 31) + 32;
  D = (u64 *) TMP_LIMBS(nd);
  _mm512_storeu_si512(D + nd - 32, _mm512_setzero_si512());
  _mm512_storeu_si512(D + nd - 24, _mm512_setzero_si512());
  _mm512_storeu_si512(D + nd - 16, _mm512_setzero_si512());
  _mm512_storeu_si512(D + nd - 8, _mm512_setzero_si512());
  sqr52(D, A, na);
  an_from52(r, D, 2 * n);
  TMP_FREE;
}

#define V16(X) \
  X(0) X(1) X(2) X(3) X(4) X(5) X(6) X(7) X(8) X(9) X(10) X(11) X(12) X(13) \
  X(14) X(15)
static INLINE void amm52(u64 * x, const u64 * t, const u64 * m, sz K, u64 k0,
                         sz k, const int nv) {
  V ra[16], rm[16], av[16], mv[16], cv[16], z = _mm512_setzero_si512(),
  mk = _mm512_set1_epi64((long long) M52);
  u64 m0 = m[0] << 12, m1 = m[8], x0 = x[0];
  sz n = k + (t != NULL), j, i, tl, l;
#define LOAD(v) \
  if (v < nv) { av[v] = _mm512_load_si512(x + 8 * v); \
               mv[v] = _mm512_load_si512(m + 8 * v); }
#define ZERO(v) if (v < nv) ra[v] = rm[v] = z;
#define LO(v) \
  if (v < nv) { ra[v] = _mm512_madd52lo_epu64(ra[v], av[v], bv); \
               rm[v] = _mm512_madd52lo_epu64(rm[v], mv[v], qv); }
#define DOWN(v) if (v + 1 < nv) { ra[v] = ra[v + 1];  rm[v] = rm[v + 1]; }
#define HI(v) \
  if (v < nv) { ra[v] = _mm512_madd52hi_epu64(ra[v], av[v], bv); \
               rm[v] = _mm512_madd52hi_epu64(rm[v], mv[v], qv); }
#define SUM(v) if (v < nv) { ra[v] = _mm512_add_epi64(ra[v], rm[v]); \
    if (!v) ra[0] = _mm512_mask_set1_epi64(ra[0], 1, (long long) acc); \
    cv[v] = _mm512_srli_epi64(ra[v], 52); }
#define NORM(v) \
  if (v < nv) { av[v] = _mm512_add_epi64(_mm512_and_si512(ra[v], mk), \
      v ? cv[v ? v - 1 : 0] : _mm512_alignr_epi64(cv[nv - 1], z, 7)); \
    over = _mm512_or_si512(over, av[v]); \
    _mm512_store_si512(x + 8 * v, av[v]); }
  V16(LOAD)
  for (j = 0; j < n; j++) {
    const u64 * y = j < k ? x : t;
    u64 acc = 0, yn = j < k ? x0 : t[0];
    V over = z;
    V16(ZERO)
    tl = 0;  l = 0;
    for (i = 0; i < K; i++) {
      u64 yi = yn, s = acc + ((x0 * yi) & M52), q = (s * k0) & M52, h, lo, up;
      V bv = _mm512_set1_epi64((long long) yi),
  qv = _mm512_set1_epi64((long long) q), ta, tm;
      if (++tl == (sz) nv) { tl = 0;  l++; }
      yn = y[8 * tl + l];
      up = (u64) _mm_cvtsi128_si64(_mm512_castsi512_si128(rm[1]));
      V16(LO)
      ta = ra[0];  tm = rm[0];
      V16(DOWN)
      ra[nv - 1] = _mm512_alignr_epi64(z, ta, 1);
      rm[nv - 1] = _mm512_alignr_epi64(z, tm, 1);
      V16(HI)
      UMUL(h, lo, m0, q);  (void) lo;
      acc = ((s + M52) >> 52) +
          (u64) _mm_cvtsi128_si64(_mm512_castsi512_si128(ra[0])) + up +
              ((m1 * q) & M52) + h;
    }
    V16(SUM)
    V16(NORM)
    x0 = acc & M52;
    if (UNLIKELY(_mm512_test_epi64_mask(over,
                                        _mm512_set1_epi64((long long) ~M52)))) {
      u64 c = 0;
      Fi(8 * (sz) nv,
        u64 * p = x + 8 * (i % (sz) nv) + i / (sz) nv;  u64 w = *p + c;
        *p = w & M52;  c = w >> 52);
      V16(LOAD)
    }
  }
#undef LOAD
#undef ZERO
#undef LO
#undef DOWN
#undef HI
#undef SUM
#undef NORM
}

#define POWM52_MIN 8
#define POWM52_NV 16
typedef char powm52_two_vectors[64 * POWM52_MIN + 2 > 52 * 8 ? 1 : -1];
typedef void (* amm52_fn)(u64 * x, const u64 * t, const u64 * m, sz K, u64 k0,
                          sz k);
#define AMM52(n) \
  static NOINLINE void amm52_##n(u64 * x, const u64 * t, const u64 * m, sz K, \
                                 u64 k0, sz k) { \
    amm52(x, t, m, K, k0, k, n); }
AMM52(2) AMM52(3) AMM52(4) AMM52(5) AMM52(6) AMM52(7)
AMM52(8) AMM52(9) AMM52(10) AMM52(11) AMM52(12) AMM52(13) AMM52(14) AMM52(15)
AMM52(16)
#undef AMM52
static const amm52_fn amm52_tab[POWM52_NV + 1] = {
  NULL, NULL, amm52_2, amm52_3, amm52_4, amm52_5, amm52_6, amm52_7, amm52_8,
  amm52_9, amm52_10, amm52_11, amm52_12, amm52_13, amm52_14, amm52_15, amm52_16
};

static void tr52(u64 * d, u64 * x, sz nv, int out) {
  sz i;
  Fi(8 * nv,
    u64 * p = d + 8 * (i % nv) + i / nv;  if (out) x[i] = *p;  else *p = x[i]);
}

void an_powm_odd_ifma(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn) {
  sz K = (64 * mn + 2 + 51) / 52, nv = (K + 7) / 8, dn, sh, w0, tsz, sq, i;
  u64 ebits, k0, * M, * tab, * x, * T, pos;
  int w, first = 1;
  amm52_fn amm;
  lp num, q, rem;
  TMP_DECL;
  if (mn < POWM52_MIN || nv > POWM52_NV) {
    an_powm_odd_c(r, b, bn, e, en, m, mn);  return;
  }
  TMP_MARK;
  amm = amm52_tab[nv];
  dn = MAX(8 * nv, (mn + 12) / 13 * 16);
  ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]);
  w = an_win_bits(ebits);
  tsz = (sz) 1 << (w - 1);
  k0 = (0 - arb_binv(m[0])) & M52;
  M = (u64 *) TMP_LIMBS(dn);  x = (u64 *) TMP_LIMBS(dn);
  tab = (u64 *) TMP_LIMBS(tsz * dn);
  T = (u64 *) TMP_LIMBS(dn);
  an_zero((lp) T, dn);  an_to52(T, m, mn);  tr52(M, T, nv, 0);
  sh = 52 * K;  w0 = sh / 64;
  num = TMP_LIMBS(w0 + bn + 1);  q = TMP_LIMBS(w0 + bn + 2 - mn);
  rem = TMP_LIMBS(mn);
  an_zero(num, w0);
  if (sh % 64) num[w0 + bn] = an_lshift(num + w0, b, bn, (unsigned) (sh % 64));
  else { an_copy(num + w0, b, bn);  num[w0 + bn] = 0; }
  an_tdiv_qr(q, rem, num, w0 + bn + 1, m, mn);
  an_zero((lp) T, dn);  an_to52(T, rem, mn);  tr52(tab, T, nv, 0);
  if (tsz > 1) {
    an_copy((lp) x, (clp) tab, dn);
    amm(x, NULL, M, K, k0, 1);
    for (i = 1; i < tsz; i++) {
      an_copy((lp) (tab + i * dn), (clp) (tab + (i - 1) * dn), dn);
      amm(tab + i * dn, x, M, K, k0, 0);
    }
  }
  for (pos = ebits, sq = 0; pos > 0;) {
    int k = (int) MIN((u64) w, pos), t;
    limb v;
    if (!an_ebits(e, en, pos - 1, 1)) { sq++;  pos--;  continue; }
    v = an_ebits(e, en, pos - (u64) k, k);
    t = arb_ctz(v);
    v >>= t;  k -= t;
    if (first) { an_copy((lp) x, (clp) (tab + (v >> 1) * dn), dn);  first = 0; }
    else { amm(x, tab + (v >> 1) * dn, M, K, k0, sq + (sz) k);  sq = 0; }
    pos -= (u64) k;
  }
  an_zero((lp) tab, dn);  tab[0] = 1;
  amm(x, tab, M, K, k0, sq);
  an_zero((lp) T, dn);  tr52(x, T, nv, 1);
  an_from52(r, T, mn);
  if (an_cmp(r, m, mn) >= 0) an_sub_n(r, r, m, mn);
  TMP_FREE;
}

#endif

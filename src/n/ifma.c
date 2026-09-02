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

#endif

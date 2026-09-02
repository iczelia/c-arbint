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

#endif

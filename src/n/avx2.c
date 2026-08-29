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

#define LD(p) _mm256_loadu_si256((const __m256i *) (const void *) (p))
#define ST(p, x) _mm256_storeu_si256((__m256i *) (void *) (p), (x))

#define SH(p, q) \
  _mm256_or_si256(_mm256_sll_epi64(LD(p), cl), _mm256_srl_epi64(LD(q), cr))

#define LSHIFT_AL 48

static INLINE void st4_pg(lp p, __m256i v) {
  __m128i l = _mm256_castsi256_si128(v), h = _mm256_extracti128_si256(v, 1);
  if ((uintptr_t) p & 8) {
    _mm_storel_epi64((__m128i *) p, l);
    _mm_store_si128((__m128i *) (p + 1), _mm_alignr_epi8(h, l, 8));
    _mm_storeh_pd((double *) (p + 3), _mm_castsi128_pd(h));
  } else {
    _mm_store_si128((__m128i *) p, l);
    _mm_store_si128((__m128i *) (p + 2), h);
  }
}

static NOINLINE limb lshift_avx2_pg(lp r, clp a, sz n, unsigned s) {
  __m128i cl = _mm_cvtsi32_si128((int) s),
        cr = _mm_cvtsi32_si128((int) (LB - s));
  __m256i x0 = LD(a), r0, xt, x;
  limb out = a[n - 1] >> (LB - s);
  sz i;
  r0 = _mm256_blend_epi32(_mm256_permute4x64_epi64(x0, 0x90),
                          _mm256_setzero_si256(), 0x03);
  r0 = _mm256_or_si256(_mm256_sll_epi64(x0, cl), _mm256_srl_epi64(r0, cr));
  if (n < 8) {
    if (n > 4) st4_pg(r + n - 4, SH(a + n - 4, a + n - 5));
    st4_pg(r, r0);
    return out;
  }
  xt = SH(a + n - 4, a + n - 5);
  i = n - (sz) (((uintptr_t) (r + n) & 31) >> 3);
  x = SH(a + i - 4, a + i - 5);
  st4_pg(r + n - 4, xt);
  ST(r + i - 4, x);
  for (i -= 4; i >= 9; i -= 8) {
    __m256i h = SH(a + i - 4, a + i - 5), l = SH(a + i - 8, a + i - 9);
    ST(r + i - 4, h);  ST(r + i - 8, l);
  }
  if (i >= 5) ST(r + i - 4, SH(a + i - 4, a + i - 5));
  st4_pg(r, r0);
  return out;
}

static limb lshift_avx2(lp r, clp a, sz n, unsigned s) {
  __m128i cl = _mm_cvtsi32_si128((int) s),
        cr = _mm_cvtsi32_si128((int) (LB - s));
  __m256i x0, r0;
  limb out = a[n - 1] >> (LB - s);
  sz i = n;
  if (n < 4) {
    if (n == 3) {
      limb a1 = a[1], a0 = a[0];  r[2] = a[2] << s | a1 >> (LB - s);
      r[1] = a1 << s | a0 >> (LB - s);  r[0] = a0 << s;
    }
    else if (n == 2) {
      limb a0 = a[0];  r[1] = a[1] << s | a0 >> (LB - s);  r[0] = a0 << s;
    } else r[0] = a[0] << s;
    return out;
  }
  if (AN_PAGESX(r, n)) return lshift_avx2_pg(r, a, n, s);
  x0 = LD(a);
  r0 = _mm256_blend_epi32(_mm256_permute4x64_epi64(x0, 0x90),
                          _mm256_setzero_si256(), 0x03);
  r0 = _mm256_or_si256(_mm256_sll_epi64(x0, cl), _mm256_srl_epi64(r0, cr));
  if (n >= LSHIFT_AL) {
    __m256i xt = SH(a + n - 4, a + n - 5), x;
    i = n - (sz) (((uintptr_t) (r + n) & 31) >> 3);
    x = SH(a + i - 4, a + i - 5);
    ST(r + n - 4, xt);
    ST(r + i - 4, x);
    for (i -= 4; i >= 9; i -= 8) {
      __m256i h = SH(a + i - 4, a + i - 5), l = SH(a + i - 8, a + i - 9);
      ST(r + i - 4, h);  ST(r + i - 8, l);
    }
    if (i >= 5) ST(r + i - 4, SH(a + i - 4, a + i - 5));
    ST(r, r0);
    return out;
  }
  if (n >= 8 && ((uintptr_t) r & 31) && (r + n <= a || a + n <= r)) {
    __m256i xt = SH(a + n - 4, a + n - 5);
    ST(r, r0);
    for (i = 4; i + 8 <= n; i += 8) {
      __m256i l = SH(a + i, a + i - 1);
      __m256i h = SH(a + i + 4, a + i + 3);
      ST(r + i, l);  ST(r + i + 4, h);
    }
    if (i + 4 < n) ST(r + i, SH(a + i, a + i - 1));
    if (i < n) ST(r + n - 4, xt);
    return out;
  }
  for (; i >= 9; i -= 8) {
    __m256i h = SH(a + i - 4, a + i - 5);
    __m256i l = SH(a + i - 8, a + i - 9);
    ST(r + i - 4, h);  ST(r + i - 8, l);
  }
  if (i >= 5) { i -= 4;  ST(r + i, SH(a + i, a + i - 1)); }
  ST(r, r0);
  return out;
}

#undef SH

#define SR(p, q) \
  _mm256_or_si256(_mm256_srl_epi64(LD(p), cr), _mm256_sll_epi64(LD(q), cl))
static NOINLINE limb rshift_avx2_pg(lp r, clp a, sz n, unsigned s) {
  __m128i cr = _mm_cvtsi32_si128((int) s),
        cl = _mm_cvtsi32_si128((int) (LB - s));
  __m256i xt = LD(a + n - 4), rt, x0, x;
  limb out = a[0] << (LB - s);
  sz i;
  rt = _mm256_blend_epi32(_mm256_permute4x64_epi64(xt, 0xf9),
                          _mm256_setzero_si256(), 0xc0);
  rt = _mm256_or_si256(_mm256_srl_epi64(xt, cr), _mm256_sll_epi64(rt, cl));
  if (n < 8) {
    if (n > 4) st4_pg(r, SR(a, a + 1));
    st4_pg(r + n - 4, rt);
    return out;
  }
  x0 = SR(a, a + 1);
  i = (sz) ((-(uintptr_t) r & 31) >> 3);
  x = SR(a + i, a + i + 1);
  st4_pg(r, x0);
  ST(r + i, x);
  for (i += 4; i + 9 <= n; i += 8) {
    __m256i l = SR(a + i, a + i + 1), h = SR(a + i + 4, a + i + 5);
    ST(r + i, l);  ST(r + i + 4, h);
  }
  if (i + 5 <= n) ST(r + i, SR(a + i, a + i + 1));
  st4_pg(r + n - 4, rt);
  return out;
}
#undef SR

static limb rshift_avx2(lp r, clp a, sz n, unsigned s) {
  __m128i cr = _mm_cvtsi32_si128((int) s),
        cl = _mm_cvtsi32_si128((int) (LB - s));
  __m256i xt, rt;
  limb out = a[0] << (LB - s);
  sz i = 0;
  if (n < 4) {
    if (n == 3) {
      limb a1 = a[1], a2 = a[2];  r[0] = a[0] >> s | a1 << (LB - s);
      r[1] = a1 >> s | a2 << (LB - s);  r[2] = a2 >> s;
    }
    else if (n == 2) {
      limb a1 = a[1];  r[0] = a[0] >> s | a1 << (LB - s);  r[1] = a1 >> s;
    } else r[0] = a[0] >> s;
    return out;
  }
  if (AN_PAGESX(r, n)) return rshift_avx2_pg(r, a, n, s);
  xt = LD(a + n - 4);
  rt = _mm256_blend_epi32(_mm256_permute4x64_epi64(xt, 0xf9),
                          _mm256_setzero_si256(), 0xc0);
  rt = _mm256_or_si256(_mm256_srl_epi64(xt, cr), _mm256_sll_epi64(rt, cl));
  for (; i + 9 <= n; i += 8) {
    __m256i l =
        _mm256_or_si256(_mm256_srl_epi64(LD(a + i), cr),
                        _mm256_sll_epi64(LD(a + i + 1), cl));
    __m256i h =
        _mm256_or_si256(_mm256_srl_epi64(LD(a + i + 4), cr),
                        _mm256_sll_epi64(LD(a + i + 5), cl));
    ST(r + i, l);  ST(r + i + 4, h);
  }
  if (i + 5 <= n)
    ST(r + i,
       _mm256_or_si256(_mm256_srl_epi64(LD(a + i), cr),
                       _mm256_sll_epi64(LD(a + i + 1), cl)));
  ST(r + n - 4, rt);
  return out;
}

#define LOGIC2(f, g) \
  if (AN_PAGES(r, n)) \
    for (; i < n && ((uintptr_t) (r + i) & 31); i++) r[i] = g(a[i], b[i]); \
  for (; i + 8 <= n; i += 8) { \
    ST(r + i, f(LD(a + i), LD(b + i))); \
    ST(r + i + 4, f(LD(a + i + 4), LD(b + i + 4))); \
  } \
  if (i + 4 <= n) { ST(r + i, f(LD(a + i), LD(b + i)));  i += 4; } \
  for (; i < n; i++) r[i] = g(a[i], b[i]); \
  break;
#define V_AND(x, y) _mm256_and_si256(x, y)
#define V_IOR(x, y) _mm256_or_si256(x, y)
#define V_XOR(x, y) _mm256_xor_si256(x, y)
#define V_ANDN(x, y) _mm256_andnot_si256(y, x)
#define V_IORN(x, y) _mm256_or_si256(x, _mm256_xor_si256(y, ones))
#define V_COM(x, y) _mm256_xor_si256(x, ones)
#define S_AND(x, y) ((x) & (y))
#define S_IOR(x, y) ((x) | (y))
#define S_XOR(x, y) ((x) ^ (y))
#define S_ANDN(x, y) ((x) & ~(y))
#define S_IORN(x, y) ((x) | ~(y))
#define S_COM(x, y) (~(x))

static void logic_avx2(lp r, clp a, clp b, sz n, int op) {
  __m256i ones = _mm256_set1_epi64x(-1);
  sz i = 0;
  if (op == AN_COM) b = a;
  switch (op) {
  case AN_AND: LOGIC2(V_AND, S_AND)
  case AN_IOR: LOGIC2(V_IOR, S_IOR)
  case AN_XOR: LOGIC2(V_XOR, S_XOR)
  case AN_ANDN: LOGIC2(V_ANDN, S_ANDN)
  case AN_IORN: LOGIC2(V_IORN, S_IORN)
  default: LOGIC2(V_COM, S_COM)
  }
}
#undef S_COM
#undef S_IORN
#undef S_ANDN
#undef S_XOR
#undef S_IOR
#undef S_AND
#undef V_COM
#undef V_IORN
#undef V_ANDN
#undef V_XOR
#undef V_IOR
#undef V_AND
#undef LOGIC2

static void copy_avx2(lp r, clp a, sz n) {
  __m256i x, y;
  sz i;
  if ((uintptr_t) r - (uintptr_t) a >= n * sizeof (limb)) {
    if ((n > 16 || AN_PAGES(r, n)) && ((uintptr_t) r & 31)) {
      sz k = (sz) ((-(uintptr_t) r & 31) / sizeof (limb));
      Fi(k, r[i] = a[i]);
      r += k;  a += k;  n -= k;
    }
    for (i = 0; i + 8 <= n; i += 8) {
      x = _mm256_loadu_si256((const __m256i *) (a + i));
      y = _mm256_loadu_si256((const __m256i *) (a + i + 4));
      _mm256_storeu_si256((__m256i *) (r + i), x);
      _mm256_storeu_si256((__m256i *) (r + i + 4), y);
    }
    if (i + 4 <= n) {
      x = _mm256_loadu_si256((const __m256i *) (a + i));
      _mm256_storeu_si256((__m256i *) (r + i), x);  i += 4;
    }
    if (i < n && n >= 4 && (uintptr_t) a - (uintptr_t) r >= n * sizeof (limb) &&
        !AN_PAGES(r + n - 4, 4)) {
      x = _mm256_loadu_si256((const __m256i *) (a + n - 4));
      _mm256_storeu_si256((__m256i *) (r + n - 4), x);
      return;
    }
    for (; i < n; i++) r[i] = a[i];
    return;
  }
  if (AN_PAGES(r, n))
    while (n && ((uintptr_t) (r + n) & 31)) { n--;  r[n] = a[n]; }
  for (i = n; i >= 8; ) {
    i -= 8;
    x = _mm256_loadu_si256((const __m256i *) (a + i));
    y = _mm256_loadu_si256((const __m256i *) (a + i + 4));
    _mm256_storeu_si256((__m256i *) (r + i), x);
    _mm256_storeu_si256((__m256i *) (r + i + 4), y);
  }
  if (i >= 4) {
    i -= 4;  x = _mm256_loadu_si256((const __m256i *) (a + i));
    _mm256_storeu_si256((__m256i *) (r + i), x);
  }
  while (i) { i--;  r[i] = a[i]; }
}

static int cmp_avx2(clp a, clp b, sz n) {
  __m256i e0, e1;
  unsigned m;
  sz i;
  if (a[n - 1] != b[n - 1]) return a[n - 1] > b[n - 1] ? 1 : -1;
  for (; n >= 8; n -= 8) {
    e0 = _mm256_cmpeq_epi64(_mm256_loadu_si256((const __m256i *) (a + n - 4)),
                            _mm256_loadu_si256((const __m256i *) (b + n - 4)));
    e1 = _mm256_cmpeq_epi64(_mm256_loadu_si256((const __m256i *) (a + n - 8)),
                            _mm256_loadu_si256((const __m256i *) (b + n - 8)));
    if ((unsigned) _mm256_movemask_epi8(_mm256_and_si256(e0, e1)) !=
        0xffffffffu) {
      m = ~(unsigned) _mm256_movemask_pd(_mm256_castsi256_pd(e0)) & 15;
      i = n - 4;
      if (!m) {
        m = ~(unsigned) _mm256_movemask_pd(_mm256_castsi256_pd(e1)) & 15;
        i = n - 8;
      }
      i += (sz) (LB - 1 - arb_clz((limb) m));
      return a[i] > b[i] ? 1 : -1;
    }
  }
  return an_cmp_s(a, b, n);
}

void an_kern_avx2(an_kern * k) {
  k->lshift = lshift_avx2;  k->rshift = rshift_avx2;
  k->logic = logic_avx2;  k->copy = copy_avx2;  k->cmp = cmp_avx2;
}

#else

void an_kern_avx2(an_kern * k) { (void) k; }

#endif

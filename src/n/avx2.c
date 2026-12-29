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
#define SH_FEW 16
#define COPY_L2 2048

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
  limb out = a[n - 1] >> (LB - s), t0;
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
  if (n >= 5 && n <= 8) {
    __m256i h = SH(a + n - 4, a + n - 5);
    r0 = SH(a + 1, a);  t0 = a[0] << s;
    ST(r + n - 4, h);  ST(r + 1, r0);  r[0] = t0;
    return out;
  }
  if (n > 8 && n <= SH_FEW) {
    __m256i h = SH(a + n - 4, a + n - 5), m = SH(a + n - 8, a + n - 9),
            l = SH(a + 5, a + 4);
    r0 = SH(a + 1, a);  t0 = a[0] << s;
    ST(r + n - 4, h);  ST(r + n - 8, m);  ST(r + 5, l);  ST(r + 1, r0);
    r[0] = t0;
    return out;
  }
  if (AN_PAGESX(r, n)) return lshift_avx2_pg(r, a, n, s);
  if (n == 4) {
    x0 = LD(a);
    r0 = _mm256_blend_epi32(_mm256_permute4x64_epi64(x0, 0x90),
                            _mm256_setzero_si256(), 0x03);
    ST(r, _mm256_or_si256(_mm256_sll_epi64(x0, cl), _mm256_srl_epi64(r0, cr)));
    return out;
  }
  r0 = SH(a + 1, a);
  t0 = a[0] << s;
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
    ST(r + 1, r0);  r[0] = t0;
    return out;
  }
  if (n >= 8 && ((uintptr_t) r & 31) && (r + n <= a || a + n <= r)) {
    ST(r + 1, r0);  r[0] = t0;
    for (i = 4; i + 8 <= n; i += 8) {
      __m256i l = SH(a + i, a + i - 1);
      __m256i h = SH(a + i + 4, a + i + 3);
      ST(r + i, l);  ST(r + i + 4, h);
    }
    if (i + 4 < n) ST(r + i, SH(a + i, a + i - 1));
    if (i < n) ST(r + n - 4, SH(a + n - 4, a + n - 5));
    return out;
  }
  for (; i >= 9; i -= 8) {
    __m256i h = SH(a + i - 4, a + i - 5);
    __m256i l = SH(a + i - 8, a + i - 9);
    ST(r + i - 4, h);  ST(r + i - 8, l);
  }
  if (i >= 5) { i -= 4;  ST(r + i, SH(a + i, a + i - 1)); }
  ST(r + 1, r0);  r[0] = t0;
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

static limb rshift_avx2(lp r, clp a, sz n, unsigned s) {
  __m128i cr = _mm_cvtsi32_si128((int) s),
        cl = _mm_cvtsi32_si128((int) (LB - s));
  __m256i rt;
  limb out = a[0] << (LB - s), tt;
  sz i = 0;
  if (n < 5) {
    if (n == 4) {
      limb a1 = a[1], a2 = a[2], a3 = a[3];  r[0] = a[0] >> s | a1 << (LB - s);
      r[1] = a1 >> s | a2 << (LB - s);  r[2] = a2 >> s | a3 << (LB - s);
      r[3] = a3 >> s;
    } else if (n == 3) {
      limb a1 = a[1], a2 = a[2];  r[0] = a[0] >> s | a1 << (LB - s);
      r[1] = a1 >> s | a2 << (LB - s);  r[2] = a2 >> s;
    }
    else if (n == 2) {
      limb a1 = a[1];  r[0] = a[0] >> s | a1 << (LB - s);  r[1] = a1 >> s;
    } else r[0] = a[0] >> s;
    return out;
  }
  if (n <= 8) {
    __m256i l = SR(a, a + 1);
    rt = SR(a + n - 5, a + n - 4);  tt = a[n - 1] >> s;
    ST(r, l);  ST(r + n - 5, rt);  r[n - 1] = tt;
    return out;
  }
  if (n <= SH_FEW) {
    __m256i l = SR(a, a + 1), h = SR(a + 4, a + 5),
            m = SR(a + n - 9, a + n - 8);
    rt = SR(a + n - 5, a + n - 4);  tt = a[n - 1] >> s;
    ST(r, l);  ST(r + 4, h);  ST(r + n - 9, m);  ST(r + n - 5, rt);
    r[n - 1] = tt;
    return out;
  }
  if (AN_PAGESX(r, n)) return rshift_avx2_pg(r, a, n, s);
  rt = SR(a + n - 5, a + n - 4);
  tt = a[n - 1] >> s;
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
  ST(r + n - 5, rt);  r[n - 1] = tt;
  return out;
}

#undef SR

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

#define CL(k) __m128i v##k = _mm_loadu_si128((const __m128i *) (a + i) + k)
#define CS(k) _mm_store_si128((__m128i *) (r + i) + k, v##k)
#define CA(k) __m128i v##k = _mm_load_si128((const __m128i *) (a + i - 1) + k)
#define CR(k, j) _mm_store_si128((__m128i *) (r + i) + k - 1, \
                                 _mm_alignr_epi8(v##k, v##j, 8))
#define CW(k) __m256i w##k = LD(a + i + 4 * k)
#define CV(k) _mm256_store_si256((__m256i *) (r + i) + k, w##k)
static NOINLINE sz copy_l2(lp r, clp a, sz n) {
  sz i = 0;
  if ((uintptr_t) a & 8) {
    __m128i vc;
    { CL(0);  CL(1);  CL(2);  CL(3);  CL(4);  CL(5);  CL(6);  CL(7);
      CS(0);  CS(1);  CS(2);  CS(3);  CS(4);  CS(5);  CS(6);  CS(7); }
    i = 16;
    vc = _mm_load_si128((const __m128i *) (a + i - 1));
    for (; i + 17 <= n; i += 16) {
      CA(1);  CA(2);  CA(3);  CA(4);  CA(5);  CA(6);  CA(7);  CA(8);
      CR(1, c);  CR(2, 1);  CR(3, 2);  CR(4, 3);  CR(5, 4);  CR(6, 5);
      CR(7, 6);  CR(8, 7);
      vc = v8;
    }
    return i;
  }
  for (; i + 32 <= n; i += 32) {
    CW(0);  CW(1);  CW(2);  CW(3);  CW(4);  CW(5);  CW(6);  CW(7);
    CV(0);  CV(1);  CV(2);  CV(3);  CV(4);  CV(5);  CV(6);  CV(7);
  }
  return i;
}
#undef CV
#undef CW
#undef CR
#undef CA
#undef CS
#undef CL

static void copy_avx2(lp r, clp a, sz n) {
  __m256i x, y;
  sz i;
  if ((uintptr_t) r - (uintptr_t) a >= n * sizeof (limb)) {
    if (n >= COPY_L2 && (uintptr_t) a - (uintptr_t) r >= 64) {
      sz k = (sz) ((-(uintptr_t) r & 63) / sizeof (limb));
      x = LD(a);  y = LD(a + 4);
      _mm256_storeu_si256((__m256i *) r, x);
      _mm256_storeu_si256((__m256i *) (r + 4), y);
      r += k;  a += k;  n -= k;
      k = copy_l2(r, a, n);
      r += k;  a += k;  n -= k;
    } else if ((n > 16 || AN_PAGES(r, n)) && ((uintptr_t) r & 31)) {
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

static INLINE __m256i vpc(__m256i v, __m256i lut, __m256i m) {
  __m256i lo = _mm256_and_si256(v, m),
          hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), m);
  return _mm256_add_epi8(_mm256_shuffle_epi8(lut, lo),
                         _mm256_shuffle_epi8(lut, hi));
}

static INLINE sz popc_asm(limb x) {
  __asm__("popcnt %0, %0" : "+r" (x));
  return (sz) x;
}
#define VPOPC2(name, args, LD, SC) \
static sz name args { \
  const __m256i lut = _mm256_setr_epi8(0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, \
                                       2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3, \
                                       1, 2, 2, 3, 2, 3, 3, 4), \
                m = _mm256_set1_epi8(0x0f), z = _mm256_setzero_si256(); \
  __m256i acc = z, s0, s1; \
  __m128i h; \
  sz i = 0, stop, c = 0; \
  while (i + 8 <= n) { \
    stop = n - i >= 8 * 31 ? i + 8 * 31 : i + ((n - i) & ~(sz) 7); \
    s0 = z;  s1 = z; \
    for (; i < stop; i += 8) { \
      s0 = _mm256_add_epi8(s0, vpc(LD(i), lut, m)); \
      s1 = _mm256_add_epi8(s1, vpc(LD(i + 4), lut, m)); \
    } \
    acc = _mm256_add_epi64(acc, _mm256_sad_epu8(s0, z)); \
    acc = _mm256_add_epi64(acc, _mm256_sad_epu8(s1, z)); \
  } \
  if (i + 4 <= n) { \
    acc = _mm256_add_epi64(acc, _mm256_sad_epu8(vpc(LD(i), lut, m), z)); \
    i += 4; \
  } \
  for (; i < n; i++) c += popc_asm(SC(i)); \
  h = _mm_add_epi64(_mm256_castsi256_si128(acc), \
                    _mm256_extracti128_si256(acc, 1)); \
  h = _mm_add_epi64(h, _mm_unpackhi_epi64(h, h)); \
  return c + (sz) _mm_cvtsi128_si64(h); }
#define LD_A(i) _mm256_loadu_si256((const __m256i *) (a + (i)))
#define LD_AB(i) _mm256_xor_si256(LD_A(i), \
  _mm256_loadu_si256((const __m256i *) (b + (i))))
#define SC_A(i) a[i]
#define SC_AB(i) (a[i] ^ b[i])
VPOPC2(popcount_avx2v, (clp a, sz n), LD_A, SC_A)
VPOPC2(hamdist_avx2, (clp a, clp b, sz n), LD_AB, SC_AB)
#undef SC_AB
#undef SC_A
#undef LD_AB
#undef LD_A
#undef VPOPC2

static sz popcount_avx2(clp a, sz n) {
  return n < AN_POPC_VMIN ? an_popcount_x64(a, n) : popcount_avx2v(a, n);
}

void an_kern_avx2(an_kern * k) {
  k->popcount = popcount_avx2;  k->hamdist = hamdist_avx2;
  k->lshift = lshift_avx2;  k->rshift = rshift_avx2;
  k->logic = logic_avx2;  k->copy = copy_avx2;  k->cmp = cmp_avx2;
  an_kern_fft256(k);
}

#else

void an_kern_avx2(an_kern * k) { an_kern_fft256(k); }

#endif

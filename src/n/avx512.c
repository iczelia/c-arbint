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
#include "sys/cpu.h"
#include <immintrin.h>

static NOINLINE limb lshift_512pg(lp r, clp a, sz n, unsigned s);

static NOINLINE limb lshift_512v(lp r, clp a, sz n, unsigned s) {
  limb out = a[n - 1] >> (LB - s);
  __m512i c, e;
  sz i = n;
  if (AN_PAGESX(r, n)) return lshift_512pg(r, a, n, s);
  if (n < 8) {
    __m256i c4 = _mm256_set1_epi64x((long long) s),
        x0 = _mm256_loadu_si256((const __m256i *) a);
    __m256i l = _mm256_alignr_epi64(x0, _mm256_setzero_si256(), 3);
    l = _mm256_shldv_epi64(x0, l, c4);
    if (n > 4)
      _mm256_storeu_si256(
          (__m256i *) (r + n - 4),
          _mm256_shldv_epi64(_mm256_loadu_si256((const __m256i *) (a + n - 4)),
                             _mm256_loadu_si256((const __m256i *) (a + n - 5)),
                             c4));
    _mm256_storeu_si256((__m256i *) r, l);
    return out;
  }
  c = _mm512_set1_epi64((long long) s);
  if (n >= 9 && (r + n <= a || r >= a + n) &&
      (((uintptr_t) r - (uintptr_t) a) & 4095) >= 2048) {
    __m512i l =
        _mm512_alignr_epi64(_mm512_loadu_si512(a), _mm512_setzero_si512(), 7);
    sz j;
    e = _mm512_shldv_epi64(_mm512_loadu_si512(a + n - 8),
                           _mm512_loadu_si512(a + n - 9), c);
    _mm512_storeu_si512(r, _mm512_shldv_epi64(_mm512_loadu_si512(a), l, c));
    for (j = 8; j + 8 < n; j += 8)
      _mm512_storeu_si512(r + j,
                          _mm512_shldv_epi64(_mm512_loadu_si512(a + j),
                                             _mm512_loadu_si512(a + j - 1), c));
    _mm512_storeu_si512(r + n - 8, e);
    return out;
  }
  while (i >= 16) {
    i -= 8;
    _mm512_storeu_si512(r + i,
                        _mm512_shldv_epi64(_mm512_loadu_si512(a + i),
                                           _mm512_loadu_si512(a + i - 1), c));
  }
  { __m512i x0 = _mm512_loadu_si512(a);
    e = _mm512_alignr_epi64(x0, _mm512_setzero_si512(), 7);
    e = _mm512_shldv_epi64(x0, e, c);
    if (i > 8)
      _mm512_storeu_si512(r + i - 8,
                          _mm512_shldv_epi64(_mm512_loadu_si512(a + i - 8),
                                             _mm512_loadu_si512(a + i - 9), c));
  }
  _mm512_storeu_si512(r, e);
  return out;
}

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

#define SHL4(p) \
  _mm256_shldv_epi64(_mm256_loadu_si256((const __m256i *) (p)), \
                     _mm256_loadu_si256((const __m256i *) ((p) - 1)), c4)
static NOINLINE limb lshift_512pg(lp r, clp a, sz n, unsigned s) {
  __m512i c = _mm512_set1_epi64((long long) s);
  __m256i c4 = _mm256_set1_epi64x((long long) s),
      x0 = _mm256_loadu_si256((const __m256i *) a), r0, xt, x;
  limb out = a[n - 1] >> (LB - s);
  sz i;
  r0 = _mm256_alignr_epi64(x0, _mm256_setzero_si256(), 3);
  r0 = _mm256_shldv_epi64(x0, r0, c4);
  if (n < 8) {
    if (n > 4) st4_pg(r + n - 4, SHL4(a + n - 4));
    st4_pg(r, r0);
    return out;
  }
  xt = SHL4(a + n - 4);
  i = n - (sz) (((uintptr_t) (r + n) & 31) >> 3);
  x = SHL4(a + i - 4);
  st4_pg(r + n - 4, xt);
  _mm256_store_si256((__m256i *) (r + i - 4), x);
  for (i -= 4; i >= 9; i -= 8)
    _mm512_storeu_si512(r + i - 8,
                        _mm512_shldv_epi64(_mm512_loadu_si512(a + i - 8),
                                           _mm512_loadu_si512(a + i - 9), c));
  if (i >= 5) _mm256_store_si256((__m256i *) (r + i - 4), SHL4(a + i - 4));
  st4_pg(r, r0);
  return out;
}
#undef SHL4

static limb lshift_512(lp r, clp a, sz n, unsigned s) {
  limb out;
  if (n >= 4) return lshift_512v(r, a, n, s);
  out = a[n - 1] >> (LB - s);
  if (n == 3) {
    limb a1 = a[1], a0 = a[0];  r[2] = a[2] << s | a1 >> (LB - s);
    r[1] = a1 << s | a0 >> (LB - s);  r[0] = a0 << s;
  }
  else if (n == 2) {
    limb a0 = a[0];  r[1] = a[1] << s | a0 >> (LB - s);  r[0] = a0 << s;
  } else r[0] = a[0] << s;
  return out;
}

#define SHR4(p) \
  _mm256_shrdv_epi64(_mm256_loadu_si256((const __m256i *) (p)), \
                     _mm256_loadu_si256((const __m256i *) ((p) + 1)), c4)
static NOINLINE limb rshift_512pg(lp r, clp a, sz n, unsigned s) {
  __m512i c = _mm512_set1_epi64((long long) s);
  __m256i c4 = _mm256_set1_epi64x((long long) s),
      xt = _mm256_loadu_si256((const __m256i *) (a + n - 4)), rt, x0, x;
  limb out = a[0] << (LB - s);
  sz i;
  rt = _mm256_alignr_epi64(_mm256_setzero_si256(), xt, 1);
  rt = _mm256_shrdv_epi64(xt, rt, c4);
  if (n < 8) {
    if (n > 4) st4_pg(r, SHR4(a));
    st4_pg(r + n - 4, rt);
    return out;
  }
  x0 = SHR4(a);
  i = (sz) ((-(uintptr_t) r & 31) >> 3);
  x = SHR4(a + i);
  st4_pg(r, x0);
  _mm256_store_si256((__m256i *) (r + i), x);
  for (i += 4; i + 9 <= n; i += 8)
    _mm512_storeu_si512(r + i,
                        _mm512_shrdv_epi64(_mm512_loadu_si512(a + i),
                                           _mm512_loadu_si512(a + i + 1), c));
  if (i + 5 <= n) _mm256_store_si256((__m256i *) (r + i), SHR4(a + i));
  st4_pg(r + n - 4, rt);
  return out;
}
#undef SHR4

static NOINLINE limb rshift_512v(lp r, clp a, sz n, unsigned s) {
  limb out = a[0] << (LB - s);
  __m512i c, e;
  sz i = 0;
  if (AN_PAGESX(r, n)) return rshift_512pg(r, a, n, s);
  c = _mm512_set1_epi64((long long) s);
  if (n >= 9 && (r + n <= a || r >= a + n) &&
      (((uintptr_t) r - (uintptr_t) a) & 4095) < 2048) {
    sz j = n - 8;
    __m512i h =
        _mm512_alignr_epi64(_mm512_setzero_si512(), _mm512_loadu_si512(a + j),
                            1);
    e = _mm512_shrdv_epi64(_mm512_loadu_si512(a), _mm512_loadu_si512(a + 1), c);
    _mm512_storeu_si512(r + j,
                        _mm512_shrdv_epi64(_mm512_loadu_si512(a + j), h, c));
    while (j > 8) {
      j -= 8;
      _mm512_storeu_si512(r + j,
                          _mm512_shrdv_epi64(_mm512_loadu_si512(a + j),
                                             _mm512_loadu_si512(a + j + 1), c));
    }
    _mm512_storeu_si512(r, e);
    return out;
  }
  for (; i + 16 <= n; i += 8)
    _mm512_storeu_si512(r + i,
                        _mm512_shrdv_epi64(_mm512_loadu_si512(a + i),
                                           _mm512_loadu_si512(a + i + 1), c));
  { __m512i xt = _mm512_loadu_si512(a + n - 8);
    e = _mm512_alignr_epi64(_mm512_setzero_si512(), xt, 1);
    e = _mm512_shrdv_epi64(xt, e, c);
    if (i + 8 < n)
      _mm512_storeu_si512(r + i,
                          _mm512_shrdv_epi64(_mm512_loadu_si512(a + i),
                                             _mm512_loadu_si512(a + i + 1), c));
  }
  _mm512_storeu_si512(r + n - 8, e);
  return out;
}

static limb rshift_512(lp r, clp a, sz n, unsigned s) {
  limb out;
  if (n >= 8 || (n >= 4 && AN_PAGESX(r, n))) return rshift_512v(r, a, n, s);
  out = a[0] << (LB - s);
  if (n >= 4) {
    __m256i c4 = _mm256_set1_epi64x((long long) s),
        xt = _mm256_loadu_si256((const __m256i *) (a + n - 4));
    __m256i h = _mm256_alignr_epi64(_mm256_setzero_si256(), xt, 1);
    h = _mm256_shrdv_epi64(xt, h, c4);
    if (n > 4)
      _mm256_storeu_si256(
          (__m256i *) r,
          _mm256_shrdv_epi64(_mm256_loadu_si256((const __m256i *) a),
                             _mm256_loadu_si256((const __m256i *) (a + 1)),
                             c4));
    _mm256_storeu_si256((__m256i *) (r + n - 4), h);
    return out;
  }
  if (n == 3) {
    limb a1 = a[1], a2 = a[2];  r[0] = a[0] >> s | a1 << (LB - s);
    r[1] = a1 >> s | a2 << (LB - s);  r[2] = a2 >> s;
  }
  else if (n == 2) {
    limb a1 = a[1];  r[0] = a[0] >> s | a1 << (LB - s);  r[1] = a1 >> s;
  } else r[0] = a[0] >> s;
  return out;
}

#define ADD_N_512_MIN 40
#define ADD_N_512_APART 24

#define NEAR_ABOVE(r, x) \
  ((((uintptr_t) (r) - (uintptr_t) (x)) & 4095) - 1 < 128)

static NOINLINE limb add_n_512v(lp r, clp a, clp b, sz n) {
  const __m512i ones = _mm512_set1_epi64(-1);
  sz i = (sz) (-(uintptr_t) r & 63) / 8;
  unsigned c = i ? (unsigned) an_add_nc_few(r, a, b, i, 0) : 0;
  for (; i + 8 <= n; i += 8) {
    __m512i x = _mm512_loadu_si512(a + i),
        s = _mm512_add_epi64(x, _mm512_loadu_si512(b + i));
    unsigned g = _mm512_cmplt_epu64_mask(s, x),
           p = _mm512_cmpeq_epi64_mask(s, ones), t;
    t = p + ((g << 1) | c);
    c = t >> 8;
    _mm512_store_si512(r + i,
                       _mm512_mask_sub_epi64(s, (__mmask8) (t ^ p), s, ones));
  }
  if (i < n) c = (unsigned) an_add_nc_few(r + i, a + i, b + i, n - i, c);
  return c;
}

static NOINLINE limb sub_n_512v(lp r, clp a, clp b, sz n) {
  const __m512i ones = _mm512_set1_epi64(-1), zero = _mm512_setzero_si512();
  sz i = (sz) (-(uintptr_t) r & 63) / 8;
  unsigned c = i ? (unsigned) an_sub_nc_few(r, a, b, i, 0) : 0;
  for (; i + 8 <= n; i += 8) {
    __m512i x = _mm512_loadu_si512(a + i),
        d = _mm512_sub_epi64(x, _mm512_loadu_si512(b + i));
    unsigned g = _mm512_cmpgt_epu64_mask(d, x),
           p = _mm512_cmpeq_epi64_mask(d, zero), t;
    t = p + ((g << 1) | c);
    c = t >> 8;
    _mm512_store_si512(r + i,
                       _mm512_mask_add_epi64(d, (__mmask8) (t ^ p), d, ones));
  }
  if (i < n) c = (unsigned) an_sub_nc_few(r + i, a + i, b + i, n - i, c);
  return c;
}

static limb add_n_512(lp r, clp a, clp b, sz n) {
  if (n - 1 < 7) return an_add_nc_few(r, a, b, n, 0);
  if (n < (r == a || r == b ? ADD_N_512_MIN : ADD_N_512_APART) ||
      NEAR_ABOVE(r, a) || NEAR_ABOVE(r, b))
    return an_add_n_x64(r, a, b, n);
  return add_n_512v(r, a, b, n);
}

static limb sub_n_512(lp r, clp a, clp b, sz n) {
  if (n - 1 < 7) return an_sub_nc_few(r, a, b, n, 0);
  if (n < (r == a || r == b ? ADD_N_512_MIN : ADD_N_512_APART) ||
      NEAR_ABOVE(r, a) || NEAR_ABOVE(r, b))
    return an_sub_n_x64(r, a, b, n);
  return sub_n_512v(r, a, b, n);
}

#define IFMA_MUL_MIN 17
#define IFMA_SQR_MIN 31

typedef char ifma_tab_size[IFMA_MUL_MIN > AN_MUL_TAB &&
                           IFMA_SQR_MIN > AN_SQR_TAB ? 1 : -1];

static void mul_bc_512(lp r, clp a, sz an, clp b, sz bn) {
  if (bn < IFMA_MUL_MIN || an < IFMA_MUL_MIN) an_mul_bc_adx(r, a, an, b, bn);
  else an_mul_bc_ifma(r, a, an, b, bn);
}

static void sqr_bc_512(lp r, clp a, sz n) {
  if (n < IFMA_SQR_MIN) an_sqr_bc_adx(r, a, n);
  else an_sqr_bc_ifma(r, a, n);
}

static INLINE sz popc_s(limb x) { return (sz) __builtin_popcountll(x); }
#define VPOPC(name, args, ld, ldm, sc) \
__attribute__((__target__("avx512vpopcntdq"))) static sz name args { \
  __m512i s0 = _mm512_setzero_si512(), s1 = s0, s2 = s0, s3 = s0; \
  sz i = 0; \
  if (n <= 8) { \
    sz c0 = 0, c1 = 0; \
    switch (n) { \
    case 8: c1 += popc_s(sc(7));  /*  Fall through.  */ \
    case 7: c0 += popc_s(sc(6));  /*  Fall through.  */ \
    case 6: c1 += popc_s(sc(5));  /*  Fall through.  */ \
    case 5: c0 += popc_s(sc(4));  /*  Fall through.  */ \
    case 4: c1 += popc_s(sc(3));  /*  Fall through.  */ \
    case 3: c0 += popc_s(sc(2));  /*  Fall through.  */ \
    case 2: c1 += popc_s(sc(1));  /*  Fall through.  */ \
    case 1: c0 += popc_s(sc(0));  /*  Fall through.  */ \
    default: break; \
    } \
    return c0 + c1; \
  } \
  if (n <= 16) { \
    s0 = _mm512_add_epi64(_mm512_popcnt_epi64(ld(0)), \
                          _mm512_popcnt_epi64(ldm(8, (1u << (n - 8)) - 1))); \
    return (sz) _mm512_reduce_add_epi64(s0); \
  } \
  if (n <= 24) { \
    s0 = _mm512_add_epi64(_mm512_popcnt_epi64(ld(0)), \
                          _mm512_popcnt_epi64(ld(8))); \
    s0 = _mm512_add_epi64(s0, \
                          _mm512_popcnt_epi64(ldm(16, (1u << (n - 16)) - 1))); \
    return (sz) _mm512_reduce_add_epi64(s0); \
  } \
  if (n <= 32) { \
    s0 = _mm512_add_epi64(_mm512_popcnt_epi64(ld(0)), \
                          _mm512_popcnt_epi64(ld(8))); \
    s1 = _mm512_add_epi64(_mm512_popcnt_epi64(ld(16)), \
                          _mm512_popcnt_epi64(ldm(24, (1u << (n - 24)) - 1))); \
    return (sz) _mm512_reduce_add_epi64(_mm512_add_epi64(s0, s1)); \
  } \
  for (; i + 32 <= n; i += 32) { \
    s0 = _mm512_add_epi64(s0, _mm512_popcnt_epi64(ld(i))); \
    s1 = _mm512_add_epi64(s1, _mm512_popcnt_epi64(ld(i + 8))); \
    s2 = _mm512_add_epi64(s2, _mm512_popcnt_epi64(ld(i + 16))); \
    s3 = _mm512_add_epi64(s3, _mm512_popcnt_epi64(ld(i + 24))); \
  } \
  for (; i + 8 <= n; i += 8) \
    s0 = _mm512_add_epi64(s0, _mm512_popcnt_epi64(ld(i))); \
  if (i < n) \
    s1 = _mm512_add_epi64(s1, \
                          _mm512_popcnt_epi64(ldm(i, (1u << (n - i)) - 1))); \
  s0 = _mm512_add_epi64(_mm512_add_epi64(s0, s1), _mm512_add_epi64(s2, s3)); \
  return (sz) _mm512_reduce_add_epi64(s0); \
}
#define LD_A(i) _mm512_loadu_si512(a + (i))
#define LD_AB(i) \
  _mm512_xor_si512(_mm512_loadu_si512(a + (i)), _mm512_loadu_si512(b + (i)))
#define LDM_A(i, m) _mm512_maskz_loadu_epi64((__mmask8) (m), a + (i))
#define LDM_AB(i, m) \
  _mm512_xor_si512(LDM_A(i, m), \
                   _mm512_maskz_loadu_epi64((__mmask8) (m), b + (i)))
#define SC_A(i) a[i]
#define SC_AB(i) (a[i] ^ b[i])
VPOPC(popcount_512, (clp a, sz n), LD_A, LDM_A, SC_A)
VPOPC(hamdist_512, (clp a, clp b, sz n), LD_AB, LDM_AB, SC_AB)
#undef SC_AB
#undef SC_A
#undef LDM_AB
#undef LDM_A
#undef LD_AB
#undef LD_A
#undef VPOPC

void an_kern_avx512(an_kern * k) {
  if (arb_cpu_flags() & CPU_VPOPCNT) {
    k->popcount = popcount_512;  k->hamdist = hamdist_512;
  }
  k->mul_bc = mul_bc_512;
  k->sqr_bc = sqr_bc_512;
  k->lshift = lshift_512;  k->rshift = rshift_512;
  k->add_n = add_n_512;  k->sub_n = sub_n_512;
  k->mul2 = 112;  k->mul3 = 180;  k->mul4 = 500;  k->mulfft = 640;
  k->sqrfft = 800;
  k->mul_big = an_mul_fft512;  k->sqr_big = an_sqr_fft512;
  k->mul_wrap = an_mul_wrap_fft512;  k->wrap_size = an_wrap_size_fft512;
  k->sqr2 = 240;  k->sqr3 = 300;  k->sqr4 = 600;
  k->div_dc = 22;  k->div_mu = 2000;  k->div_muh = 1500;  k->divq_sb = 60;
  k->redc_n = 36;  k->redc_wrap = 48;
  k->aors_mid = 24;
  k->bdiv_dc = 60;
  k->powm_odd = an_powm_odd_ifma;
}

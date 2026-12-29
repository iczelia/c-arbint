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

#ifndef ARB_Z_H
#define ARB_Z_H

#include "n/n.h"
#if ARB_X64
#include <emmintrin.h>
#endif
#if !defined(HAVE_LGAMMA)
#include <math.h>
#endif

#define ZN(x) ((sz) ((x)->n < 0 ? -(x)->n : (x)->n))
#define ZNEG(x) ((x)->n < 0)
#define Z_MAXN ((sz) INT32_MAX)
#define Z_COPY 48
#define Z_LG_MIN 8
#define Z_LN_SQRT2PI 0.91893853320467274178

#if !defined(HAVE_LGAMMA)
static INLINE double z_lgamma(double x) {
  double s = 0, y;
  while (x < Z_LG_MIN) { s -= log(x);  x += 1; }
  y = 1 / (x * x);
  return s + (x - 0.5) * log(x) - x + Z_LN_SQRT2PI +
         (1.0 / 12 - y * (1.0 / 360 - y * (1.0 / 1260 - y / 1680))) / x;
}
#define lgamma z_lgamma
#endif

void z_realloc(az_ptr x, sz n);
lp z_fresh(az_ptr x, sz n);

/*  Keeps the contents.  */
static INLINE lp z_need(az_ptr x, sz n) {
  if (UNLIKELY(x->cap < (size_t) n)) z_realloc(x, n);
  return x->d;
}

/*  Does not keep the contents.  */
static INLINE lp z_room(az_ptr x, sz n) {
  if (UNLIKELY(x->cap < (size_t) n)) return z_fresh(x, n);
  return x->d;
}

#if ARB_X64 && LB == 64
#define ZC_LD(k) __m128i v##k = _mm_loadu_si128((const __m128i *) a + k)
#define ZC_ST(k) _mm_storeu_si128((__m128i *) r + k, v##k)
#define ZC16 do { \
  ZC_LD(0);  ZC_LD(1);  ZC_LD(2);  ZC_LD(3);  ZC_LD(4);  ZC_LD(5);  ZC_LD(6); \
  ZC_LD(7);  ZC_ST(0);  ZC_ST(1);  ZC_ST(2);  ZC_ST(3);  ZC_ST(4);  ZC_ST(5); \
  ZC_ST(6);  ZC_ST(7);  a += 128;  r += 128; } while (0)
static INLINE void z_copyb(void * rv, const void * av, sz n) {
  u8 * r = (u8 *) rv;
  const u8 * a = (const u8 *) av;
  sz k;
  if (n >= 16 && ((uintptr_t) r & 8)) {
    memcpy(r, a, 8);  r += 8;  a += 8;  n--;
  }
  for (k = n >> 4; k; k--) ZC16;
  if (n & 8) {
    ZC_LD(0);  ZC_LD(1);  ZC_LD(2);  ZC_LD(3);
    ZC_ST(0);  ZC_ST(1);  ZC_ST(2);  ZC_ST(3);
    a += 64;  r += 64;
  }
  if (n & 4) { ZC_LD(0);  ZC_LD(1);  ZC_ST(0);  ZC_ST(1);  a += 32;  r += 32; }
  if (n & 2) { ZC_LD(0);  ZC_ST(0);  a += 16;  r += 16; }
  if (n & 1) memcpy(r, a, 8);
}
#undef ZC16
#undef ZC_ST
#undef ZC_LD
static INLINE void z_copy(lp r, clp a, sz n) {
  if (n >= Z_COPY) an_copy(r, a, n);
  else z_copyb(r, a, n);
}

static INLINE void z_copy_few(lp r, clp a, sz n) {
  if (n < 4) {
    if (n >= 2) {
      __m128i u0 = _mm_loadu_si128((const __m128i *) a);
      __m128i w0 = _mm_loadu_si128((const __m128i *) (a + n - 2));
      _mm_storeu_si128((__m128i *) r, u0);
      _mm_storeu_si128((__m128i *) (r + n - 2), w0);
    } else if (n) r[0] = a[0];
  } else {
    __m128i u0 = _mm_loadu_si128((const __m128i *) a);
    __m128i u1 = _mm_loadu_si128((const __m128i *) (a + 2));
    __m128i w0 = _mm_loadu_si128((const __m128i *) (a + n - 4));
    __m128i w1 = _mm_loadu_si128((const __m128i *) (a + n - 2));
    _mm_storeu_si128((__m128i *) r, u0);
    _mm_storeu_si128((__m128i *) (r + 2), u1);
    _mm_storeu_si128((__m128i *) (r + n - 4), w0);
    _mm_storeu_si128((__m128i *) (r + n - 2), w1);
  }
}
#else
static INLINE void z_copyb(void * r, const void * a, sz n) {
  memcpy(r, a, (size_t) n * sizeof (limb));
}

static INLINE void z_copy(lp r, clp a, sz n) {
  sz i = 0;
  if (n > 32) { an_copy(r, a, n);  return; }
  for (; i + 4 <= n; i += 4) {
    limb w = a[i], x = a[i + 1], y = a[i + 2], z = a[i + 3];
    r[i] = w;  r[i + 1] = x;  r[i + 2] = y;  r[i + 3] = z;
  }
  if (i + 2 <= n) {
    limb w = a[i], x = a[i + 1];  r[i] = w;  r[i + 1] = x;  i += 2;
  }
  if (i < n) r[i] = a[i];
}

static INLINE void z_copy_few(lp r, clp a, sz n) {
  sz i;
  Fi(n, r[i] = a[i]);
}
#endif

static INLINE void z_fix(az_ptr x, sz n, int neg) {
  n = an_norm(x->d, n);
  x->n = neg ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static INLINE void z_setmag(az_ptr x, clp p, sz n, int neg) {
  lp d;
  n = an_norm(p, n);
  d = z_room(x, n);
  if (d != p) an_copy(d, p, n);
  x->n = neg ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static INLINE sz z_u64(limb * t, u64 v) {
#if LB == 64
  t[0] = v;
  return v != 0;
#else
  t[0] = (limb) v;  t[1] = (limb) (v >> 32);
  return t[1] ? 2 : t[0] != 0;
#endif
}

static INLINE u64 z_low64(clp p, sz n) {
#if LB == 64
  return n ? p[0] : 0;
#else
  return n == 0 ? 0 : n == 1 ? p[0] : p[0] | (u64) p[1] << 32;
#endif
}

static INLINE void z_view(az_struct * v, clp p, sz n, int neg) {
  v->d = (lp) p;  v->n = neg ? -(ptrdiff_t) n : (ptrdiff_t) n;  v->cap = 0;
}

#define Z_U64(name, val) \
  limb name##_l[2];  az_struct name[1]; \
  z_view(name, name##_l, z_u64(name##_l, (val)), 0)

void z_addmag(az_ptr r, clp b, sz bn, int neg);

const u32 * z_odd_primes(sz * n);
/*  The odd primes up to m; arb_free(p, cap * 4) when cap is not 0.  */
const u32 * z_primes(u64 m, sz * n, sz * cap);
/*  l = lcm(1, ..., n).  */
void z_lcm_upto(az_ptr l, u64 n);

#endif

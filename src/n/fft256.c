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
#include <stdlib.h>

#if LB == 64

typedef __m256d V;
typedef unsigned __int128 u128;

static const u64 NP[3] =
    { UINT64_C(0x3ffc000000001), UINT64_C(0x3fff300000001),
      UINT64_C(0x3ffed00000001) };
static const u64 NG[3] = { 11, 5, 7 };

static u64 mulmod(u64 a, u64 b, u64 p) { return (u64) ((u128) a * b % p); }

static u64 powmod(u64 b, u64 e, u64 p) {
  u64 r = 1;
  while (e) { if (e & 1) r = mulmod(r, b, p);  b = mulmod(b, b, p);  e >>= 1; }
  return r;
}

static double * allocd(sz n) {
  void * p = NULL;
  if (posix_memalign(&p, 64, n * sizeof (double))) arb_fatal("out of memory");
  return (double *) p;
}

typedef struct { double * w, * wq, * iw, * iwq;  sz n; } roots;

static roots * roots_make(int k, sz n) {
  u64 p = NP[k], w = powmod(NG[k], (p - 1) / n, p), wi = powmod(w, p - 2, p),
    x = 1, y = 1;
  roots * r = (roots *) malloc(sizeof (roots));
  sz j, m;
  if (!r) arb_fatal("out of memory");
  r->w = allocd(n);  r->wq = allocd(n);  r->iw = allocd(n);  r->iwq = allocd(n);
  r->n = n;
  r->w[0] = r->iw[0] = 0;
  for (j = 0; j < n / 2; j++) {
    r->w[n / 2 + j] = (double) x;  r->iw[n / 2 + j] = (double) y;
    x = mulmod(x, w, p);  y = mulmod(y, wi, p);
  }
  for (m = n / 2; m >= 2; m /= 2)
    for (j = 0; j < m / 2; j++) {
      r->w[m / 2 + j] = r->w[m + 2 * j];  r->iw[m / 2 + j] = r->iw[m + 2 * j];
    }
  for (j = 0; j < n; j++) {
    r->wq[j] = r->w[j] / (double) p;  r->iwq[j] = r->iw[j] / (double) p;
  }
  return r;
}

typedef struct { V p, p2, pinv, c, c1, cs, cs1; } mod;

#define BCAST(x) _mm256_set1_pd((double) (x))
#define LD(p) _mm256_load_pd(p)
#define ST(p, v) _mm256_store_pd((p), (v))

static void mod_init(mod * m, u64 p) {
  m->p = BCAST(p);  m->p2 = BCAST(2 * p);  m->pinv = BCAST(1.0 / (double) p);
  m->c = BCAST(4503599627370496.0);  m->c1 = BCAST(4503599627370497.0);
  m->cs = BCAST(6755399441055744.0);  m->cs1 = BCAST(6755399441055745.0);
}

static INLINE V red2(V x, V p2) {
  V t = _mm256_sub_pd(x, p2);  return _mm256_blendv_pd(t, x, t);
}

static INLINE V redn(V x, V p2) {
  V t = _mm256_add_pd(x, p2);  return _mm256_blendv_pd(x, t, t);
}

static INLINE V mulw(V x, V w, V wq, const mod * m) {
  V h = _mm256_mul_pd(x, w), l = _mm256_fmsub_pd(x, w, h);
  V q = _mm256_sub_pd(_mm256_fmadd_pd(x, wq, m->c), m->c1);
  return _mm256_add_pd(_mm256_fnmadd_pd(q, m->p, h), l);
}

static INLINE V mulws(V x, V w, V wq, const mod * m) {
  V h = _mm256_mul_pd(x, w), l = _mm256_fmsub_pd(x, w, h);
  V q = _mm256_sub_pd(_mm256_fmadd_pd(x, wq, m->cs), m->cs1);
  return _mm256_add_pd(_mm256_fnmadd_pd(q, m->p, h), l);
}

static INLINE void bf_dif(V * a, V * b, V w, V wq, const mod * m) {
  V x = *a, y = *b;
  *a = red2(_mm256_add_pd(x, y), m->p2);
  *b = mulws(_mm256_sub_pd(x, y), w, wq, m);
}

static INLINE void bf_dif1(V * a, V * b, const mod * m) {
  V x = *a, y = *b;
  *a = red2(_mm256_add_pd(x, y), m->p2);
  *b = red2(_mm256_add_pd(_mm256_sub_pd(x, y), m->p2), m->p2);
}

static INLINE void bf_dit(V * a, V * b, V w, V wq, const mod * m) {
  V x = *a, t = mulws(*b, w, wq, m);
  *a = red2(_mm256_add_pd(x, t), m->p2);
  *b = redn(_mm256_sub_pd(x, t), m->p2);
}

static INLINE void bf_dit1(V * a, V * b, const mod * m) {
  V x = *a, y = *b;
  *a = red2(_mm256_add_pd(x, y), m->p2);
  *b = _mm256_sub_pd(x, y);
}

static INLINE void tr4(V * c) {
  V t0 = _mm256_unpacklo_pd(c[0], c[1]), t1 = _mm256_unpackhi_pd(c[0], c[1]);
  V t2 = _mm256_unpacklo_pd(c[2], c[3]), t3 = _mm256_unpackhi_pd(c[2], c[3]);
  c[0] = _mm256_permute2f128_pd(t0, t2, 0x20);
  c[1] = _mm256_permute2f128_pd(t1, t3, 0x20);
  c[2] = _mm256_permute2f128_pd(t0, t2, 0x31);
  c[3] = _mm256_permute2f128_pd(t1, t3, 0x31);
}

static void dif_last2(double * x, sz n, const roots * R, const mod * m) {
  V w41 = BCAST(R->w[3]), w41q = BCAST(R->wq[3]);
  sz g;
  for (g = 0; g < n; g += 16) {
    V c[4];
    c[0] = LD(x + g);  c[1] = LD(x + g + 4);  c[2] = LD(x + g + 8);
    c[3] = LD(x + g + 12);
    tr4(c);
    bf_dif1(&c[0], &c[2], m);  bf_dif(&c[1], &c[3], w41, w41q, m);
    bf_dif1(&c[0], &c[1], m);  bf_dif1(&c[2], &c[3], m);
    ST(x + g, c[0]);  ST(x + g + 4, c[1]);  ST(x + g + 8, c[2]);
    ST(x + g + 12, c[3]);
  }
}

static void dit_first2(double * x, sz n, const roots * R, const mod * m) {
  V w41 = BCAST(R->iw[3]), w41q = BCAST(R->iwq[3]);
  sz g;
  for (g = 0; g < n; g += 16) {
    V c[4];
    c[0] = LD(x + g);  c[1] = LD(x + g + 4);  c[2] = LD(x + g + 8);
    c[3] = LD(x + g + 12);
    bf_dit1(&c[0], &c[1], m);  bf_dit1(&c[2], &c[3], m);
    bf_dit1(&c[0], &c[2], m);  bf_dit(&c[1], &c[3], w41, w41q, m);
    tr4(c);
    ST(x + g, c[0]);  ST(x + g + 4, c[1]);  ST(x + g + 8, c[2]);
    ST(x + g + 12, c[3]);
  }
}

static void dif_level(double * x, sz n, sz len, const roots * R,
                      const mod * m) {
  sz h = len / 2, s, j;
  const double * w = R->w + h, * wq = R->wq + h;
  for (s = 0; s < n; s += len)
    for (j = 0; j < h; j += 4) {
      V a = LD(x + s + j), b = LD(x + s + j + h);
      bf_dif(&a, &b, LD(w + j), LD(wq + j), m);
      ST(x + s + j, a);  ST(x + s + j + h, b);
    }
}

static void dit_level(double * x, sz n, sz len, const roots * R,
                      const mod * m) {
  sz h = len / 2, s, j;
  const double * w = R->iw + h, * wq = R->iwq + h;
  for (s = 0; s < n; s += len)
    for (j = 0; j < h; j += 4) {
      V a = LD(x + s + j), b = LD(x + s + j + h);
      bf_dit(&a, &b, LD(w + j), LD(wq + j), m);
      ST(x + s + j, a);  ST(x + s + j + h, b);
    }
}

static void dif_level4(double * x, sz n, sz len, const roots * R,
                       const mod * m) {
  sz q = len / 4, s, j;
  const double * w1 = R->w + 2 * q, * w1q = R->wq + 2 * q, * w2 = R->w + q,
               * w2q = R->wq + q;
  for (s = 0; s < n; s += len)
    for (j = 0; j < q; j += 4) {
      double * y = x + s + j;
      V a = LD(y), b = LD(y + q), c = LD(y + 2 * q), d = LD(y + 3 * q);
      V t = LD(w2 + j), tq = LD(w2q + j);
      bf_dif(&a, &c, LD(w1 + j), LD(w1q + j), m);
      bf_dif(&b, &d, LD(w1 + j + q), LD(w1q + j + q), m);
      bf_dif(&a, &b, t, tq, m);
      bf_dif(&c, &d, t, tq, m);
      ST(y, a);  ST(y + q, b);  ST(y + 2 * q, c);  ST(y + 3 * q, d);
    }
}

static void dit_level4(double * x, sz n, sz len, const roots * R,
                       const mod * m) {
  sz q = len / 4, s, j;
  const double * w1 = R->iw + 2 * q, * w1q = R->iwq + 2 * q, * w2 = R->iw + q,
               * w2q = R->iwq + q;
  for (s = 0; s < n; s += len)
    for (j = 0; j < q; j += 4) {
      double * y = x + s + j;
      V a = LD(y), b = LD(y + q), c = LD(y + 2 * q), d = LD(y + 3 * q);
      V t = LD(w2 + j), tq = LD(w2q + j);
      bf_dit(&a, &b, t, tq, m);
      bf_dit(&c, &d, t, tq, m);
      bf_dit(&a, &c, LD(w1 + j), LD(w1q + j), m);
      bf_dit(&b, &d, LD(w1 + j + q), LD(w1q + j + q), m);
      ST(y, a);  ST(y + q, b);  ST(y + 2 * q, c);  ST(y + 3 * q, d);
    }
}

#define CACHE_LEN ((sz) 1 << 13)

static void dif(double * x, sz n, const roots * R, const mod * m) {
  sz len;
  if (n > CACHE_LEN) {
    if (n / 2 == CACHE_LEN) {
      dif_level(x, n, n, R, m);
      dif(x, n / 2, R, m);
      dif(x + n / 2, n / 2, R, m);
      return;
    }
    dif_level4(x, n, n, R, m);
    for (len = 0; len < 4; len++) dif(x + len * (n / 4), n / 4, R, m);
    return;
  }
  for (len = n; len >= 16; len /= 4) dif_level4(x, n, len, R, m);
  if (len == 8) dif_level(x, n, 8, R, m);
  dif_last2(x, n, R, m);
}

static void dit(double * x, sz n, const roots * R, const mod * m) {
  sz len, lens[40];
  int c = 0;
  if (n > CACHE_LEN) {
    if (n / 2 == CACHE_LEN) {
      dit(x, n / 2, R, m);
      dit(x + n / 2, n / 2, R, m);
      dit_level(x, n, n, R, m);
      return;
    }
    for (len = 0; len < 4; len++) dit(x + len * (n / 4), n / 4, R, m);
    dit_level4(x, n, n, R, m);
    return;
  }
  dit_first2(x, n, R, m);
  for (len = n; len >= 16; len /= 4) lens[c++] = len;
  if (len == 8) dit_level(x, n, 8, R, m);
  while (c) dit_level4(x, n, lens[--c], R, m);
}

typedef struct { double * t, * tq, o, oq;  sz m; } roots3;

static void r3_fwd(double * x, sz m, const roots3 * R, const mod * mo) {
  V o = BCAST(R->o), oq = BCAST(R->oq), p2 = mo->p2;
  sz j;
  for (j = 0; j < m; j += 4) {
    V a = LD(x + j), b = LD(x + m + j), c = LD(x + 2 * m + j), e, t1, t2;
    e = mulw(_mm256_add_pd(_mm256_sub_pd(b, c), p2), o, oq, mo);
    t1 = red2(_mm256_add_pd(_mm256_sub_pd(a, c), p2), p2);
    t2 = red2(_mm256_add_pd(_mm256_sub_pd(a, b), p2), p2);
    ST(x + j, red2(_mm256_add_pd(a, red2(_mm256_add_pd(b, c), p2)), p2));
    ST(x + m + j, mulw(_mm256_add_pd(t1, e), LD(R->t + j), LD(R->tq + j), mo));
    ST(x + 2 * m + j,
       mulw(_mm256_add_pd(_mm256_sub_pd(t2, e), p2), LD(R->t + m + j),
            LD(R->tq + m + j), mo));
  }
}

static void r3_inv(double * x, sz m, const roots3 * R, const mod * mo) {
  V o = BCAST(R->o), oq = BCAST(R->oq), p2 = mo->p2;
  sz j;
  for (j = 0; j < m; j += 4) {
    V z0 = LD(x + j), z1, z2, e, t1, t2;
    z1 = mulws(LD(x + m + j), LD(R->t + 2 * m + j), LD(R->tq + 2 * m + j), mo);
    z2 = mulws(LD(x + 2 * m + j), LD(R->t + 3 * m + j), LD(R->tq + 3 * m + j),
               mo);
    e = mulws(_mm256_sub_pd(z1, z2), o, oq, mo);
    t1 = redn(_mm256_sub_pd(z0, z1), p2);
    t2 = redn(_mm256_sub_pd(z0, z2), p2);
    ST(x + j, red2(_mm256_add_pd(z0, red2(_mm256_add_pd(z1, z2), p2)), p2));
    ST(x + m + j, redn(_mm256_sub_pd(t1, e), p2));
    ST(x + 2 * m + j, red2(_mm256_add_pd(t2, e), p2));
  }
}

static void fwd(double * x, sz n, sz m3, const roots * R, const roots3 * R3,
                const mod * m) {
  if (!m3) { dif(x, n, R, m);  return; }
  r3_fwd(x, m3, R3, m);
  dif(x, m3, R, m);  dif(x + m3, m3, R, m);  dif(x + 2 * m3, m3, R, m);
}

static void inv(double * x, sz n, sz m3, const roots * R, const roots3 * R3,
                const mod * m) {
  if (!m3) { dit(x, n, R, m);  return; }
  dit(x, m3, R, m);  dit(x + m3, m3, R, m);  dit(x + 2 * m3, m3, R, m);
  r3_inv(x, m3, R3, m);
}

#endif

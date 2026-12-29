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

#define M52 UINT64_C(0xFFFFFFFFFFFFF)
typedef __m256d V;
typedef unsigned __int128 u128;

static const u64 NP[3] =
    { UINT64_C(0x3ffc000000001), UINT64_C(0x3fff300000001),
      UINT64_C(0x3ffed00000001) };
static const u64 NG[3] = { 11, 5, 7 };
static const u64 NO[3] =
    { UINT64_C(0x273b0e6db656f), UINT64_C(0x17f97d81f13b6),
      UINT64_C(0x17be28104f3d9) };
#define C01 UINT64_C(0x16964d2d2e6e7)
#define C012 UINT64_C(0x1fff670d4f2b9)

static u64 mulmod(u64 a, u64 b, u64 p) { return (u64) ((u128) a * b % p); }

static u64 ninv(sz n, u64 p) {
  u64 r = p - ((p - 1) >> __builtin_ctzll((u64) n));
  return n & (n - 1) ? mulmod(r, p - (p - 1) / 3, p) : r;
}

static u64 powmod(u64 b, u64 e, u64 p) {
  u64 r = 1;
  while (e) { if (e & 1) r = mulmod(r, b, p);  b = mulmod(b, b, p);  e >>= 1; }
  return r;
}

static double * allocd(sz n) {
  u8 * p = (u8 *) malloc(n * sizeof (double) + 63);
  if (!p) arb_fatal("out of memory");
  return (double *) (p + (-(uintptr_t) p & 63));
}

typedef struct { double * w, * wq, * iw, * iwq;  sz n; } roots;
typedef struct {
  double * l, * lq, * l2, * l2q, * h, * hq, * hi, * hiq, * h2, * h2q;  sz nl;
} tw2;

#define TW_FULL ((sz) 1 << 17)
#define TW_LO ((sz) 256)
#define R3_FULL ((sz) 1 << 14)
#define LG_MAX 48
#define DIG_MAX ((sz) 1 << 18)

static roots * RT[3];
static int rt_lock;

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

static const roots * roots_get(int k, sz n) {
  roots * r = __atomic_load_n(&RT[k], __ATOMIC_ACQUIRE);
  n = MIN(n, TW_FULL);
  if (r && r->n >= n) return r;
  while (__atomic_exchange_n(&rt_lock, 1, __ATOMIC_ACQUIRE)) ;
  r = RT[k];
  if (!r || r->n < n) {
    r = roots_make(k, MAX(n, (sz) 1 << 12));
    __atomic_store_n(&RT[k], r, __ATOMIC_RELEASE);
  }
  __atomic_store_n(&rt_lock, 0, __ATOMIC_RELEASE);
  return r;
}

typedef struct { V p, p2, pinv, c, c1, cs, cs1; } mod;

static tw2 * tw_make(u64 p, u64 w, sz c, sz nl, u64 s) {
  sz nh = c / nl, i;
  u64 x = 1, wb = powmod(w, (u64) nl, p);
  tw2 * t = (tw2 *) malloc(sizeof (tw2));
  double * d;
  if (!t) arb_fatal("out of memory");
  d = allocd(4 * nl + 6 * nh);
  t->l = d;  t->lq = d + nl;  t->l2 = d + 2 * nl;  t->l2q = d + 3 * nl;
  t->h = d + 4 * nl;  t->hq = t->h + nh;  t->hi = t->hq + nh;
  t->hiq = t->hi + nh;  t->h2 = t->hiq + nh;  t->h2q = t->h2 + nh;
  t->nl = nl;
  Fi(nl,
    t->l[i] = (double) x;  t->l2[i] = (double) mulmod(x, x, p);
    t->lq[i] = t->l[i] / (double) p;  t->l2q[i] = t->l2[i] / (double) p;
    x = mulmod(x, w, p));
  x = 1;
  Fi(nh,
    t->h[i] = (double) x;  t->hi[i] = (double) mulmod(x, s, p);
    t->h2[i] = (double) mulmod(x, x, p);
    t->hq[i] = t->h[i] / (double) p;  t->hiq[i] = t->hi[i] / (double) p;
    t->h2q[i] = t->h2[i] / (double) p;
    x = mulmod(x, wb, p));
  return t;
}

static tw2 * TWB[3][2][LG_MAX], * TW3[3][2][LG_MAX];

static const tw2 * tw_get(int k, int inv, sz len, int r3) {
  int lg = __builtin_ctzll((u64) len);
  tw2 ** s = r3 ? &TW3[k][inv][lg] : &TWB[k][inv][lg], * r;
  if ((r = __atomic_load_n(s, __ATOMIC_ACQUIRE))) return r;
  while (__atomic_exchange_n(&rt_lock, 1, __ATOMIC_ACQUIRE)) ;
  if (!(r = *s)) {
    u64 p = NP[k], n = r3 ? 3 * (u64) len : (u64) len,
        w = powmod(NG[k], (p - 1) / n, p);
    if (inv) w = powmod(w, p - 2, p);
    r = r3 ? tw_make(p, w, len, len <= R3_FULL ? len : TW_LO, 1)
           : tw_make(p, w, len / 4, TW_LO, powmod(w, n / 4, p));
    __atomic_store_n(s, r, __ATOMIC_RELEASE);
  }
  __atomic_store_n(&rt_lock, 0, __ATOMIC_RELEASE);
  return r;
}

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

static INLINE V mulp(V x, V y, const mod * m) {
  V h = _mm256_mul_pd(x, y), l = _mm256_fmsub_pd(x, y, h);
  V q = _mm256_sub_pd(_mm256_fmadd_pd(h, m->pinv, m->c), m->c);
  V r = _mm256_add_pd(_mm256_fnmadd_pd(q, m->p, h), l);
  return _mm256_blendv_pd(r, _mm256_add_pd(r, m->p2), r);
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

static INLINE void bf_dif2(V * a, V * b, V l, V lq, V h, V hq,
                           const mod * m) {
  V x = *a, y = *b;
  *a = red2(_mm256_add_pd(x, y), m->p2);
  *b = mulws(mulws(_mm256_sub_pd(x, y), l, lq, m), h, hq, m);
}

static INLINE void bf_dit2(V * a, V * b, V l, V lq, V h, V hq,
                           const mod * m) {
  V x = *a, t = mulws(mulws(*b, l, lq, m), h, hq, m);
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

#define BIG_LD(T, a)                                                      \
  V h = BCAST(T->h[a]), hq = BCAST(T->hq[a]), hi = BCAST(T->hi[a]),       \
    hiq = BCAST(T->hiq[a]), h2 = BCAST(T->h2[a]), h2q = BCAST(T->h2q[a])
#define BIG_LO(T, b)                                                      \
  V l = LD(T->l + b), lq = LD(T->lq + b), l2 = LD(T->l2 + b),             \
    l2q = LD(T->l2q + b)

static void dif_big(double * x, sz n, const tw2 * T, const mod * m) {
  sz q = n / 4, a, b;
  for (a = 0; a < q / T->nl; a++) {
    BIG_LD(T, a);
    for (b = 0; b < T->nl; b += 4) {
      double * y = x + a * T->nl + b;
      V u = LD(y), v = LD(y + q), c = LD(y + 2 * q), d = LD(y + 3 * q);
      BIG_LO(T, b);
      bf_dif2(&u, &c, l, lq, h, hq, m);
      bf_dif2(&v, &d, l, lq, hi, hiq, m);
      bf_dif2(&u, &v, l2, l2q, h2, h2q, m);
      bf_dif2(&c, &d, l2, l2q, h2, h2q, m);
      ST(y, u);  ST(y + q, v);  ST(y + 2 * q, c);  ST(y + 3 * q, d);
    }
  }
}

static void dit_big(double * x, sz n, const tw2 * T, const mod * m) {
  sz q = n / 4, a, b;
  for (a = 0; a < q / T->nl; a++) {
    BIG_LD(T, a);
    for (b = 0; b < T->nl; b += 4) {
      double * y = x + a * T->nl + b;
      V u = LD(y), v = LD(y + q), c = LD(y + 2 * q), d = LD(y + 3 * q);
      BIG_LO(T, b);
      bf_dit2(&u, &v, l2, l2q, h2, h2q, m);
      bf_dit2(&c, &d, l2, l2q, h2, h2q, m);
      bf_dit2(&u, &c, l, lq, h, hq, m);
      bf_dit2(&v, &d, l, lq, hi, hiq, m);
      ST(y, u);  ST(y + q, v);  ST(y + 2 * q, c);  ST(y + 3 * q, d);
    }
  }
}

#define CACHE_LEN ((sz) 1 << 13)

static void dif(double * x, sz n, const roots * R, const mod * m, int k) {
  sz len;
  if (n > CACHE_LEN) {
    if (n / 2 == CACHE_LEN) {
      dif_level(x, n, n, R, m);
      dif(x, n / 2, R, m, k);
      dif(x + n / 2, n / 2, R, m, k);
      return;
    }
    if (n > TW_FULL) dif_big(x, n, tw_get(k, 0, n, 0), m);
    else dif_level4(x, n, n, R, m);
    for (len = 0; len < 4; len++) dif(x + len * (n / 4), n / 4, R, m, k);
    return;
  }
  for (len = n; len >= 16; len /= 4) dif_level4(x, n, len, R, m);
  if (len == 8) dif_level(x, n, 8, R, m);
  dif_last2(x, n, R, m);
}

static void dit(double * x, sz n, const roots * R, const mod * m, int k) {
  sz len, lens[40];
  int c = 0;
  if (n > CACHE_LEN) {
    if (n / 2 == CACHE_LEN) {
      dit(x, n / 2, R, m, k);
      dit(x + n / 2, n / 2, R, m, k);
      dit_level(x, n, n, R, m);
      return;
    }
    for (len = 0; len < 4; len++) dit(x + len * (n / 4), n / 4, R, m, k);
    if (n > TW_FULL) dit_big(x, n, tw_get(k, 1, n, 0), m);
    else dit_level4(x, n, n, R, m);
    return;
  }
  dit_first2(x, n, R, m);
  for (len = n; len >= 16; len /= 4) lens[c++] = len;
  if (len == 8) dit_level(x, n, 8, R, m);
  while (c) dit_level4(x, n, lens[--c], R, m);
}

static INLINE void r3_fwd_blk(double * x, sz m, const tw2 * T, sz a, V o,
                              V oq, int two, const mod * mo) {
  V p2 = mo->p2, h = BCAST(T->h[a]), hq = BCAST(T->hq[a]),
    h2 = BCAST(T->h2[a]), h2q = BCAST(T->h2q[a]);
  sz b;
  for (b = 0; b < T->nl; b += 4) {
    double * y = x + a * T->nl + b;
    V u = LD(y), v = LD(y + m), c = LD(y + 2 * m), e, t1, t2, r1, r2;
    e = mulw(_mm256_add_pd(_mm256_sub_pd(v, c), p2), o, oq, mo);
    t1 = red2(_mm256_add_pd(_mm256_sub_pd(u, c), p2), p2);
    t2 = red2(_mm256_add_pd(_mm256_sub_pd(u, v), p2), p2);
    ST(y, red2(_mm256_add_pd(u, red2(_mm256_add_pd(v, c), p2)), p2));
    r1 = mulw(_mm256_add_pd(t1, e), LD(T->l + b), LD(T->lq + b), mo);
    r2 = mulw(_mm256_add_pd(_mm256_sub_pd(t2, e), p2), LD(T->l2 + b),
              LD(T->l2q + b), mo);
    if (two) { r1 = mulw(r1, h, hq, mo);  r2 = mulw(r2, h2, h2q, mo); }
    ST(y + m, r1);  ST(y + 2 * m, r2);
  }
}

static INLINE void r3_inv_blk(double * x, sz m, const tw2 * T, sz a, V o,
                              V oq, int two, const mod * mo) {
  V p2 = mo->p2, h = BCAST(T->h[a]), hq = BCAST(T->hq[a]),
    h2 = BCAST(T->h2[a]), h2q = BCAST(T->h2q[a]);
  sz b;
  for (b = 0; b < T->nl; b += 4) {
    double * y = x + a * T->nl + b;
    V z0 = LD(y), z1, z2, e, t1, t2;
    z1 = mulws(LD(y + m), LD(T->l + b), LD(T->lq + b), mo);
    z2 = mulws(LD(y + 2 * m), LD(T->l2 + b), LD(T->l2q + b), mo);
    if (two) { z1 = mulws(z1, h, hq, mo);  z2 = mulws(z2, h2, h2q, mo); }
    e = mulws(_mm256_sub_pd(z1, z2), o, oq, mo);
    t1 = redn(_mm256_sub_pd(z0, z1), p2);
    t2 = redn(_mm256_sub_pd(z0, z2), p2);
    ST(y, red2(_mm256_add_pd(z0, red2(_mm256_add_pd(z1, z2), p2)), p2));
    ST(y + m, redn(_mm256_sub_pd(t1, e), p2));
    ST(y + 2 * m, red2(_mm256_add_pd(t2, e), p2));
  }
}

static void r3(double * x, sz m, int k, int inv, const mod * mo) {
  const tw2 * T = tw_get(k, inv, m, 1);
  V o = BCAST(NO[k]), oq = BCAST((double) NO[k] / (double) NP[k]);
  sz a;
  if (inv) {
    r3_inv_blk(x, m, T, 0, o, oq, 0, mo);
    for (a = 1; a < m / T->nl; a++) r3_inv_blk(x, m, T, a, o, oq, 1, mo);
  } else {
    r3_fwd_blk(x, m, T, 0, o, oq, 0, mo);
    for (a = 1; a < m / T->nl; a++) r3_fwd_blk(x, m, T, a, o, oq, 1, mo);
  }
}

static void fwd(double * x, sz n, sz m3, const roots * R, const mod * m,
                int k) {
  if (!m3) { dif(x, n, R, m, k);  return; }
  r3(x, m3, k, 0, m);
  dif(x, m3, R, m, k);  dif(x + m3, m3, R, m, k);  dif(x + 2 * m3, m3, R, m, k);
}

static void inv(double * x, sz n, sz m3, const roots * R, const mod * m,
                int k) {
  if (!m3) { dit(x, n, R, m, k);  return; }
  dit(x, m3, R, m, k);  dit(x + m3, m3, R, m, k);  dit(x + 2 * m3, m3, R, m, k);
  r3(x, m3, k, 1, m);
}

static void load_mod(double * f, const double * d, sz n, const mod * m) {
  sz i;
  for (i = 0; i < n; i += 4) ST(f + i, red2(red2(LD(d + i), m->p2), m->p2));
}

static void pointwise(double * f, const double * g, sz n, const mod * m) {
  sz i;
  for (i = 0; i < n; i += 4) ST(f + i, mulp(LD(f + i), LD(g + i), m));
}

static void scale(double * f, sz n, u64 s, u64 p, const mod * m) {
  V w = BCAST(s), wq = BCAST((double) s / (double) p);
  sz i;
  for (i = 0; i < n; i += 4) {
    V x = mulws(LD(f + i), w, wq, m), t = _mm256_sub_pd(x, m->p);
    ST(f + i, _mm256_blendv_pd(t, x, t));
  }
}

static INLINE __m256i to_int(V x, V c) {
  return _mm256_sub_epi64(_mm256_castpd_si256(_mm256_add_pd(x, c)),
                          _mm256_castpd_si256(c));
}

#define MUL32 _mm256_mul_epu32
#define ADD64 _mm256_add_epi64
#define SET64(x) _mm256_set1_epi64x((long long) (x))

static void scale_garner(double * f0, double * f1, double * f2, sz n, u64 s) {
  u64 p0 = NP[0], p1 = NP[1], p2 = NP[2];
  u64 c01 = C01, p0m2 = p0 % p2, c012 = C012;
  u128 P01 = (u128) p0 * p1;
  V w = BCAST(s), wq = BCAST((double) s / (double) p2);
  V vc01 = BCAST(c01), vc01q = BCAST((double) c01 / (double) p1);
  V vp0 = BCAST(p0m2), vp0q = BCAST((double) p0m2 / (double) p2);
  V vc012 = BCAST(c012), vc012q = BCAST((double) c012 / (double) p2);
  V P1 = BCAST(p1), P2 = BCAST(p2), P23 = BCAST(3 * p2);
  __m256i m26 = SET64((1u << 26) - 1), A0 = SET64(p0 & ((1u << 26) - 1)),
        A1 = SET64(p0 >> 26);
  __m256i B0 = SET64((u64) P01 & ((1u << 26) - 1)),
        B1 = SET64((u64) (P01 >> 26) & ((1u << 26) - 1));
  __m256i B2 = SET64((u64) (P01 >> 52) & ((1u << 26) - 1)),
        B3 = SET64((u64) (P01 >> 78));
  mod m1, m2;
  sz i;
  mod_init(&m1, p1);  mod_init(&m2, p2);
  for (i = 0; i < n; i += 4) {
    V r0 = LD(f0 + i), r1 = LD(f1 + i), r2, v1, v2, y, t;
    __m256i R0, v1l, v1h, v2l, v2h, T0, T26, T52, T78, T104;
    r2 = mulws(LD(f2 + i), w, wq, &m2);
    t = _mm256_sub_pd(r2, P2);  r2 = _mm256_blendv_pd(t, r2, t);
    v1 = mulw(_mm256_add_pd(_mm256_sub_pd(r1, r0), P1), vc01, vc01q, &m1);
    t = _mm256_sub_pd(v1, P1);  v1 = _mm256_blendv_pd(t, v1, t);
    y = mulw(v1, vp0, vp0q, &m2);
    v2 = mulw(_mm256_add_pd(_mm256_sub_pd(_mm256_sub_pd(r2, y), r0), P23),
              vc012, vc012q, &m2);
    t = _mm256_sub_pd(v2, P2);  v2 = _mm256_blendv_pd(t, v2, t);
    R0 = to_int(r0, m2.c);
    v1l = to_int(v1, m2.c);  v1h = _mm256_srli_epi64(v1l, 26);
    v1l = _mm256_and_si256(v1l, m26);
    v2l = to_int(v2, m2.c);  v2h = _mm256_srli_epi64(v2l, 26);
    v2l = _mm256_and_si256(v2l, m26);
    T0 = ADD64(R0, ADD64(MUL32(v1l, A0), MUL32(v2l, B0)));
    T26 = ADD64(ADD64(MUL32(v1l, A1), MUL32(v1h, A0)),
                ADD64(MUL32(v2l, B1), MUL32(v2h, B0)));
    T52 = ADD64(MUL32(v1h, A1), ADD64(MUL32(v2l, B2), MUL32(v2h, B1)));
    T78 = ADD64(MUL32(v2l, B3), MUL32(v2h, B2));
    T104 = MUL32(v2h, B3);
    _mm256_store_si256((__m256i *) (void *) (f0 + i),
                       ADD64(T0, _mm256_slli_epi64(
                                     _mm256_and_si256(T26, m26), 26)));
    _mm256_store_si256((__m256i *) (void *) (f1 + i),
                       ADD64(ADD64(_mm256_srli_epi64(T26, 26), T52),
                             _mm256_slli_epi64(
                                 _mm256_and_si256(T78, m26), 26)));
    _mm256_store_si256((__m256i *) (void *) (f2 + i),
                       ADD64(_mm256_srli_epi64(T78, 26), T104));
  }
}

static sz digits(sz n) { return (n * 64 + 51) / 52; }

static void to52d(double * d, clp a, sz an, sz n, u64 p) {
  sz nd = digits(an), j = 0, nb = 8 * an;
  const unsigned char * b = (const unsigned char *) a;
  V p2 = BCAST(2 * p);
  if (nb >= 29) {
    __m256i sh =
        _mm256_setr_epi8(0, 1, 2, 3, 4, 5, 6, 7, 6, 7, 8, 9, 10, 11, 12, 13,
                                  0, 1, 2, 3, 4, 5, 6, 7, 6, 7, 8, 9, 10, 11,
                                  12, 13);
    __m256i cnt = _mm256_setr_epi64x(0, 4, 0, 4),
        mk = _mm256_set1_epi64x((long long) M52);
    __m256i ex = _mm256_set1_epi64x(0x4330000000000000ll);
    V c = BCAST(4503599627370496.0);
    for (; j + 4 <= nd && 26 * (j / 4) + 29 <= nb; j += 4) {
      const unsigned char * q = b + 26 * (j / 4);
      __m256i x =
          _mm256_loadu2_m128i((const __m128i *) (const void *) (q + 13),
                              (const __m128i *) (const void *) q);
      x = _mm256_and_si256(_mm256_srlv_epi64(_mm256_shuffle_epi8(x, sh), cnt),
                           mk);
      ST(d + j, red2(red2(_mm256_sub_pd(
                    _mm256_castsi256_pd(_mm256_or_si256(x, ex)), c), p2), p2));
    }
  }
  for (; j < nd; j++) {
    sz bit = 52 * j, k = bit / 64;
    unsigned s = (unsigned) (bit % 64);
    u64 v = a[k] >> s;
    if (s > 12 && k + 1 < an) v |= a[k + 1] << (64 - s);
    v &= M52;
    if (v >= 2 * p) v -= 2 * p;
    if (v >= 2 * p) v -= 2 * p;
    d[j] = (double) (int64_t) v;
  }
  for (; j < n; j++) d[j] = 0;
}

static void from52(lp r, const u64 * D, sz n) {
  sz k = 0;
  for (; k + 13 <= n; k += 13) {
    const u64 * d = D + k / 13 * 16;
    lp o = r + k;
    o[0] = d[0] | d[1] << 52;  o[1] = d[1] >> 12 | d[2] << 40;
    o[2] = d[2] >> 24 | d[3] << 28;  o[3] = d[3] >> 36 | d[4] << 16;
    o[4] = d[4] >> 48 | d[5] << 4 | d[6] << 56;  o[5] = d[6] >> 8 | d[7] << 44;
    o[6] = d[7] >> 20 | d[8] << 32;  o[7] = d[8] >> 32 | d[9] << 20;
    o[8] = d[9] >> 44 | d[10] << 8 | d[11] << 60;
    o[9] = d[11] >> 4 | d[12] << 48;
    o[10] = d[12] >> 16 | d[13] << 36;  o[11] = d[13] >> 28 | d[14] << 24;
    o[12] = d[14] >> 40 | d[15] << 12;
  }
  for (; k < n; k++) {
    sz bit = 64 * k, j = bit / 52;
    unsigned o = (unsigned) (bit % 52);
    u128 w = (u128) D[j] | (u128) D[j + 1] << 52 | (u128) D[j + 2] << 104;
    r[k] = (u64) (w >> o);
  }
}

static void crt(u64 * D, sz nd, u64 * const * f, sz n) {
  const u64 * f0 = f[0], * f1 = f[1], * f2 = f[2];
  u64 e1 = 0, e2 = 0, g2 = 0, cy = 0;
  sz i, e = MIN(n, nd);
  for (i = 0; i < e; i++) {
    u64 x = f0[i] + e1 + g2 + cy;
    D[i] = x & M52;  cy = x >> 52;
    g2 = e2;  e1 = f1[i];  e2 = f2[i];
  }
  for (; i < nd; i++) {
    u64 x = e1 + g2 + cy;
    D[i] = x & M52;  cy = x >> 52;
    g2 = e2;  e1 = e2 = 0;
  }
}

static sz tlen(sz nd, sz * m3) {
  sz n = 64;
  if (n < nd) n = (sz) 1 << (64 - __builtin_clzll((u64) nd - 1));
  *m3 = 0;
  if (n >= 256 && n / 4 * 3 >= nd) { *m3 = n / 4;  n = 3 * *m3; }
  return n;
}

static void digs(double * d, const double * dd, clp a, sz an, sz n,
                 const mod * m, u64 p) {
  if (dd) load_mod(d, dd, n, m);
  else to52d(d, a, an, n, p);
}

static void convolve(u64 * const * f, double * g, clp a, sz an, clp b, sz bn,
                     sz n, sz m3) {
  double * da = NULL, * db = NULL;
  int k;
  TMP_DECL;
  TMP_MARK;
  if (n <= DIG_MAX) {
    to52d(da = (double *) (void *) TMP_LIMBS(n), a, an, n, 0);
    if (g) to52d(db = (double *) (void *) TMP_LIMBS(n), b, bn, n, 0);
  }
  for (k = 0; k < 3; k++) {
    const roots * R = roots_get(k, m3 ? m3 : n);
    double * F = (double *) (void *) f[k];
    mod m;
    u64 p = NP[k];
    mod_init(&m, p);
    digs(F, da, a, an, n, &m, p);
    fwd(F, n, m3, R, &m, k);
    if (!g) pointwise(F, F, n, &m);
    else {
      digs(g, db, b, bn, n, &m, p);
      fwd(g, n, m3, R, &m, k);
      pointwise(F, g, n, &m);
    }
    inv(F, n, m3, R, &m, k);
    if (k < 2) scale(F, n, ninv(n, p), p, &m);
    else scale_garner((double *) (void *) f[0], (double *) (void *) f[1], F, n,
                      ninv(n, p));
  }
  TMP_FREE;
}

static void transform_mul(lp r, clp a, sz an, clp b, sz bn, int sqr) {
  sz na = digits(an), nb = digits(bn), nd = na + nb, m3, n = tlen(nd, &m3),
   out = digits(an + bn) + 3;
  double * g;
  u64 * f[3];
  TMP_DECL;
  TMP_MARK;
  f[0] = (u64 *) TMP_LIMBS(MAX(n, out));  f[1] = (u64 *) TMP_LIMBS(n);
  f[2] = (u64 *) TMP_LIMBS(n);
  g = sqr ? NULL : (double *) (void *) TMP_LIMBS(n);
  convolve(f, g, a, an, b, bn, n, m3);
  crt(f[0], out, f, n);
  from52(r, f[0], an + bn);
  TMP_FREE;
}

#define FFT256_WRAP_MIN 640

sz an_wrap_size_fft256(sz m) {
  sz m3, n, c;
  if (m + 8 < FFT256_WRAP_MIN && (c = an_wrap_size_c(m)) < FFT256_WRAP_MIN)
    return c;
  n = tlen(digits(m), &m3);
  return n / 16 * 13;
}

void an_mul_wrap_fft256(lp r, sz m, clp a, sz an, clp b, sz bn) {
  sz n = m / 13 * 16, m3 = n & (n - 1) ? n / 3 : 0, i;
  int sqr = a == b && an == bn;
  double * g;
  u64 * f[3], * D;
  if (m < FFT256_WRAP_MIN) { an_mul_wrap_c(r, m, a, an, b, bn);  return; }
  TMP_DECL;
  TMP_MARK;
  f[0] = D = (u64 *) TMP_LIMBS(n + 3);  f[1] = (u64 *) TMP_LIMBS(n);
  f[2] = (u64 *) TMP_LIMBS(n);
  g = sqr ? NULL : (double *) (void *) TMP_LIMBS(n);
  convolve(f, g, a, an, b, bn, n, m3);
  crt(D, n + 3, f, n);
  { u64 c[3], cy;
    sz j;
    c[0] = D[n];  c[1] = D[n + 1];  c[2] = D[n + 2];
    D[n] = D[n + 1] = D[n + 2] = 0;
    for (j = 0, cy = 0; j < 3; j++) {
      u64 x = D[j] + c[j] + cy;  D[j] = x & M52;  cy = x >> 52;
    }
    while (cy) {
      for (i = 3; cy && i < n; i++) {
        u64 x = D[i] + cy;  D[i] = x & M52;  cy = x >> 52;
      }
      if (cy) {
        for (i = 0; cy && i < 3; i++) {
          u64 x = D[i] + cy;  D[i] = x & M52;  cy = x >> 52;
        }
      }
    }
  }
  from52(r, D, m);
  if (r[m - 1] == LMAX) {
    for (i = 0; i < m && r[i] == LMAX; i++) ;
    if (i == m) an_zero(r, m);
  }
  TMP_FREE;
}

static sz full_len(sz an, sz bn) {
  sz m3;  return tlen(digits(an) + digits(bn), &m3);
}

void an_mul_fft256(lp r, clp a, sz an, clp b, sz bn) {
  if (!an_mul_trunc(r, a, an, b, bn, full_len(an, bn)))
    transform_mul(r, a, an, b, bn, 0);
}

void an_sqr_fft256(lp r, clp a, sz n) {
  if (!an_mul_trunc(r, a, n, a, n, full_len(n, n)))
    transform_mul(r, a, n, a, n, 1);
}

void an_kern_fft256(an_kern * k) {
  if (!(arb_cpu_flags() & CPU_FMA)) return;
  k->mul_big = an_mul_fft256;  k->sqr_big = an_sqr_fft256;
  k->mul_wrap = an_mul_wrap_fft256;  k->wrap_size = an_wrap_size_fft256;
  k->msum = an_msum_fma;
  k->mulfft = 600;  k->sqrfft = 680;
  k->redc_wrap = 48;  k->div_mu = 2000;  k->div_muh = 1500;  k->mul8 = 450;
}

#else

void an_kern_fft256(an_kern * k) { (void) k; }

#endif

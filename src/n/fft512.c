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

#define TW_FULL ((sz) 1 << 17)
#define TW_LO ((sz) 256)
#define R3_FULL ((sz) 1 << 14)
#define LG_MAX 48
#define DIG_MAX ((sz) 1 << 18)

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

static u64 shoup(u64 w, u64 p) { return (u64) (((u128) w << 52) / p); }

typedef struct { u64 * w, * wp, * iw, * iwp;  sz n; } roots;
typedef struct {
  u64 * l, * ls, * l2, * l2s, * h, * hs, * hi, * his, * h2, * h2s;  sz nl;
} tw2;

static roots * RT[3];
static int rt_lock;

static u64 * alloc64(sz n) {
  u8 * p = (u8 *) malloc(n * sizeof (u64) + 63);
  if (!p) arb_fatal("out of memory");
  return (u64 *) (p + (-(uintptr_t) p & 63));
}

static roots * roots_make(int k, sz n) {
  u64 p = NP[k], w = powmod(NG[k], (p - 1) / n, p), wi = powmod(w, p - 2, p),
    x = 1, y = 1;
  roots * r = (roots *) malloc(sizeof (roots));
  sz j, m;
  if (!r) arb_fatal("out of memory");
  r->w = alloc64(n);  r->wp = alloc64(n);  r->iw = alloc64(n);
  r->iwp = alloc64(n);
  r->n = n;
  r->w[0] = r->iw[0] = 0;
  for (j = 0; j < n / 2; j++) {
    r->w[n / 2 + j] = x;  r->iw[n / 2 + j] = y;
    x = mulmod(x, w, p);  y = mulmod(y, wi, p);
  }
  for (m = n / 2; m >= 2; m /= 2)
    for (j = 0; j < m / 2; j++) {
      r->w[m / 2 + j] = r->w[m + 2 * j];  r->iw[m / 2 + j] = r->iw[m + 2 * j];
    }
  for (j = 1; j < n; j++) {
    r->wp[j] = shoup(r->w[j], p);  r->iwp[j] = shoup(r->iw[j], p);
  }
  r->wp[0] = r->iwp[0] = 0;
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

static tw2 * tw_make(u64 p, u64 w, sz c, sz nl, u64 s) {
  sz nh = c / nl, i;
  u64 x = 1, wb = powmod(w, (u64) nl, p), * d;
  tw2 * t = (tw2 *) malloc(sizeof (tw2));
  if (!t) arb_fatal("out of memory");
  d = alloc64(4 * nl + 6 * nh);
  t->l = d;  t->ls = d + nl;  t->l2 = d + 2 * nl;  t->l2s = d + 3 * nl;
  t->h = d + 4 * nl;  t->hs = t->h + nh;  t->hi = t->hs + nh;
  t->his = t->hi + nh;  t->h2 = t->his + nh;  t->h2s = t->h2 + nh;
  t->nl = nl;
  Fi(nl,
    t->l[i] = x;  t->l2[i] = mulmod(x, x, p);
    t->ls[i] = shoup(t->l[i], p);  t->l2s[i] = shoup(t->l2[i], p);
    x = mulmod(x, w, p));
  x = 1;
  Fi(nh,
    t->h[i] = x;  t->hi[i] = mulmod(x, s, p);  t->h2[i] = mulmod(x, x, p);
    t->hs[i] = shoup(t->h[i], p);  t->his[i] = shoup(t->hi[i], p);
    t->h2s[i] = shoup(t->h2[i], p);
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

typedef struct { V p, p2, z, np; } mod;

static INLINE V red2(V x, V p2) {
  return _mm512_min_epu64(x, _mm512_sub_epi64(x, p2));
}

static INLINE V mulw(V x, V w, V wp, const mod * m) {
  V q = _mm512_madd52hi_epu64(m->z, x, wp);
  V r = _mm512_madd52lo_epu64(m->z, x, w);
  return _mm512_and_si512(_mm512_madd52lo_epu64(r, q, m->np),
                          _mm512_set1_epi64((long long) M52));
}

static INLINE void bf_dif(V * a, V * b, V w, V wp, const mod * m) {
  V x = *a, y = *b;
  *a = red2(_mm512_add_epi64(x, y), m->p2);
  *b = mulw(_mm512_add_epi64(_mm512_sub_epi64(x, y), m->p2), w, wp, m);
}

static INLINE void bf_dif1(V * a, V * b, const mod * m) {
  V x = *a, y = *b;
  *a = red2(_mm512_add_epi64(x, y), m->p2);
  *b = red2(_mm512_add_epi64(_mm512_sub_epi64(x, y), m->p2), m->p2);
}

static INLINE void bf_dit(V * a, V * b, V w, V wp, const mod * m) {
  V x = *a, t = mulw(*b, w, wp, m);
  *a = red2(_mm512_add_epi64(x, t), m->p2);
  *b = red2(_mm512_add_epi64(_mm512_sub_epi64(x, t), m->p2), m->p2);
}

static INLINE void bf_dif2(V * a, V * b, V l, V ls, V h, V hs,
                           const mod * m) {
  V x = *a, y = *b;
  *a = red2(_mm512_add_epi64(x, y), m->p2);
  *b = mulw(mulw(_mm512_add_epi64(_mm512_sub_epi64(x, y), m->p2), l, ls, m),
            h, hs, m);
}

static INLINE void bf_dit2(V * a, V * b, V l, V ls, V h, V hs,
                           const mod * m) {
  V x = *a, t = mulw(mulw(*b, l, ls, m), h, hs, m);
  *a = red2(_mm512_add_epi64(x, t), m->p2);
  *b = red2(_mm512_add_epi64(_mm512_sub_epi64(x, t), m->p2), m->p2);
}

static INLINE void bf_dit1(V * a, V * b, const mod * m) {
  V x = *a, t = *b;
  *a = red2(_mm512_add_epi64(x, t), m->p2);
  *b = red2(_mm512_add_epi64(_mm512_sub_epi64(x, t), m->p2), m->p2);
}

static INLINE void tr8(V * r) {
  V t0 = _mm512_unpacklo_epi64(r[0], r[1]),
  t1 = _mm512_unpackhi_epi64(r[0], r[1]);
  V t2 = _mm512_unpacklo_epi64(r[2], r[3]),
  t3 = _mm512_unpackhi_epi64(r[2], r[3]);
  V t4 = _mm512_unpacklo_epi64(r[4], r[5]),
  t5 = _mm512_unpackhi_epi64(r[4], r[5]);
  V t6 = _mm512_unpacklo_epi64(r[6], r[7]),
  t7 = _mm512_unpackhi_epi64(r[6], r[7]);
  V u0 = _mm512_shuffle_i64x2(t0, t2, 0x88),
  u1 = _mm512_shuffle_i64x2(t0, t2, 0xDD);
  V u2 = _mm512_shuffle_i64x2(t4, t6, 0x88),
  u3 = _mm512_shuffle_i64x2(t4, t6, 0xDD);
  V v0 = _mm512_shuffle_i64x2(t1, t3, 0x88),
  v1 = _mm512_shuffle_i64x2(t1, t3, 0xDD);
  V v2 = _mm512_shuffle_i64x2(t5, t7, 0x88),
  v3 = _mm512_shuffle_i64x2(t5, t7, 0xDD);
  r[0] = _mm512_shuffle_i64x2(u0, u2, 0x88);
  r[4] = _mm512_shuffle_i64x2(u0, u2, 0xDD);
  r[2] = _mm512_shuffle_i64x2(u1, u3, 0x88);
  r[6] = _mm512_shuffle_i64x2(u1, u3, 0xDD);
  r[1] = _mm512_shuffle_i64x2(v0, v2, 0x88);
  r[5] = _mm512_shuffle_i64x2(v0, v2, 0xDD);
  r[3] = _mm512_shuffle_i64x2(v1, v3, 0x88);
  r[7] = _mm512_shuffle_i64x2(v1, v3, 0xDD);
}

#define BCAST(x) _mm512_set1_epi64((long long) (x))

static void dif_last3(u64 * x, sz n, const roots * R, const mod * m) {
  V w81 = BCAST(R->w[5]), w81p = BCAST(R->wp[5]), w82 = BCAST(R->w[6]),
  w82p = BCAST(R->wp[6]);
  V w83 = BCAST(R->w[7]), w83p = BCAST(R->wp[7]), w41 = BCAST(R->w[3]),
  w41p = BCAST(R->wp[3]);
  sz g;
  int i;
  for (g = 0; g < n; g += 64) {
    V c[8];
    for (i = 0; i < 8; i++) c[i] = _mm512_load_si512(x + g + 8 * i);
    tr8(c);
    bf_dif1(&c[0], &c[4], m);
    bf_dif(&c[1], &c[5], w81, w81p, m);
    bf_dif(&c[2], &c[6], w82, w82p, m);
    bf_dif(&c[3], &c[7], w83, w83p, m);
    bf_dif1(&c[0], &c[2], m);  bf_dif(&c[1], &c[3], w41, w41p, m);
    bf_dif1(&c[4], &c[6], m);  bf_dif(&c[5], &c[7], w41, w41p, m);
    bf_dif1(&c[0], &c[1], m);  bf_dif1(&c[2], &c[3], m);
    bf_dif1(&c[4], &c[5], m);  bf_dif1(&c[6], &c[7], m);
    for (i = 0; i < 8; i++) _mm512_store_si512(x + g + 8 * i, c[i]);
  }
}

static void dit_first3(u64 * x, sz n, const roots * R, const mod * m) {
  V w81 = BCAST(R->iw[5]), w81p = BCAST(R->iwp[5]), w82 = BCAST(R->iw[6]),
  w82p = BCAST(R->iwp[6]);
  V w83 = BCAST(R->iw[7]), w83p = BCAST(R->iwp[7]), w41 = BCAST(R->iw[3]),
  w41p = BCAST(R->iwp[3]);
  sz g;
  int i;
  for (g = 0; g < n; g += 64) {
    V c[8];
    for (i = 0; i < 8; i++) c[i] = _mm512_load_si512(x + g + 8 * i);
    bf_dit1(&c[0], &c[1], m);  bf_dit1(&c[2], &c[3], m);
    bf_dit1(&c[4], &c[5], m);  bf_dit1(&c[6], &c[7], m);
    bf_dit1(&c[0], &c[2], m);  bf_dit(&c[1], &c[3], w41, w41p, m);
    bf_dit1(&c[4], &c[6], m);  bf_dit(&c[5], &c[7], w41, w41p, m);
    bf_dit1(&c[0], &c[4], m);
    bf_dit(&c[1], &c[5], w81, w81p, m);
    bf_dit(&c[2], &c[6], w82, w82p, m);
    bf_dit(&c[3], &c[7], w83, w83p, m);
    tr8(c);
    for (i = 0; i < 8; i++) _mm512_store_si512(x + g + 8 * i, c[i]);
  }
}

static INLINE V ld_raw(const u64 * d, const mod * m) {
  return red2(red2(_mm512_load_si512(d), m->p2), m->p2);
}

static void load_mod(u64 * f, const u64 * d, sz n, const mod * m) {
  sz i;
  for (i = 0; i < n; i += 8) _mm512_store_si512(f + i, ld_raw(d + i, m));
}

static void dif_level(u64 * x, const u64 * src, sz n, sz len, const roots * R,
                      const mod * m) {
  sz h = len / 2, s, j;
  const u64 * w = R->w + h, * wp = R->wp + h;
  if (src)
    for (j = 0; j < h; j += 8) {
      V a = ld_raw(src + j, m), b = ld_raw(src + j + h, m);
      bf_dif(&a, &b, _mm512_load_si512(w + j), _mm512_load_si512(wp + j), m);
      _mm512_store_si512(x + j, a);  _mm512_store_si512(x + j + h, b);
    }
  else
    for (s = 0; s < n; s += len)
      for (j = 0; j < h; j += 8) {
        V a = _mm512_load_si512(x + s + j),
  b = _mm512_load_si512(x + s + j + h);
        bf_dif(&a, &b, _mm512_load_si512(w + j), _mm512_load_si512(wp + j), m);
        _mm512_store_si512(x + s + j, a);  _mm512_store_si512(x + s + j + h, b);
      }
}

static void dit_level(u64 * x, sz n, sz len, const roots * R, const mod * m) {
  sz h = len / 2, s, j;
  const u64 * w = R->iw + h, * wp = R->iwp + h;
  for (s = 0; s < n; s += len)
    for (j = 0; j < h; j += 8) {
      V a = _mm512_load_si512(x + s + j), b = _mm512_load_si512(x + s + j + h);
      bf_dit(&a, &b, _mm512_load_si512(w + j), _mm512_load_si512(wp + j), m);
      _mm512_store_si512(x + s + j, a);  _mm512_store_si512(x + s + j + h, b);
    }
}

static INLINE void dif4(u64 * y, V a, V b, V c, V d, sz q, sz j, const u64 * w1,
                        const u64 * w1p,
                        const u64 * w2, const u64 * w2p, const mod * m) {
  V t = _mm512_load_si512(w2 + j), tp = _mm512_load_si512(w2p + j);
  bf_dif(&a, &c, _mm512_load_si512(w1 + j), _mm512_load_si512(w1p + j), m);
  bf_dif(&b, &d, _mm512_load_si512(w1 + j + q), _mm512_load_si512(w1p + j + q),
         m);
  bf_dif(&a, &b, t, tp, m);
  bf_dif(&c, &d, t, tp, m);
  _mm512_store_si512(y, a);  _mm512_store_si512(y + q, b);
  _mm512_store_si512(y + 2 * q, c);  _mm512_store_si512(y + 3 * q, d);
}

static void dif_level4(u64 * x, const u64 * src, sz n, sz len, const roots * R,
                       const mod * m) {
  sz q = len / 4, s, j;
  const u64 * w1 = R->w + 2 * q, * w1p = R->wp + 2 * q, * w2 = R->w + q,
            * w2p = R->wp + q;
  if (src)
    for (j = 0; j < q; j += 8)
      dif4(x + j, ld_raw(src + j, m), ld_raw(src + j + q, m),
           ld_raw(src + j + 2 * q, m),
           ld_raw(src + j + 3 * q, m), q, j, w1, w1p, w2, w2p, m);
  else
    for (s = 0; s < n; s += len)
      for (j = 0; j < q; j += 8) {
        u64 * y = x + s + j;
        dif4(y, _mm512_load_si512(y), _mm512_load_si512(y + q),
             _mm512_load_si512(y + 2 * q),
             _mm512_load_si512(y + 3 * q), q, j, w1, w1p, w2, w2p, m);
      }
}

static void dit_level4(u64 * x, sz n, sz len, const roots * R, const mod * m) {
  sz q = len / 4, s, j;
  const u64 * w1 = R->iw + 2 * q, * w1p = R->iwp + 2 * q, * w2 = R->iw + q,
            * w2p = R->iwp + q;
  for (s = 0; s < n; s += len)
    for (j = 0; j < q; j += 8) {
      u64 * y = x + s + j;
      V a = _mm512_load_si512(y), b = _mm512_load_si512(y + q);
      V c = _mm512_load_si512(y + 2 * q), d = _mm512_load_si512(y + 3 * q);
      V t = _mm512_load_si512(w2 + j), tp = _mm512_load_si512(w2p + j);
      bf_dit(&a, &b, t, tp, m);
      bf_dit(&c, &d, t, tp, m);
      bf_dit(&a, &c, _mm512_load_si512(w1 + j), _mm512_load_si512(w1p + j), m);
      bf_dit(&b, &d, _mm512_load_si512(w1 + j + q),
             _mm512_load_si512(w1p + j + q), m);
      _mm512_store_si512(y, a);  _mm512_store_si512(y + q, b);
      _mm512_store_si512(y + 2 * q, c);  _mm512_store_si512(y + 3 * q, d);
    }
}

#define BIG_LD(T, a)                                                      \
  V h = BCAST(T->h[a]), hs = BCAST(T->hs[a]), hi = BCAST(T->hi[a]),       \
    his = BCAST(T->his[a]), h2 = BCAST(T->h2[a]), h2s = BCAST(T->h2s[a])
#define BIG_LO(T, b)                                                      \
  V l = _mm512_load_si512(T->l + b), ls = _mm512_load_si512(T->ls + b),   \
    l2 = _mm512_load_si512(T->l2 + b), l2s = _mm512_load_si512(T->l2s + b)

static void dif_big(u64 * x, const u64 * src, sz n, const tw2 * T,
                    const mod * m) {
  sz q = n / 4, a, b;
  for (a = 0; a < q / T->nl; a++) {
    BIG_LD(T, a);
    for (b = 0; b < T->nl; b += 8) {
      sz j = a * T->nl + b;
      u64 * y = x + j;
      V u, v, c, d;
      BIG_LO(T, b);
      if (src) {
        u = ld_raw(src + j, m);  v = ld_raw(src + j + q, m);
        c = ld_raw(src + j + 2 * q, m);  d = ld_raw(src + j + 3 * q, m);
      } else {
        u = _mm512_load_si512(y);  v = _mm512_load_si512(y + q);
        c = _mm512_load_si512(y + 2 * q);  d = _mm512_load_si512(y + 3 * q);
      }
      bf_dif2(&u, &c, l, ls, h, hs, m);
      bf_dif2(&v, &d, l, ls, hi, his, m);
      bf_dif2(&u, &v, l2, l2s, h2, h2s, m);
      bf_dif2(&c, &d, l2, l2s, h2, h2s, m);
      _mm512_store_si512(y, u);  _mm512_store_si512(y + q, v);
      _mm512_store_si512(y + 2 * q, c);  _mm512_store_si512(y + 3 * q, d);
    }
  }
}

static void dit_big(u64 * x, sz n, const tw2 * T, const mod * m) {
  sz q = n / 4, a, b;
  for (a = 0; a < q / T->nl; a++) {
    BIG_LD(T, a);
    for (b = 0; b < T->nl; b += 8) {
      u64 * y = x + a * T->nl + b;
      V u = _mm512_load_si512(y), v = _mm512_load_si512(y + q);
      V c = _mm512_load_si512(y + 2 * q), d = _mm512_load_si512(y + 3 * q);
      BIG_LO(T, b);
      bf_dit2(&u, &v, l2, l2s, h2, h2s, m);
      bf_dit2(&c, &d, l2, l2s, h2, h2s, m);
      bf_dit2(&u, &c, l, ls, h, hs, m);
      bf_dit2(&v, &d, l, ls, hi, his, m);
      _mm512_store_si512(y, u);  _mm512_store_si512(y + q, v);
      _mm512_store_si512(y + 2 * q, c);  _mm512_store_si512(y + 3 * q, d);
    }
  }
}

#define CACHE_LEN ((sz) 1 << 13)

static void dif(u64 * x, const u64 * src, sz n, const roots * R,
                const mod * m, int k) {
  sz len;
  if (n > CACHE_LEN) {
    if (n / 2 == CACHE_LEN) {
      dif_level(x, src, n, n, R, m);
      dif(x, NULL, n / 2, R, m, k);
      dif(x + n / 2, NULL, n / 2, R, m, k);
      return;
    }
    if (n > TW_FULL) dif_big(x, src, n, tw_get(k, 0, n, 0), m);
    else dif_level4(x, src, n, n, R, m);
    for (len = 0; len < 4; len++)
      dif(x + len * (n / 4), NULL, n / 4, R, m, k);
    return;
  }
  if (src) load_mod(x, src, n, m);
  for (len = n; len >= 64; len /= 4) dif_level4(x, NULL, n, len, R, m);
  if (len == 32) dif_level(x, NULL, n, 32, R, m);
  if (len >= 16) dif_level(x, NULL, n, 16, R, m);
  dif_last3(x, n, R, m);
}

static void dit(u64 * x, sz n, const roots * R, const mod * m, int k) {
  sz len;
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
  dit_first3(x, n, R, m);
  { sz lens[40];
    int c = 0;
    for (len = n; len >= 64; len /= 4) lens[c++] = len;
    if (len >= 16) dit_level(x, n, 16, R, m);
    if (len == 32) dit_level(x, n, 32, R, m);
    while (c) dit_level4(x, n, lens[--c], R, m);
  }
}

#define LD(p) _mm512_load_si512(p)
#define ST(p, v) _mm512_store_si512((p), (v))

static INLINE void r3_fwd_blk(u64 * x, const u64 * src, sz m, const tw2 * T,
                              sz a, V o, V op, int two, const mod * mo) {
  V p2 = mo->p2, h = BCAST(T->h[a]), hs = BCAST(T->hs[a]),
    h2 = BCAST(T->h2[a]), h2s = BCAST(T->h2s[a]);
  sz b;
  for (b = 0; b < T->nl; b += 8) {
    sz j = a * T->nl + b;
    V u, v, c, e, t1, t2, r1, r2;
    if (src) {
      u = ld_raw(src + j, mo);  v = ld_raw(src + m + j, mo);
      c = ld_raw(src + 2 * m + j, mo);
    } else { u = LD(x + j);  v = LD(x + m + j);  c = LD(x + 2 * m + j); }
    e = mulw(_mm512_add_epi64(_mm512_sub_epi64(v, c), p2), o, op, mo);
    t1 = red2(_mm512_add_epi64(_mm512_sub_epi64(u, c), p2), p2);
    t2 = red2(_mm512_add_epi64(_mm512_sub_epi64(u, v), p2), p2);
    ST(x + j, red2(_mm512_add_epi64(u, red2(_mm512_add_epi64(v, c), p2)), p2));
    r1 = mulw(_mm512_add_epi64(t1, e), LD(T->l + b), LD(T->ls + b), mo);
    r2 = mulw(_mm512_add_epi64(_mm512_sub_epi64(t2, e), p2), LD(T->l2 + b),
              LD(T->l2s + b), mo);
    if (two) { r1 = mulw(r1, h, hs, mo);  r2 = mulw(r2, h2, h2s, mo); }
    ST(x + m + j, r1);  ST(x + 2 * m + j, r2);
  }
}

static INLINE void r3_inv_blk(u64 * x, sz m, const tw2 * T, sz a, V o, V op,
                              int two, const mod * mo) {
  V p2 = mo->p2, h = BCAST(T->h[a]), hs = BCAST(T->hs[a]),
    h2 = BCAST(T->h2[a]), h2s = BCAST(T->h2s[a]);
  sz b;
  for (b = 0; b < T->nl; b += 8) {
    u64 * y = x + a * T->nl + b;
    V z0 = LD(y), z1, z2, e, t1, t2;
    z1 = mulw(LD(y + m), LD(T->l + b), LD(T->ls + b), mo);
    z2 = mulw(LD(y + 2 * m), LD(T->l2 + b), LD(T->l2s + b), mo);
    if (two) { z1 = mulw(z1, h, hs, mo);  z2 = mulw(z2, h2, h2s, mo); }
    e = mulw(_mm512_add_epi64(_mm512_sub_epi64(z1, z2), p2), o, op, mo);
    t1 = red2(_mm512_add_epi64(_mm512_sub_epi64(z0, z1), p2), p2);
    t2 = red2(_mm512_add_epi64(_mm512_sub_epi64(z0, z2), p2), p2);
    ST(y, red2(_mm512_add_epi64(z0, red2(_mm512_add_epi64(z1, z2), p2)), p2));
    ST(y + m, red2(_mm512_add_epi64(_mm512_sub_epi64(t1, e), p2), p2));
    ST(y + 2 * m, red2(_mm512_add_epi64(t2, e), p2));
  }
}

static void r3(u64 * x, const u64 * src, sz m, int k, int inv,
               const mod * mo) {
  const tw2 * T = tw_get(k, inv, m, 1);
  V o = BCAST(NO[k]), op = BCAST(shoup(NO[k], NP[k]));
  sz a;
  if (inv) {
    r3_inv_blk(x, m, T, 0, o, op, 0, mo);
    for (a = 1; a < m / T->nl; a++) r3_inv_blk(x, m, T, a, o, op, 1, mo);
  } else {
    r3_fwd_blk(x, src, m, T, 0, o, op, 0, mo);
    for (a = 1; a < m / T->nl; a++)
      r3_fwd_blk(x, src, m, T, a, o, op, 1, mo);
  }
}

static void fwd(u64 * x, const u64 * src, sz n, sz m3, const roots * R,
                const mod * m, int k) {
  if (!m3) { dif(x, src, n, R, m, k);  return; }
  r3(x, src, m3, k, 0, m);
  dif(x, NULL, m3, R, m, k);  dif(x + m3, NULL, m3, R, m, k);
  dif(x + 2 * m3, NULL, m3, R, m, k);
}

static void inv(u64 * x, sz n, sz m3, const roots * R, const mod * m, int k) {
  if (!m3) { dit(x, n, R, m, k);  return; }
  dit(x, m3, R, m, k);  dit(x + m3, m3, R, m, k);  dit(x + 2 * m3, m3, R, m, k);
  r3(x, NULL, m3, k, 1, m);
}

static void mod_init(mod * m, u64 p) {
  m->p = BCAST(p);  m->p2 = BCAST(2 * p);  m->z = _mm512_setzero_si512();
  m->np = BCAST(((u64) 1 << 52) - p);
}

static u64 pinv52(u64 p) {
  u64 x = p;
  int i;
  for (i = 0; i < 6; i++) x *= 2 - p * x;
  return (-x) & M52;
}

static void pointwise(u64 * f, const u64 * g, sz n, u64 p, const mod * m) {
  V pi = BCAST(pinv52(p)), one = BCAST(1);
  sz i;
  for (i = 0; i < n; i += 8) {
    V a = _mm512_load_si512(f + i), b = _mm512_load_si512(g + i);
    V lo = _mm512_madd52lo_epu64(m->z, a, b),
  hi = _mm512_madd52hi_epu64(m->z, a, b);
    V q = _mm512_madd52lo_epu64(m->z, lo, pi);
    hi = _mm512_madd52hi_epu64(hi, q, m->p);
    hi = _mm512_mask_add_epi64(hi, _mm512_test_epi64_mask(lo, lo), hi, one);
    _mm512_store_si512(f + i, hi);
  }
}

static void scale(u64 * f, sz n, u64 s, u64 p, const mod * m) {
  V w = BCAST(s), wp = BCAST(shoup(s, p));
  sz i;
  for (i = 0; i < n; i += 8) {
    V x = mulw(_mm512_load_si512(f + i), w, wp, m);
    _mm512_store_si512(f + i, _mm512_min_epu64(x, _mm512_sub_epi64(x, m->p)));
  }
}

static void crt(u64 * D, sz nd, u64 * const * f, sz n) {
  u64 p0 = NP[0], p1 = NP[1], p2 = NP[2];
  u64 c01 = C01, p0m2 = p0 % p2, c012 = C012;
  u128 P01 = (u128) p0 * p1;
  V vp0 = BCAST(p0), vp1 = BCAST(p1), vp2 = BCAST(p2), v2p2 = BCAST(2 * p2);
  V q0 = BCAST((u64) P01 & M52), q1 = BCAST((u64) (P01 >> 52));
  V wc01 = BCAST(c01), wc01p = BCAST(shoup(c01, p1));
  V wp0 = BCAST(p0m2), wp0p = BCAST(shoup(p0m2, p2));
  V wc012 = BCAST(c012), wc012p = BCAST(shoup(c012, p2));
  V m52 = BCAST(M52), z = _mm512_setzero_si512();
  V h1p = z, h2p = z, cp = z, over = z;
  mod m1, m2;
  sz i;
  mod_init(&m1, p1);  mod_init(&m2, p2);
  for (i = 0; i < nd; i += 8) {
    V r0 = z, r1 = z, r2 = z, v1, v2, y, t, l1, h1, h2, o, c;
    if (i < n) {
      r0 = _mm512_load_si512(f[0] + i);  r1 = _mm512_load_si512(f[1] + i);
      r2 = _mm512_load_si512(f[2] + i);
    }
    t = _mm512_sub_epi64(_mm512_add_epi64(r1, vp1),
                         _mm512_min_epu64(r0, _mm512_sub_epi64(r0, vp1)));
    v1 = mulw(t, wc01, wc01p, &m1);
    v1 = _mm512_min_epu64(v1, _mm512_sub_epi64(v1, vp1));
    y = mulw(v1, wp0, wp0p, &m2);
    y = _mm512_add_epi64(y, _mm512_min_epu64(r0, _mm512_sub_epi64(r0, vp2)));
    y = _mm512_min_epu64(y, _mm512_sub_epi64(y, v2p2));
    t = _mm512_sub_epi64(_mm512_add_epi64(r2, v2p2), y);
    v2 = mulw(t, wc012, wc012p, &m2);
    v2 = _mm512_min_epu64(v2, _mm512_sub_epi64(v2, vp2));
    l1 = _mm512_madd52lo_epu64(r0, v1, vp0);
    h1 = _mm512_madd52hi_epu64(z, v1, vp0);
    l1 = _mm512_madd52lo_epu64(l1, v2, q0);
    h1 = _mm512_madd52hi_epu64(h1, v2, q0);
    h1 = _mm512_madd52lo_epu64(h1, v2, q1);
    h2 = _mm512_madd52hi_epu64(z, v2, q1);
    o = _mm512_add_epi64(l1, _mm512_alignr_epi64(h1, h1p, 7));
    o = _mm512_add_epi64(o, _mm512_alignr_epi64(h2, h2p, 6));
    h1p = h1;  h2p = h2;
    c = _mm512_srli_epi64(o, 52);
    o = _mm512_add_epi64(_mm512_and_si512(o, m52),
                         _mm512_alignr_epi64(c, cp, 7));
    cp = c;
    over = _mm512_or_si512(over, o);
    _mm512_store_si512(D + i, o);
  }
  if (_mm512_test_epi64_mask(over, BCAST(~M52))) {
    u64 cy = 0;
    Fi(nd, u64 x = D[i] + cy;  D[i] = x & M52;  cy = x >> 52);
  }
  (void) vp2;
}

void an_to52(u64 * d, clp a, sz n);
void an_from52(lp r, const u64 * d, sz n);

static sz digits(sz n) { return (n * 64 + 51) / 52; }

static void to52_pad(u64 * d, clp a, sz an, sz t) {
  sz w = (an + 12) / 13 * 16;
  an_to52(d, a, an);
  memset(d + w, 0, (t - w) * sizeof (u64));
}

static sz tlen(sz nd, sz * m3) {
  sz n = 64;
  if (n < nd) n = (sz) 1 << (64 - __builtin_clzll((u64) nd - 1));
  *m3 = 0;
  if (n >= 256 && n / 4 * 3 >= nd) { *m3 = n / 4;  n = 3 * *m3; }
  return n;
}

static const u64 * digs(u64 * x, const u64 * d, clp a, sz an, sz n) {
  if (d) return d;
  to52_pad(x, a, an, n + 16);
  return x;
}

static void convolve(u64 * const * f, u64 * g, clp a, sz an, clp b, sz bn,
                     sz n, sz m3) {
  u64 * da = NULL, * db = NULL;
  int k;
  TMP_DECL;
  TMP_MARK;
  if (n <= DIG_MAX) {
    to52_pad(da = (u64 *) TMP_LIMBS(n + 16), a, an, n + 16);
    if (g) to52_pad(db = (u64 *) TMP_LIMBS(n + 16), b, bn, n + 16);
  }
  for (k = 0; k < 3; k++) {
    const roots * R = roots_get(k, m3 ? m3 : n);
    mod m;
    u64 p = NP[k], s;
    mod_init(&m, p);
    fwd(f[k], digs(f[k], da, a, an, n), n, m3, R, &m, k);
    if (!g) pointwise(f[k], f[k], n, p, &m);
    else {
      fwd(g, digs(g, db, b, bn, n), n, m3, R, &m, k);
      pointwise(f[k], g, n, p, &m);
    }
    inv(f[k], n, m3, R, &m, k);
    s = mulmod(ninv(n, p), ((u64) 1 << 52) % p, p);
    scale(f[k], n, s, p, &m);
  }
  TMP_FREE;
}

static void transform_mul(lp r, clp a, sz an, clp b, sz bn, int sqr) {
  sz na = digits(an), nb = digits(bn), nd = na + nb, m3, n = tlen(nd, &m3), out;
  u64 * f[3], * g, * D;
  TMP_DECL;
  out = ((nd + 15) & ~(sz) 15) + 16;
  TMP_MARK;
  f[0] = D = (u64 *) TMP_LIMBS(MAX(out, n) + 16);
  f[1] = (u64 *) TMP_LIMBS(n + 16);  f[2] = (u64 *) TMP_LIMBS(n + 16);
  g = sqr ? NULL : (u64 *) TMP_LIMBS(n + 16);
  convolve(f, g, a, an, b, bn, n, m3);
  crt(D, (nd + 7) & ~(sz) 7, f, n);
  memset(D + ((nd + 7) & ~(sz) 7), 0,
         (MAX(out, n) + 16 - ((nd + 7) & ~(sz) 7)) * sizeof (u64));
  an_from52(r, D, an + bn);
  TMP_FREE;
}

#define FFT512_WRAP_MIN 720

sz an_wrap_size_fft512(sz m) {
  sz m3, n, c;
  if (m + 8 < FFT512_WRAP_MIN && (c = an_wrap_size_c(m)) < FFT512_WRAP_MIN)
    return c;
  n = tlen(digits(m), &m3);
  return n / 16 * 13;
}

void an_mul_wrap_fft512(lp r, sz m, clp a, sz an, clp b, sz bn) {
  sz n = m / 13 * 16, m3 = n & (n - 1) ? n / 3 : 0, i;
  int sqr = a == b && an == bn;
  u64 * f[3], * g, * D, cy;
  if (m < FFT512_WRAP_MIN) { an_mul_wrap_c(r, m, a, an, b, bn);  return; }
  TMP_DECL;
  TMP_MARK;
  f[0] = D = (u64 *) TMP_LIMBS(n + 32);
  f[1] = (u64 *) TMP_LIMBS(n + 16);  f[2] = (u64 *) TMP_LIMBS(n + 16);
  g = sqr ? NULL : (u64 *) TMP_LIMBS(n + 16);
  convolve(f, g, a, an, b, bn, n, m3);
  crt(D, n + 8, f, n);
  cy = 0;
  for (i = 0; i < 8; i++) {
    u64 x = D[i] + D[n + i] + cy;  D[i] = x & M52;  cy = x >> 52;
  }
  for (i = 8; cy; i = i + 1 == n ? 0 : i + 1) {
    u64 x = D[i] + cy;  D[i] = x & M52;  cy = x >> 52;
  }
  memset(D + n, 0, 32 * sizeof (u64));
  an_from52(r, D, m);
  if (r[m - 1] == LMAX) {
    for (i = 0; i < m && r[i] == LMAX; i++) ;
    if (i == m) an_zero(r, m);
  }
  TMP_FREE;
}

static sz full_len(sz an, sz bn) {
  sz m3;  return tlen(digits(an) + digits(bn), &m3);
}

void an_mul_fft512(lp r, clp a, sz an, clp b, sz bn) {
  if (!an_mul_trunc(r, a, an, b, bn, full_len(an, bn)))
    transform_mul(r, a, an, b, bn, 0);
}

void an_sqr_fft512(lp r, clp a, sz n) {
  if (!an_mul_trunc(r, a, n, a, n, full_len(n, n)))
    transform_mul(r, a, n, a, n, 1);
}

#endif

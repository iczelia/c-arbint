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

static u64 mulmod(u64 a, u64 b, u64 p) { return (u64) ((u128) a * b % p); }

static u64 powmod(u64 b, u64 e, u64 p) {
  u64 r = 1;
  while (e) { if (e & 1) r = mulmod(r, b, p);  b = mulmod(b, b, p);  e >>= 1; }
  return r;
}

static u64 shoup(u64 w, u64 p) { return (u64) (((u128) w << 52) / p); }

typedef struct { u64 * w, * wp, * iw, * iwp;  sz n; } roots;

static roots * RT[3];
static int rt_lock;

static u64 * alloc64(sz n) {
  void * p = NULL;
  if (posix_memalign(&p, 64, n * sizeof (u64))) arb_fatal("out of memory");
  return (u64 *) p;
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

#define CACHE_LEN ((sz) 1 << 13)

static void dif(u64 * x, const u64 * src, sz n, const roots * R,
                const mod * m) {
  sz len;
  if (n > CACHE_LEN) {
    if (n / 2 == CACHE_LEN) {
      dif_level(x, src, n, n, R, m);
      dif(x, NULL, n / 2, R, m);
      dif(x + n / 2, NULL, n / 2, R, m);
      return;
    }
    dif_level4(x, src, n, n, R, m);
    for (len = 0; len < 4; len++) dif(x + len * (n / 4), NULL, n / 4, R, m);
    return;
  }
  if (src) load_mod(x, src, n, m);
  for (len = n; len >= 64; len /= 4) dif_level4(x, NULL, n, len, R, m);
  if (len == 32) dif_level(x, NULL, n, 32, R, m);
  if (len >= 16) dif_level(x, NULL, n, 16, R, m);
  dif_last3(x, n, R, m);
}

static void dit(u64 * x, sz n, const roots * R, const mod * m) {
  sz len;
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
  dit_first3(x, n, R, m);
  { sz lens[40];
    int c = 0;
    for (len = n; len >= 64; len /= 4) lens[c++] = len;
    if (len >= 16) dit_level(x, n, 16, R, m);
    if (len == 32) dit_level(x, n, 32, R, m);
    while (c) dit_level4(x, n, lens[--c], R, m);
  }
}

typedef struct { u64 * t, * tp, o, op;  sz m; } roots3;

static roots3 * RT3[3][48];

static const roots3 * roots3_get(int k, sz m) {
  int lg = __builtin_ctzll((u64) m);
  roots3 * r = __atomic_load_n(&RT3[k][lg], __ATOMIC_ACQUIRE);
  if (r) return r;
  while (__atomic_exchange_n(&rt_lock, 1, __ATOMIC_ACQUIRE)) ;
  r = RT3[k][lg];
  if (!r) {
    u64 p = NP[k], w = powmod(NG[k], (p - 1) / (3 * (u64) m), p),
    wi = powmod(w, p - 2, p), x = 1, y = 1;
    sz j;
    r = (roots3 *) malloc(sizeof (roots3));
    if (!r) arb_fatal("out of memory");
    r->t = alloc64(4 * m);  r->tp = alloc64(4 * m);  r->m = m;
    for (j = 0; j < m; j++) {
      r->t[j] = x;  r->t[2 * m + j] = y;
      r->t[m + j] = mulmod(x, x, p);  r->t[3 * m + j] = mulmod(y, y, p);
      x = mulmod(x, w, p);  y = mulmod(y, wi, p);
    }
    for (j = 0; j < 4 * m; j++) r->tp[j] = shoup(r->t[j], p);
    r->o = powmod(w, (u64) m, p);  r->op = shoup(r->o, p);
    __atomic_store_n(&RT3[k][lg], r, __ATOMIC_RELEASE);
  }
  __atomic_store_n(&rt_lock, 0, __ATOMIC_RELEASE);
  return r;
}

#define LD(p) _mm512_load_si512(p)
#define ST(p, v) _mm512_store_si512((p), (v))

static INLINE void r3_step(u64 * x, sz m, sz j, V a, V b, V c, V o, V op,
                           const roots3 * R, const mod * mo) {
  V p2 = mo->p2, e, t1, t2;
  e = mulw(_mm512_add_epi64(_mm512_sub_epi64(b, c), p2), o, op, mo);
  t1 = red2(_mm512_add_epi64(_mm512_sub_epi64(a, c), p2), p2);
  t2 = red2(_mm512_add_epi64(_mm512_sub_epi64(a, b), p2), p2);
  ST(x + j, red2(_mm512_add_epi64(a, red2(_mm512_add_epi64(b, c), p2)), p2));
  ST(x + m + j, mulw(_mm512_add_epi64(t1, e), LD(R->t + j), LD(R->tp + j), mo));
  ST(x + 2 * m + j,
     mulw(_mm512_add_epi64(_mm512_sub_epi64(t2, e), p2), LD(R->t + m + j),
          LD(R->tp + m + j), mo));
}

static void r3_fwd(u64 * x, const u64 * src, sz m, const roots3 * R,
                   const mod * mo) {
  V o = BCAST(R->o), op = BCAST(R->op);
  sz j;
  if (src)
    for (j = 0; j < m; j += 8)
      r3_step(x, m, j, ld_raw(src + j, mo), ld_raw(src + m + j, mo),
              ld_raw(src + 2 * m + j, mo), o, op, R, mo);
  else
    for (j = 0; j < m; j += 8)
      r3_step(x, m, j, LD(x + j), LD(x + m + j), LD(x + 2 * m + j), o, op, R,
              mo);
}

static void r3_inv(u64 * x, sz m, const roots3 * R, const mod * mo) {
  V o = BCAST(R->o), op = BCAST(R->op), p2 = mo->p2;
  sz j;
  for (j = 0; j < m; j += 8) {
    V z0 = LD(x + j), z1, z2, e, t1, t2;
    z1 = mulw(LD(x + m + j), LD(R->t + 2 * m + j), LD(R->tp + 2 * m + j), mo);
    z2 = mulw(LD(x + 2 * m + j), LD(R->t + 3 * m + j), LD(R->tp + 3 * m + j),
              mo);
    e = mulw(_mm512_add_epi64(_mm512_sub_epi64(z1, z2), p2), o, op, mo);
    t1 = red2(_mm512_add_epi64(_mm512_sub_epi64(z0, z1), p2), p2);
    t2 = red2(_mm512_add_epi64(_mm512_sub_epi64(z0, z2), p2), p2);
    ST(x + j,
       red2(_mm512_add_epi64(z0, red2(_mm512_add_epi64(z1, z2), p2)), p2));
    ST(x + m + j, red2(_mm512_add_epi64(_mm512_sub_epi64(t1, e), p2), p2));
    ST(x + 2 * m + j, red2(_mm512_add_epi64(t2, e), p2));
  }
}

static void fwd(u64 * x, const u64 * src, sz n, sz m3, const roots * R,
                const roots3 * R3, const mod * m) {
  if (!m3) { dif(x, src, n, R, m);  return; }
  r3_fwd(x, src, m3, R3, m);
  dif(x, NULL, m3, R, m);  dif(x + m3, NULL, m3, R, m);
  dif(x + 2 * m3, NULL, m3, R, m);
}

static void inv(u64 * x, sz n, sz m3, const roots * R, const roots3 * R3,
                const mod * m) {
  if (!m3) { dit(x, n, R, m);  return; }
  dit(x, m3, R, m);  dit(x + m3, m3, R, m);  dit(x + 2 * m3, m3, R, m);
  r3_inv(x, m3, R3, m);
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
  u64 c01 = powmod(p0 % p1, p1 - 2, p1), p0m2 = p0 % p2;
  u64 c012 = powmod(mulmod(p0 % p2, p1 % p2, p2), p2 - 2, p2);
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

static void convolve(u64 * const * f, u64 * g, const u64 * da, const u64 * db,
                     sz n, sz m3, int sqr) {
  sz k;
  for (k = 0; k < 3; k++) {
    const roots * R = roots_get((int) k, m3 ? m3 : n);
    const roots3 * R3 = m3 ? roots3_get((int) k, m3) : NULL;
    mod m;
    u64 p = NP[k], s;
    mod_init(&m, p);
    fwd(f[k], da, n, m3, R, R3, &m);
    if (sqr) pointwise(f[k], f[k], n, p, &m);
    else {
      fwd(g, db, n, m3, R, R3, &m);
      pointwise(f[k], g, n, p, &m);
    }
    inv(f[k], n, m3, R, R3, &m);
    s = mulmod(powmod((u64) n % p, p - 2, p), ((u64) 1 << 52) % p, p);
    scale(f[k], n, s, p, &m);
  }
}

static void transform_mul(lp r, clp a, sz an, clp b, sz bn, int sqr) {
  sz na = digits(an), nb = digits(bn), nd = na + nb, m3, n = tlen(nd, &m3), out;
  u64 * da, * db, * f[3], * g, * D;
  TMP_DECL;
  out = ((nd + 15) & ~(sz) 15) + 16;
  TMP_MARK;
  da = (u64 *) TMP_LIMBS(n + 16);  db = sqr ? da : (u64 *) TMP_LIMBS(n + 16);
  f[0] = (u64 *) TMP_LIMBS(n);  f[1] = (u64 *) TMP_LIMBS(n);
  f[2] = (u64 *) TMP_LIMBS(n);
  g = sqr ? NULL : (u64 *) TMP_LIMBS(n);
  D = (u64 *) TMP_LIMBS(MAX(out, n) + 16);
  to52_pad(da, a, an, n + 16);
  if (!sqr) to52_pad(db, b, bn, n + 16);
  convolve(f, g, da, db, n, m3, sqr);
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
  u64 * da, * db, * f[3], * g, * D, cy;
  if (m < FFT512_WRAP_MIN) { an_mul_wrap_c(r, m, a, an, b, bn);  return; }
  TMP_DECL;
  TMP_MARK;
  da = (u64 *) TMP_LIMBS(n + 16);  db = sqr ? da : (u64 *) TMP_LIMBS(n + 16);
  f[0] = (u64 *) TMP_LIMBS(n);  f[1] = (u64 *) TMP_LIMBS(n);
  f[2] = (u64 *) TMP_LIMBS(n);
  g = sqr ? NULL : (u64 *) TMP_LIMBS(n);
  D = (u64 *) TMP_LIMBS(n + 32);
  to52_pad(da, a, an, n + 16);
  if (!sqr) to52_pad(db, b, bn, n + 16);
  convolve(f, g, da, db, n, m3, sqr);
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

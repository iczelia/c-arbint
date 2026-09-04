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

void an_to52(u64 * d, clp a, sz n);
void an_from52(lp r, const u64 * d, sz n);

#endif

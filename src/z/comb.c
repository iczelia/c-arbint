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

#include "z/z.h"

static INLINE int arb_popc64(u64 x) {
#if LB == 64
  return arb_popc(x);
#else
  return arb_popc((limb) x) + arb_popc((limb) (x >> 32));
#endif
}

static const u64 FAC[21] = {
  UINT64_C(1), UINT64_C(1), UINT64_C(2), UINT64_C(6), UINT64_C(24),
  UINT64_C(120), UINT64_C(720), UINT64_C(5040), UINT64_C(40320),
  UINT64_C(362880), UINT64_C(3628800), UINT64_C(39916800), UINT64_C(479001600),
  UINT64_C(6227020800), UINT64_C(87178291200), UINT64_C(1307674368000),
  UINT64_C(20922789888000), UINT64_C(355687428096000),
  UINT64_C(6402373705728000), UINT64_C(121645100408832000),
  UINT64_C(2432902008176640000)
};

static const u64 ODDFAC[68] = {
  UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x1), UINT64_C(0x3), UINT64_C(0x3),
  UINT64_C(0xf), UINT64_C(0x2d), UINT64_C(0x13b), UINT64_C(0x13b),
  UINT64_C(0xb13), UINT64_C(0x375f), UINT64_C(0x26115), UINT64_C(0x7233f),
  UINT64_C(0x5cca33), UINT64_C(0x2898765), UINT64_C(0x260eeeeb),
  UINT64_C(0x260eeeeb), UINT64_C(0x286fddd9b), UINT64_C(0x16beecca73),
  UINT64_C(0x1b02b930689), UINT64_C(0x870d9df20ad), UINT64_C(0xb141df4dae31),
  UINT64_C(0x79dd498567c1b), UINT64_C(0xaf2e19afc5266d),
  UINT64_C(0x20d8a4d0f4f7347), UINT64_C(0x335281867ec241ef),
  UINT64_C(0x9b3093d46fdd5923), UINT64_C(0x5e1f9767cc5866b1),
  UINT64_C(0x92dd23d6966aced7), UINT64_C(0xa30d0f4f0a196e5b),
  UINT64_C(0x8dc3e5a1977d7755), UINT64_C(0x2ab8ce915831734b),
  UINT64_C(0x2ab8ce915831734b), UINT64_C(0x81d2a0bc5e5fdcab),
  UINT64_C(0x9efcac82445da75b), UINT64_C(0xbc8b95cf58cde171),
  UINT64_C(0xa0e8444a1f3cecf9), UINT64_C(0x4191deb683ce3ffd),
  UINT64_C(0xddd3878bc84ebfc7), UINT64_C(0xcb39a64b83ff3751),
  UINT64_C(0xf8203f7993fc1495), UINT64_C(0xbd2a2a78b35f4bdd),
  UINT64_C(0x84757be6b6d13921), UINT64_C(0x3fbbcfc0b524988b),
  UINT64_C(0xbd11ed47c8928df9), UINT64_C(0x3c26b59e41c2f4c5),
  UINT64_C(0x677a5137e883fdb3), UINT64_C(0xff74e943b03b93dd),
  UINT64_C(0xfe5ebbcb10b2bb97), UINT64_C(0xb021f1de3235e7e7),
  UINT64_C(0x33509eb2e743a58f), UINT64_C(0x390f9da41279fb7d),
  UINT64_C(0xe5cb0154f031c559), UINT64_C(0x93074695ba4ddb6d),
  UINT64_C(0x81c471caa636247f), UINT64_C(0xe1347289b5a1d749),
  UINT64_C(0x286f21c3f76ce2ff), UINT64_C(0xbe84a2173e8ac7),
  UINT64_C(0x1595065ca215b88b), UINT64_C(0xf95877595b018809),
  UINT64_C(0x9c2efe3c5516f887), UINT64_C(0x373294604679382b),
  UINT64_C(0xaf1ff7a888adcd35), UINT64_C(0x18ddf279a2c5800b),
  UINT64_C(0x18ddf279a2c5800b), UINT64_C(0x505a90e2542582cb),
  UINT64_C(0x5bacad2cd8d5dc2b), UINT64_C(0xfe3152bcbff89f41)
};

#if LB == 64

static const u64 ODDFAC4[43][4] = {
  { UINT64_C(0x9b3093d46fdd5923), UINT64_C(0x2), UINT64_C(0x0), UINT64_C(0x0) },
  { UINT64_C(0x5e1f9767cc5866b1), UINT64_C(0x46), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x92dd23d6966aced7), UINT64_C(0x1ec), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xa30d0f4f0a196e5b), UINT64_C(0x37cc), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x8dc3e5a1977d7755), UINT64_C(0x344fd), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x2ab8ce915831734b), UINT64_C(0x655ab4), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x2ab8ce915831734b), UINT64_C(0x655ab4), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x81d2a0bc5e5fdcab), UINT64_C(0xd10b139), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x9efcac82445da75b), UINT64_C(0xde1bc4d1), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xbc8b95cf58cde171), UINT64_C(0x1e5dcbe8a8), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xa0e8444a1f3cecf9), UINT64_C(0x1114c2b2dee), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x4191deb683ce3ffd), UINT64_C(0x2780023da37d), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xddd3878bc84ebfc7), UINT64_C(0x2ee802a93224b), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xcb39a64b83ff3751), UINT64_C(0x7255867c6a398e), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xf8203f7993fc1495), UINT64_C(0x23baba06e131fc9), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0xbd2a2a78b35f4bdd), UINT64_C(0x5b8e7cb1a1101758), UINT64_C(0x0),
    UINT64_C(0x0) },
  { UINT64_C(0x84757be6b6d13921), UINT64_C(0x82b03a923651ea47), UINT64_C(0x7),
    UINT64_C(0x0) },
  { UINT64_C(0x3fbbcfc0b524988b), UINT64_C(0xf399d68f1fc25a03), UINT64_C(0x142),
    UINT64_C(0x0) },
  { UINT64_C(0xbd11ed47c8928df9), UINT64_C(0x779c38265d59de23), UINT64_C(0xde0),
    UINT64_C(0x0) },
  { UINT64_C(0x3c26b59e41c2f4c5), UINT64_C(0x675debe68cc0c48),
    UINT64_C(0x27075), UINT64_C(0x0) },
  { UINT64_C(0x677a5137e883fdb3), UINT64_C(0x9497031b6a551a7d),
    UINT64_C(0x381a83), UINT64_C(0x0) },
  { UINT64_C(0xff74e943b03b93dd), UINT64_C(0x47b99208859fdd05),
    UINT64_C(0xa4cde28), UINT64_C(0x0) },
  { UINT64_C(0xfe5ebbcb10b2bb97), UINT64_C(0xd72cb61990df9711),
    UINT64_C(0x1ee69a78), UINT64_C(0x0) },
  { UINT64_C(0xb021f1de3235e7e7), UINT64_C(0x2f8edae4bacbea71),
    UINT64_C(0x5ea239121), UINT64_C(0x0) },
  { UINT64_C(0x33509eb2e743a58f), UINT64_C(0xa4f360563de9e51a),
    UINT64_C(0x93dd792c3d), UINT64_C(0x0) },
  { UINT64_C(0x390f9da41279fb7d), UINT64_C(0xdc7c312e5598a438),
    UINT64_C(0x1d751f23d047), UINT64_C(0x0) },
  { UINT64_C(0xe5cb0154f031c559), UINT64_C(0x324e7f5a58c056da),
    UINT64_C(0x17ef294d193a6), UINT64_C(0x0) },
  { UINT64_C(0x93074695ba4ddb6d), UINT64_C(0x6a405db45fd1fb51),
    UINT64_C(0x4f4838cf639168), UINT64_C(0x0) },
  { UINT64_C(0x81c471caa636247f), UINT64_C(0x34c9e2061b25819a),
    UINT64_C(0x85c9dfddf805603), UINT64_C(0x0) },
  { UINT64_C(0xe1347289b5a1d749), UINT64_C(0x575f8f4fd50ed831),
    UINT64_C(0xcbe5f18b04927ab0), UINT64_C(0x1) },
  { UINT64_C(0x286f21c3f76ce2ff), UINT64_C(0x639ceb2ed367e95d),
    UINT64_C(0x93499acd20015ad2), UINT64_C(0xc) },
  { UINT64_C(0xbe84a2173e8ac7), UINT64_C(0x2df05d6d1222f5be),
    UINT64_C(0xcb6377ac204d38d8), UINT64_C(0x2cc) },
  { UINT64_C(0x1595065ca215b88b), UINT64_C(0x343a955b0df5d686),
    UINT64_C(0xa448e7fa8bf707d), UINT64_C(0x5133) },
  { UINT64_C(0xf95877595b018809), UINT64_C(0x9806bfc37a870e6),
    UINT64_C(0x5dccd76be41eecdb), UINT64_C(0x12b6c3) },
  { UINT64_C(0x9c2efe3c5516f887), UINT64_C(0x8e8653c742de9d88),
    UINT64_C(0x7f009f525dcfe0d5), UINT64_C(0x118b572) },
  { UINT64_C(0x373294604679382b), UINT64_C(0xf601f67aef0b898d),
    UINT64_C(0x4325f6a05a8892e2), UINT64_C(0x42e33c48) },
  { UINT64_C(0xaf1ff7a888adcd35), UINT64_C(0xca3cd8e2f265a819),
    UINT64_C(0x2198dd6af689c97b), UINT64_C(0x819844cc0) },
  { UINT64_C(0x18ddf279a2c5800b), UINT64_C(0xc4f95fd9a7045e52),
    UINT64_C(0x449e7d52abe89576), UINT64_C(0x1fe478ee348) },
  { UINT64_C(0x18ddf279a2c5800b), UINT64_C(0xc4f95fd9a7045e52),
    UINT64_C(0x449e7d52abe89576), UINT64_C(0x1fe478ee348) },
  { UINT64_C(0x505a90e2542582cb), UINT64_C(0x3515643681bf2d8),
    UINT64_C(0x6c3dd1fda60df328), UINT64_C(0x81902b47b559) },
  { UINT64_C(0x5bacad2cd8d5dc2b), UINT64_C(0x6d7c1eb06b9a4de2),
    UINT64_C(0xf3f811b267cc5828), UINT64_C(0x10b395943e6086) },
  { UINT64_C(0xfe3152bcbff89f41), UINT64_C(0xa77c082c2962623d),
    UINT64_C(0xd9eca1b12a7b1294), UINT64_C(0x45f0025cc534351) },
  { UINT64_C(0xe1467e88bf829351), UINT64_C(0x1f3c8aeebf88861d),
    UINT64_C(0x78b6bcc3d22c3bdf), UINT64_C(0x4a4f02829187786f) }
};
#endif

static const u64 DFAC[34] = {
  UINT64_C(1), UINT64_C(1), UINT64_C(2), UINT64_C(3), UINT64_C(8), UINT64_C(15),
  UINT64_C(48), UINT64_C(105), UINT64_C(384), UINT64_C(945), UINT64_C(3840),
  UINT64_C(10395), UINT64_C(46080), UINT64_C(135135), UINT64_C(645120),
  UINT64_C(2027025), UINT64_C(10321920), UINT64_C(34459425),
  UINT64_C(185794560), UINT64_C(654729075), UINT64_C(3715891200),
  UINT64_C(13749310575), UINT64_C(81749606400), UINT64_C(316234143225),
  UINT64_C(1961990553600), UINT64_C(7905853580625), UINT64_C(51011754393600),
  UINT64_C(213458046676875), UINT64_C(1428329123020800),
  UINT64_C(6190283353629375), UINT64_C(42849873690624000),
  UINT64_C(191898783962510625), UINT64_C(1371195958099968000),
  UINT64_C(6332659870762850625)
};

static const u8 per_bits[65] = {
#if LB == 64
  64, 64, 32, 21, 16, 12, 10, 9, 8, 7, 6, 5, 5, 4, 4, 4, 4, 3, 3, 3, 3, 3, 2, 2,
  2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1
#else
  32, 32, 16, 10, 8, 6, 5, 4, 4, 3, 3, 2, 2, 2, 2, 2, 2, 1, 1, 1, 1, 1, 1, 1, 1,
  1, 1, 1, 1, 1, 1, 1, 1
#endif
};

typedef struct { lp v;  sz n;  limb acc; } pack;

static INLINE void pack_add(pack * k, limb f) {
  limb h, l;
  UMUL(h, l, k->acc, f);
  if (h) { k->v[k->n++] = k->acc;  k->acc = f; }
  else k->acc = l;
}

static INLINE sz pack_end(pack * k) {
  if (k->acc != 1 || !k->n) k->v[k->n++] = k->acc;
  k->acc = 1;
  return k->n;
}

static INLINE sz mul_1_to(lp p, sz pn, limb v) {
  limb c;
  if (pn <= 4) {
    limb h, l;
    sz i;
    c = 0;
    Fi(pn, UMUL(h, l, p[i], v);  l += c;  h += l < c;  p[i] = l;  c = h);
  } else c = an_mul_1(p, p, pn, v);
  if (c) p[pn++] = c;
  return pn;
}

#define PROD_BC 24

static sz prod_limbs(lp r, clp v, sz n) {
  sz rn, h, an, bn;
  lp a, b;
  TMP_DECL;
  if (n <= PROD_BC) {
    sz i;
    r[0] = v[0];  rn = 1;
    for (i = 1; i < n; i++) {
      limb c = an_mul_1(r, r, rn, v[i]);
      if (c) r[rn++] = c;
    }
    return rn;
  }
  TMP_MARK;
  h = n / 2;
  a = TMP_LIMBS(h);  b = TMP_LIMBS(n - h);
  an = prod_limbs(a, v, h);
  bn = prod_limbs(b, v + h, n - h);
  if (an >= bn) an_mul(r, a, an, b, bn);
  else an_mul(r, b, bn, a, an);
  rn = an_norm(r, an + bn);
  TMP_FREE;
  return rn;
}

static void z_prod(az_ptr r, pack * k) {
  sz n = pack_end(k), rn;
  lp p;
  if (n == 1) { az_set_u64(r, k->v[0]);  return; }
  p = z_room(r, n);
  rn = prod_limbs(p, k->v, n);
  r->n = (ptrdiff_t) rn;
}

typedef struct { u32 * p;  sz n, cap; } primes;

#define SMALL_PRIMES_MAX 65536
static u32 small_primes_tab[6542];
static sz small_primes_n;
static int small_primes_lock;

static void small_primes_make(void) {
  static u8 comp[SMALL_PRIMES_MAX / 2];
  u32 i, j;
  sz c = 0;
  for (i = 1; (2 * i + 1) * (2 * i + 1) < SMALL_PRIMES_MAX; i++)
    if (!comp[i])
      for (j = (2 * i + 1) * (2 * i + 1) / 2; j < SMALL_PRIMES_MAX / 2; j += 2 *
           i + 1) comp[j] = 1;
  for (i = 1; i < SMALL_PRIMES_MAX / 2; i++) if (!comp[i])
    small_primes_tab[c++] = 2 * i + 1;
  __atomic_store_n(&small_primes_n, c, __ATOMIC_RELEASE);
}

static void small_primes(void) {
  if (__atomic_load_n(&small_primes_n, __ATOMIC_ACQUIRE)) return;
  while (__atomic_exchange_n(&small_primes_lock, 1, __ATOMIC_ACQUIRE)) ;
  if (!small_primes_n) small_primes_make();
  __atomic_store_n(&small_primes_lock, 0, __ATOMIC_RELEASE);
}

const u32 * z_odd_primes(sz * n) {
  small_primes();
  *n = small_primes_n;
  return small_primes_tab;
}

static sz primes_upto(const primes * ps, u64 m);

#define SIEVE_SEG 262144
static void sieve(primes * ps, u64 n) {
  u64 base = SMALL_PRIMES_MAX + 1, cnt, lo, hi, j, x, * next;
  sz c, cap, np, ns, i, w, wn, bytes, f;
  const u32 * tp;
  limb b, m, * seg, mk[512];
  u32 off[32], ph[32], st[32];
  ps->p = NULL;  ps->n = 0;  ps->cap = 0;
  if (n < 3) return;
  small_primes();
  tp = small_primes_tab;
  if (n <= SMALL_PRIMES_MAX) {
    ps->p = small_primes_tab;  ps->n = small_primes_n;
    ps->n = primes_upto(ps, n);
    return;
  }
  cap = (sz) (n * 29 / (16 * (u64) arb_ilog2(n)) + 16);
  ps->p = (u32 *) arb_alloc(cap * sizeof (u32));
  memcpy(ps->p, tp, (size_t) small_primes_n * sizeof (u32));
  c = small_primes_n;
  for (np = 0; np < small_primes_n && (u64) tp[np] * tp[np] <= n; np++) ;
  cnt = (n - base) / 2 + 1;
  bytes = SIEVE_SEG / 8 + np * (sz) sizeof (u64);
  next = (u64 *) arb_alloc(bytes);
  seg = (limb *) (next + np);
  Fi(np,
    x = (base + tp[i] - 1) / tp[i] * tp[i];  if (!(x & 1)) x += tp[i];
    next[i] = (x - base) / 2);
  for (ns = 0, f = 0; tp[ns] < LB; f += tp[ns], ns++) {
    u32 p = tp[ns], g;
    off[ns] = (u32) f;  st[ns] = LB % p;
    ph[ns] = (u32) ((p - next[ns] % p) % p);
    for (g = 0; g < p; g++) {
      u32 t;
      for (m = 0, t = (p - g) % p; t < LB; t += p) m |= (limb) 1 << t;
      mk[f + g] = m;
    }
  }
  for (lo = 0; lo < cnt; lo = hi) {
    hi = MIN(lo + SIEVE_SEG, cnt);
    wn = (sz) ((hi - lo + LB - 1) / LB);
    for (w = 0; w < wn; w++) {
      for (m = 0, i = 0; i < ns; i++) {
        u32 g = ph[i];
        m |= mk[off[i] + g];
        g += st[i];  ph[i] = g >= tp[i] ? g - tp[i] : g;
      }
      seg[w] = m;
    }
    for (i = ns; i < np; i++) {
      u64 p = tp[i];
      for (j = next[i] - lo; j < hi - lo; j += p) seg[j / LB] |= (limb)
        1 << (j % LB);
      next[i] = j + lo;
    }
    if ((hi - lo) % LB) seg[wn - 1] |= LMAX << ((hi - lo) % LB);
    for (w = 0; w < wn; w++)
      for (b = ~seg[w]; b; b &= b - 1) ps->p[c++] = (u32)
        (base + 2 * (lo + (u64) w * LB + (u64) arb_ctz(b)));
  }
  arb_free(next, bytes);
  ps->n = c;  ps->cap = cap;
}

static void primes_free(primes * ps) {
  if (ps->cap) arb_free(ps->p, ps->cap * sizeof (u32));
}

static sz primes_upto(const primes * ps, u64 m) {
  sz lo = 0, hi = ps->n;
  while (lo < hi) {
    sz mid = (lo + hi) / 2;  if (ps->p[mid] <= m) lo = mid + 1;  else hi = mid;
  }
  return lo;
}

#define SWING_RUNS 8

static void swing_pack(pack * k, const primes * ps, u64 n) {
  const u32 * pp = ps->p;
  sz i = primes_upto(ps, n), lo;
  u64 q, b;
  int cnt = 0, per = 0, j;
  limb acc = 1;
  for (q = 1; q <= SWING_RUNS; q++) {
    b = n / (q + 1);
    if (b * b < n) break;
    lo = primes_upto(ps, b);
    if (q & 1)
      while (i > lo) {
        per = per_bits[arb_ilog2(pp[i - 1]) + 1];
        acc = 1;
        if (i - lo >= (sz) per) {
          for (j = 0; j < per; j++) acc *= pp[i - 1 - j];
          k->v[k->n++] = acc;  i -= per;
        } else {
          while (i > lo) acc *= pp[--i];
          pack_add(k, acc);
        }
      }
    i = lo;
  }
  acc = 1;  q = 0;
  for (; i > 0; i--) {
    u64 p = pp[i - 1];
    if (p * p <= n) break;
    if (!q) q = n / p;
    while ((q + 1) * p <= n) q++;
    if (!(q & 1)) continue;
    if (!cnt) per = per_bits[arb_ilog2(p) + 1];
    acc *= p;
    if (++cnt == per) { k->v[k->n++] = acc;  acc = 1;  cnt = 0; }
  }
  if (cnt) k->v[k->n++] = acc;
  for (; i > 0; i--) {
    u64 p = pp[i - 1], t = n, pe = 1;
    while ((t /= p)) if (t & 1) pe *= p;
    if (pe > 1) pack_add(k, (limb) pe);
  }
}

static sz fac_limbs(u64 n) {
  return (sz) (n / LB * (u64) (arb_ilog2(n) + 1) + (n % LB) *
               (u64) (arb_ilog2(n) + 1) / LB + 2);
}

#define FAC_DIRECT 384

static INLINE limb O3f(limb x) { limb y = x + 2;  return y * (y * y - 4); }
static INLINE limb O4f(limb x) { limb a = x * (x + 6);  return a * (a + 8); }
static INLINE limb O6f(limb x) {
  limb a = x * (x + 10);  return a * (a + 16) * (a + 24);
}

static INLINE limb O8f(limb x) {
  limb a = x * (x + 14), b = a * (a + 48);  return b * (b + 16 * a + 960);
}

static INLINE limb odd_run(limb x, int c) {
  switch (c) {
  case 1: return x;
  case 2: return x * (x + 2);
  case 3: return O3f(x);
  case 4: return O4f(x);
  case 5: return O4f(x) * (x + 8);
  case 6: return O6f(x);
  case 7: return O6f(x) * (x + 12);
  case 8: return O8f(x);
  case 9: return O8f(x) * (x + 16);
  case 10: return O8f(x) * ((x + 16) * (x + 18));
  case 11: return O8f(x) * O3f(x + 16);
  default: return O6f(x) * O6f(x + 12);
  }
}

static sz odd_runs(lp v, sz vn, u64 lo, u64 hi) {
  int per = MIN(per_bits[arb_ilog2(hi | 1) + 1], 12);
  u64 x = lo, step = 2 * (u64) per;
  for (; x + step - 2 <= hi; x += step) v[vn++] = odd_run(x, per);
  if (x <= hi) v[vn++] = odd_run(x, (int) ((hi - x) / 2 + 1));
  return vn;
}

static void oddfac_direct(az_ptr r, u64 n, u64 s) {
  limb v[FAC_DIRECT / 2 + 32];
  sz vn = 0, rn, sl = (sz) (s / LB), i;
  unsigned sb = (unsigned) (s % LB);
  lp p;
#if LB == 64
  while (n > 68) {
    v[vn++] = DFAC[33];
    vn = odd_runs(v, vn, 35, n - !(n & 1));
    n /= 2;
  }
  p = z_room(r, vn + sl + 5);
  p += sl;
  if (n <= 25) { p[0] = ODDFAC[n];  rn = 1; }
  else { an_copy(p, ODDFAC4[n - 26], 4);  rn = 4 - !p[3] - (!p[3] && !p[2]); }
#else
  for (; n > 2; n /= 2) vn = odd_runs(v, vn, 3, n - !(n & 1));
  p = z_room(r, vn + sl + 3);
  p += sl;
  p[0] = 1;  rn = 1;
#endif
  if (vn <= PROD_BC) { Fi(vn, rn = mul_1_to(p, rn, v[i])); }
  else {
    lp t;
    sz tn;
    TMP_DECL;
    TMP_MARK;
    t = TMP_LIMBS(vn + 2);
    tn = prod_limbs(t, v, vn);
    an_copy(t + tn, p, rn);
    an_mul(p, t, tn, t + tn, rn);
    rn = an_norm(p, tn + rn);
    TMP_FREE;
  }
  if (sb) {
    limb c = p[rn - 1] >> (LB - sb);
    if (rn <= 4) {
      for (i = rn - 1; i > 0; i--)
        p[i] = (p[i] << sb) | (p[i - 1] >> (LB - sb));
      p[0] <<= sb;
    } else an_lshift(p, p, rn, sb);
    if (c) p[rn++] = c;
  }
  an_zero(p - sl, sl);
  r->n = (ptrdiff_t) (rn + sl);
}

static void oddfac(az_ptr r, u64 n, const primes * ps) {
  u64 ns[64];
  int m = 0;
  sz room, rn, sn;
  lp x, y, sw;
  pack k;
  TMP_DECL;
  while (n > FAC_DIRECT) { ns[m++] = n;  n /= 2; }
  oddfac_direct(r, n, 0);
  if (!m) return;
  room = fac_limbs(ns[0]);
  TMP_MARK;
  x = TMP_LIMBS(room);
  sw = TMP_LIMBS(room);
  y = z_need(r, room);
  k.v = TMP_LIMBS(primes_upto(ps, ns[0]) + 2);
  k.n = 0;  k.acc = 1;
  rn = ZN(r);
  while (m--) {
    sz kn;
    an_sqr(x, y, rn);
    rn = an_norm(x, 2 * rn);
    swing_pack(&k, ps, ns[m]);
    kn = pack_end(&k);
    sn = prod_limbs(sw, k.v, kn);
    k.n = 0;
    if (rn >= sn) an_mul(y, x, rn, sw, sn);
    else an_mul(y, sw, sn, x, rn);
    rn = an_norm(y, rn + sn);
  }
  r->n = (ptrdiff_t) rn;
  TMP_FREE;
}

void az_fac_u64(az_ptr r, u64 n) {
  primes ps;
  if (n <= 20) { az_set_u64(r, FAC[n]);  return; }
  if (n <= FAC_DIRECT) {
    oddfac_direct(r, n, n - (u64) arb_popc64(n));  return;
  }
  sieve(&ps, n);
  oddfac(r, n, &ps);
  primes_free(&ps);
  az_mul_2exp(r, r, n - (u64) arb_popc64(n));
}

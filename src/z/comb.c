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

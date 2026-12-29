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

#ifndef ARB_Q_H
#define ARB_Q_H

#include "z/z.h"

#define QN(q) (&(q)->num)
#define QD(q) (&(q)->den)
#define QONE(x) ((x)->n == 1 && (x)->d[0] == 1)

#if LB == 64 && ARB_DLIMB
#define ARB_Q1 1
#else
#define ARB_Q1 0
#endif

/*  h < d.  */
static INLINE limb q_div21(limb * r, limb h, limb l, limb d) {
#if ARB_X64 && LB == 64
  limb q, m;
  __asm__("divq %4" : "=a" (q), "=d" (m) : "0" (l), "1" (h), "r" (d));
  *r = m;
  return q;
#elif ARB_DLIMB
  dlimb x = (dlimb) h << LB | l;
  *r = (limb) (x % d);
  return (limb) (x / d);
#else
  limb q = 0;
  int i;
  for (i = LB - 1; i >= 0; i--) {
    limb b = h >> (LB - 1);
    h = (h << 1) | ((l >> i) & 1);
    if (b || h >= d) { h -= d;  q |= (limb) 1 << i; }
  }
  *r = h;
  return q;
#endif
}

/*  a, b not 0.  */
static INLINE limb q_gcd11(limb a, limb b) {
  int s = arb_ctz(a | b);
  return an_gcd_11(a >> arb_ctz(a), b >> arb_ctz(b)) << s;
}

/*  b not 0.  */
static INLINE limb q_gcd1(limb a, limb b) {
  if (!a) return b;
  if (b == 1 || a == 1) return 1;
  return q_gcd11(a, b);
}

static INLINE void q_set1(az_ptr x, limb v, int neg) {
  z_room(x, 1)[0] = v;
  x->n = !v ? 0 : neg ? -1 : 1;
}

static INLINE void q_set2(az_ptr x, limb h, limb l, int neg) {
  lp p = z_room(x, 2);
  sz n = h ? 2 : l != 0;
  p[0] = l;  p[1] = h;
  x->n = neg ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static INLINE void q_one(az_ptr x) { z_room(x, 1)[0] = 1;  x->n = 1; }

static INLINE void q_zset(az_ptr r, az_srcptr a) {
  sz n = ZN(a);
  lp p = z_room(r, n);
  if (n <= 8) z_copy_few(p, a->d, n);
  else z_copy(p, a->d, n);
  r->n = a->n;
}

#if ARB_Q1
static INLINE dlimb q_ld2(clp p, sz n) {
  return n >= 2 ? (dlimb) p[1] << LB | p[0] : n ? p[0] : 0;
}

static INLINE int q_ctz2(dlimb x) {
  limb l = (limb) x;
  return l ? arb_ctz(l) : LB + arb_ctz((limb) (x >> LB));
}

/*  a, b not 0.  */
static INLINE dlimb q_gcd2(dlimb a, dlimb b) {
  int za = q_ctz2(a), zb = q_ctz2(b);
  limb g[2];
  a >>= za;  b >>= zb;
  if (!(a >> LB) && !(b >> LB))
    return (dlimb) an_gcd_11((limb) a, (limb) b) << MIN(za, zb);
  an_gcd_22(g, (limb) (a >> LB), (limb) a, (limb) (b >> LB), (limb) b);
  return ((dlimb) g[1] << LB | g[0]) << MIN(za, zb);
}

/*  g divides a.  */
static INLINE dlimb q_divx2(dlimb a, dlimb g) {
  int z = q_ctz2(g);
  dlimb x;
  a >>= z;  g >>= z;
  if (!(a >> LB)) return (limb) a / (limb) g;
  x = arb_binv((limb) g);
  x *= 2 - g * x;
  return a * x;
}

static INLINE void q_setd(az_ptr x, dlimb v, int neg) {
  q_set2(x, (limb) (v >> LB), (limb) v, neg);
}
#endif

/*  r has an + bn limbs, apart from a and b.  */
static INLINE void q_mul(lp r, clp a, sz an, clp b, sz bn) {
  if (an < bn) { SWAP(clp, a, b);  SWAP(sz, an, bn); }
  if (bn == 1) r[an] = an_mul_1(r, a, an, b[0]);
  else an_mul(r, a, an, b, bn);
}

/*  a, b < p < 2^50, pi = 1 / p.  */
static INLINE u64 q_mulm(u64 a, u64 b, u64 p, double pi) {
  u64 r = a * b - (u64) ((double) a * (double) b * pi) * p;
  r += p & (0 - (r >> 63));
  return r - (p & (0 - (u64) (r >= p)));
}

/*  1 / a mod p, 0 < a < p, p < 2^63 prime.  */
u64 q_invm(u64 a, u64 p);
/*  x = the value mod m = p_0 ... p_{k-1} that is r_i mod p_i, p_i < 2^50.  */
void q_crt(az_ptr x, az_ptr m, const u64 * p, const u64 * r, sz k);
/*  Compares a e with b d, all positive and normalised.  */
int q_cmp_cross(clp a, sz an, clp d, sz dn, clp b, sz bn, clp e, sz en);
/*  d > 0.  Divides n and d by their gcd.  */
void q_reduce(az_ptr n, az_ptr d);

#endif

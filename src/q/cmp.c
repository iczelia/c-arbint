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

#include "q/q.h"

static INLINE sz nbits(clp a, sz n) { return n * LB - (sz) arb_clz(a[n - 1]); }

#if ARB_Q1
static INLINE limb top(clp a, sz n, int * inexact) {
  int c = arb_clz(a[n - 1]);
  limb t = a[n - 1] << c;
  *inexact = n > 1;
  if (c && n > 1) t |= a[n - 2] >> (LB - c);
  return t;
}

static INLINE int bound(dlimb * t, dlimb * u, clp a, sz an, clp e, sz en) {
  int ia, ie;
  limb x = top(a, an, &ia), y = top(e, en, &ie);
  dlimb p = (dlimb) x * y, q = p;
  if (ia) q += y;
  if (ie) q += x;
  q += (dlimb) (ia & ie);
  *t = p;  *u = q;
  return q < p;
}
#endif

static NOINLINE int cmp_exact(clp a, sz an, clp d, sz dn, clp b, sz bn, clp e,
                              sz en) {
  sz xn = an + en, yn = bn + dn;
  lp x, y;
  int c;
  TMP_DECL;
  TMP_MARK;
  x = TMP_LIMBS(xn);  y = TMP_LIMBS(yn);
  q_mul(x, a, an, e, en);  q_mul(y, b, bn, d, dn);
  xn = an_norm(x, xn);  yn = an_norm(y, yn);
  c = an_cmp2(x, xn, y, yn);
  TMP_FREE;
  return c;
}

static NOINLINE int cmp_near(clp a, sz an, clp d, sz dn, clp b, sz bn, clp e,
                             sz en, sd x) {
#if ARB_Q1
  dlimb t1, u1, t2, u2;
  if (!bound(&t1, &u1, a, an, e, en) && !bound(&t2, &u2, b, bn, d, dn)) {
    if (!x) {
      if (u1 <= t2) return -1;
      if (u2 <= t1) return 1;
    } else if (x > 0) {
      if (t1 >= (u2 >> 1) + (u2 & 1)) return 1;
      if (u1 <= t2 >> 1) return -1;
    } else {
      if (t2 >= (u1 >> 1) + (u1 & 1)) return -1;
      if (u2 <= t1 >> 1) return 1;
    }
  }
#else
  (void) x;
#endif
  return cmp_exact(a, an, d, dn, b, bn, e, en);
}

static INLINE int cross(clp a, sz an, clp d, sz dn, clp b, sz bn, clp e,
                        sz en) {
  sd x;
#if ARB_Q1
  if ((an | dn | bn | en) == 1) {
    dlimb p = (dlimb) a[0] * e[0], q = (dlimb) b[0] * d[0];
    return (p > q) - (p < q);
  }
#endif
  if (an + en > bn + dn + 1) return 1;
  if (bn + dn > an + en + 1) return -1;
  { limb h1, h2, l;
    sd k = (sd) (an + en) - (sd) (bn + dn);
    UMUL(h1, l, a[an - 1], e[en - 1]);
    UMUL(h2, l, b[bn - 1], d[dn - 1]);
    (void) l;
    if (!k) {
      if (h2 >= 3 && h1 <= h2 - 3) return -1;
      if (h1 >= 3 && h2 <= h1 - 3) return 1;
    } else if (k > 0) {
      if (h1 >= 2) return 1;
    } else if (h2 >= 2) return -1;
  }
  x = (sd) (nbits(a, an) + nbits(e, en)) - (sd) (nbits(b, bn) + nbits(d, dn));
  if (x > 1) return 1;
  if (x < -1) return -1;
  return cmp_near(a, an, d, dn, b, bn, e, en, x);
}

int q_cmp_cross(clp a, sz an, clp d, sz dn, clp b, sz bn, clp e, sz en) {
  return cross(a, an, d, dn, b, bn, e, en);
}

static const limb one = 1;

int aq_cmp(aq_srcptr a, aq_srcptr b) {
  ptrdiff_t as = QN(a)->n, bs = QN(b)->n;
  int sa = (as > 0) - (as < 0), sb = (bs > 0) - (bs < 0), c;
  az_srcptr ad = QD(a), bd = QD(b);
  if (sa != sb) return sa < sb ? -1 : 1;
  if (!sa) return 0;
  if (ad->n == 1 && bd->n == 1 && ad->d[0] == bd->d[0])
    return az_cmp(QN(a), QN(b));
  c = cross(QN(a)->d, (sz) (as * sa), ad->d, ZN(ad), QN(b)->d,
                  (sz) (bs * sb), bd->d, ZN(bd));
  return sa < 0 ? -c : c;
}

int aq_cmpabs(aq_srcptr a, aq_srcptr b) {
  sz an = ZN(QN(a)), bn = ZN(QN(b));
  if (!an || !bn) return (an != 0) - (bn != 0);
  return cross(QN(a)->d, an, QD(a)->d, ZN(QD(a)), QN(b)->d, bn,
                     QD(b)->d, ZN(QD(b)));
}

int aq_cmp_z(aq_srcptr a, az_srcptr b) {
  ptrdiff_t as = QN(a)->n, bs = b->n, dn = QD(a)->n;
  sz an, bn;
  int c;
  if ((as ^ bs) < 0 || !as || !bs) return (as > bs) - (as < bs);
  an = (sz) (as < 0 ? -as : as);  bn = (sz) (bs < 0 ? -bs : bs);
  if (an > bn + (sz) dn) return as < 0 ? -1 : 1;
  if (bn + (sz) dn >= an + 2) return as < 0 ? 1 : -1;
  if (dn == 1 && QD(a)->d[0] == 1) return az_cmp(QN(a), b);
  c = cross(QN(a)->d, an, QD(a)->d, (sz) dn, b->d, bn, &one, 1);
  return as < 0 ? -c : c;
}

static int cmp_nd(aq_srcptr a, u64 n, u64 d, int neg) {
  ptrdiff_t as = QN(a)->n;
  int sa = (as > 0) - (as < 0), sb = !n ? 0 : neg ? -1 : 1, c;
  limb t[2], s[2];
  sz tn, sn;
  if (!d) ARB_DIV0();
  if (sa != sb) return sa < sb ? -1 : 1;
  if (!sa) return 0;
  tn = z_u64(t, n);  sn = z_u64(s, d);
  c = cross(QN(a)->d, (sz) (as * sa), QD(a)->d, ZN(QD(a)), t, tn, s, sn);
  return sa < 0 ? -c : c;
}

int aq_cmp_u64(aq_srcptr a, u64 n, u64 d) { return cmp_nd(a, n, d, 0); }

int aq_cmp_i64(aq_srcptr a, i64 n, u64 d) {
  return cmp_nd(a, n < 0 ? -(u64) n : (u64) n, d, n < 0);
}

static NOINLINE int eq_rest(az_srcptr an, az_srcptr bn, az_srcptr ad,
                            az_srcptr bd) {
  sz n = ZN(an), i;
  Fi(n, if (an->d[i] != bn->d[i]) return 0);
  n = (sz) ad->n;
  Fi(n, if (ad->d[i] != bd->d[i]) return 0);
  return 1;
}

int aq_equal(aq_srcptr a, aq_srcptr b) {
  az_srcptr an = QN(a), bn = QN(b), ad = QD(a), bd = QD(b);
  if (an->n != bn->n) return 0;
  if (!an->n) return 1;
  if (an->d[0] != bn->d[0] || ad->n != bd->n) return 0;
  return eq_rest(an, bn, ad, bd);
}

void aq_floor(az_ptr r, aq_srcptr a) { az_fdiv_q(r, QN(a), QD(a)); }
void aq_ceil(az_ptr r, aq_srcptr a) { az_cdiv_q(r, QN(a), QD(a)); }
void aq_trunc(az_ptr r, aq_srcptr a) { az_tdiv_q(r, QN(a), QD(a)); }

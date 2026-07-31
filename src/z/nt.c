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

void az_gcd(az_ptr g, az_srcptr a, az_srcptr b) {
  sz an = ZN(a), bn = ZN(b), gn;
  lp t;
  TMP_DECL;
  if (!an) { az_abs(g, b);  return; }
  if (!bn) { az_abs(g, a);  return; }
  if (an == 1 && bn == 1) {
    limb x = a->d[0], y = b->d[0];
    int s = arb_ctz(x | y);
    x >>= arb_ctz(x);  y >>= arb_ctz(y);
    z_room(g, 1)[0] = an_gcd_11(x, y) << s;
    g->n = 1;
    return;
  }
  if (an == 2 && bn == 2) {
    limb a0 = a->d[0], a1 = a->d[1], b0 = b->d[0], b1 = b->d[1], r[2];
    int c, sa, sb;
    lp gp;
    sa = a0 ? arb_ctz(a0) : LB + arb_ctz(a1);
    sb = b0 ? arb_ctz(b0) : LB + arb_ctz(b1);
    c = MIN(sa, sb);
    if (sa >= LB) { a0 = a1 >> (sa - LB);  a1 = 0; }
    else if (sa) { a0 = (a0 >> sa) | (a1 << (LB - sa));  a1 >>= sa; }
    if (sb >= LB) { b0 = b1 >> (sb - LB);  b1 = 0; }
    else if (sb) { b0 = (b0 >> sb) | (b1 << (LB - sb));  b1 >>= sb; }
    if (a1 | b1) an_gcd_22(r, a1, a0, b1, b0);
    else { r[0] = an_gcd_11(a0, b0);  r[1] = 0; }
    if (c >= LB) { r[1] = r[0] << (c - LB);  r[0] = 0; }
    else if (c) { r[1] = (r[1] << c) | (r[0] >> (LB - c));  r[0] <<= c; }
    gp = z_room(g, 2);
    gp[0] = r[0];  gp[1] = r[1];
    g->n = r[1] ? 2 : 1;
    return;
  }
  if (an == 1 || bn == 1) {
    limb x = bn == 1 ? an_gcd_1(a->d, an, b->d[0]) :
                       an_gcd_1(b->d, bn, a->d[0]);
    z_room(g, 1)[0] = x;
    g->n = 1;
    return;
  }
  TMP_MARK;
  t = TMP_LIMBS(MAX(an, bn) + 1);
  gn = an_gcd(t, a->d, an, b->d, bn);
  z_setmag(g, t, gn, 0);
  TMP_FREE;
}

u64 az_gcd_u64(az_ptr g, az_srcptr a, u64 b) {
  sz an = ZN(a);
  u64 r;
  if (!b) {
    if (g) az_abs(g, a);
    return az_fits_u64(a) ||
        ZNEG(a) ? (an <= 64 / LB ? z_low64(a->d, an) : 0) : 0;
  }
#if LB == 64
  r = an ? an_gcd_1(a->d, an, b) : b;
#else
  { Z_U64(t, b);
    az_t gg;
    az_init(gg);
    az_gcd(gg, a, t);
    r = z_low64(gg->d, ZN(gg));
    az_clear(gg);
  }
#endif
  if (g) az_set_u64(g, r);
  return r;
}

void az_lcm(az_ptr r, az_srcptr a, az_srcptr b) {
  sz an = ZN(a), bn = ZN(b);
  if (!an || !bn) { r->n = 0;  return; }
  if (an < bn) { az_srcptr t = a;  a = b;  b = t;  SWAP(sz, an, bn); }
  if (bn == 1) {
    limb y = b->d[0], q;
    lp rp;
    if (an == 1) {
      limb x = a->d[0], h, l;
      int s = arb_ctz(x | y);
      q = y / (an_gcd_11(x >> arb_ctz(x), y >> arb_ctz(y)) << s);
      UMUL(h, l, x, q);
      rp = z_room(r, 2);
      rp[0] = l;  rp[1] = h;
      r->n = h ? 2 : 1;
      return;
    }
    q = y / an_gcd_1(a->d, an, y);
    rp = z_need(r, an + 1);
    rp[an] = an_mul_1(rp, a->d, an, q);
    r->n = (ptrdiff_t) (an + (rp[an] != 0));
    return;
  }
  { sz gn, qn;
    lp gp, qp, pp;
    TMP_DECL;
    TMP_MARK;
    gp = TMP_LIMBS(an + 1);
    gn = an_gcd(gp, a->d, an, b->d, bn);
    if (gn == 1 && gp[0] == 1) { qp = a->d;  qn = an; }
    else {
      qp = TMP_LIMBS(an - gn + 1);
      an_divexact(qp, a->d, an, gp, gn);
      qn = an_norm(qp, an - gn + 1);
    }
    pp = TMP_LIMBS(qn + bn);
    if (qn >= bn) an_mul(pp, qp, qn, b->d, bn);
    else an_mul(pp, b->d, bn, qp, qn);
    z_setmag(r, pp, qn + bn, 0);
    TMP_FREE;
  }
}

void az_lcm_u64(az_ptr r, az_srcptr a, u64 b) {
  Z_U64(t, b);
  az_lcm(r, a, t);
}

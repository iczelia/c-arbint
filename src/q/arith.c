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

#define INV_FEW 8

static const limb one = 1;

static INLINE int is1(clp a, sz n) { return n == 1 && a[0] == 1; }

static INLINE void set_zero(aq_ptr r) { QN(r)->n = 0;  q_one(QD(r)); }

#if ARB_Q1
static void gcd2x2(dlimb * g, dlimb a, dlimb b, dlimb c, dlimb d) {
  int za = q_ctz2(a), zb = q_ctz2(b), zc = q_ctz2(c), zd = q_ctz2(d);
  limb x[8], h[4];
  a >>= za;  b >>= zb;  c >>= zc;  d >>= zd;
  x[0] = (limb) a;  x[1] = (limb) (a >> LB);  x[2] = (limb) b;
  x[3] = (limb) (b >> LB);  x[4] = (limb) c;  x[5] = (limb) (c >> LB);
  x[6] = (limb) d;  x[7] = (limb) (d >> LB);
  an_gcd_22x2(h, x);
  g[0] = ((dlimb) h[1] << LB | h[0]) << MIN(za, zb);
  g[1] = ((dlimb) h[3] << LB | h[2]) << MIN(zc, zd);
}

static INLINE void mul2(lp r, dlimb a, dlimb b) {
  limb a0 = (limb) a, a1 = (limb) (a >> LB), b0 = (limb) b,
       b1 = (limb) (b >> LB);
  dlimb lo = (dlimb) a0 * b0, m1 = (dlimb) a0 * b1, m2 = (dlimb) a1 * b0,
        hi = (dlimb) a1 * b1, t;
  r[0] = (limb) lo;
  t = (lo >> LB) + (limb) m1 + (limb) m2;
  r[1] = (limb) t;
  t = (t >> LB) + (m1 >> LB) + (m2 >> LB) + (limb) hi;
  r[2] = (limb) t;
  r[3] = (limb) ((t >> LB) + (hi >> LB));
}

static INLINE void set4(az_ptr x, dlimb a, dlimb b, int neg) {
  lp p = z_room(x, 4);
  sz n = 4;
  mul2(p, a, b);
  while (n && !p[n - 1]) n--;
  x->n = neg ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static INLINE sz st2(lp p, dlimb x) {
  p[0] = (limb) x;  p[1] = (limb) (x >> LB);
  return p[1] ? 2 : 1;
}
#endif

/*  g has max(an, bn) + 1 limbs.  */
static sz gcd_any(lp g, clp a, sz an, clp b, sz bn) {
  if (an == 1 || bn == 1) {
    g[0] = an == 1 ? an_gcd_1(b, bn, a[0]) : an_gcd_1(a, an, b[0]);
    return 1;
  }
#if ARB_Q1
  if (an == 2 && bn == 2) return st2(g, q_gcd2(q_ld2(a, 2), q_ld2(b, 2)));
  if (an == 2 || bn == 2) {
    limb q[8], m[2];
    TMP_DECL;
    lp w = q;
    if (an == 2) { SWAP(clp, a, b);  SWAP(sz, an, bn); }
    if (an > 9) { TMP_MARK;  w = TMP_LIMBS(an - 1); }
    an_tdiv_qr(w, m, a, an, b, 2);
    if (an > 9) TMP_FREE;
    if (!(m[0] | m[1])) { g[0] = b[0];  g[1] = b[1];  return 2; }
    return st2(g, q_gcd2(q_ld2(m, 2), q_ld2(b, 2)));
  }
#endif
  return an_gcd(g, (lp) a, an, (lp) b, bn);
}

static INLINE sz cut(lp q, clp a, sz an, clp g, sz gn) {
  if (gn == 1) an_divexact_1(q, a, an, g[0]);
#if ARB_Q1
  else if (an == 2) return st2(q, q_divx2(q_ld2(a, 2), q_ld2(g, 2)));
#endif
  else an_divexact(q, a, an, g, gn);
  return an_norm(q, an - gn + 1);
}

/*  r has max(an, bn) + 1 limbs and may be a or b.  */
static sd sadd(lp r, clp a, sz an, int sa, clp b, sz bn, int sb) {
  sz n;
  if (an < bn || (an == bn && sa != sb && an_cmp(a, b, an) < 0)) {
    SWAP(clp, a, b);  SWAP(sz, an, bn);  SWAP(int, sa, sb);
  }
  if (sa == sb) {
    limb c = an_add(r, a, an, b, bn);
    r[an] = c;
    n = an + (sz) c;
  } else {
    an_sub(r, a, an, b, bn);
    n = an_norm(r, an);
  }
  return sa ? -(sd) n : (sd) n;
}

#if ARB_Q1
static NOINLINE void add_11(aq_ptr r, limb n1, limb d1, int s1, limb n2,
                            limb d2, int s2) {
  limb g = 1, t1 = d1, t2 = d2, c = 0, h, l, m;
  dlimb x, y;
  lp p;
  sz n;
  int neg = s1;
  if (d1 == d2) { g = d1;  t1 = t2 = 1; }
  else if (d1 != 1 && d2 != 1) {
    g = q_gcd11(d1, d2);
    if (g != 1) { t1 = d1 / g;  t2 = d2 / g; }
  }
  x = (dlimb) n1 * t2;  y = (dlimb) n2 * t1;
  if (s1 == s2) { y += x;  c = y < x;  x = y; }
  else if (x >= y) x -= y;
  else { x = y - x;  neg = s2; }
  if (!x && !c) { set_zero(r);  return; }
  h = (limb) (x >> LB);  l = (limb) x;
  if (g != 1) {
    limb g2;
    q_div21(&m, c, h, g);
    q_div21(&m, m, l, g);
    g2 = m ? q_gcd11(m, g) : g;
    if (g2 != 1) {
      h = q_div21(&m, c, h, g2);
      l = q_div21(&m, m, l, g2);
      c = 0;
      d1 /= g2;
    }
  }
  p = z_room(QN(r), 3);
  p[0] = l;  p[1] = h;  p[2] = c;
  n = c ? 3 : h ? 2 : 1;
  QN(r)->n = neg ? -(ptrdiff_t) n : (ptrdiff_t) n;
  x = (dlimb) d1 * t2;
  q_set2(QD(r), (limb) (x >> LB), (limb) x, 0);
}

static NOINLINE void mul_11(aq_ptr r, limb n1, limb d1, limb n2, limb d2,
                            int neg) {
  dlimb x;
  int k1 = d2 != 1 && n1 != 1, k2 = d1 != 1 && n2 != 1;
  limb g1 = 1, g2 = 1;
  if (k1 && k2) {
    limb g[2];
    int z1 = arb_ctz(n1 | d2), z2 = arb_ctz(n2 | d1);
    an_gcd_11x2(g, n1 >> arb_ctz(n1), d2 >> arb_ctz(d2), n2 >> arb_ctz(n2),
                d1 >> arb_ctz(d1));
    g1 = g[0] << z1;  g2 = g[1] << z2;
  } else if (k1) g1 = q_gcd11(n1, d2);
  else if (k2) g2 = q_gcd11(n2, d1);
  if (g1 != 1) { n1 /= g1;  d2 /= g1; }
  if (g2 != 1) { n2 /= g2;  d1 /= g2; }
  x = (dlimb) n1 * n2;
  q_set2(QN(r), (limb) (x >> LB), (limb) x, neg);
  x = (dlimb) d1 * d2;
  q_set2(QD(r), (limb) (x >> LB), (limb) x, 0);
}
#endif

#if ARB_Q1
static NOINLINE void mul_22(aq_ptr r, dlimb n1, dlimb d1, dlimb n2, dlimb d2,
                            int neg) {
  int k1 = n1 != 1 && d2 != 1, k2 = n2 != 1 && d1 != 1;
  dlimb g[2];
  g[0] = g[1] = 1;
  if (k1 && k2) gcd2x2(g, n1, d2, n2, d1);
  else if (k1) g[0] = q_gcd2(n1, d2);
  else if (k2) g[1] = q_gcd2(n2, d1);
  if (g[0] != 1) { n1 = q_divx2(n1, g[0]);  d2 = q_divx2(d2, g[0]); }
  if (g[1] != 1) { n2 = q_divx2(n2, g[1]);  d1 = q_divx2(d1, g[1]); }
  set4(QN(r), n1, n2, neg);
  set4(QD(r), d1, d2, 0);
}
#endif

/*  s1 n1 / d1 + s2 n2 / d2, n1 and n2 not 0.  */
static NOINLINE void aors_gen(aq_ptr r, clp n1, sz n1n, int s1, clp d1,
                              sz d1n, clp n2, sz n2n, int s2, clp d2, sz d2n) {
  sz xn, en, gn, t1n, t2n;
  sd xs;
  lp x, e, g;
  clp t1, t2;
  TMP_DECL;
  TMP_MARK;
  if (is1(d2, d2n) || is1(d1, d1n)) {
    if (is1(d1, d1n)) {
      SWAP(clp, n1, n2);  SWAP(sz, n1n, n2n);  SWAP(int, s1, s2);
      SWAP(clp, d1, d2);  SWAP(sz, d1n, d2n);
    }
    xn = MAX(n1n, n2n + d1n) + 1;
    x = TMP_LIMBS(xn);
    q_mul(x, n2, n2n, d1, d1n);
    xs = sadd(x, x, an_norm(x, n2n + d1n), s2, n1, n1n, s1);
    e = (lp) d1;  en = d1n;
    goto out;
  }
  if (d1n == d2n && an_cmp(d1, d2, d1n) == 0) {
    g = (lp) d1;  gn = d1n;
    t1 = t2 = &one;  t1n = t2n = 1;
    x = TMP_LIMBS(MAX(n1n, n2n) + 1);
    xs = sadd(x, n1, n1n, s1, n2, n2n, s2);
  } else {
    g = TMP_LIMBS(MAX(d1n, d2n) + 1);
    gn = gcd_any(g, d1, d1n, d2, d2n);
    if (gn == 1 && g[0] == 1) {
      t1 = d1;  t1n = d1n;  t2 = d2;  t2n = d2n;
    } else {
      lp u = TMP_LIMBS(d1n), v = TMP_LIMBS(d2n);
      t1n = cut(u, d1, d1n, g, gn);  t2n = cut(v, d2, d2n, g, gn);
      t1 = u;  t2 = v;
    }
    { sz an = n1n + t2n, bn = n2n + t1n;
      lp y = TMP_LIMBS(bn);
      x = TMP_LIMBS(MAX(an, bn) + 1);
      q_mul(x, n1, n1n, t2, t2n);  q_mul(y, n2, n2n, t1, t1n);
      xs = sadd(x, x, an_norm(x, an), s1, y, an_norm(y, bn), s2);
    }
  }
  if (!xs) { TMP_FREE;  set_zero(r);  return; }
  xn = (sz) ABS(xs);
  if (gn > 1 || g[0] != 1) {
    lp h = TMP_LIMBS(MAX(xn, gn) + 1);
    sz hn = gcd_any(h, x, xn, g, gn);
    if (hn > 1 || h[0] != 1) {
      lp w = TMP_LIMBS(d1n);
      xn = cut(x, x, xn, h, hn);
      xs = xs < 0 ? -(sd) xn : (sd) xn;
      d1n = cut(w, d1, d1n, h, hn);
      d1 = w;
    }
  }
  en = d1n + t2n;
  e = TMP_LIMBS(en);
  q_mul(e, d1, d1n, t2, t2n);
out:
  z_setmag(QN(r), x, (sz) ABS(xs), xs < 0);
  if (QD(r)->d != e) z_setmag(QD(r), e, en, 0);
  TMP_FREE;
}

static INLINE void aors(aq_ptr r, aq_srcptr a, aq_srcptr b, int flip) {
  ptrdiff_t as = QN(a)->n, bs = QN(b)->n;
  az_srcptr ad = QD(a), bd = QD(b);
  if (!bs) { aq_set(r, a);  return; }
  if (!as) {
    aq_set(r, b);
    if (flip) QN(r)->n = -QN(r)->n;
    return;
  }
#if ARB_Q1
  if ((as == 1 || as == -1) && (bs == 1 || bs == -1) && ad->n == 1 &&
      bd->n == 1) {
    add_11(r, QN(a)->d[0], ad->d[0], as < 0, QN(b)->d[0], bd->d[0],
           (bs < 0) ^ flip);
    return;
  }
#endif
  if (ad->n == 1 && bd->n == 1 && ad->d[0] == 1 && bd->d[0] == 1) {
    if (flip) az_sub(QN(r), QN(a), QN(b));
    else az_add(QN(r), QN(a), QN(b));
    q_one(QD(r));
    return;
  }
  aors_gen(r, QN(a)->d, ZN(QN(a)), as < 0, ad->d, ZN(ad), QN(b)->d,
           ZN(QN(b)), (bs < 0) ^ flip, bd->d, ZN(bd));
}

void aq_add(aq_ptr r, aq_srcptr a, aq_srcptr b) { aors(r, a, b, 0); }
void aq_sub(aq_ptr r, aq_srcptr a, aq_srcptr b) { aors(r, a, b, 1); }

static void aors_z(aq_ptr r, aq_srcptr a, az_srcptr b, int flip) {
  ptrdiff_t as = QN(a)->n, bs = b->n;
  if (!bs) { aq_set(r, a);  return; }
  if (!as || QONE(QD(a))) {
    if (flip) az_sub(QN(r), QN(a), b);
    else az_add(QN(r), QN(a), b);
    q_one(QD(r));
    return;
  }
  aors_gen(r, QN(a)->d, ZN(QN(a)), as < 0, QD(a)->d, ZN(QD(a)), b->d, ZN(b),
           (bs < 0) ^ flip, &one, 1);
}

void aq_add_z(aq_ptr r, aq_srcptr a, az_srcptr b) { aors_z(r, a, b, 0); }
void aq_sub_z(aq_ptr r, aq_srcptr a, az_srcptr b) { aors_z(r, a, b, 1); }

/*  n1 n2 / (d1 d2) with n1 / d1 and n2 / d2 reduced, none 0.  */
static NOINLINE void mul_gen(aq_ptr r, clp n1, sz n1n, clp d1, sz d1n,
                             clp n2, sz n2n, clp d2, sz d2n, int neg) {
  sz m = MAX(MAX(n1n, n2n), MAX(d1n, d2n)) + 1, gn, xn, en;
  lp g, x, e;
  TMP_DECL;
  TMP_MARK;
  g = TMP_LIMBS(m);
  if (!is1(n1, n1n) && !is1(d2, d2n)) {
    gn = gcd_any(g, n1, n1n, d2, d2n);
    if (gn > 1 || g[0] != 1) {
      lp u = TMP_LIMBS(n1n), v = TMP_LIMBS(d2n);
      n1n = cut(u, n1, n1n, g, gn);  d2n = cut(v, d2, d2n, g, gn);
      n1 = u;  d2 = v;
    }
  }
  if (!is1(n2, n2n) && !is1(d1, d1n)) {
    gn = gcd_any(g, n2, n2n, d1, d1n);
    if (gn > 1 || g[0] != 1) {
      lp u = TMP_LIMBS(n2n), v = TMP_LIMBS(d1n);
      n2n = cut(u, n2, n2n, g, gn);  d1n = cut(v, d1, d1n, g, gn);
      n2 = u;  d1 = v;
    }
  }
  xn = n1n + n2n;  en = d1n + d2n;
  x = TMP_LIMBS(xn);  e = TMP_LIMBS(en);
  q_mul(x, n1, n1n, n2, n2n);  q_mul(e, d1, d1n, d2, d2n);
  z_setmag(QN(r), x, xn, neg);
  z_setmag(QD(r), e, en, 0);
  TMP_FREE;
}

void aq_mul(aq_ptr r, aq_srcptr a, aq_srcptr b) {
  ptrdiff_t as = QN(a)->n, bs = QN(b)->n;
  az_srcptr ad = QD(a), bd = QD(b);
  if (!as || !bs) { set_zero(r);  return; }
  if (a == b) { aq_sqr(r, a);  return; }
#if ARB_Q1
  if ((as == 1 || as == -1) && (bs == 1 || bs == -1) && ad->n == 1 &&
      bd->n == 1) {
    mul_11(r, QN(a)->d[0], ad->d[0], QN(b)->d[0], bd->d[0], (as ^ bs) < 0);
    return;
  }
  if ((size_t) (as + 2) <= 4 && (size_t) (bs + 2) <= 4 && ad->n <= 2 &&
      bd->n <= 2) {
    mul_22(r, q_ld2(QN(a)->d, ZN(QN(a))), q_ld2(ad->d, ZN(ad)),
           q_ld2(QN(b)->d, ZN(QN(b))), q_ld2(bd->d, ZN(bd)), (as ^ bs) < 0);
    return;
  }
#endif
  if (QONE(ad) && QONE(bd)) {
    az_mul(QN(r), QN(a), QN(b));
    q_one(QD(r));
    return;
  }
  mul_gen(r, QN(a)->d, ZN(QN(a)), ad->d, ZN(ad), QN(b)->d, ZN(QN(b)), bd->d,
          ZN(bd), (as ^ bs) < 0);
}

void aq_div(aq_ptr r, aq_srcptr a, aq_srcptr b) {
  ptrdiff_t as = QN(a)->n, bs = QN(b)->n;
  az_srcptr ad = QD(a), bd = QD(b);
  if (!bs) ARB_DIV0();
  if (!as) { set_zero(r);  return; }
  if (a == b) { az_set_u64(QN(r), 1);  q_one(QD(r));  return; }
#if ARB_Q1
  if ((as == 1 || as == -1) && (bs == 1 || bs == -1) && ad->n == 1 &&
      bd->n == 1) {
    mul_11(r, QN(a)->d[0], ad->d[0], bd->d[0], QN(b)->d[0], (as ^ bs) < 0);
    return;
  }
  if ((size_t) (as + 2) <= 4 && (size_t) (bs + 2) <= 4 && ad->n <= 2 &&
      bd->n <= 2) {
    mul_22(r, q_ld2(QN(a)->d, ZN(QN(a))), q_ld2(ad->d, ZN(ad)),
           q_ld2(bd->d, ZN(bd)), q_ld2(QN(b)->d, ZN(QN(b))), (as ^ bs) < 0);
    return;
  }
#endif
  mul_gen(r, QN(a)->d, ZN(QN(a)), ad->d, ZN(ad), bd->d, ZN(bd), QN(b)->d,
          ZN(QN(b)), (as ^ bs) < 0);
}

void aq_mul_z(aq_ptr r, aq_srcptr a, az_srcptr b) {
  ptrdiff_t as = QN(a)->n, bs = b->n;
  if (!as || !bs) { set_zero(r);  return; }
  if (QONE(QD(a))) { az_mul(QN(r), QN(a), b);  q_one(QD(r));  return; }
  mul_gen(r, QN(a)->d, ZN(QN(a)), QD(a)->d, ZN(QD(a)), b->d, ZN(b), &one, 1,
          (as ^ bs) < 0);
}

void aq_div_z(aq_ptr r, aq_srcptr a, az_srcptr b) {
  ptrdiff_t as = QN(a)->n, bs = b->n;
  if (!bs) ARB_DIV0();
  if (!as) { set_zero(r);  return; }
  mul_gen(r, QN(a)->d, ZN(QN(a)), QD(a)->d, ZN(QD(a)), &one, 1, b->d, ZN(b),
          (as ^ bs) < 0);
}

void aq_mul_i64(aq_ptr r, aq_srcptr a, i64 b) {
  Z_U64(t, b < 0 ? -(u64) b : (u64) b);
  if (b < 0) t->n = -t->n;
  aq_mul_z(r, a, t);
}

void aq_sqr(aq_ptr r, aq_srcptr a) {
  az_sqr(QN(r), QN(a));
  az_sqr(QD(r), QD(a));
}

static NOINLINE void inv_copy(aq_ptr r, aq_srcptr a, sz nn, sz dn, int neg) {
  lp p = z_room(QN(r), dn), q = z_room(QD(r), nn);
  z_copy(p, QD(a)->d, dn);  z_copy(q, QN(a)->d, nn);
  QN(r)->n = neg ? -(int32_t) dn : (int32_t) dn;
  QD(r)->n = (int32_t) nn;
}

static NOINLINE void inv_mid(aq_ptr r, aq_srcptr a, sz nn, sz dn, int neg) {
  z_copyb(QN(r)->d, QD(a)->d, dn);  z_copyb(QD(r)->d, QN(a)->d, nn);
  QN(r)->n = neg ? -(int32_t) dn : (int32_t) dn;
  QD(r)->n = (int32_t) nn;
}

void aq_inv(aq_ptr r, aq_srcptr a) {
  int neg = ZNEG(QN(a));
  sz nn, dn;
  lp p, q;
  if (!QN(a)->n) ARB_DIV0();
  if (r == a) {
    az_struct t = r->num;
    r->num = r->den;  r->den = t;
    QD(r)->n = (int32_t) ZN(QD(r));
    if (neg) QN(r)->n = -QN(r)->n;
    return;
  }
  nn = ZN(QN(a));  dn = ZN(QD(a));
  if (QN(r)->cap < (size_t) dn || QD(r)->cap < (size_t) nn ||
      MAX(nn, dn) >= Z_COPY) {
    inv_copy(r, a, nn, dn, neg);
    return;
  }
  if (MAX(nn, dn) > INV_FEW) { inv_mid(r, a, nn, dn, neg);  return; }
  p = QN(r)->d;  q = QD(r)->d;
  z_copy_few(p, QD(a)->d, dn);  z_copy_few(q, QN(a)->d, nn);
  QN(r)->n = neg ? -(int32_t) dn : (int32_t) dn;
  QD(r)->n = (int32_t) nn;
}

void aq_neg(aq_ptr r, aq_srcptr a) { aq_set(r, a);  QN(r)->n = -QN(r)->n; }

void aq_abs(aq_ptr r, aq_srcptr a) {
  aq_set(r, a);
  QN(r)->n = (ptrdiff_t) ZN(QN(r));
}

static void addmul(aq_ptr r, aq_srcptr a, aq_srcptr b, int flip) {
  aq_t t;
  aq_init(t);
  aq_mul(t, a, b);
  aors(r, r, t, flip);
  aq_clear(t);
}

void aq_addmul(aq_ptr r, aq_srcptr a, aq_srcptr b) { addmul(r, a, b, 0); }
void aq_submul(aq_ptr r, aq_srcptr a, aq_srcptr b) { addmul(r, a, b, 1); }

static void mord(az_ptr ld, az_srcptr ls, az_ptr rd, az_srcptr rs, u64 k) {
  sz rn = ZN(rs), ln = ZN(ls), w = 0, qn, on, i;
  unsigned b;
  ptrdiff_t rsg = rs->n, lsg = ls->n;
  clp p = rs->d;
  lp q, o;
  u64 z = 0;
  if (p[0] & 1) {
    if (rd != rs) {
      q = z_need(rd, rn);
      if (rn <= 8) z_copy_few(q, rs->d, rn);  else z_copy(q, rs->d, rn);
      rd->n = rsg;
    }
  } else {
    while (!p[w]) w++;
    z = MIN((u64) w * LB + (u64) arb_ctz(p[w]), k);
    w = (sz) (z / LB);  b = (unsigned) (z % LB);  qn = rn - w;
    q = z_need(rd, qn);  p = rs->d + w;
    if (!b) memmove(q, p, (size_t) qn * sizeof (limb));
    else if (qn <= 4) {
      Fi(qn - 1, q[i] = p[i] >> b | p[i + 1] << (LB - b));
      q[qn - 1] = p[qn - 1] >> b;
    } else an_rshift(q, p, qn, b);
    if (b) qn -= !q[qn - 1];
    rd->n = rsg < 0 ? -(ptrdiff_t) qn : (ptrdiff_t) qn;
  }
  k -= z;  w = (sz) (k / LB);  b = (unsigned) (k % LB);  on = ln + w;
  o = z_need(ld, on + 1);  p = ls->d;
  if (!b) {
    if (ld != ls && ln <= 8) z_copy_few(o + w, p, ln);
    else if (ld != ls) z_copy(o + w, p, ln);
    else if (w) memmove(o + w, p, (size_t) ln * sizeof (limb));
  } else if (ln <= 4) {
    o[on] = p[ln - 1] >> (LB - b);
    for (i = ln - 1; i > 0; i--) o[w + i] = p[i] << b | p[i - 1] >> (LB - b);
    o[w] = p[0] << b;
  } else o[on] = an_lshift(o + w, p, ln, b);
  if (b) on += o[on] != 0;
  an_zero(o, w);
  ld->n = lsg < 0 ? -(ptrdiff_t) on : (ptrdiff_t) on;
}

void aq_mul_2exp(aq_ptr r, aq_srcptr a, u64 k) {
  if (!QN(a)->n) { set_zero(r);  return; }
  mord(QN(r), QN(a), QD(r), QD(a), k);
}

void aq_div_2exp(aq_ptr r, aq_srcptr a, u64 k) {
  if (!QN(a)->n) { set_zero(r);  return; }
  mord(QD(r), QD(a), QN(r), QN(a), k);
}

void aq_pow_i64(aq_ptr r, aq_srcptr a, i64 e) {
  u64 m = e < 0 ? -(u64) e : (u64) e;
  if (e < 0) { aq_inv(r, a);  a = r; }
  az_pow_u64(QN(r), QN(a), m);
  az_pow_u64(QD(r), QD(a), m);
}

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
#include <math.h>

#define CF_LEHMER 128
#define CF_WIN 4
#define CF_CMAX ((u64) 1 << 62)

/*  x >= y >= 0 below 2^62, the leading bits of a pair known to lie in
    [x - o, x + 1 + o) by [y - o, y + 1 + o).  Sets M to the magnitudes of
    the cofactors of the quotients it proves.  */
static int lehm(i64 x, i64 y, i64 o, u64 * M, limb * qs, int m) {
  i64 A = 1, B = 0, C = 0, D = 1, ea = 1 + o, ec = -o, eb = -o, ed = 1 + o;
  int j = 0;
  if (!o)
    while (j < m) {
      i64 yc = y + C, yd = y + D, q, r, w;
      if (yc <= 0 || yd <= 0) break;
      q = (i64) ((u64) x / (u64) y);  r = x - q * y;
      w = r + A - q * C;
      if (w < 0 || w >= yc) break;
      w = r + B - q * D;
      if (w < 0 || w >= yd) break;
      w = A - q * C;  A = C;  C = w;
      w = B - q * D;  B = D;  D = w;
      x = y;  y = r;
      qs[j++] = (limb) q;
    }
  else
    while (j < m) {
      i64 yc = y + ec, yd = y + ed, q, r, w;
      if (yc <= 0 || yd <= 0) break;
      q = (i64) ((u64) x / (u64) y);  r = x - q * y;
      w = r + ea - q * ec;
      if (w < 0 || w >= yc) break;
      w = r + eb - q * ed;
      if (w < 0 || w >= yd) break;
      w = ea - q * ec;  ea = ec;  ec = w;
      w = eb - q * ed;  eb = ed;  ed = w;
      w = A - q * C;  A = C;  C = w;
      w = B - q * D;  B = D;  D = w;
      x = y;  y = r;
      qs[j++] = (limb) q;
    }
  M[0] = (u64) (A < 0 ? -A : A);  M[1] = (u64) (B < 0 ? -B : B);
  M[2] = (u64) (C < 0 ? -C : C);  M[3] = (u64) (D < 0 ? -D : D);
  return j;
}

#if ARB_Q1
static INLINE dlimb ld_n(az_srcptr x) {
  return ZN(x) > 2 ? ~(dlimb) 0 : q_ld2(x->d, ZN(x));
}
#endif

void aq_height(az_ptr r, aq_srcptr a) {
  if (az_cmpabs(QN(a), QD(a)) > 0) az_abs(r, QN(a));
  else az_set(r, QD(a));
}

size_t aq_height_bits(aq_srcptr a) {
  size_t x = az_nbits(QN(a)), y = az_nbits(QD(a));
  return x > y ? x : y;
}

void aq_gcd(aq_ptr r, aq_srcptr a, aq_srcptr b) {
  az_t g;
  az_init(g);
  az_gcd(g, QN(a), QN(b));
  if (!g->n) { QN(r)->n = 0;  q_one(QD(r)); }
  else { az_lcm(QD(r), QD(a), QD(b));  az_swap(QN(r), g); }
  az_clear(g);
}

int aq_mod_z(az_ptr r, aq_srcptr a, az_srcptr m) {
  az_t t;
  int ok;
  if (!m->n) ARB_DIV0();
  az_init(t);
  ok = az_invert(t, QD(a), m);
  if (ok) { az_mul(t, t, QN(a));  az_mod(r, t, m); }
  az_clear(t);
  return ok;
}

/*  a = sg sa x, b = -sg sb x mod m, with a >= b once ordered.  */
typedef struct { lp a, b, sa, sb, q, t;  sz an, bn, cn, m;  int sg; } euc;

static void euc_order(euc * e) {
  if (e->an < e->bn || (e->an == e->bn && an_cmp(e->a, e->b, e->an) < 0)) {
    SWAP(lp, e->a, e->b);  SWAP(sz, e->an, e->bn);  SWAP(lp, e->sa, e->sb);
    e->sg = -e->sg;
  }
}

static void euc_step(euc * e) {
  sz qn = e->an - e->bn + 1, i, m = e->m;
  an_tdiv_qr(e->q, e->t, e->a, e->an, e->b, e->bn);
  an_copy(e->a, e->t, e->bn);
  e->an = an_norm(e->a, e->bn);
  qn = an_norm(e->q, qn);
  for (i = 0; i < qn; i++) {
    limb c = an_addmul_1(e->sa + i, e->sb, e->cn, e->q[i]);
    if (i + e->cn < m) an_add_1(e->sa + i + e->cn, e->sa + i + e->cn,
                                m - i - e->cn, c);
  }
  e->cn = MAX(an_norm(e->sa, m), an_norm(e->sb, m));
  if (!e->cn) e->cn = 1;
  SWAP(lp, e->a, e->b);  SWAP(sz, e->an, e->bn);  SWAP(lp, e->sa, e->sb);
  e->sg = -e->sg;
}

static int above(clp b, sz bn, az_srcptr N) {
  sz nn = ZN(N);
  return bn > nn || (bn == nn && an_cmp(b, N->d, nn) > 0);
}

static int recon_done(aq_ptr r, clp b, sz bn, clp s, sz sn, int neg,
                      az_srcptr D) {
  az_struct v;
  az_t g;
  int ok;
  sn = an_norm(s, sn);
  z_view(&v, s, sn, 0);
  if (!sn || az_cmp(&v, D) > 0) return 0;
  az_init(g);
  az_set_limbs(QN(r), b, bn, 0);
  az_gcd(g, QN(r), &v);
  ok = az_cmp_u64(g, 1) == 0;
  az_clear(g);
  if (!ok) return 0;
  if (neg) QN(r)->n = -QN(r)->n;
  az_set(QD(r), &v);
  return 1;
}

#if ARB_Q1
static INLINE dlimb dquot(dlimb r0, dlimb r1, dlimb * rem) {
  dlimb q = 1, t = r0 - r1;
  if (t < r1) { *rem = t;  return q; }
  t -= r1;
  if (t < r1) { *rem = t;  return 2; }
  t -= r1;
  if (t < r1) { *rem = t;  return 3; }
  t -= r1;
  if (t < r1) { *rem = t;  return 4; }
  if (!(r0 >> LB)) {
    q = (limb) r0 / (limb) r1;  *rem = (limb) r0 - (limb) q * (limb) r1;
    return q;
  }
  { int k = LB - arb_clz((limb) (r0 >> LB));
    limb x = (limb) (r0 >> k), y = (limb) (r1 >> k);
    if (y >= (limb) 1 << 20) {
      q = x / (y + 1);
      t = r0 - q * r1;
      while (t >= r1) { t -= r1;  q++; }
      *rem = t;
      return q;
    }
  }
  q = r0 / r1;
  *rem = r0 - q * r1;
  return q;
}

static int recon_2(aq_ptr r, dlimb x, dlimb m, dlimb n, dlimb d) {
  dlimb r0 = m, r1 = x, s0 = 0, s1 = 1, t;
  int sg = -1;
  limb qs[CF_LEHMER];
  while (r1 > n) {
    dlimb q;
    if (r0 >> (LB + 8)) {
      int e = 2 * LB - 62 - arb_clz((limb) (r0 >> LB));
      u64 M[4];
      int j = lehm((i64) (r0 >> e), (i64) (r1 >> e), 0, M, qs, CF_LEHMER);
      if (j) {
        dlimb a, b;
        if (j & 1) {
          a = (dlimb) M[1] * r1 - (dlimb) M[0] * r0;
          b = (dlimb) M[2] * r0 - (dlimb) M[3] * r1;
        } else {
          a = (dlimb) M[0] * r0 - (dlimb) M[1] * r1;
          b = (dlimb) M[3] * r1 - (dlimb) M[2] * r0;
        }
        if (b > n) {
          r0 = a;  r1 = b;
          a = (dlimb) M[0] * s0 + (dlimb) M[1] * s1;
          s1 = (dlimb) M[2] * s0 + (dlimb) M[3] * s1;  s0 = a;
          if (j & 1) sg = -sg;
          continue;
        }
      }
    }
    q = dquot(r0, r1, &t);
    r0 = r1;  r1 = t;
    t = s0 + q * s1;  s0 = s1;  s1 = t;
    sg = -sg;
  }
  if (s1 > d || !s1 || (r1 ? q_gcd2(r1, s1) : s1) != 1) return 0;
  q_setd(QN(r), r1, sg > 0);
  q_setd(QD(r), s1, 0);
  return 1;
}

static dlimb dsqrt(dlimb v) {
  dlimb r = (dlimb) sqrt((double) v);
  if (r) r = (r + v / r) >> 1;
  while (r * r > v) r--;
  while ((r + 1) * (r + 1) <= v) r++;
  return r;
}
#endif

#if ARB_Q1
static u64 isqrt64(u64 v) {
  u64 r = (u64) sqrt((double) v);
  while (r * r > v) r--;
  while ((r + 1) * (r + 1) <= v) r++;
  return r;
}

static int recon_1(aq_ptr r, limb x, limb m, limb n, limb d) {
  limb r0 = m, r1 = x, s0 = 0, s1 = 1, t;
  int sg = -1;
  x %= m;
  r1 = x;
  if (r1 <= n) { q_set1(QN(r), r1, 0);  q_one(QD(r));  return 1; }
  while (r1 > n) {
    limb q = 1;
    t = r0 - r1;
    if (t >= r1) {
      t -= r1;  q = 2;
      if (t >= r1) { q = r0 / r1;  t = r0 - q * r1; }
    }
    r0 = r1;  r1 = t;
    t = s0 + q * s1;  s0 = s1;  s1 = t;
    sg = -sg;
  }
  if (s1 > d || q_gcd1(r1, s1) != 1) return 0;
  q_set1(QN(r), r1, sg > 0);
  q_set1(QD(r), s1, 0);
  return 1;
}
#endif

#define RECON_HGCD 4

int aq_reconstruct2(aq_ptr r, az_srcptr x, az_srcptr m, az_srcptr N,
                    az_srcptr D) {
  sz n = ZN(m), Nn = ZN(N);
  euc e;
  az_t u;
  int ok;
  TMP_DECL;
  if (az_sgn(m) <= 0 || az_sgn(N) < 0 || az_sgn(D) < 0)
    arb_fatal("aq_reconstruct2: bad bounds");
  az_init(u);
  az_mod(u, x, m);
  if (!above(u->d, ZN(u), N)) {
    aq_set_z(r, u);
    az_clear(u);
    return 1;
  }
#if ARB_Q1
  if (n <= 2) {
    ok = recon_2(r, q_ld2(u->d, ZN(u)), q_ld2(m->d, n), ld_n(N), ld_n(D));
    az_clear(u);
    return ok;
  }
#endif
  TMP_MARK;
  e.m = n + 3;
  e.a = TMP_LIMBS(10 * e.m);  e.b = e.a + e.m;  e.sa = e.b + e.m;
  e.sb = e.sa + e.m;  e.q = e.sb + e.m;  e.t = e.q + e.m;
  an_zero(e.a, 4 * e.m);
  an_copy(e.a, m->d, n);  e.an = n;
  an_copy(e.b, u->d, ZN(u));  e.bn = ZN(u);
  e.sb[0] = 1;  e.cn = 1;  e.sg = -1;
  while (above(e.b, e.bn, N)) {
    if (e.bn + 1 >= e.an && e.an >= Nn + RECON_HGCD) {
      sz p = e.an / 3, need = 2 * (Nn + 1), nn;
      if (need > e.an) p = MAX(p, need - e.an);
      if (e.an - p > 2) {
        nn = an_hgcd_cof(e.a, e.b, e.an, p, e.sa, e.sb, &e.cn);
        if (nn) {
          e.an = an_norm(e.a, nn);  e.bn = an_norm(e.b, nn);
          euc_order(&e);
          continue;
        }
      }
    }
    if (e.bn + 1 >= e.an && e.bn >= Nn + 2 && e.an >= 2) {
      lp k = e.t + e.m, ka = k, kb = k + e.m, ksa = kb + e.m, ksb = ksa + e.m;
      sz an = e.an, bn = e.bn, cn = e.cn, nn;
      an_copy(ka, e.a, an);  an_copy(kb, e.b, bn);
      an_copy(ksa, e.sa, cn + 1);  an_copy(ksb, e.sb, cn + 1);
      if (bn < an) e.b[an - 1] = 0;
      nn = an_lehmer_cof(e.a, e.b, an, e.sa, e.sb, &e.cn);
      if (nn) {
        sz x1 = an_norm(e.a, nn), x2 = an_norm(e.b, nn);
        if (above(e.a, x1, N) && above(e.b, x2, N)) {
          e.an = x1;  e.bn = x2;
          euc_order(&e);
          continue;
        }
      }
      an_copy(e.a, ka, an);  an_copy(e.b, kb, bn);
      an_copy(e.sa, ksa, cn + 1);  an_copy(e.sb, ksb, cn + 1);
      if (cn + 1 < e.m) { e.sa[cn + 1] = 0;  e.sb[cn + 1] = 0; }
      e.an = an;  e.bn = bn;  e.cn = cn;
    }
    euc_step(&e);
  }
  ok = recon_done(r, e.b, e.bn, e.sb, e.m, e.sg > 0, D);
  TMP_FREE;
  az_clear(u);
  return ok;
}

int aq_reconstruct(aq_ptr r, az_srcptr x, az_srcptr m) {
  az_t N;
  int ok;
#if ARB_Q1
  if (m->n == 1) {
    limb v = m->d[0], n = isqrt64((v - 1) / 2), y;
    if ((size_t) (x->n + 1) <= 2) {
      y = x->n ? x->d[0] % v : 0;
      if (x->n < 0 && y) y = v - y;
    } else {
      az_t t;
      az_init(t);
      az_mod(t, x, m);
      y = t->n ? t->d[0] : 0;
      az_clear(t);
    }
    return recon_1(r, y, v, n, n);
  }
  if (m->n == 2 && (size_t) (x->n + 2) <= 4) {
    dlimb v = q_ld2(m->d, 2), n = dsqrt((v - 1) >> 1), y;
    y = q_ld2(x->d, ZN(x)) % v;
    if (x->n < 0 && y) y = v - y;
    if (y <= n) { q_setd(QN(r), y, 0);  q_one(QD(r));  return 1; }
    return recon_2(r, y, v, n, n);
  }
#endif
  az_init(N);
  az_sub_u64(N, m, 1);
  az_tdiv_q_2exp(N, N, 1);
  az_sqrt(N, N);
  ok = aq_reconstruct2(r, x, m, N, N);
  az_clear(N);
  return ok;
}

static void tops62(clp u, clp v, sz n, sz vn, i64 * x, i64 * y) {
  int s = arb_clz(u[n - 1] | (vn == n ? v[n - 1] : 0));
  limb uh = u[n - 1] << s, vh = vn == n ? v[n - 1] << s : 0;
  if (s && n >= 2) {
    uh |= u[n - 2] >> (LB - s);
    if (n - 1 < vn) vh |= v[n - 2] >> (LB - s);
  }
  *x = (i64) (uh >> 2);  *y = (i64) (vh >> 2);
}

/*  (u; v) = M (u; v) with M from j quotients, u and v of n limbs.  */
static void cf_apply(lp * up, lp * vp, sz n, const u64 * M, int j) {
  limb mu[4];
  if (j & 1) {
    mu[0] = M[2];  mu[1] = M[0];  mu[2] = M[3];  mu[3] = M[1];
    an_k.mat22(*vp, *vp, *up, n, mu);
    SWAP(lp, *up, *vp);
  } else {
    mu[0] = M[3];  mu[1] = M[1];  mu[2] = M[2];  mu[3] = M[0];
    an_k.mat22(*up, *up, *vp, n, mu);
  }
}

#define SK_BIG ((i64) 1 << 61)
#define SK_RING 128

typedef struct {
  az_struct * c;  size_t k;  az_ptr s;  i64 acc;  limb v[SK_RING];
  az_t l[SK_RING], t;
} sink;

static void sk_small(sink * sk, limb q, int neg) {
  sk->acc += neg ? -(i64) q : (i64) q;
  if (sk->acc > SK_BIG || sk->acc < -SK_BIG) {
    az_set_i64(sk->t, sk->acc);  az_add(sk->s, sk->s, sk->t);  sk->acc = 0;
  }
}

static void sk_put1(sink * sk, limb q) {
  if (sk->c) { q_set1(sk->c + sk->k++, q, 0);  return; }
  if (q < (limb) SK_BIG) {
    sk->v[sk->k % SK_RING] = q;  sk_small(sk, q, sk->k & 1);  sk->k++;
    return;
  }
  sk->v[sk->k % SK_RING] = 0;
  q_set1(sk->l[sk->k % SK_RING], q, 0);
  if (sk->k & 1) az_sub_u64(sk->s, sk->s, q);  else az_add_u64(sk->s, sk->s, q);
  sk->k++;
}

static void sk_putn(sink * sk, clp t, sz n) {
  az_ptr x;
  if (sk->c) { az_set_limbs(sk->c + sk->k++, t, (size_t) n, 0);  return; }
  if (n == 1) { sk_put1(sk, t[0]);  return; }
  x = sk->l[sk->k % SK_RING];
  sk->v[sk->k % SK_RING] = 0;
  az_set_limbs(x, t, (size_t) n, 0);
  if (sk->k & 1) az_sub(sk->s, sk->s, x);  else az_add(sk->s, sk->s, x);
  sk->k++;
}

static az_struct * sk_last(sink * sk) {
  limb q;
  if (sk->c) return sk->c + sk->k - 1;
  q = sk->v[(sk->k - 1) % SK_RING];
  if (!q) return sk->l[(sk->k - 1) % SK_RING];
  q_set1(sk->t, q, 0);
  return sk->t;
}

static void sk_drop(sink * sk) {
  limb q;
  az_ptr x;
  sk->k--;
  if (sk->c) return;
  q = sk->v[sk->k % SK_RING];
  if (q) { sk_small(sk, q, !(sk->k & 1));  return; }
  x = sk->l[sk->k % SK_RING];
  if (sk->k & 1) az_add(sk->s, sk->s, x);  else az_sub(sk->s, sk->s, x);
}

/*  u > v >= 0 with u of un limbs and room for un + 1 limbs in u and v.
    Appends the quotients of u / v to c while *k < kmax, leaving the last
    pair in u and v.  t has un + 1 limbs.  */
static void cf_run(sink * sk, size_t kmax, lp * up, sz * unp, lp * vp,
                   sz * vnp, lp t) {
  lp u = *up, v = *vp;
  sz un = *unp, vn = *vnp;
  limb qs[2 * CF_LEHMER];
  while (sk->k < kmax && vn) {
    i64 x, y;
    u64 M[4];
    int j, i, m = (int) MIN((size_t) CF_LEHMER, kmax - sk->k);
    if (un == 1) {
      limb a = u[0], b = v[0];
      while (sk->k < kmax && b) {
        limb q = a / b, r = a - q * b;
        sk_put1(sk, q);
        a = b;  b = r;
      }
      u[0] = a;  v[0] = b;  vn = b != 0;
      break;
    }
    tops62(u, v, un, vn, &x, &y);
    j = lehm(x, y, 0, M, qs, m);
    if (!j) {
      sz qn = un - vn + 1;
      an_tdiv_qr(t, u, u, un, v, vn);
      qn = an_norm(t, qn);
      sk_putn(sk, t, qn);
      un = an_norm(u, vn);
      SWAP(lp, u, v);  SWAP(sz, un, vn);
      continue;
    }
    if (vn < un) an_zero(v + vn, un - vn);
    if (un > CF_WIN && j < m) {
      limb w[2 * CF_WIN];
      lp wa = w, wb = w + CF_WIN;
      u64 N[4], P[4];
      int j2;
      an_copy(wa, u + un - CF_WIN, CF_WIN);
      an_copy(wb, v + un - CF_WIN, CF_WIN);
      cf_apply(&wa, &wb, CF_WIN, M, j);
      tops62(wa, wb, an_norm(wa, CF_WIN), CF_WIN, &x, &y);
      if (x < y) j2 = 0;
      else j2 = lehm(x, y, 1, N, qs + j, m - j);
      if (j2) {
        P[0] = N[0] * M[0] + N[1] * M[2];  P[1] = N[0] * M[1] + N[1] * M[3];
        P[2] = N[2] * M[0] + N[3] * M[2];  P[3] = N[2] * M[1] + N[3] * M[3];
        if ((P[0] | P[1] | P[2] | P[3]) < CF_CMAX &&
            N[0] < CF_CMAX >> 31 && N[1] < CF_CMAX >> 31 &&
            N[2] < CF_CMAX >> 31 && N[3] < CF_CMAX >> 31) {
          Fi(4, M[i] = P[i]);
          j += j2;
        }
      }
    }
    cf_apply(&u, &v, un, M, j);
    for (i = 0; i < j; i++) sk_put1(sk, qs[i]);
    un = an_norm(u, un);  vn = an_norm(v, un);
  }
  *up = u;  *vp = v;  *unp = un;  *vnp = vn;
}

#define CF_HGCD 500
#define CF_TERMS(n) (47 * (size_t) (n) + 160)

static void cf_big(sink * sk, size_t kmax, lp * up, sz * unp, lp * vp,
                   sz * vnp, lp t) {
  lp u = *up, v = *vp;
  sz un = *unp, vn = *vnp;
  while (vn && sk->k < kmax && un >= CF_HGCD && kmax - sk->k >= CF_TERMS(un)) {
    sz mn, nn, wn, i;
    lp m[4], w0, w1, s;
    int even;
    TMP_DECL;
    TMP_MARK;
    an_zero(v + vn, un - vn + 1);
    m[0] = TMP_LIMBS(4 * (un / 2 + 2) + 2 * (un / 2 + 4));
    Fi(3, m[i + 1] = m[i] + un / 2 + 2);
    w0 = m[3] + un / 2 + 2;  w1 = w0 + un / 2 + 4;
    nn = an_hgcd_mat(u, v, un, 0, m, &mn);
    if (!nn) {
      TMP_FREE;
      cf_run(sk, sk->k + 1, &u, &un, &v, &vn, t);
      continue;
    }
    even = an_cmp(m[0], m[1], mn) > 0;
    s = even ? m[1] : m[0];
    w0[mn] = an_lshift(w0, even ? m[0] : m[1], mn, 1);
    w0[mn] += an_add_n(w0, w0, s, mn);
    s = even ? m[3] : m[2];
    w1[mn] = an_lshift(w1, even ? m[2] : m[3], mn, 1);
    w1[mn] += an_add_n(w1, w1, s, mn);
    wn = mn + 1;
    { sz w1n = an_norm(w1, wn);
      wn = an_norm(w0, wn);
      cf_big(sk, sk->k + CF_TERMS(wn) + 1, &w0, &wn, &w1, &w1n, t);
    }
    sk_drop(sk);
    un = an_norm(u, nn);  vn = an_norm(v, nn);
    if (!even) { SWAP(lp, u, v);  SWAP(sz, un, vn); }
    if (un < vn || (un == vn && an_cmp(u, v, un) < 0)) {
      az_struct * q = sk_last(sk);
      sz qn = ZN(q), rn = vn + qn;
      if (qn == 1) t[un] = an_mul_1(t, u, un, q->d[0]);
      else q_mul(t, u, un, q->d, qn);
      rn = un + qn;
      t[rn] = an_add(t, t, rn, v, vn);
      rn = an_norm(t, rn + 1);
      an_copy(v, t, rn);
      SWAP(lp, u, v);  vn = un;  un = rn;
      sk_drop(sk);
    }
    TMP_FREE;
  }
  if (vn && sk->k < kmax) cf_run(sk, kmax, &u, &un, &v, &vn, t);
  *up = u;  *vp = v;  *unp = un;  *vnp = vn;
}

size_t aq_get_cfrac(az_struct * c, size_t n, aq_ptr rem, aq_srcptr x) {
  sink sk;
  az_t p, q;
  size_t k = 0;
  sz m, un, vn;
  lp u, v, t;
  TMP_DECL;
  if (!n) {
    if (rem) {
      if (QN(x)->n) aq_inv(rem, x);
      else { QN(rem)->n = 0;  q_one(QD(rem)); }
    }
    return 0;
  }
  az_inits(p, q, NULL);
  az_fdiv_qr(c, p, QN(x), QD(x));
  k = 1;
  if (!p->n || n == 1) {
    if (rem) {
      if (!p->n) { QN(rem)->n = 0;  q_one(QD(rem)); }
      else { az_set(q, QD(x));  az_swap(QN(rem), p);  az_swap(QD(rem), q); }
    }
    az_clears(p, q, NULL);
    return k;
  }
  TMP_MARK;
  m = ZN(QD(x)) + 1;
  u = TMP_LIMBS(3 * m);  v = u + m;  t = v + m;
  un = ZN(QD(x));  vn = ZN(p);
  an_copy(u, QD(x)->d, un);  an_copy(v, p->d, vn);
  sk.c = c;  sk.k = k;
  cf_big(&sk, n, &u, &un, &v, &vn, t);
  k = sk.k;
  if (rem) {
    if (!vn) { QN(rem)->n = 0;  q_one(QD(rem)); }
    else { az_set_limbs(QN(rem), v, vn, 0);  az_set_limbs(QD(rem), u, un, 0); }
  }
  TMP_FREE;
  az_clears(p, q, NULL);
  return k;
}

static void ded1(az_ptr s, az_ptr g, az_ptr iv, size_t * n, limb a, limb b) {
  limb u = b, v = a, sp = 0, sn = 0, t0 = 0, t1 = 1, q, r, x;
  size_t i = 0;
  for (; v; i++) {
    q = u / v;  r = u - q * v;
    if (i & 1) sn += q;  else sp += q;
    x = t0 + q * t1;  t0 = t1;  t1 = x;  u = v;  v = r;
  }
  *n = i;
  az_set_u64(s, sp);  az_sub_u64(s, s, sn);
  az_set_u64(g, u);
  az_set_u64(iv, i & 1 ? t0 : t1 - t0);
}

void aq_dedekind_sum(aq_ptr r, az_srcptr h, az_srcptr k) {
  az_t g, a, b, t, s;
  size_t n, i;
  if (az_sgn(k) <= 0) { aq_set_u64(r, 0, 1);  return; }
  az_inits(g, a, b, t, s, NULL);
  az_fdiv_r(a, h, k);
  if (!a->n) { aq_set_u64(r, 0, 1);  az_clears(g, a, b, t, s, NULL);  return; }
  if (ZN(k) == 1) ded1(s, g, t, &n, a->d[0], k->d[0]);
  else {
    sz m = ZN(k), un, vn, pn = 0, qn = 0, dc = (sz) an_k.gcd_dc;
    lp x, y, u, v, w, sp, sq;
    sink sk;
    TMP_DECL;
    az_gcdext(g, t, NULL, a, k);
    TMP_MARK;
    x = TMP_LIMBS(5 * (m + 2));  y = x + m + 2;  w = y + m + 2;
    sp = w + m + 2;  sq = sp + m + 2;
    an_copy(x, k->d, m);
    an_copy(y, a->d, ZN(a));  an_zero(y + ZN(a), m - ZN(a));
    sk.c = NULL;  sk.k = 0;  sk.s = s;  sk.acc = 0;
    az_init(sk.t);  Fi(SK_RING, az_init(sk.l[i]));
    for (;;) {
      while (m >= dc && (un = an_hgcd_sum(x, y, m, sp, &pn, sq, &qn))) m = un;
      un = an_norm(x, m);  vn = an_norm(y, m);
      if (!un || !vn) break;
      u = x;  v = y;
      if (un < vn || (un == vn && an_cmp(x, y, un) < 0)) {
        SWAP(lp, u, v);  SWAP(sz, un, vn);
      }
      sk.k = (sk.k & ~(size_t) 1) | (u != x);
      cf_run(&sk, m >= dc ? sk.k + 1 : SIZE_MAX, &u, &un, &v, &vn, w);
      if (!vn) break;
      m = un;
      if (u != x) an_zero(x + vn, un - vn);  else an_zero(y + vn, un - vn);
    }
    az_set_i64(sk.t, sk.acc);  az_add(s, s, sk.t);  n = sk.k;
    az_set_limbs(sk.t, sp, (size_t) pn, 0);  az_add(s, s, sk.t);
    az_set_limbs(sk.t, sq, (size_t) qn, 0);  az_sub(s, s, sk.t);
    az_clear(sk.t);  Fi(SK_RING, az_clear(sk.l[i]));
    TMP_FREE;
  }
  az_divexact(b, k, g);  az_divexact(a, a, g);  az_fdiv_r(t, t, b);
  az_mul(s, s, b);  az_add(s, s, t);  az_add(s, s, a);
  az_submul_u64(s, b, n & 1 ? 3 : 1);
  az_mul_u64(b, b, 12);
  aq_set_zz(r, s, b);
  az_clears(g, a, b, t, s, NULL);
}

/*  [[p0, p1], [q0, q1]] = prod [[c[i], 1], [1, 0]], all c[i] > 0.  */
static void cf_seq(az_ptr p0, az_ptr p1, az_ptr q0, az_ptr q1,
                   const az_struct * c, size_t n) {
  sz m = 3, i, pn = 1, big = 0;
  lp b, x0, x1, y0, y1, t = NULL;
  TMP_DECL;
  Fi(n, sz cn = ZN(c + i);  m += cn;  if (cn > big) big = cn);
  TMP_MARK;
  b = TMP_LIMBS(4 * m);
  an_zero(b, 4 * m);
  x0 = b;  x1 = b + m;  y0 = b + 2 * m;  y1 = b + 3 * m;
  x0[0] = 1;  y1[0] = 1;
  if (big > 1) t = TMP_LIMBS(m + big);
  for (i = 0; i < n; i++) {
    sz cn = ZN(c + i);
    if (cn == 1) {
      limb v = c[i].d[0], e, f;
      e = an_addmul_1(x1, x0, pn, v);  f = an_addmul_1(y1, y0, pn, v);
      x1[pn] += e;  y1[pn] += f;
      pn += (e | f) != 0;
    } else {
      sz k = pn + cn;
      q_mul(t, x0, pn, c[i].d, cn);  an_add(x1, t, k, x1, pn);
      q_mul(t, y0, pn, c[i].d, cn);  an_add(y1, t, k, y1, pn);
      while (k > pn && !x1[k - 1] && !y1[k - 1]) k--;
      pn = k;
    }
    SWAP(lp, x0, x1);  SWAP(lp, y0, y1);
  }
  az_set_limbs(p0, x0, an_norm(x0, pn), 0);
  az_set_limbs(p1, x1, an_norm(x1, pn), 0);
  az_set_limbs(q0, y0, an_norm(y0, pn), 0);
  az_set_limbs(q1, y1, an_norm(y1, pn), 0);
  TMP_FREE;
}

#define CF_SEQ 48

static void cf_prod(az_ptr p0, az_ptr p1, az_ptr q0, az_ptr q1,
                    const az_struct * c, size_t n) {
  az_t a0, a1, b0, b1, t;
  size_t h = n / 2;
  if (n <= CF_SEQ) { cf_seq(p0, p1, q0, q1, c, n);  return; }
  az_inits(a0, a1, b0, b1, t, NULL);
  cf_prod(p0, p1, q0, q1, c, h);
  cf_prod(a0, a1, b0, b1, c + h, n - h);
  az_mul(t, p0, a1);  az_mul(p0, p0, a0);  az_addmul(p0, p1, b0);
  az_mul(p1, p1, b1);  az_add(p1, p1, t);
  az_mul(t, q0, a1);  az_mul(q0, q0, a0);  az_addmul(q0, q1, b0);
  az_mul(q1, q1, b1);  az_add(q1, q1, t);
  az_clears(a0, a1, b0, b1, t, NULL);
}

/*  The convergents of c[0..n), c[0] of any sign.  */
static void cf_conv(az_ptr p0, az_ptr p1, az_ptr q0, az_ptr q1,
                    const az_struct * c, size_t n) {
  az_t a, b;
  if (n == 1) {
    az_set(p0, c);  az_set_u64(p1, 1);  az_set_u64(q0, 1);  q1->n = 0;
    return;
  }
  az_inits(a, b, NULL);
  cf_prod(p0, p1, a, b, c + 1, n - 1);
  az_set(q0, p0);  az_set(q1, p1);
  az_mul(p0, p0, c);  az_add(p0, p0, a);
  az_mul(p1, p1, c);  az_add(p1, p1, b);
  az_clears(a, b, NULL);
}

void aq_set_cfrac(aq_ptr r, const az_struct * c, size_t n) {
  az_t p1, q1;
  if (!n) arb_fatal("aq_set_cfrac: no terms");
  az_inits(p1, q1, NULL);
  cf_conv(QN(r), p1, QD(r), q1, c, n);
  if (!QD(r)->n) ARB_DIV0();
  if (ZNEG(QD(r))) { az_neg(QN(r), QN(r));  az_neg(QD(r), QD(r)); }
  az_clears(p1, q1, NULL);
}

/*  l <= h.  */
static void simplest(az_ptr rn, az_ptr rd, az_ptr ln, az_ptr ld, az_ptr hn,
                     az_ptr hd) {
  az_t f, t, p0, p1, q0, q1;
  az_inits(f, t, p0, p1, q0, q1, NULL);
  az_set_u64(p0, 1);  az_set_u64(q1, 1);
  for (;;) {
    az_fdiv_qr(f, t, ln, ld);
    if (!t->n) break;
    az_add_u64(f, f, 1);
    az_mul(t, f, hd);
    if (az_cmp(t, hn) <= 0) break;
    az_sub_u64(f, f, 1);
    az_mul(t, f, p0);  az_add(t, t, p1);  az_swap(p1, p0);  az_swap(p0, t);
    az_mul(t, f, q0);  az_add(t, t, q1);  az_swap(q1, q0);  az_swap(q0, t);
    az_submul(hn, f, hd);  az_submul(ln, f, ld);
    az_swap(ln, hd);  az_swap(ld, hn);
  }
  az_mul(rn, f, p0);  az_add(rn, rn, p1);
  az_mul(rd, f, q0);  az_add(rd, rd, q1);
  az_clears(f, t, p0, p1, q0, q1, NULL);
}

#define SIMPLEST_CF 4

void aq_simplest_between(aq_ptr r, aq_srcptr a, aq_srcptr b) {
  aq_t l, h;
  az_t f, g;
  az_struct v;
  sz xn, yn, k, mn, i;
  lp xa, xb, ya, yb, m[4];
  TMP_DECL;
  if (aq_cmp(a, b) > 0) { aq_srcptr t = a;  a = b;  b = t; }
  aq_inits(l, h, NULL);
  az_inits(f, g, NULL);
  aq_floor(f, a);  aq_floor(g, b);
  if (az_cmp(f, g) || ZN(QD(a)) < SIMPLEST_CF || ZN(QD(b)) < SIMPLEST_CF ||
      aq_equal(a, b)) {
    aq_set(l, a);  aq_set(h, b);
    simplest(QN(r), QD(r), QN(l), QD(l), QN(h), QD(h));
    aq_clears(l, h, NULL);  az_clears(f, g, NULL);
    return;
  }
  TMP_MARK;
  az_mul(g, f, QD(a));  az_sub(QN(l), QN(a), g);
  az_mul(g, f, QD(b));  az_sub(QN(h), QN(b), g);
  xn = ZN(QD(a));  yn = ZN(QD(b));  k = xn + yn + 2;
  xa = TMP_LIMBS(2 * (xn + 1) + 2 * (yn + 1) + 4 * k);
  xb = xa + xn + 1;  ya = xb + xn + 1;  yb = ya + yn + 1;
  Fi(4, m[i] = yb + yn + 1 + i * k);
  an_zero(xa, 2 * (xn + 1) + 2 * (yn + 1));
  an_copy(xa, QN(l)->d, ZN(QN(l)));  an_copy(xb, QD(a)->d, xn);
  an_copy(ya, QN(h)->d, ZN(QN(h)));  an_copy(yb, QD(b)->d, yn);
  an_cf_common(xa, xb, &xn, ya, yb, &yn, m, &mn);
  az_set_limbs(QN(l), xa, an_norm(xa, xn), 0);
  az_set_limbs(QD(l), xb, an_norm(xb, xn), 0);
  az_set_limbs(QN(h), ya, an_norm(ya, yn), 0);
  az_set_limbs(QD(h), yb, an_norm(yb, yn), 0);
  if (aq_cmp(l, h) > 0) aq_swap(l, h);
  simplest(QN(l), QD(l), QN(l), QD(l), QN(h), QD(h));
  z_view(&v, m[1], an_norm(m[1], mn), 0);
  az_mul(g, &v, QD(l));
  z_view(&v, m[0], an_norm(m[0], mn), 0);
  az_addmul(g, &v, QN(l));
  z_view(&v, m[3], an_norm(m[3], mn), 0);
  az_mul(QD(r), &v, QD(l));
  z_view(&v, m[2], an_norm(m[2], mn), 0);
  az_addmul(QD(r), &v, QN(l));
  az_addmul(g, f, QD(r));
  az_swap(QN(r), g);
  TMP_FREE;
  aq_clears(l, h, NULL);  az_clears(f, g, NULL);
}

void aq_farey_neighbors(aq_ptr l, aq_ptr r, aq_srcptr x, az_srcptr Q) {
  az_t b, d, t;
  if (az_cmp(Q, QD(x)) < 0) arb_fatal("aq_farey_neighbors: Q too small");
  az_inits(b, d, t, NULL);
  if (QONE(QD(x))) { az_set(b, Q);  az_set(d, Q); }
  else {
    az_invert(b, QN(x), QD(x));
    az_sub(d, QD(x), b);
    az_sub(t, Q, b);  az_fdiv_q(t, t, QD(x));  az_addmul(b, t, QD(x));
    az_sub(t, Q, d);  az_fdiv_q(t, t, QD(x));  az_addmul(d, t, QD(x));
  }
  az_mul(t, QN(x), b);  az_sub_u64(t, t, 1);
  az_divexact(t, t, QD(x));
  az_mul(QN(r), QN(x), d);  az_add_u64(QN(r), QN(r), 1);
  az_divexact(QN(r), QN(r), QD(x));
  az_swap(QD(r), d);
  az_swap(QN(l), t);  az_swap(QD(l), b);
  az_clears(b, d, t, NULL);
}

void aq_next_calkin_wilf(aq_ptr r, aq_srcptr x) {
  az_t t;
  az_init(t);
  az_fdiv_q(t, QN(x), QD(x));
  az_mul_2exp(t, t, 1);
  az_add_u64(t, t, 1);
  az_mul(t, t, QD(x));
  az_sub(t, t, QN(x));
  az_set(QN(r), QD(x));
  az_swap(QD(r), t);
  az_clear(t);
}

void aq_next_signed_calkin_wilf(aq_ptr r, aq_srcptr x) {
  if (aq_sgn(x) > 0) { aq_neg(r, x);  return; }
  aq_neg(r, x);
  aq_next_calkin_wilf(r, r);
}

void aq_next_minimal(aq_ptr r, aq_srcptr x) {
  az_t n, g;
  if (!QN(x)->n) { aq_set_u64(r, 1, 1);  return; }
  if (az_cmp(QN(x), QD(x)) < 0) { aq_inv(r, x);  return; }
  az_inits(n, g, NULL);
  az_set(n, QD(x));
  for (;;) {
    az_add_u64(n, n, 1);
    if (az_cmp(n, QN(x)) >= 0) {
      az_add_u64(QD(r), QN(x), 1);
      az_set_u64(QN(r), 1);
      break;
    }
    az_gcd(g, n, QN(x));
    if (az_cmp_u64(g, 1) == 0) {
      az_set(QD(r), QN(x));
      az_swap(QN(r), n);
      break;
    }
  }
  az_clears(n, g, NULL);
}

void aq_next_signed_minimal(aq_ptr r, aq_srcptr x) {
  if (aq_sgn(x) > 0) { aq_neg(r, x);  return; }
  aq_neg(r, x);
  aq_next_minimal(r, r);
}

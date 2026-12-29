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
#include "sys/cpu.h"

static limb divrem_2n(lp q, lp n, sz nn, limb d1, limb d0) {
  limb r1 = n[nn - 1], r0 = n[nn - 2], qh = 0, di = arb_inv32(d1, d0);
  sz i;
  if (r1 > d1 || (r1 == d1 && r0 >= d0)) {
    SUB2(r1, r0, r1, r0, d1, d0);  qh = 1;
  }
  for (i = nn - 2; i-- > 0;) {
    limb qq, n0 = n[i];
    DIV32(qq, r1, r0, r1, r0, n0, d1, d0, di);
    q[i] = qq;
  }
  n[1] = r1;  n[0] = r0;
  return qh;
}

static void divrem_2_any(lp q, lp r, clp n, sz nn, limb d1, limb d0) {
  int s = arb_clz(d1);
  limb r1, r0, di;
  sz i;
  if (!s) {
    limb qh = 0;
    r1 = n[nn - 1];  r0 = n[nn - 2];
    di = arb_inv32(d1, d0);
    if (r1 > d1 || (r1 == d1 && r0 >= d0)) {
      SUB2(r1, r0, r1, r0, d1, d0);  qh = 1;
    }
    for (i = nn - 2; i-- > 0;) DIV32(q[i], r1, r0, r1, r0, n[i], d1, d0, di);
    q[nn - 2] = qh;
    r[0] = r0;  r[1] = r1;
    return;
  }
  d1 = (d1 << s) | (d0 >> (LB - s));  d0 <<= s;
  di = arb_inv32(d1, d0);
  r1 = n[nn - 1] >> (LB - s);
  r0 = (n[nn - 1] << s) | (nn >= 2 ? n[nn - 2] >> (LB - s) : 0);
  for (i = nn - 2; i > 0; i--)
    DIV32(q[i], r1, r0, r1, r0, (n[i] << s) | (n[i - 1] >> (LB - s)), d1, d0,
          di);
  DIV32(q[0], r1, r0, r1, r0, n[0] << s, d1, d0, di);
  r[0] = (r0 >> s) | (r1 << (LB - s));  r[1] = r1 >> s;
}

#define DIV3_STEP(qq, x) do { \
  limb h_, l_, cy_, cy1_, c_; \
  if (UNLIKELY(r2 == e2 && r1 == e1)) { \
    limb t_[4], dd_[3]; \
    t_[0] = (x);  t_[1] = r0;  t_[2] = r1;  t_[3] = r2; \
    dd_[0] = e0;  dd_[1] = e1;  dd_[2] = e2; \
    an_submul_1(t_, dd_, 3, LMAX); \
    r2 = t_[2];  r1 = t_[1];  r0 = t_[0];  (qq) = LMAX; \
  } else { \
    DIV32((qq), r2, r1, r2, r1, r0, e2, e1, di); \
    UMUL(h_, l_, (qq), e0); \
    cy_ = h_ + ((x) < l_);  r0 = (x) - l_; \
    cy1_ = r1 < cy_;  r1 -= cy_; \
    cy_ = r2 < cy1_;  r2 -= cy1_; \
    if (UNLIKELY(cy_)) { \
      r0 += e0;  c_ = r0 < e0;  r1 += c_;  c_ = r1 < c_;  r1 += e1; \
      c_ += r1 < e1;  r2 += e2 + c_; \
      (qq)--; \
    } \
  } } while (0)

static void divrem_3_any(lp q, lp r, clp n, sz nn, clp d) {
  int s = arb_clz(d[2]);
  limb e2 = d[2], e1 = d[1], e0 = d[0], r2, r1, r0, di, qq;
  sz i;
  if (!s) {
    limb qh = 0;
    di = arb_inv32(e2, e1);
    r2 = n[nn - 1];  r1 = n[nn - 2];  r0 = n[nn - 3];
    if (r2 > e2 || (r2 == e2 && (r1 > e1 || (r1 == e1 && r0 >= e0)))) {
      limb c = r0 < e0;
      r0 -= e0;  SUB2(r2, r1, r2, r1, e2, e1);  SUB2(r2, r1, r2, r1, 0, c);
      qh = 1;
    }
    for (i = nn - 3; i-- > 0;) { DIV3_STEP(qq, n[i]);  q[i] = qq; }
    q[nn - 3] = qh;
    r[0] = r0;  r[1] = r1;  r[2] = r2;
    return;
  }
  e2 = (e2 << s) | (e1 >> (LB - s));  e1 = (e1 << s) | (e0 >> (LB - s));
  e0 <<= s;
  di = arb_inv32(e2, e1);
  r2 = n[nn - 1] >> (LB - s);
  r1 = (n[nn - 1] << s) | (n[nn - 2] >> (LB - s));
  r0 = (n[nn - 2] << s) | (n[nn - 3] >> (LB - s));
  for (i = nn - 3; i > 0; i--) {
    DIV3_STEP(qq, (n[i] << s) | (n[i - 1] >> (LB - s)));  q[i] = qq;
  }
  DIV3_STEP(qq, n[0] << s);
  q[0] = qq;
  r[0] = (r0 >> s) | (r1 << (LB - s));  r[1] = (r1 >> s) | (r2 << (LB - s));
  r[2] = r2 >> s;
}

limb an_divrem_2(lp q, lp r, clp n, sz nn, clp d) {
  lp t;
  limb qh;
  TMP_DECL;
  TMP_MARK;
  t = TMP_LIMBS(nn);
  an_copy(t, n, nn);
  qh = divrem_2n(q, t, nn, d[1], d[0]);
  r[0] = t[0];  r[1] = t[1];
  TMP_FREE;
  return qh;
}

static INLINE limb sb_div_qr(lp q, lp n, sz nn, clp d, sz dn, limb dinv,
                             int cm) {
  limb qh, n1, n0, d1, d0, cy, cy1, qq, x = cm ? LMAX : 0;
  an_mul1_fn row = cm ? an_k.addmul_1 : an_k.submul_1;
  lp nb = n;
  sz i;
  n += nn;
  qh = an_cmp(n - dn, d, dn) >= 0;
  if (qh) an_sub_n(n - dn, n - dn, d, dn);
  q += nn - dn;
  dn -= 2;
  d1 = d[dn + 1];  d0 = d[dn];
  n -= 2;
  n1 = n[1];  n0 = n[0];
  if (cm) an_logic(nb, nb, nb, nn - 2, AN_COM);
  for (i = nn - (dn + 2); i > 0; i--) {
    n--;
    if (UNLIKELY(n1 == d1) && n0 == d0) {
      n[2] = n1 ^ x;  n[1] = n0 ^ x;
      qq = LMAX;
      row(n - dn, d, dn + 2, qq);
      n1 = n[1] ^ x;  n0 = n[0] ^ x;
    } else {
      DIV32(qq, n1, n0, n1, n0, n[0] ^ x, d1, d0, dinv);
      cy = row(n - dn, d, dn, qq);
      cy1 = n0 < cy;  n0 -= cy;
      cy = n1 < cy1;  n1 -= cy1;
      if (UNLIKELY(cy)) {
        n[0] = n0 ^ x;
        n1 += d1 +
            (cm ? an_sub_n(n - dn, n - dn, d, dn + 1) :
             an_add_n(n - dn, n - dn, d, dn + 1));
        n0 = n[0] ^ x;
        qq--;
      }
    }
    *--q = qq;
  }
  n[1] = n1;  n[0] = n0;
  if (cm && dn) an_logic(nb, nb, nb, dn, AN_COM);
  return qh;
}

limb an_sb_div_qr(lp q, lp n, sz nn, clp d, sz dn, limb dinv) {
  if (dn - 2 >= an_k.sb_comp && nn - dn >= 4)
    return sb_div_qr(q, n, nn, d, dn, dinv, 1);
  return sb_div_qr(q, n, nn, d, dn, dinv, 0);
}

static limb dc_div_qr_n(lp q, lp n, clp d, sz dn, limb dinv, lp tp) {
  sz lo = dn / 2, hi = dn - lo;
  limb cy, qh, ql;
  if (hi < an_k.div_dc)
    qh = an_sb_div_qr(q + lo, n + 2 * lo, 2 * hi, d + lo, hi, dinv);
  else qh = dc_div_qr_n(q + lo, n + 2 * lo, d + lo, hi, dinv, tp);
  an_mul(tp, q + lo, hi, d, lo);
  cy = an_sub_n(n + lo, n + lo, tp, dn);
  if (qh) cy += an_sub_n(n + dn, n + dn, d, lo);
  while (cy) {
    qh -= an_sub_1(q + lo, q + lo, hi, 1);
    cy -= an_add_n(n + lo, n + lo, d, dn);
  }
  if (lo < an_k.div_dc) ql = an_sb_div_qr(q, n + hi, 2 * lo, d + hi, lo, dinv);
  else ql = dc_div_qr_n(q, n + hi, d + hi, lo, dinv, tp);
  an_mul(tp, d, hi, q, lo);
  cy = an_sub_n(n, n, tp, dn);
  if (ql) cy += an_sub_n(n + lo, n + lo, d, hi);
  while (cy) {
    an_sub_1(q, q, lo, 1);
    cy -= an_add_n(n, n, d, dn);
  }
  return qh;
}

#define SB_TOP 10
#define SB_TOP_P(qn, dn) \
  ((qn) >= 3 && (dn) - (qn) >= SB_TOP && (dn) >= 2 * SB_TOP)

static limb dc_div_qr_small(lp q, lp n, sz qn, clp d, sz dn, limb dinv, lp tp) {
  limb qh, cy;
  sz lo = dn - qn;
  if (qn >= an_k.div_dc) qh = dc_div_qr_n(q, n + lo, d + lo, qn, dinv, tp);
  else if (SB_TOP_P(qn, dn))
    qh = an_sb_div_qr(q, n + lo, 2 * qn, d + lo, qn, dinv);
  else return an_sb_div_qr(q, n, dn + qn, d, dn, dinv);
  if (lo) {
    if (qn >= lo) an_mul(tp, q, qn, d, lo);
    else an_mul(tp, d, lo, q, qn);
    cy = an_sub_n(n, n, tp, dn);
    if (qh) cy += an_sub_n(n + qn, n + qn, d, lo);
    while (cy) {
      qh -= an_sub_1(q, q, qn, 1);
      cy -= an_add_n(n, n, d, dn);
    }
  }
  return qh;
}

limb an_dc_div_qr(lp q, lp n, sz nn, clp d, sz dn, limb dinv) {
  sz qn = nn - dn, top;
  limb qh;
  lp tp;
  TMP_DECL;
  if ((qn < an_k.div_dc || dn < an_k.div_dc) && !(qn < dn && SB_TOP_P(qn, dn)))
    return an_sb_div_qr(q, n, nn, d, dn, dinv);
  TMP_MARK;
  tp = TMP_LIMBS(dn);
  top = qn % dn;
  if (!top) top = dn;
  qn -= top;
  qh = dc_div_qr_small(q + qn, n + qn, top, d, dn, dinv, tp);
  while (qn) {
    qn -= dn;
    dc_div_qr_n(q + qn, n + qn, d, dn, dinv, tp);
  }
  TMP_FREE;
  return qh;
}

static void invert_appr(lp inv, clp d, sz n) {
  sz l, h, m, i;
  lp t, x, u;
  TMP_DECL;
  if (n < an_k.inv_newton || n <= 2) {
    lp num, q;
    TMP_MARK;
    num = TMP_LIMBS(2 * n);  q = TMP_LIMBS(n + 1);
    memset(num, 0xFF, 2 * n * sizeof (limb));
    if (n == 1) {
      limb r;
      (void) r;
      inv[0] = arb_inv(d[0]);
    } else if (n == 2) {
      divrem_2n(q, num, 4, d[1], d[0]);
      an_copy(inv, q, 2);
    } else {
      an_dc_div_qr(q, num, 2 * n, d, n, arb_inv32(d[n - 1], d[n - 2]));
      an_copy(inv, q, n);
    }
    TMP_FREE;
    return;
  }
  l = (n - 1) / 2;  h = n - l;
  TMP_MARK;
  x = TMP_LIMBS(h + 1);
  u = TMP_LIMBS(2 * h + 2);
  invert_appr(x, d + l, h);
  x[h] = 1;
  m = an_wrap_size(n + 2);
  if (m && m <= n + h) {
    t = TMP_LIMBS(m);
    an_mul_wrap(t, m, d, n, x, h + 1);
    Fi(m, t[i] = ~t[i]);
    if (an_add_1(t + n + h - m, t + n + h - m, 2 * m - n - h, 1))
      an_add_1(t, t, m, 1);
    while ((t[m - 1] >> (LB - 1)) || (!t[n] && an_zero_p(t, n))) {
      an_sub_1(x, x, h + 1, 1);
      if (an_add(t, t, m, d, n)) an_add_1(t, t, m, 1);
    }
  } else {
    t = TMP_LIMBS(n + h + 1);
    an_mul(t, d, n, x, h + 1);
    while (t[n + h]) {
      an_sub_1(x, x, h + 1, 1);
      an_sub(t, t, n + h + 1, d, n);
    }
    Fi(n + h, t[i] = ~t[i]);
    an_add_1(t, t, n + h, 1);
  }
  an_mul(u, x, h + 1, t + l, h + 1);
  { lp X = TMP_LIMBS(n + 2);
    an_zero(X, n + 2);
    an_copy(X, u + 2 * h - l, l + 2);
    an_add(X + l, X + l, n + 2 - l, x, h + 1);
    an_copy(inv, X, n);
  }
  TMP_FREE;
}

void an_invert(lp inv, clp d, sz n) { invert_appr(inv, d, n); }

static sz mu_in(sz qn, sz dn) {
  sz b;
  if (qn > dn) {
    b = (qn - 1) / dn + 1;  b += b <= 3 && 2 * qn >= 3 * dn;
    return (qn - 1) / b + 1;
  }
  if (3 * qn > dn) return (qn - 1) / 2 + 1;
  return qn;
}

static void mu_inverse(lp ip, clp d, sz dn, sz in) {
  lp t, x;
  TMP_DECL;
  TMP_MARK;
  t = TMP_LIMBS(in + 1);  x = TMP_LIMBS(in + 1);
  if (dn == in) { t[0] = 1;  an_copy(t + 1, d, in); }
  else if (an_add_1(t, d + dn - in - 1, in + 1, 1)) {
    an_zero(ip, in);  TMP_FREE;  return;
  }
  invert_appr(x, t, in + 1);
  an_copy(ip, x + 1, in);
  TMP_FREE;
}

static INLINE void mu_est(lp q, clp r, sz k, sz dn, clp ip, lp t) {
  an_mul_n(t, r + dn, ip, k);
  an_add_n(q, t + k, r + dn, k);
}

static void mu_rem(lp q, lp r, sz k, clp d, sz dn, lp t, sz tn) {
  if (!tn || k + dn <= tn) {
    an_mul(t, d, dn, q, k);
    an_sub_n(r, r, t, k + dn);
  } else {
    sz wn = k + dn - tn;
    limb c;
    an_mul_wrap(t, tn, d, dn, q, k);
    c = an_add_n(r, r, r + tn, wn);
    if (an_add_1(r + wn, r + wn, tn - wn, c)) an_add_1(r, r, tn, 1);
    if (an_sub_n(r, r, t, tn)) an_sub_1(r, r, tn, 1);
    if (UNLIKELY(r[tn - 1] == LMAX)) an_zero(r, tn);
  }
  while (r[dn] || an_cmp(r, d, dn) >= 0) {
    an_add_1(q, q, k, 1);
    r[dn] -= an_sub_n(r, r, d, dn);
  }
}

static limb mu_div(lp q, lp n, sz nn, clp d, sz dn, int appr) {
  sz qn = nn - dn, in = mu_in(qn, dn), tn = an_wrap_size(dn + 1), k;
  limb qh;
  lp ip, t;
  TMP_DECL;
  TMP_MARK;
  ip = TMP_LIMBS(in);
  t = TMP_LIMBS(MAX(2 * in, MAX(tn, in + dn)));
  mu_inverse(ip, d, dn, in);
  qh = an_cmp(n + qn, d, dn) >= 0;
  if (qh) an_sub_n(n + qn, n + qn, d, dn);
  while (qn) {
    k = MIN(qn, in);
    qn -= k;
    mu_est(q + qn, n + qn, k, dn, ip + in - k, t);
    if (appr && !qn) break;
    mu_rem(q + qn, n + qn, k, d, dn, t, tn);
  }
  if (appr) qh += an_add_1(q, q, nn - dn, 4);
  TMP_FREE;
  return qh;
}

static INLINE int mu_p(sz qn, sz dn) {
  return 4 * dn >= an_k.div_mu &&
      ((4 * qn >= 3 * dn && qn + dn >= an_k.div_mu) ||
       (2 * qn >= dn && dn >= an_k.div_muh));
}

static limb div_qr_norm(lp q, lp n, sz nn, clp d, sz dn) {
  sz qn = nn - dn;
  if (dn == 2) return divrem_2n(q, n, nn, d[1], d[0]);
  if (mu_p(qn, dn)) return mu_div(q, n, nn, d, dn, 0);
  return an_dc_div_qr(q, n, nn, d, dn, arb_inv32(d[dn - 1], d[dn - 2]));
}

limb an_div_qr_norm(lp q, lp n, sz nn, clp d, sz dn) {
  return div_qr_norm(q, n, nn, d, dn);
}

static limb sb_div_appr(lp q, lp n, sz nn, clp d, sz dn, limb dinv) {
  sz k = nn - dn, j;
  limb qh, n1, n0, d1 = d[dn - 1], d0 = d[dn - 2], qq, cy, cy1, x;
  int cm;
  an_mul1_fn row;
  lp w = n + dn - 2;
  clp dj;
  if (k >= dn) {
    qh = an_sb_div_qr(q + dn - 1, n + dn - 1, nn - dn + 1, d, dn, dinv);
    j = dn - 1;
  } else {
    qh = an_cmp(n + k, d, dn) >= 0;
    if (qh) an_sub_n(n + k, n + k, d, dn);
    j = k;
  }
  if (!j) return qh;
  n1 = w[j + 1];  n0 = w[j];
  dj = d + dn - 1 - j;
  cm = j - 1 >= an_k.sb_comp + 3;
  row = cm ? an_k.addmul_1 : an_k.submul_1;
  x = cm ? LMAX : 0;
  if (cm) an_logic(w, w, w, j, AN_COM);
  while (--j > 0) {
    if (UNLIKELY(n1 == d1 && n0 == d0)) {
      if (cm) an_logic(w, w, w, j + 1, AN_COM);
      w[j + 2] = n1;  w[j + 1] = n0;
      if (!an_cmp(w + 1, dj, j + 2)) {
        an_zero(w + 1, j + 2);
        qq = 0;
        if (j + 1 == k || an_add_1(q + j + 1, q + j + 1, k - j - 1, 1)) qh++;
      } else {
        qq = LMAX;
        an_k.submul_1(w, dj, j + 2, qq);
      }
      n1 = w[j + 1];  n0 = w[j];
      if (cm) an_logic(w, w, w, j, AN_COM);
    } else {
      DIV32(qq, n1, n0, n1, n0, w[j] ^ x, d1, d0, dinv);
      cy = row(w, dj, j, qq);
      cy1 = n0 < cy;  n0 -= cy;
      cy = n1 < cy1;  n1 -= cy1;
      if (UNLIKELY(cy)) {
        w[j] = n0 ^ x;
        n1 += d1 + (cm ? an_sub_n(w, w, dj, j + 1) : an_add_n(w, w, dj, j + 1));
        n0 = w[j] ^ x;
        qq--;
      }
    }
    q[j] = qq;
    dj++;
  }
  if (UNLIKELY(n1 == d1 && n0 == d0)) {
    w[1] = w[2] = 0;
    qq = 0;
    if (k == 1 || an_add_1(q + 1, q + 1, k - 1, 1)) qh++;
  } else {
    DIV32(qq, n1, n0, n1, n0, w[0] ^ x, d1, d0, dinv);
    w[1] = n1;  w[0] = n0;
  }
  q[0] = qq;
  return qh;
}

static limb div_appr(lp q, lp n, sz k, clp d, sz dn, limb dinv) {
  sz k1, k0, t;
  limb qh, c;
  if (k < an_k.divq_sb) return sb_div_appr(q, n, k + dn, d, dn, dinv);
  k1 = k / 2;  k0 = k - k1;
  qh = div_qr_norm(q + k0, n + k0, k1 + dn, d, dn);
  t = dn > k0 + 1 ? dn - k0 - 1 : 0;
  c = div_appr(q, n + t, k0, d + t, dn - t, dinv);
  if (c) qh += an_add_1(q + k0, q + k0, k1, c);
  return qh;
}

limb an_div_appr(lp q, lp n, sz nn, clp d, sz dn) {
  sz k = nn - dn, t = 0;
  if (dn == 2) return divrem_2n(q, n, nn, d[1], d[0]);
  if (k >= an_k.divq_sb && dn > k + 1) {
    t = dn - k - 1;  n += t;  d += t;  dn -= t;
  }
  if (mu_p(k, dn)) return mu_div(q, n, nn - t, d, dn, 1);
  return div_appr(q, n, k, d, dn, arb_inv32(d[dn - 1], d[dn - 2]));
}

void an_tdiv_qr(lp q, lp r, clp n, sz nn, clp d, sz dn) {
  int s;
  lp nt, dt;
  TMP_DECL;
  if (dn == 1) { r[0] = an_divrem_1(q, n, nn, d[0]);  return; }
  if (dn == 2) { divrem_2_any(q, r, n, nn, d[1], d[0]);  return; }
  if (dn == 3) { divrem_3_any(q, r, n, nn, d);  return; }
  TMP_MARK;
  s = arb_clz(d[dn - 1]);
  nt = TMP_LIMBS(nn + 1);
  if (s) {
    dt = TMP_LIMBS(dn);
    an_lshift(dt, d, dn, (unsigned) s);
    nt[nn] = an_lshift(nt, n, nn, (unsigned) s);
    div_qr_norm(q, nt, nn + 1, dt, dn);
    an_rshift(r, nt, dn, (unsigned) s);
  } else {
    an_copy(nt, n, nn);
    q[nn - dn] = div_qr_norm(q, nt, nn, d, dn);
    an_copy(r, nt, dn);
  }
  TMP_FREE;
}

int an_div_q(lp q, clp n, sz nn, clp d, sz dn) {
  sz qn = nn - dn + 1, m = qn + 2, k;
  lp r;
  int nz;
  TMP_DECL;
  if (dn >= 3 && (qn == 1 || (qn == 2 && n[nn - 1] < d[dn - 1]))) {
    unsigned s = (unsigned) arb_clz(d[dn - 1]);
    limb w3 = qn == 2 ? n[dn] : 0, w2 = n[dn - 1], w1 = n[dn - 2],
     w0 = n[dn - 3];
    limb d1 = d[dn - 1], d0 = d[dn - 2], qq, r1, r0;
    if (s) {
      d1 = d1 << s | d0 >> (LB - s);  d0 = d0 << s | d[dn - 3] >> (LB - s);
      w3 = w3 << s | w2 >> (LB - s);  w2 = w2 << s | w1 >> (LB - s);
      w1 = w1 << s | w0 >> (LB - s);
    }
    DIV32(qq, r1, r0, w3, w2, w1, d1, d0, arb_inv32(d1, d0));
    if (LIKELY(r1 || r0 >= qq)) {
      q[0] = qq;
      if (qn == 2) q[1] = 0;
      return 1;
    }
  }
  TMP_MARK;
  if (dn >= 2 * qn + 4) {
    lp t = TMP_LIMBS(qn + 1);
    k = dn - m;
    r = TMP_LIMBS(m);
    an_tdiv_qr(t, r, n + k - 1, nn - k + 1, d + k, m);
    if (t[0] >= 3 && t[0] <= ~(limb) 1) {
      an_copy(q, t + 1, qn);
      TMP_FREE;
      return 1;
    }
  } else if (qn >= an_k.divq_appr && dn >= an_k.divq_appr &&
             qn < an_k.divq_sb) {
    int s = arb_clz(d[dn - 1]);
    sz nnt = nn + (s != 0), kk = nnt - dn;
    lp nt = TMP_LIMBS(nnt), qt = q, lo, qq;
    clp dt = d;
    if (s) {
      lp u = TMP_LIMBS(dn);
      an_lshift(u, d, dn, (unsigned) s);
      dt = u;
      nt[nn] = an_lshift(nt, n, nn, (unsigned) s);
    } else an_copy(nt, n, nn);
    qt[kk] =
        sb_div_appr(qt, nt, nnt, dt, dn, arb_inv32(dt[dn - 1], dt[dn - 2]));
    if (LIKELY(nt[dn - 1] > kk && !(s && qt[kk]))) { TMP_FREE;  return 1; }
    lo = TMP_LIMBS(3 * (dn + 1));
    qq = lo + dn + 1;
    an_zero(qq, 2 * (dn + 1));
    an_copy(qq, qt, MIN(kk + 1, dn + 1));
    an_copy(qq + dn + 1, d, dn);
    an_mullo(lo, qq, qq + dn + 1, dn + 1);
    an_zero(qq, dn + 1);
    an_copy(qq, n, MIN(nn, dn + 1));
    an_sub_n(lo, qq, lo, dn + 1);
    if (lo[dn] >> (LB - 1)) {
      an_sub_1(qt, qt, kk + 1, 1);
      nz = 1;
    } else nz = !an_zero_p(lo, dn + 1);
    TMP_FREE;
    return nz;
  } else if (qn >= an_k.divq_appr && dn >= an_k.divq_appr) {
    int s = arb_clz(d[dn - 1]);
    lp nt = TMP_LIMBS(nn + 2), qt = TMP_LIMBS(qn + 1);
    clp dt = d;
    limb qa;
    if (s) {
      lp u = TMP_LIMBS(dn);
      an_lshift(u, d, dn, (unsigned) s);
      dt = u;
      nt[nn + 1] = an_lshift(nt + 1, n, nn, (unsigned) s);
    } else {
      an_copy(nt + 1, n, nn);
      nt[nn + 1] = 0;
    }
    nt[0] = 0;
    qa = an_div_appr(qt, nt, nn + 2, dt, dn);
    if (LIKELY(!qa && qt[0] > AN_APPR_ERR)) {
      an_copy(q, qt + 1, qn);
      TMP_FREE;
      return 1;
    }
  }
  r = TMP_LIMBS(dn);
  an_tdiv_qr(q, r, n, nn, d, dn);
  nz = !an_zero_p(r, dn);
  TMP_FREE;
  return nz;
}

static int bdiv_exact(lp t, sz tn, clp d, sz dn) {
  limb dm = -arb_binv(d[0]), rh = 0, cy, x;
  sz qn, i;
  if (t[tn - 1] >= d[dn - 1]) t[tn++] = 0;
  qn = tn - dn;
  if (!qn) return 0;
  for (i = 0; i < qn; i++) {
    cy = an_addmul_1(t + i, d, dn, t[i] * dm) + rh;
    rh = cy < rh;
    x = t[i + dn] + cy;  rh += x < cy;  t[i + dn] = x;
  }
  return !rh && an_cmp(t + qn, d, dn) == 0;
}

#define DIVIS_ROWS (an_k.tier == CPU_AVX512 ? 56 : 96)
#define DIVIS_MUL 160

static int mul_exact(clp t, sz tn, clp d, sz dn) {
  sz qn = tn - dn + (t[tn - 1] >= d[dn - 1]);
  lp q, p;
  int z;
  TMP_DECL;
  if (!qn) return 0;
  TMP_MARK;
  q = TMP_LIMBS(tn - dn + 2);  p = TMP_LIMBS(tn + 1);
  an_divexact(q, t, tn, d, dn);
  if (qn >= dn) an_mul(p, q, qn, d, dn); else an_mul(p, d, dn, q, qn);
  z = an_cmp(p, t, tn) == 0 && (qn + dn == tn || !p[tn]);
  TMP_FREE;
  return z;
}

limb an_pm_c(clp d, sz dn) {
  limb dt = d[dn - 1], c = -d[0];
  sz i;
  for (i = 1; i < dn - 1; i++) if (d[i] != LMAX) return 0;
  return (dt & (dt + 1)) || c >> 31 >> 1 ? 0 : c;
}

void an_pm_fold(lp r, lp w, sz wn, lp h, clp d, sz dn, limb c) {
  limb dt = d[dn - 1], cy;
  unsigned j = (unsigned) (LB - arb_clz(dt)), s = LB - j;
  sz hn;
  wn = an_norm(w, wn);
  if (!s || !(c >> (LB - s))) {
    limb cs = c << s;
    while (wn > dn) {
      hn = wn - dn;
      cy = an_addmul_1(w, w + dn, hn, cs);
      w[dn] = an_add_1(w + hn, w + hn, dn - hn, cy);
      wn = an_norm(w, dn + 1);
    }
    if (wn < dn) an_zero(w + wn, dn - wn);
    while (w[dn - 1] > dt) {
      limb t = w[dn - 1] >> j;
      w[dn - 1] &= dt;
      an_add_1(w, w, dn, t * c);
    }
    if (an_cmp(w, d, dn) >= 0) an_sub_n(w, w, d, dn);
    an_copy(r, w, dn);
    return;
  }
  while (wn > dn || (wn == dn && w[dn - 1] > dt)) {
    if (j == LB) { hn = wn - dn;  an_copy(h, w + dn, hn); }
    else { hn = wn - dn + 1;  an_rshift(h, w + dn - 1, hn, j); }
    hn = an_norm(h, hn);
    w[dn - 1] &= dt;
    h[hn] = an_mul_1(h, h, hn, c);
    hn++;
    if (hn <= dn) { cy = an_add(w, w, dn, h, hn);  w[dn] = cy;  wn = dn + 1; }
    else { cy = an_add(w, h, hn, w, dn);  w[hn] = cy;  wn = hn + 1; }
    wn = an_norm(w, wn);
  }
  if (wn < dn) an_zero(w + wn, dn - wn);
  if (an_cmp(w, d, dn) >= 0) an_sub_n(w, w, d, dn);
  an_copy(r, w, dn);
}

int an_mod_pm(lp r, clp n, sz nn, clp d, sz dn) {
  limb c = an_pm_c(d, dn);
  lp w, h;
  TMP_DECL;
  if (!c) return 0;
  TMP_MARK;
  w = TMP_LIMBS(nn + 2);  h = TMP_LIMBS(nn + 2);
  an_copy(w, n, nn);
  an_pm_fold(r, w, nn, h, d, dn, c);
  TMP_FREE;
  return 1;
}

int an_divisible(clp n, sz nn, clp d, sz dn) {
  lp t, u;
  int z;
  unsigned s;
  TMP_DECL;
  if (nn < dn) return an_zero_p(n, nn);
  while (!d[0]) { if (n[0]) return 0;  n++;  d++;  nn--;  dn--; }
  s = (unsigned) arb_ctz(d[0]);
  if (n[0] & (((limb) 1 << s) - 1)) return 0;
  if (dn == 1) {
    limb d0 = d[0] >> s, di, c, x, l, h;
    sz i;
    if (d0 == 1) return 1;
    if (nn == 1) return n[0] % d[0] == 0;
    if (nn > 11) return an_mod_1(n, nn, d[0]) == 0;
    di = arb_binv(d0);
    if (!s) {
      l = n[0] * di;
      UMUL(c, x, l, d0);
      for (i = 1; i < nn; i++) {
        x = n[i];  l = x - c;  c = x < c;  l *= di;  UMUL(h, x, l, d0);  c += h;
      }
    } else {
      l = (n[0] >> s | n[1] << (LB - s)) * di;
      UMUL(c, x, l, d0);
      for (i = 1; i < nn; i++) {
        x = n[i] >> s;
        if (i + 1 < nn) x |= n[i + 1] << (LB - s);
        l = x - c;  c = x < c;  l *= di;  UMUL(h, x, l, d0);  c += h;
      }
    }
    return c == 0;
  }
  if (MIN(nn - dn + 1, dn) >= DIVIS_ROWS &&
      (dn >= DIVIS_MUL || nn - dn + 1 > 2 * dn)) {
    TMP_MARK;
    t = TMP_LIMBS(nn - dn + 1);  u = TMP_LIMBS(dn);
    an_tdiv_qr(t, u, n, nn, d, dn);
    z = an_zero_p(u, dn);
    TMP_FREE;
    return z;
  }
  if (!s && MIN(nn - dn + 1, dn) >= DIVIS_ROWS) return mul_exact(n, nn, d, dn);
  TMP_MARK;
  t = TMP_LIMBS(nn + 1);
  if (s) {
    u = TMP_LIMBS(dn);
    an_rshift(u, d, dn, s);
    an_rshift(t, n, nn, s);
    dn -= !u[dn - 1];
    nn -= !t[nn - 1];
    d = u;
  } else an_copy(t, n, nn);
  z = nn < dn ? 0 : dn == 1 ? an_mod_1(t, nn, d[0]) == 0
    : MIN(nn - dn + 1, dn) >= DIVIS_ROWS ? mul_exact(t, nn, d, dn)
    : bdiv_exact(t, nn, d, dn);
  TMP_FREE;
  return z;
}

#define DX_BOT(i, ai1) do { limb ai_ = a[i], x_, l_, t_; \
    x_ = z ? (ai_ >> z) | ((ai1) << 1 << (LB - 1 - z)) : ai_; \
    l_ = x_ - b;  b = x_ < b; \
    b += l_ < h;  l_ -= h; \
    l_ *= hi;  q[i] = l_; \
    UMUL(h, t_, l_, dd);  (void) t_; } while (0)
#define DX_TOP(j, aj1) do { limb aj_ = a[j], y_, qq_; \
    y_ = (aj_ << sh) | ((aj1) >> 1 >> (LB - 1 - sh)); \
    DIV21(qq_, r, r, y_, dn, ni); \
    q[j] = qq_; } while (0)

#define DIVEXACT_SPLIT 40
static INLINE void dx_split(lp q, clp a, sz n, limb d, unsigned z) {
  sz nt = n / 3, kt = n - nt, i, j;
  unsigned sh = (unsigned) arb_clz(d);
  limb dd = d >> z, hi = arb_binv(dd), dn = d << sh, ni = arb_inv(dn), b = 0,
     h = 0, r;
  limb bot = a[kt], top = a[kt - 1];
  r = a[n - 1] >> 1 >> (LB - 1 - sh);
  for (i = 0, j = n - 1; j > kt; i += 2, j--) {
    DX_TOP(j, a[j - 1]);
    DX_BOT(i, a[i + 1]);
    DX_BOT(i + 1, a[i + 2]);
  }
  DX_TOP(j, top);
  for (; i < kt; i++) DX_BOT(i, i + 1 == kt ? bot : a[i + 1]);
}

static NOINLINE void divexact_1_split(lp q, clp a, sz n, limb d) {
  unsigned z = (unsigned) arb_ctz(d);
  if (z) dx_split(q, a, n, d, z);
  else dx_split(q, a, n, d, 0);
}

#if ARB_X64 && ARB_GNU
static INLINE void dx_hensel(lp q, clp a, sz n, limb d, unsigned z) {
  limb dd = d >> z, hi = arb_binv(dd), b = 0, h = 0, x, t;
  sz i = -(n - 1);
  if (n > 1) {
    if (!z)
      __asm__ volatile(
        "1:\n\t"
        "movq (%[a],%[i],8), %%rax\n\t"
        "subq %[b], %%rax\n\t"
        "setc %b[b]\n\t"
        "subq %%rdx, %%rax\n\t"
        "adcq $0, %[b]\n\t"
        "imulq %[hi], %%rax\n\t"
        "movq %%rax, (%[q],%[i],8)\n\t"
        "mulq %[dd]\n\t"
        "incq %[i]\n\t"
        "jnz 1b\n"
        : [i] "+&r" (i), [b] "+&q" (b), "+&d" (h), "=&a" (x)
        : [a] "r" (a + n - 1), [q] "r" (q + n - 1), [hi] "r" (hi), [dd] "r" (dd)
        : "cc", "memory");
    else
      __asm__ volatile(
        "1:\n\t"
        "movq (%[a],%[i],8), %%rax\n\t"
        "movq 8(%[a],%[i],8), %[t]\n\t"
        "shrdq %%cl, %[t], %%rax\n\t"
        "subq %[b], %%rax\n\t"
        "setc %b[b]\n\t"
        "subq %%rdx, %%rax\n\t"
        "adcq $0, %[b]\n\t"
        "imulq %[hi], %%rax\n\t"
        "movq %%rax, (%[q],%[i],8)\n\t"
        "mulq %[dd]\n\t"
        "incq %[i]\n\t"
        "jnz 1b\n"
        : [i] "+&r" (i), [b] "+&q" (b), "+&d" (h), "=&a" (x), [t] "=&r" (t)
        : [a] "r" (a + n - 1), [q] "r" (q + n - 1), [hi] "r" (hi),
        [dd] "r" (dd), "c" (z)
        : "cc", "memory");
  }
  q[n - 1] = ((a[n - 1] >> z) - b - h) * hi;
}
#else
static INLINE void dx_hensel(lp q, clp a, sz n, limb d, unsigned z) {
  limb dd = d >> z, hi = arb_binv(dd), b = 0, h = 0;
  sz i;
  for (i = 0; i + 1 < n; i++) DX_BOT(i, a[i + 1]);
  DX_BOT(i, (limb) 0);
}
#endif
#undef DX_TOP
#undef DX_BOT

void an_divexact_1(lp q, clp a, sz n, limb d) {
  unsigned z;
  if (n == 1) { q[0] = a[0] / d;  return; }
  if (n >= DIVEXACT_SPLIT) { divexact_1_split(q, a, n, d);  return; }
  z = (unsigned) arb_ctz(d);
  if (z) dx_hensel(q, a, n, d, z);
  else dx_hensel(q, a, n, d, 0);
}

void an_bdiv_1(lp q, clp a, sz n, limb d) { dx_hensel(q, a, n, d, 0); }

limb an_mod_1_any(clp a, sz n, limb d) { return an_mod_1(a, n, d); }

void an_bdiv_rows_c(lp q, lp t, sz qn, clp d, sz dn, limb dm) {
  sz i;
  for (i = 0; i + 1 < qn; i++) {
    limb qi = t[i] * dm, cy;
    sz l = MIN(dn, qn - i);
    q[i] = ~qi;
    cy = an_k.addmul_1(t + i, d, l, qi);
    if (l < qn - i) an_add_1(t + i + l, t + i + l, qn - i - l, cy);
  }
  q[i] = ~(t[i] * dm);
  an_add_1(q, q, qn, 1);
}

#define BDIV_DC an_k.bdiv_dc
#define DIVEXACT_APPR_Q 450
#define DIVEXACT_APPR_D 150
#define DIVEXACT_BIDI 28

static void bdiv_dc(lp q, lp t, sz qn, clp d, sz dn, limb dm, lp w) {
  sz h, k, m;
  limb c;
  if (qn < BDIV_DC || dn < BDIV_DC) {
    an_k.bdiv_rows(q, t, qn, d, dn, dm);
    return;
  }
  if (qn > 2 * dn) {
    while (qn > 2 * dn) {
      bdiv_dc(q, t, dn, d, dn, dm, w);
      an_mul_n(w, q, d, dn);
      c = an_sub_n(t + dn, t + dn, w + dn, dn);
      if (c) an_sub_1(t + 2 * dn, t + 2 * dn, qn - 2 * dn, c);
      q += dn;  t += dn;  qn -= dn;
    }
    bdiv_dc(q, t, qn, d, dn, dm, w);
    return;
  }
  h = qn / 2;  k = qn - h;
  bdiv_dc(q, t, h, d, MIN(dn, h), dm, w);
  if (dn <= h) {
    an_mul(w, q, h, d, dn);
    c = an_sub_n(t + h, t + h, w + h, dn);
    if (c && h + dn < qn) an_sub_1(t + h + dn, t + h + dn, k - dn, c);
  } else {
    lp u = w + 2 * h;
    m = MIN(dn, qn) - h;
    an_mul_n(w, q, d, h);
    if (m < k) an_mul(u, q, h, d + h, m);
    else if (k == h) an_mullo(u, q, d + h, k);
    else {
      lp v = u + k;
      an_copy(v, q, h);  v[h] = 0;
      an_mullo(u, v, d + h, k);
    }
    c = an_sub_n(t + h, t + h, w + h, h);
    if (k > h) t[qn - 1] -= c;
    an_sub_n(t + h, t + h, u, k);
  }
  bdiv_dc(q + h, t + h, k, d, MIN(dn, k), dm, w);
}

static void divexact_appr(lp q, clp n, sz nn, clp d, sz dn) {
  int s = arb_clz(d[dn - 1]), z = arb_ctz(d[0]);
  sz qn = nn - dn + 1, nnt = nn + (s != 0);
  limb n0 = z ? (n[0] >> z) | (n[1] << (LB - z)) : n[0];
  limb d0 = z ? (d[0] >> z) | (d[1] << (LB - z)) : d[0], qh;
  lp nt, qt;
  clp dt = d;
  TMP_DECL;
  TMP_MARK;
  nt = TMP_LIMBS(nnt);  qt = TMP_LIMBS(qn + 1);
  if (s) {
    lp u = TMP_LIMBS(dn);
    an_lshift(u, d, dn, (unsigned) s);
    dt = u;
    nt[nn] = an_lshift(nt, n, nn, (unsigned) s);
  } else an_copy(nt, n, nn);
  qh = an_div_appr(qt, nt, nnt, dt, dn);
  qt[nnt - dn] = qh;
  an_sub_1(qt, qt, nnt - dn + 1, qt[0] - n0 * arb_binv(d0));
  an_copy(q, qt, qn);
  TMP_FREE;
}

static void dx_low(lp q, clp n, sz nn, clp d, sz dn, sz qn) {
  lp t, dt;
  limb dm;
  int s;
  TMP_DECL;
  TMP_MARK;
  t = TMP_LIMBS(qn + 1);
  s = arb_ctz(d[0]);
  if (s) {
    sz dl = MIN(dn, qn + 1);
    dt = TMP_LIMBS(dl);
    an_rshift(dt, d, dl, (unsigned) s);
    if (dl < dn) dt[dl - 1] |= d[dl] << (LB - s);
    d = dt;  dn = an_norm(d, dl);
    an_rshift(t, n, qn, (unsigned) s);
    if (nn > qn) t[qn - 1] |= n[qn] << (LB - s);
  } else an_copy(t, n, qn);
  dn = MIN(dn, qn);
  dm = -arb_binv(d[0]);
  if (qn < BDIV_DC) an_k.bdiv_rows(q, t, qn, d, dn, dm);
  else bdiv_dc(q, t, qn, d, dn, dm, TMP_LIMBS(3 * qn));
  TMP_FREE;
}

static void divexact_bidi(lp q, clp n, sz nn, clp d, sz dn) {
  sz qn = nn - dn + 1, h = (qn + 1) / 2, k = qn - h, dt = MIN(dn, k + 3),
   j = dn - dt, o = h - 1 + j, nl = k + dt;
  unsigned s = (unsigned) arb_clz(d[dn - 1]);
  lp nt, dd, qt;
  limb del;
  TMP_DECL;
  TMP_MARK;
  nt = TMP_LIMBS(nl + 1);  dd = TMP_LIMBS(dt);  qt = TMP_LIMBS(k + 2);
  if (s) {
    an_lshift(dd, d + j, dt, s);
    if (j) dd[0] |= d[j - 1] >> (LB - s);
    nt[nl] = an_lshift(nt, n + o, nl, s);
    if (o) nt[0] |= n[o - 1] >> (LB - s);
    nl++;
  } else { an_copy(dd, d + j, dt);  an_copy(nt, n + o, nl); }
  qt[nl - dt] = an_div_appr(qt, nt, nl, dd, dt);
  dx_low(q, n, nn, d, dn, h);
  del = qt[0] - q[h - 1];
  if (del >> (LB - 1)) an_add_1(qt, qt, nl - dt + 1, -del);
  else an_sub_1(qt, qt, nl - dt + 1, del);
  an_copy(q + h, qt + 1, k);
  TMP_FREE;
}

static NOINLINE void dx_hensel2(lp q, clp n, sz nn, clp d) {
  limb d0 = d[0], d1 = d[1], di = arb_binv(d0), w0 = n[0], w1 = n[1], b = 0;
  sz qn = nn - 1, i;
#if ARB_X64 && ARB_GNU && LB == 64
  if (qn > 1) {
    limb t, h, qi, ca, cd;
    sd k = -(qn - 1);
    clp np = n + 2 + (qn - 1);
    lp qp = q + (qn - 1);
    __asm__("1:\n\t"
            "movq (%[np],%[k],8), %[t]\n\t"
            "movq %[w0], %%rax\n\t"
            "imulq %[di], %%rax\n\t"
            "movq %%rax, %[qi]\n\t"
            "mulq %[d1]\n\t"
            "movq %%rdx, %[h]\n\t"
            "movq %[w1], %[w0]\n\t"
            "subq %%rax, %[w0]\n\t"
            "movq %[qi], %%rax\n\t"
            "adcq %[b], %[h]\n\t"
            "movl $0, %k[b]\n\t"
            "adcq $0, %[b]\n\t"
            "mulq %[d0]\n\t"
            "movq %[qi], (%[qp],%[k],8)\n\t"
            "subq %%rdx, %[w0]\n\t"
            "adcq $0, %[h]\n\t"
            "adcq $0, %[b]\n\t"
            "subq %[h], %[t]\n\t"
            "adcq $0, %[b]\n\t"
            "movq %[t], %[w1]\n\t"
            "incq %[k]\n\t"
            "jnz 1b"
            : [w0] "+&r" (w0), [w1] "+&r" (w1), [b] "+&r" (b), [k] "+&r" (k),
              [t] "=&r" (t), [h] "=&r" (h), [qi] "=&r" (qi), "=&a" (ca),
              "=&d" (cd), "=m" (*(limb (*)[]) q)
            : [np] "r" (np), [qp] "r" (qp), [di] "m" (di), [d0] "m" (d0),
              [d1] "m" (d1), "m" (*(const limb (*)[]) n)
            : "cc");
  }
#else
  for (i = 0; i + 1 < qn; i++) {
    limb t = n[i + 2], qi = w0 * di, h0, l0, h1, l1, s, x, y, u, c, bb;
    UMUL(h0, l0, qi, d0);  UMUL(h1, l1, qi, d1);
    (void) l0;
    s = h0 + l1;  c = s < h0;
    x = w1 - s;  bb = w1 < s;
    u = h1 + c;
    y = t - b;  b = t < b;
    b += y < u;  y -= u;
    b += y < bb;  y -= bb;
    q[i] = qi;
    w0 = x;  w1 = y;
  }
#endif
  (void) i;
  q[qn - 1] = w0 * di;
}

void an_divexact(lp q, clp n, sz nn, clp d, sz dn) {
  sz qn;
  clp n0 = n;
  while (!d[0]) { d++;  n++;  dn--;  nn--; }
  if (dn == 1) {
    unsigned z = (unsigned) arb_ctz(d[0]);
    if (n == n0) an_divexact_1(q, n, nn, d[0]);
    else if (z) dx_hensel(q, n, nn, d[0], z);
    else dx_hensel(q, n, nn, d[0], 0);
    return;
  }
  if (dn == 2 && (d[0] & 1)) { dx_hensel2(q, n, nn, d);  return; }
  qn = nn - dn + 1;
  if ((4 * dn >= 3 * qn && qn >= DIVEXACT_BIDI &&
       qn < 2 * an_k.mulfft + 1000) ||
           (2 * dn >= qn && qn >= 150 && qn < 1500)) {
    divexact_bidi(q, n, nn, d, dn);
    return;
  }
  if (qn >= DIVEXACT_APPR_Q && dn >= DIVEXACT_APPR_D) {
    divexact_appr(q, n, nn, d, dn);  return;
  }
  dx_low(q, n, nn, d, dn, qn);
}

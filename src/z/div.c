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

enum { RT = 0, RF = 1, RC = 2, RM = 3 };

#define DIV_PM_MIN 4

static INLINE limb div21q(limb h, limb l, limb d) {
#if ARB_X64
  limb q, r;
  __asm__("divq %4" : "=a" (q), "=d" (r) : "0" (l), "1" (h), "r" (d));
  (void) r;
  return q;
#else
  limb q, r, di;
  unsigned s = arb_clz(d);
  if (s) { h = h << s | l >> (LB - s);  l <<= s;  d <<= s; }
  di = arb_inv(d);
  DIV21(q, r, h, l, d, di);
  (void) r;
  return q;
#endif
}

static NOINLINE void div22(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d,
                           int mode, int nneg, int qneg) {
  limb n1 = n->d[1], n0 = n->d[0], d1 = d->d[1], d0 = d->d[0], qh;
  limb ph, pl, mh, ml, r0, r1, neg, c, qc = 0;
  unsigned s = arb_clz(d1);
  int adj;
  if (!s) qh = n1 > d1 || (n1 == d1 && n0 >= d0);
  else qh = div21q(n1 >> (LB - s), n1 << s | n0 >> (LB - s),
                   d1 << s | d0 >> (LB - s));
  UMUL(ph, pl, qh, d0);
  UMUL(mh, ml, qh, d1);
  ml += ph;  mh += ml < ph;
  r0 = n0 - pl;  c = n0 < pl;
  r1 = n1 - ml;  neg = mh + (n1 < ml) + (r1 < c);  r1 -= c;
  while (neg) {
    r0 += d0;  c = r0 < d0;
    r1 += c;  neg -= r1 < c;
    r1 += d1;  neg -= r1 < d1;
    qh--;
  }
  adj = ((mode == RF && qneg) || (mode == RC && !qneg)) && (r0 | r1);
  if (adj) {
    qc = !++qh;
    c = d0 < r0;  r0 = d0 - r0;  r1 = d1 - r1 - c;
  }
  if (q) {
    lp qp = z_room(q, 2);
    ptrdiff_t m = qc ? 2 : qh ? 1 : 0;
    qp[0] = qh;  qp[1] = qc;
    q->n = qneg ? -m : m;
  }
  if (r) {
    lp rp = z_room(r, 2);
    ptrdiff_t m = r1 ? 2 : r0 ? 1 : 0;
    rp[0] = r0;  rp[1] = r1;
    r->n = nneg ^ adj ? -m : m;
  }
}

static NOINLINE void div1(az_ptr q, az_ptr r, az_srcptr n, limb d, int mode,
                          int nneg, int qneg) {
  sz nn = ZN(n), qn;
  limb rem;
  int adj;
  if (q) {
    lp qp = z_need(q, nn + 1);
    rem = an_divrem_1(qp, n->d, nn, d);
    qn = nn - (qp[nn - 1] == 0);
    adj = rem && ((mode == RF && qneg) || (mode == RC && !qneg));
    if (adj) { qp[qn] = an_add_1(qp, qp, qn, 1);  qn += qp[qn] != 0; }
    q->n = qneg ? -(ptrdiff_t) qn : (ptrdiff_t) qn;
  } else {
    rem = nn == 1 ? n->d[0] % d : an_mod_1(n->d, nn, d);
    adj = rem && ((mode == RF && qneg) || (mode == RC && !qneg));
  }
  if (r) {
    if (adj) rem = d - rem;
    z_need(r, 1)[0] = rem;
    r->n = !rem ? 0 : nneg ^ adj ? -1 : 1;
  }
}

static NOINLINE void divqr_any(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d,
                               int mode) {
  sz nn = ZN(n), dn = ZN(d), qn;
  int nneg = ZNEG(n), dneg = mode == RM ? 0 : ZNEG(d), qneg = nneg ^ dneg, adj;
  lp qp, rp;
  TMP_DECL;
  if (mode == RM) mode = RF;
  if (!dn) ARB_DIV0();
  if (nn == 2 && dn == 2) { div22(q, r, n, d, mode, nneg, qneg);  return; }
  adj = nn && ((mode == RF && qneg) || (mode == RC && !qneg));
  if (nn < dn && !adj) {
    if (r) az_set(r, n);
    if (q) q->n = 0;
    return;
  }
  if (dn == 1) { div1(q, r, n, d->d[0], mode, nneg, qneg);  return; }
  TMP_MARK;
  if (nn < dn) {
    rp = TMP_LIMBS(dn);
    an_sub(rp, d->d, dn, n->d, nn);
    if (q) { az_set_u64(q, 1);  if (qneg) q->n = -1; }
    if (r) z_setmag(r, rp, dn, mode == RF ? dneg : !dneg);
    TMP_FREE;
    return;
  }
  qn = nn - dn + 1;
  if (!r && dn > 1) {
    qp = q != n && q != d ? z_room(q, qn + 1) : TMP_LIMBS(qn + 1);
    adj = an_div_q(qp, n->d, nn, d->d, dn) &&
        ((mode == RF && qneg) || (mode == RC && !qneg));
    if (adj) { qp[qn] = an_add_1(qp, qp, qn, 1);  qn++; }
    if (qp == q->d) z_fix(q, qn, qneg);
    else z_setmag(q, qp, qn, qneg);
    TMP_FREE;
    return;
  }
  if (!q && dn >= DIV_PM_MIN && nn <= 2 * dn) {
    rp = r != d ? (r == n ? r->d : z_room(r, dn)) : TMP_LIMBS(dn);
    if (an_mod_pm(rp, n->d, nn, d->d, dn)) {
      adj = mode != RT && (mode == RF) == qneg && !an_zero_p(rp, dn);
      if (adj) an_sub_n(rp, d->d, rp, dn);
      if (rp == r->d) z_fix(r, dn, nneg ^ adj);
      else z_setmag(r, rp, dn, nneg ^ adj);
      TMP_FREE;
      return;
    }
  }
  qp = q && q != n && q != d && q != r ? z_room(q, qn + 1) : TMP_LIMBS(qn + 1);
  rp = r && r != d ? (r == n ? r->d : z_room(r, dn)) : TMP_LIMBS(dn);
  if (dn == 1) { rp[0] = an_divrem_1(qp, n->d, nn, d->d[0]); }
  else an_tdiv_qr(qp, rp, n->d, nn, d->d, dn);
  adj = ((mode == RF && qneg) || (mode == RC && !qneg)) && !an_zero_p(rp, dn);
  if (adj) {
    qp[qn] = an_add_1(qp, qp, qn, 1);
    qn++;
    an_sub_n(rp, d->d, rp, dn);
  }
  if (q) {
    if (qp == q->d) z_fix(q, qn, qneg);
    else z_setmag(q, qp, qn, qneg);
  }
  if (r) {
    if (rp == r->d) z_fix(r, dn, nneg ^ adj);
    else z_setmag(r, rp, dn, nneg ^ adj);
  }
  TMP_FREE;
}

static INLINE void divqr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d,
                         int mode) {
  sz nn = ZN(n), dn = ZN(d);
  if (nn < dn) {
    int qneg = ZNEG(n) ^ (mode == RM ? 0 : ZNEG(d));
    if (mode == RT || !nn || (mode == RC ? qneg : !qneg)) {
      if (r) az_set(r, n);
      if (q) q->n = 0;
      return;
    }
  }
  divqr_any(q, r, n, d, mode);
}

void az_tdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d) {
  divqr(q, r, n, d, RT);
}

void az_tdiv_q(az_ptr q, az_srcptr n, az_srcptr d) { divqr(q, NULL, n, d, RT); }
void az_tdiv_r(az_ptr r, az_srcptr n, az_srcptr d) { divqr(NULL, r, n, d, RT); }
void az_fdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d) {
  divqr(q, r, n, d, RF);
}

void az_fdiv_q(az_ptr q, az_srcptr n, az_srcptr d) { divqr(q, NULL, n, d, RF); }
void az_fdiv_r(az_ptr r, az_srcptr n, az_srcptr d) { divqr(NULL, r, n, d, RF); }
void az_cdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d) {
  divqr(q, r, n, d, RC);
}

void az_cdiv_q(az_ptr q, az_srcptr n, az_srcptr d) { divqr(q, NULL, n, d, RC); }
void az_cdiv_r(az_ptr r, az_srcptr n, az_srcptr d) { divqr(NULL, r, n, d, RC); }

void az_mod(az_ptr r, az_srcptr n, az_srcptr d) { divqr(NULL, r, n, d, RM); }

void az_divexact(az_ptr q, az_srcptr n, az_srcptr d) {
  sz nn = ZN(n), dn = ZN(d), qn;
  int neg = (n->n ^ d->n) < 0;
  lp t;
  TMP_DECL;
  if (!dn) ARB_DIV0();
  if (nn < dn) { q->n = 0;  return; }
  if (nn == 1) {
    limb v = n->d[0] / d->d[0];
    z_need(q, 1)[0] = v;
    q->n = !v ? 0 : neg ? -1 : 1;
    return;
  }
  qn = nn - dn + 1;
  if (dn == 1 || q != d) {
    limb d0 = d->d[0];
    lp qp = z_need(q, qn);
    if (dn == 1) an_divexact_1(qp, n->d, nn, d0);
    else an_divexact(qp, n->d, nn, d->d, dn);
    z_fix(q, qn, neg);
    return;
  }
  TMP_MARK;
  t = TMP_LIMBS(qn);
  an_divexact(t, n->d, nn, d->d, dn);
  z_setmag(q, t, qn, neg);
  TMP_FREE;
}

void az_divexact_u64(az_ptr q, az_srcptr n, u64 d) {
#if LB == 64
  sz nn = ZN(n);
  lp qp;
  if (!d) ARB_DIV0();
  if (!nn) { q->n = 0;  return; }
  qp = z_need(q, nn);
  an_divexact_1(qp, n->d, nn, d);
  nn -= qp[nn - 1] == 0;
  q->n = ZNEG(n) ? -(ptrdiff_t) nn : (ptrdiff_t) nn;
#else
  Z_U64(t, d);
  az_divexact(q, n, t);
#endif
}

static INLINE u64 divqr_u64(az_ptr q, az_ptr r, az_srcptr n, u64 d, int mode) {
  sz nn = ZN(n);
  int nneg = ZNEG(n);
  if (!d) ARB_DIV0();
#if LB == 64
  { limb rem;
    int adj;
    if (!nn) { if (q) q->n = 0;  if (r) r->n = 0;  return 0; }
    if (q) {
      lp qp = z_need(q, nn + 1);
      sz qn;
      rem = an_divrem_1(qp, n->d, nn, d);
      qn = nn - (qp[nn - 1] == 0);
      adj = rem && ((mode == RF && nneg) || (mode == RC && !nneg));
      if (adj) { qp[qn] = an_add_1(qp, qp, qn, 1);  qn += qp[qn] != 0; }
      q->n = nneg ? -(ptrdiff_t) qn : (ptrdiff_t) qn;
    } else {
      rem = nn == 1 ? n->d[0] % d : an_mod_1(n->d, nn, d);
      adj = rem && ((mode == RF && nneg) || (mode == RC && !nneg));
    }
    if (adj) rem = d - rem;
    if (r) {
      z_need(r, 1)[0] = rem;
      r->n = !rem ? 0 : nneg ^ adj ? -1 : 1;
    }
    return rem;
  }
#else
  { Z_U64(t, d);
    az_t rr;
    u64 v;
    az_init(rr);
    divqr(q, rr, n, t, mode);
    v = z_low64(rr->d, ZN(rr));
    if (r) az_set(r, rr);
    az_clear(rr);
    (void) nn;  (void) nneg;
    return v;
  }
#endif
}

u64 az_tdiv_qr_u64(az_ptr q, az_ptr r, az_srcptr n, u64 d) {
  return divqr_u64(q, r, n, d, RT);
}

u64 az_tdiv_q_u64(az_ptr q, az_srcptr n, u64 d) {
  return divqr_u64(q, NULL, n, d, RT);
}

u64 az_tdiv_r_u64(az_ptr r, az_srcptr n, u64 d) {
  return divqr_u64(NULL, r, n, d, RT);
}

u64 az_tdiv_u64(az_srcptr n, u64 d) { return divqr_u64(NULL, NULL, n, d, RT); }
u64 az_fdiv_qr_u64(az_ptr q, az_ptr r, az_srcptr n, u64 d) {
  return divqr_u64(q, r, n, d, RF);
}

u64 az_fdiv_q_u64(az_ptr q, az_srcptr n, u64 d) {
  return divqr_u64(q, NULL, n, d, RF);
}

u64 az_fdiv_r_u64(az_ptr r, az_srcptr n, u64 d) {
  return divqr_u64(NULL, r, n, d, RF);
}

u64 az_fdiv_u64(az_srcptr n, u64 d) { return divqr_u64(NULL, NULL, n, d, RF); }
u64 az_cdiv_q_u64(az_ptr q, az_srcptr n, u64 d) {
  return divqr_u64(q, NULL, n, d, RC);
}

static int low_zero(clp p, sz n, u64 k) {
  sz w = (sz) (k / LB), i;
  unsigned s = (unsigned) (k % LB);
  if (w >= n) return an_zero_p(p, n);
  Fi(w, if (p[i]) return 0);
  return !s || !(p[w] & (((limb) 1 << s) - 1));
}

static NOINLINE void q2exp(az_ptr q, az_srcptr n, u64 k, int up) {
  sz nn = ZN(n), w = (sz) (k / LB), qn, i;
  unsigned s = (unsigned) (k % LB);
  int neg = ZNEG(n), inc;
  lp qp;
  clp np;
  limb top;
  if (w >= nn) {
    inc = up && nn;
    if (inc) { z_need(q, 1)[0] = 1;  q->n = neg ? -1 : 1; }
    else q->n = 0;
    return;
  }
  inc = up && !low_zero(n->d, nn, k);
  qn = nn - w;
  qp = z_need(q, qn + 1);
  np = n->d + w;
  top = np[qn - 1] >> s;
  if (qn <= 4) {
    if (s) {
      Fi(qn - 1, qp[i] = np[i] >> s | np[i + 1] << (LB - s));  qp[qn - 1] = top;
    } else Fi(qn, qp[i] = np[i]);
  } else if (s) an_rshift(qp, np, qn, s);
  else an_copy(qp, np, qn);
  qn -= !top;
  if (inc) {
    if (!qn) qp[qn++] = 1;
    else { limb c = an_add_1(qp, qp, qn, 1);  qp[qn] = c;  qn += c != 0; }
  }
  q->n = neg ? -(ptrdiff_t) qn : (ptrdiff_t) qn;
}

static void q2_t(az_ptr q, az_srcptr n, u64 k) {
  sz nn = ZN(n), w = (sz) (k / LB), qn;
  unsigned s = (unsigned) (k % LB);
  ptrdiff_t qs;
  lp qp;
  clp np;
  limb top;
  if (w >= nn) { q->n = 0;  return; }
  qn = nn - w;
  qp = z_need(q, qn);
  np = n->d + w;
  top = np[qn - 1] >> s;
  qs = (ptrdiff_t) (qn - !top);
  q->n = n->n < 0 ? -qs : qs;
  if (qn <= 4) {
    sz i;
    Fi(qn - 1, qp[i] = s ? np[i] >> s | np[i + 1] << (LB - s) : np[i]);
    qp[qn - 1] = top;
  } else if (s) an_rshift(qp, np, qn, s);
  else an_copy(qp, np, qn);
}

static void q2_up(az_ptr q, az_srcptr n, u64 k) {
  sz nn = ZN(n), w = (sz) (k / LB), qn;
  unsigned s = (unsigned) (k % LB);
  ptrdiff_t qs;
  lp qp;
  clp np;
  limb top, q0;
  if (w >= nn) { q2exp(q, n, k, 1);  return; }
  q0 = w ? n->d[0] : n->d[0] & (((limb) 1 << s) - 1);
  if (!q0 && low_zero(n->d, nn, k)) { q2exp(q, n, k, 1);  return; }
  qn = nn - w;
  np = n->d + w;
  top = np[qn - 1] >> s;
  q0 = qn == 1 ? top : s ? np[0] >> s | np[1] << (LB - s) : np[0];
  if (q0 == LMAX) { q2exp(q, n, k, 1);  return; }
  qp = z_need(q, qn);
  np = n->d + w;
  qs = (ptrdiff_t) (qn - !top);
  qs += !qs;
  q->n = n->n < 0 ? -qs : qs;
  qp[0] = q0 + 1;
  if (qn <= 2) {
    if (qn == 2) qp[1] = top;
  } else if (s) an_rshift(qp + 1, np + 1, qn - 1, s);
  else an_copy(qp + 1, np + 1, qn - 1);
}

void az_tdiv_q_2exp(az_ptr q, az_srcptr n, u64 k) { q2_t(q, n, k); }
void az_fdiv_q_2exp(az_ptr q, az_srcptr n, u64 k) {
  if (n->n < 0) q2_up(q, n, k);
  else q2_t(q, n, k);
}

void az_cdiv_q_2exp(az_ptr q, az_srcptr n, u64 k) {
  if (n->n > 0) q2_up(q, n, k);
  else q2_t(q, n, k);
}

void az_tdiv_r_2exp(az_ptr r, az_srcptr n, u64 k) {
  sz nn = ZN(n), w = (sz) (k / LB), rn;
  unsigned s = (unsigned) (k % LB);
  lp rp;
  if (w >= nn) { az_set(r, n);  return; }
  { clp np = n->d;
    limb top = s ? np[w] & (((limb) 1 << s) - 1) : 0;
    rn = w + (s != 0);
    if (!top) { rn = w;  while (rn && !np[rn - 1]) rn--; }
    if (r == n) { if (top) r->d[w] = top; }
    else {
      sz cn = top ? w : rn;
      rp = z_room(r, rn);
      if (top) rp[w] = top;
      if (cn) z_copy(rp, np, cn);
    }
    r->n = ZNEG(n) ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
  }
}

void az_fdiv_r_2exp(az_ptr r, az_srcptr n, u64 k) {
  sz w = (sz) ((k + LB - 1) / LB), nn = ZN(n), m, i, j;
  unsigned s = (unsigned) (k % LB);
  lp rp;
  clp np;
  if (n->n >= 0) { az_tdiv_r_2exp(r, n, k);  return; }
  np = n->d;
  if (nn == 1 && w == 1) {
    limb v = -np[0];
    if (s) v &= ((limb) 1 << s) - 1;
    z_need(r, 1)[0] = v;
    r->n = v != 0;
    return;
  }
  if (np[0] && w - 1 < nn) {
    sz t = w - 1;
    limb lo = -np[0], top = t ? ~np[t] : lo;
    if (s) top &= ((limb) 1 << s) - 1;
    rp = r == n ? r->d : z_room(r, w);
    rp[0] = lo;
    if (t > 17) an_logic(rp + 1, np + 1, NULL, t - 1, AN_COM);
    else {
      for (i = 1; i + 2 <= t; i += 2) {
        limb x = np[i], y = np[i + 1];  rp[i] = ~x;  rp[i + 1] = ~y;
      }
      if (i < t) rp[i] = ~np[i];
    }
    rp[t] = top;
    if (top) r->n = (ptrdiff_t) w;
    else z_fix(r, t, 0);
    return;
  }
  for (j = 0; !np[j]; j++) ;
  if (j >= w || (s && j == w - 1 && !(np[j] & (((limb) 1 << s) - 1)))) {
    r->n = 0;  return;
  }
  { sz t = w - 1;
    limb top = t < j ? 0 : t == j ? -np[j] : t < nn ? ~np[t] : LMAX;
    if (s) top &= ((limb) 1 << s) - 1;
    rp = r == n ? z_need(r, w) : z_room(r, w);
    np = n->d;
    if (t > j) {
      m = MIN(nn, t);
      Fi(j, rp[i] = 0);
      rp[j] = -np[j];
      i = j + 1;
      if (m > i + 16) { an_logic(rp + i, np + i, NULL, m - i, AN_COM);  i = m; }
      for (; i < m; i++) rp[i] = ~np[i];
      for (; i < t; i++) rp[i] = LMAX;
    } else Fi(t, rp[i] = 0);
    rp[t] = top;
    if (top) r->n = (ptrdiff_t) w;
    else z_fix(r, t, 0);
  }
}

int az_divisible_p(az_srcptr n, az_srcptr d) {
  sz nn = ZN(n), dn = ZN(d);
  if (!dn) return nn == 0;
  if (!nn) return 1;
  if (nn < dn) return 0;
  return an_divisible(n->d, nn, d->d, dn);
}

#if LB == 64
static ARB_TLS limb binv_last;
#endif

int az_divisible_u64_p(az_srcptr n, u64 d) {
#if LB == 64
  sz nn = ZN(n);
  limb t = d, di, c;
  clp p = n->d;
  if (!d) return nn == 0;
  if (nn <= 1) return !nn || p[0] % d == 0;
  if (!(d & 1) || nn > 11) return an_divisible(p, nn, &t, 1);
  di = binv_last;
  if (di * d != 1) { di = arb_binv(d);  binv_last = di; }
  c = an_bmod_1(p, nn, d, di);
  return c == 0 || c == d;
#else
  Z_U64(t, d);
  return az_divisible_p(n, t);
#endif
}

int az_divisible_2exp_p(az_srcptr n, u64 k) { return low_zero(n->d, ZN(n), k); }

int az_congruent_p(az_srcptr a, az_srcptr b, az_srcptr m) {
  sz an = ZN(a), bn = ZN(b), mn = ZN(m), tn;
  limb sb[17];
  lp t = sb;
  int c;
  TMP_DECL;
  if (an < bn) { az_srcptr x = a;  a = b;  b = x;  SWAP(sz, an, bn); }
  if (mn == 1 && an <= 2) {
    limb xh = an > 1 ? a->d[1] : 0, xl = an ? a->d[0] : 0,
     yh = bn > 1 ? b->d[1] : 0, yl = bn ? b->d[0] : 0;
    limb z = m->d[0], u[3];
    u[2] = 0;
    if (ZNEG(a) != ZNEG(b) && bn) {
      limb k;
      u[0] = xl + yl;  k = u[0] < xl;
      u[1] = xh + yh;  u[2] = u[1] < xh;
      u[1] += k;  u[2] += u[1] < k;
    } else if (xh > yh || (xh == yh && xl >= yl))
      SUB2(u[1], u[0], xh, xl, yh, yl);
    else SUB2(u[1], u[0], yh, yl, xh, xl);
    return (u[2] ? an_mod_1(u, 3, z) : u[1] ? an_mod_1(u, 2, z) : u[0] % z) ==
        0;
  }
  if (an > 16) { TMP_MARK;  t = TMP_LIMBS(an + 1); }
  if (ZNEG(a) != ZNEG(b) && bn) {
    t[an] = an_add(t, a->d, an, b->d, bn);  tn = an + 1;
  } else if (an_cmp2(a->d, an, b->d, bn) >= 0) {
    an_sub(t, a->d, an, b->d, bn);  tn = an;
  } else { an_sub(t, b->d, bn, a->d, an);  tn = bn; }
  tn = an_norm(t, tn);
  c = !tn ? 1 : !mn ? 0 : tn < mn ? 0 : an_divisible(t, tn, m->d, mn);
  if (an > 16) TMP_FREE;
  return c;
}

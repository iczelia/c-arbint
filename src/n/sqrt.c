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
#include <float.h>
#include <math.h>

#define HB (LB / 2)
#define HMASK (((limb) 1 << HB) - 1)

static limb isqrt1(limb x) {
  limb s = (limb) (sd) sqrt((double) (sd) (x >> 1) * 2.0), top = HMASK;
  s = s > top ? top : s;
  s -= s * s > x;
  s += (s < top) & ((s + 1) * (s + 1) <= x);
  return s;
}

static limb udiv21(limb h, limb l, limb d, limb * r) {
#if ARB_X64
  limb q, rr;
  __asm__("divq %4" : "=a" (q), "=d" (rr) : "0" (l), "1" (h), "rm" (d));
  *r = rr;
  return q;
#elif ARB_DLIMB
  dlimb n = ((dlimb) h << LB) | l;
  *r = (limb) (n % d);
  return (limb) (n / d);
#else
  limb q = 0;
  int i;
  for (i = LB - 1; i >= 0; i--) {
    limb top = h >> (LB - 1);
    h = (h << 1) | ((l >> i) & 1);
    q <<= 1;
    if (top || h >= d) { h -= d;  q |= 1; }
  }
  *r = h;
  return q;
#endif
}

static limb sqrtrem2(limb * sp, limb * r0, limb n1, limb n0) {
  limb s1 = isqrt1(n1), r1 = n1 - s1 * s1, q, u, s, sov, rl, rh, qh, ql;
  limb d = 2 * s1;
  q = udiv21(r1 >> HB, (r1 << HB) | (n0 >> HB), d, &u);
  s = (s1 << HB) + q;
  sov = s < q;
  rh = u >> HB;  rl = (u << HB) | (n0 & HMASK);
  UMUL(qh, ql, q, q);
  SUB2(rh, rl, rh, rl, qh, ql);
  if ((sd) rh < 0) {
    limb tl = s << 1, th = 2 * sov + (s >> (LB - 1));
    th -= tl == 0;  tl--;
    ADD2(rh, rl, rh, rl, th, tl);
    s--;
  }
  *sp = s;  *r0 = rl;
  return rh;
}

static limb dc_sqrtrem_2(lp sp, lp np, limb approx) {
  limb s1, s0, r2, rm, q0, q, c, h, l, n0, n1, b, k;
  sd cc;
  q = sqrtrem2(&s1, &r2, np[3], np[2]);
  if (q) r2 -= s1;
  c = r2 >= s1;
  r2 -= c ? s1 : 0;
  q += c;
  q0 = udiv21(r2, np[1], s1, &rm);
  c = q0 & 1;
  s0 = (q0 >> 1) | (q << (LB - 1));
  if (UNLIKELY(s0 & approx)) { sp[0] = s0;  sp[1] = s1;  return 1; }
  q >>= 1;
  n1 = rm;
  if (c) { n1 += s1;  c = n1 < s1; }
  UMUL(h, l, s0, s0);
  n0 = np[0];
  b = n0 < l;  n0 -= l;
  k = n1 < h;  n1 -= h;  k += n1 < b;  n1 -= b;
  cc = (sd) c - (sd) (q + k);
  if (cc < 0) {
    limb t0, t1, top;
    s1 += q;  q = s1 < q;
    t0 = s0 << 1;  t1 = (s1 << 1) | (s0 >> (LB - 1));  top = s1 >> (LB - 1);
    n0 += t0;  k = n0 < t0;
    n1 += k;  k = n1 < k;  n1 += t1;  k += n1 < t1;
    cc += (sd) (top + k + 2 * q);
    k = !n0;  n0--;  n1 -= k;  cc -= (sd) (k & !(n1 + 1));
    k = !s0;  s0--;  s1 -= k;
  } else s1 += q;
  sp[0] = s0;  sp[1] = s1;  np[0] = n0;  np[1] = n1;
  return (limb) cc;
}

static limb dc_sqrtrem(lp sp, lp np, sz dn, limb approx, lp scratch) {
  sz l = dn / 2, h = dn - l;
  limb q, c, b;
  sd cc;
  if (dn == 2) return dc_sqrtrem_2(sp, np, approx);
  if (h == 1) q = sqrtrem2(sp + l, np + 2 * l, np[2 * l + 1], np[2 * l]);
  else q = dc_sqrtrem(sp + l, np + 2 * l, h, 0, scratch);
  if (q) an_sub_n(np + 2 * l, np + 2 * l, sp + l, h);
  if (h == 1) np[l] = an_divrem_1(scratch, np + l, dn, sp[l]);
  else scratch[l] = an_div_qr_norm(scratch, np + l, dn, sp + l, h);
  q += scratch[l];
  c = scratch[0] & 1;
  an_rshift(sp, scratch, l, 1);
  sp[l - 1] |= q << (LB - 1);
  if (UNLIKELY(sp[0] & approx)) return 1;
  q >>= 1;
  if (c) c = an_add_n(np + l, np + l, sp + l, h);
  an_sqr(np + dn, sp, l);
  b = q + an_sub_n(np, np, np + dn, 2 * l);
  cc = (sd) c - (sd) (l == h ? b : an_sub_1(np + 2 * l, np + 2 * l, 1, b));
  if (cc < 0) {
    q = an_add_1(sp + l, sp + l, h, q);
    cc += (sd) (an_addmul_1(np, sp, dn, 2) + 2 * q);
    cc -= (sd) an_sub_1(np, np, dn, 1);
    q -= an_sub_1(sp, sp, dn, 1);
  } else if (q) an_add_1(sp + l, sp + l, h, q);
  return (limb) cc;
}

static void dc_sqrt(lp sp, lp t, sz dn, limb mask, lp scratch) {
  sz l = (dn - 1) / 2, h = dn - l, i;
  limb q, qa, w;
  lp qp, sq, nc;
  TMP_DECL;
  q = dc_sqrtrem(sp + l, t + 2 * l, h, 0, scratch);
  if (q) an_sub_n(t + 2 * l, t + 2 * l, sp + l, h);
  TMP_MARK;
  qp = TMP_LIMBS(l + 2);
  if (l + 1 >= an_k.sqrt_appr) {
    nc = TMP_LIMBS(dn + 1);
    an_copy(nc, t + l - 1, dn + 1);
    qa = q + an_div_appr(qp, t + l - 1, dn + 1, sp + l, h);
    if (LIKELY(qa <= 1 && ((qp[1] & 1) || qp[0] >= AN_APPR_ERR + 4))) {
      an_rshift(sp, qp + 1, l, 1);
      sp[l - 1] |= qa << (LB - 1);
      TMP_FREE;
      return;
    }
    an_copy(t + l - 1, nc, dn + 1);
  }
  q += an_div_qr_norm(qp, t + l - 1, dn + 1, sp + l, h);
  if (UNLIKELY(q > 1)) { Fi(l, sp[i] = LMAX);  TMP_FREE;  return; }
  an_rshift(sp, qp + 1, l, 1);
  sp[l - 1] |= q << (LB - 1);
  if (LIKELY((qp[0] >> 2) | (qp[1] & 1) | (sp[0] & mask))) {
    TMP_FREE;  return;
  }
  w = qp[0];
  t[l - 1 + h] = an_addmul_1(t + l - 1, sp + l, h, w);
  sq = TMP_LIMBS(2 * l);
  an_sqr(sq, sp, l);
  if (an_zero_p(t + 2 * l, dn - 2 * l) && an_cmp(t, sq, 2 * l) < 0)
    an_sub_1(sp, sp, dn, 1);
  TMP_FREE;
}

static sz sqrtrem_2(lp s, lp rem, limb a1, limb a0) {
  int c = arb_clz(a1) / 2;
  limb r0, rh, x;
  if (!c) {
    rh = sqrtrem2(s, &r0, a1, a0);
    if (!rem) return 0;
    rem[0] = r0;  rem[1] = rh;
    return rh ? 2 : r0 != 0;
  }
  sqrtrem2(&x, &r0, (a1 << 2 * c) | (a0 >> (LB - 2 * c)), a0 << 2 * c);
  x >>= c;
  s[0] = x;
  if (!rem) return 0;
  rem[0] = a0 - x * x;
  return rem[0] != 0;
}

sz an_sqrtrem(lp s, lp rem, clp a, sz n) {
  sz tn, i, rn;
  int c;
  unsigned sh;
  limb rl, mask;
  lp t, sc;
  TMP_DECL;
  if (n == 1) {
    limb x = a[0], r = isqrt1(x);
    s[0] = r;
    if (rem) { rem[0] = x - r * r;  return rem[0] != 0; }
    return 0;
  }
  if (n == 2) return sqrtrem_2(s, rem, a[1], a[0]);
  TMP_MARK;
  tn = (n + 1) / 2;
  c = arb_clz(a[n - 1]) / 2;
  t = TMP_LIMBS(2 * tn + 1);
  sc = TMP_LIMBS(tn / 2 + 2);
  i = n & 1;
  t[0] = 0;
  if (c) an_lshift(t + i, a, n, (unsigned) (2 * c));
  else an_copy(t + i, a, n);
  sh = (unsigned) c + (n & 1 ? HB : 0);
  if (!rem && n >= an_k.sqrt_root && tn != 4) {
    dc_sqrt(s, t, tn, ((limb) 1 << sh) - 1, sc);
    if (sh) an_rshift(s, s, tn, sh);
    TMP_FREE;
    return 0;
  }
  if (!sh) {
    rl = dc_sqrtrem(s, t, tn, 0, sc);
    if (rem) { an_copy(rem, t, tn);  rem[tn] = rl;  rn = an_norm(rem, tn + 1); }
    else rn = 0;
    TMP_FREE;
    return rn;
  }
  mask = ((limb) 1 << sh) - 1;
  rl = dc_sqrtrem(s, t, tn, rem ? 0 : mask - 1, sc);
  if (rem) {
    limb s0 = s[0] & mask, cy;
    unsigned c2 = 2 * sh;
    lp tp = t;
    sz m = tn;
    rl += an_addmul_1(tp, s, tn, 2 * s0);
    cy = an_submul_1(tp, &s0, 1, s0);
    rl -= tn > 1 ? an_sub_1(tp + 1, tp + 1, tn - 1, cy) : cy;
    tp[tn] = rl;
    if (c2 < LB) m++;
    else { tp++;  c2 -= LB; }
    if (c2) an_rshift(rem, tp, m, c2);
    else an_copy(rem, tp, m);
    rn = an_norm(rem, m);
  } else rn = 0;
  an_rshift(s, s, tn, sh);
  TMP_FREE;
  return rn;
}

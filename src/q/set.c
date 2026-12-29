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
#include <stdarg.h>
#include <math.h>

#define GETD_K 54
#define GETD_E 1000

void aq_init(aq_ptr q) {
  az_init(QN(q));
  QD(q)->d = arb_alloc_limbs(1);  QD(q)->cap = 1;
  QD(q)->d[0] = 1;  QD(q)->n = 1;
}

void aq_inits(aq_ptr q, ...) {
  va_list ap;
  va_start(ap, q);
  while (q) { aq_init(q);  q = va_arg(ap, aq_ptr); }
  va_end(ap);
}

void aq_clear(aq_ptr q) { az_clear(QN(q));  az_clear(QD(q)); }

void aq_clears(aq_ptr q, ...) {
  va_list ap;
  va_start(ap, q);
  while (q) { aq_clear(q);  q = va_arg(ap, aq_ptr); }
  va_end(ap);
}

void aq_swap(aq_ptr a, aq_ptr b) {
  aq_struct t = *a;
  *a = *b;  *b = t;
}

void q_reduce(az_ptr n, az_ptr d) {
  sz nn = ZN(n), dn = ZN(d), gn;
  lp g;
  TMP_DECL;
  if (!nn) { q_one(d);  return; }
  if (dn == 1 && d->d[0] == 1) return;
  if (dn == 1 || nn == 1) {
    limb v = dn == 1 ? an_gcd_1(n->d, nn, d->d[0]) : an_gcd_1(d->d, dn, n->d[0]);
    if (v == 1) return;
    an_divexact_1(n->d, n->d, nn, v);  an_divexact_1(d->d, d->d, dn, v);
    z_fix(n, nn, ZNEG(n));  z_fix(d, dn, 0);
    return;
  }
  TMP_MARK;
  g = TMP_LIMBS(MAX(nn, dn) + 1);
  gn = an_gcd(g, n->d, nn, d->d, dn);
  if (gn > 1 || g[0] != 1) {
    an_divexact(n->d, n->d, nn, g, gn);  an_divexact(d->d, d->d, dn, g, gn);
    z_fix(n, nn - gn + 1, ZNEG(n));  z_fix(d, dn - gn + 1, 0);
  }
  TMP_FREE;
}

void aq_canonicalize(aq_ptr q) {
  az_ptr n = QN(q), d = QD(q);
  if (!d->n) ARB_DIV0();
  if (ZNEG(d)) { n->n = -n->n;  d->n = -d->n; }
  q_reduce(n, d);
}

void aq_set(aq_ptr r, aq_srcptr a) {
  if (r == a) return;
  q_zset(QN(r), QN(a));  q_zset(QD(r), QD(a));
}

void aq_set_z(aq_ptr r, az_srcptr a) { az_set(QN(r), a);  q_one(QD(r)); }

void aq_set_zz(aq_ptr r, az_srcptr n, az_srcptr d) {
  int neg = (n->n ^ d->n) < 0;
  if (!d->n) ARB_DIV0();
  if (QN(r) == d && QD(r) == n) az_swap(QN(r), QD(r));
  else if (QN(r) == d) { az_set(QD(r), d);  az_set(QN(r), n); }
  else { az_set(QN(r), n);  az_set(QD(r), d); }
  QN(r)->n = neg ? -(ptrdiff_t) ZN(QN(r)) : (ptrdiff_t) ZN(QN(r));
  QD(r)->n = (ptrdiff_t) ZN(QD(r));
  q_reduce(QN(r), QD(r));
}

void aq_set_u64(aq_ptr r, u64 n, u64 d) {
  u64 g;
  if (!d) ARB_DIV0();
  if (!n) { QN(r)->n = 0;  q_one(QD(r));  return; }
  if (LB < 64) {
    az_set_u64(QN(r), n);  az_set_u64(QD(r), d);  q_reduce(QN(r), QD(r));
    return;
  }
  g = d == 1 ? 1 : q_gcd11((limb) n, (limb) d);
  az_set_u64(QN(r), n / g);  az_set_u64(QD(r), d / g);
}

void aq_set_i64(aq_ptr r, i64 n, u64 d) {
  aq_set_u64(r, n < 0 ? -(u64) n : (u64) n, d);
  if (n < 0) QN(r)->n = -QN(r)->n;
}

static INLINE int ctz64(u64 x) {
  return LB == 64 || (u32) x ? arb_ctz((limb) x) : 32 + arb_ctz((limb) (x >> 32));
}

void aq_set_d(aq_ptr r, double v) {
  u64 u, m;
  int e, t;
  memcpy(&u, &v, 8);
  e = (int) (u >> 52 & 0x7ff);
  if (e == 0x7ff) arb_fatal("aq_set_d: not finite");
  m = u & ((UINT64_C(1) << 52) - 1);
  if (e) m |= UINT64_C(1) << 52;
  else e = 1;
  if (!m) { QN(r)->n = 0;  q_one(QD(r));  return; }
  e -= 1075;
  if (e >= 0) {
    az_set_u64(QN(r), m);  az_mul_2exp(QN(r), QN(r), (u64) e);
    q_one(QD(r));
  } else {
    t = MIN(ctz64(m), -e);
    m >>= t;  e += t;
    az_set_u64(QN(r), m);
    QD(r)->n = 0;  az_setbit(QD(r), (size_t) -e);
  }
  if (u >> 63) QN(r)->n = -QN(r)->n;
}

static lp shl(clp a, sz an, sz k, sz * tn) {
  sz w = k / LB, n = an + w + 1;
  lp t = TMP_LIMBS(n);
  an_zero(t, w);
  if (k % LB) t[n - 1] = an_lshift(t + w, a, an, (unsigned) (k % LB));
  else { an_copy(t + w, a, an);  t[n - 1] = 0; }
  *tn = an_norm(t, n);
  return t;
}

static INLINE limb div21(limb h, limb l, limb d) {
  limb q, r;
#if ARB_X64
  __asm__("divq %4" : "=a" (q), "=d" (r) : "0" (l), "1" (h), "r" (d));
#else
  int s = arb_clz(d);
  d <<= s;
  if (s) { h = (h << s) | (l >> (LB - s));  l <<= s; }
  DIV21(q, r, h, l, d, arb_inv(d));
#endif
  (void) r;
  return q;
}

static double get_d22(limb x1, limb x0, limb y1, limb y0, int k, int neg) {
  limb q, n2, n1, n0, r1, r0;
  u64 u;
  double v;
  int s = y1 ? arb_clz(y1) : 0, t = k + s, b;
  if (s) { y1 = (y1 << s) | (y0 >> (LB - s));  y0 <<= s; }
  if (t <= -LB) { n2 = n1 = 0;  n0 = x1 >> (-t - LB); }
  else if (t < 0) {
    n2 = 0;  n1 = x1 >> -t;  n0 = (x0 >> -t) | (x1 << (LB + t));
  }
  else if (t >= 2 * LB) { n2 = x0 << (t - 2 * LB);  n1 = n0 = 0; }
  else {
    if (t >= LB) { n2 = x1;  n1 = x0;  n0 = 0;  t -= LB; }
    else { n2 = 0;  n1 = x1;  n0 = x0; }
    if (t) {
      n2 = (n2 << t) | (n1 >> (LB - t));  n1 = (n1 << t) | (n0 >> (LB - t));
      n0 <<= t;
    }
  }
  if (y1) DIV32(q, r1, r0, n2, n1, n0, y1, y0, arb_inv32(y1, y0));
  else q = div21(n1, n0, y0);
  (void) r1;  (void) r0;
  b = LB - arb_clz(q);
  if (b > 53) { q >>= b - 53;  k -= b - 53; }
  u = (u64) (1023 - k) << 52;
  memcpy(&v, &u, 8);
  v *= (double) q;
  return neg ? -v : v;
}

static sd top2(clp p, sz n, limb * h, limb * l) {
  int c = arb_clz(p[n - 1]);
  limb a = p[n - 1], b = n > 1 ? p[n - 2] : 0, d = n > 2 ? p[n - 3] : 0;
  *h = c ? a << c | b >> (LB - c) : a;
  *l = c ? b << c | d >> (LB - c) : b;
  return (sd) (n * LB) - c - 2 * LB;
}

static int get_dbig(clp np, sz nn, clp dp, sz dn, int neg, double * v) {
  limb x1, x0, y1, y0, z1, z0;
  sd e = top2(np, nn, &x1, &x0) - top2(dp, dn, &y1, &y0);
  double a, b, c;
  u64 u = (u64) (1023 + e) << 52;
  if (!~x1 && !~x0) return 0;
  if (!~y1 && !~y0) return 0;
  z0 = x0 + 1;  z1 = x1 + !z0;
  a = get_d22(x1, x0, y1 + !(y0 + 1), y0 + 1, GETD_K, 0);
  b = get_d22(z1, z0, y1, y0, GETD_K, 0);
  if (a != b) return 0;
  memcpy(&c, &u, 8);
  *v = neg ? -a * c : a * c;
  return 1;
}

double aq_get_d(aq_srcptr a) {
  sz nn = ZN(QN(a)), dn = ZN(QD(a)), tn, qn, b;
  sd e;
  int k, neg = ZNEG(QN(a));
  clp np = QN(a)->d, dp = QD(a)->d;
  lp q;
  u64 m;
  double v;
  TMP_DECL;
  if (!nn) return 0;
  e = (sd) (nn * LB - (sz) arb_clz(np[nn - 1])) -
      (sd) (dn * LB - (sz) arb_clz(dp[dn - 1]));
  if (e > 1025) return neg ? -HUGE_VAL : HUGE_VAL;
  if (e < -1080) return 0.0;
  k = e < -1020 ? 1074 : 54 - (int) e;
  if (LB == 64 && nn <= 2 && dn <= 2)
    return get_d22(nn > 1 ? np[1] : 0, np[0], dn > 1 ? dp[1] : 0, dp[0], k, neg);
  if (LB == 64 && e > -GETD_E && e < GETD_E && get_dbig(np, nn, dp, dn, neg, &v))
    return v;
  TMP_MARK;
  if (k >= 0) {
    lp t = shl(np, nn, (sz) k, &tn);
    qn = tn - dn + 1;
    q = TMP_LIMBS(qn + 1);
    an_div_q(q, t, tn, dp, dn);
  } else {
    lp t = shl(dp, dn, (sz) -k, &tn);
    qn = nn - tn + 1;
    q = TMP_LIMBS(qn + 1);
    an_div_q(q, np, nn, t, tn);
  }
  qn = an_norm(q, qn);
  if (!qn) { TMP_FREE;  return 0.0; }
  b = qn * LB - (sz) arb_clz(q[qn - 1]);
  if (b > 53) {
    sz d = b - 53, w = d / LB;
    if (d % LB) an_rshift(q, q + w, qn - w, (unsigned) (d % LB));
    else an_copy(q, q + w, qn - w);
    qn -= w;
    k -= (int) d;
  }
  m = z_low64(q, qn);
  TMP_FREE;
  v = ldexp((double) m, -k);
  return neg ? -v : v;
}

int aq_set_str(aq_ptr r, const char * s, int base) {
  const char * p = strchr(s, '/');
  char * b;
  sz len;
  TMP_DECL;
  if (!p) {
    if (az_set_str(QN(r), s, base)) return -1;
    q_one(QD(r));
    return 0;
  }
  len = (sz) (p - s);
  TMP_MARK;
  b = (char *) TMP_BYTES(len + 1);
  memcpy(b, s, len);  b[len] = 0;
  if (az_set_str(QN(r), b, base) || az_set_str(QD(r), p + 1, base) ||
      !QD(r)->n) {
    TMP_FREE;
    QN(r)->n = 0;  q_one(QD(r));
    return -1;
  }
  TMP_FREE;
  if (ZNEG(QD(r))) { QN(r)->n = -QN(r)->n;  QD(r)->n = -QD(r)->n; }
  q_reduce(QN(r), QD(r));
  return 0;
}

char * aq_get_str(char * s, int base, aq_srcptr a) {
  sz cap = 0, len;
  int own = s == NULL, b = base < 0 ? -base : base;
  if (b < 2 || b > 62) return NULL;
  if (own) {
    cap = (sz) az_sizeinbase(QN(a), base) + (sz) az_sizeinbase(QD(a), base) + 3;
    s = (char *) arb_alloc(cap);
  }
  az_get_str(s, base, QN(a));
  len = (sz) strlen(s);
  if (!QONE(QD(a))) {
    s[len++] = '/';
    az_get_str(s + len, base, QD(a));
    len += (sz) strlen(s + len);
  }
  if (own && len + 1 != cap) s = (char *) arb_realloc(s, cap, len + 1);
  return s;
}

size_t aq_out_str(FILE * f, int base, aq_srcptr a) {
  char * s;
  size_t n, w;
  if (!f) f = stdout;
  s = aq_get_str(NULL, base, a);
  if (!s) return 0;
  n = strlen(s);
  w = fwrite(s, 1, n, f);
  arb_free(s, (sz) n + 1);
  return w;
}

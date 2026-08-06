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
#include <float.h>
#include <math.h>

static void pow_1(az_ptr r, limb v, unsigned s, u64 e, int neg) {
  limb sb[2][16], x0 = v, h = 0, l = 0, y;
  lp x, t, rp;
  sz rn, cap, w;
  u64 bits;
  int i = arb_ilog2(e) - 1, more = 0;
  TMP_DECL;
  for (; i >= 0; i--) {
    UMUL(h, l, x0, x0);
    if (h) { more = (int) ((e >> i) & 1);  break; }
    y = l;
    if ((e >> i) & 1) { UMUL(h, l, y, v);  if (h) break; }
    x0 = l;
  }
  w = (sz) ((u64) s * e / LB);  s = (unsigned) ((u64) s * e % LB);
  if (i < 0) {
    rp = z_room(r, w + 2);
    an_zero(rp, w);
    rp[w] = x0 << s;  rp[w + 1] = s ? x0 >> (LB - s) : 0;
    rn = w + 1 + (rp[w + 1] != 0);
    r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    return;
  }
  bits = (u64) (LB - arb_clz(v)) * e;
  cap = (sz) (bits / LB) + 2;
  if (cap <= 16) { x = sb[0];  t = sb[1]; }
  else { TMP_MARK;  x = TMP_LIMBS(cap);  t = TMP_LIMBS(cap); }
  x[0] = l;  x[1] = h;  rn = 2;
  if (more) { x[2] = an_mul_1(x, x, 2, v);  rn += x[2] != 0; }
  for (i--; i >= 0; i--) {
    an_sqr(t, x, rn);
    rn = 2 * rn;  rn -= !t[rn - 1];
    if ((e >> i) & 1) { t[rn] = an_mul_1(t, t, rn, v);  rn += t[rn] != 0; }
    SWAP(lp, x, t);
  }
  rp = z_room(r, rn + w + 1);
  an_zero(rp, w);
  if (s) { rp[rn + w] = an_lshift(rp + w, x, rn, s);  rn += rp[rn + w] != 0; }
  else an_copy(rp + w, x, rn);
  rn += w;
  r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
  if (cap > 16) TMP_FREE;
}

void az_pow_u64(az_ptr r, az_srcptr b, u64 e) {
  sz bn = ZN(b), rn, cap;
  int neg = ZNEG(b) && (e & 1), i;
  lp x, t, bp;
  u64 bits;
  TMP_DECL;
  if (!e) { az_set_u64(r, 1);  return; }
  if (!bn) { r->n = 0;  return; }
  if (e == 1) { az_set(r, b);  return; }
  if (e == 2) { az_mul(r, b, b);  return; }
  if (bn == 1) {
    limb v = b->d[0];
    unsigned s = (unsigned) arb_ctz(v);
    v >>= s;
    if (v == 1) {
      u64 k = (u64) s * e;
      sz kw = (sz) (k / LB);
      lp rp = z_room(r, kw + 1);
      an_zero(rp, kw);
      rp[kw] = (limb) 1 << (k % LB);
      r->n = neg ? -(ptrdiff_t) (kw + 1) : (ptrdiff_t) (kw + 1);
      return;
    }
    pow_1(r, v, s, e, neg);
    return;
  }
  bits = (u64) (bn * LB - (sz) arb_clz(b->d[bn - 1])) * e;
  cap = (sz) (bits / LB) + 2;
  TMP_MARK;
  if (r != b) {
    int w = arb_ilog2(e) - 1;
    u64 f;
    lp rp = z_room(r, cap);
    for (f = e; f; f &= f - 1) w++;
    t = TMP_LIMBS(cap);
    if (w & 1) x = t, t = rp;
    else x = rp;
    bp = b->d;
  } else {
    x = TMP_LIMBS(cap);  t = TMP_LIMBS(cap);  bp = TMP_LIMBS(bn);
    an_copy(bp, b->d, bn);
  }
  an_copy(x, bp, bn);
  rn = bn;
  for (i = arb_ilog2(e) - 1; i >= 0; i--) {
    an_sqr(t, x, rn);
    rn = an_norm(t, 2 * rn);
    if ((e >> i) & 1) {
      if (rn >= bn) an_mul(x, t, rn, bp, bn);
      else an_mul(x, bp, bn, t, rn);
      rn = an_norm(x, rn + bn);
      SWAP(lp, x, t);
    }
    SWAP(lp, x, t);
  }
  if (x == r->d) r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
  else z_setmag(r, x, rn, neg);
  TMP_FREE;
}

void az_u64_pow_u64(az_ptr r, u64 b, u64 e) {
#if LB == 64
  unsigned s;
  if (b <= 1 || e <= 1) { az_set_u64(r, !e ? 1 : b);  return; }
  s = (unsigned) arb_ctz(b);
  if (b >> s == 1) {
    az_set_u64(r, 1);  az_mul_2exp(r, r, (u64) s * e);  return;
  }
  pow_1(r, b >> s, s, e, 0);
#else
  Z_U64(t, b);
  az_pow_u64(r, t, e);
#endif
}

static NOINLINE void sqrtrem_any(az_ptr r, az_ptr rem, az_srcptr a) {
  sz n = ZN(a), sn = (n + 1) / 2, rn;
  lp s, t;
  TMP_DECL;
  if (a->n < 0) arb_fatal("square root of a negative number");
  if (!n) { if (r) r->n = 0;  if (rem) rem->n = 0;  return; }
  if (r && !rem && r != a) {
    an_sqrtrem(z_room(r, sn), NULL, a->d, n);
    r->n = (ptrdiff_t) sn;
    return;
  }
  if (n <= 16) {
    limb sb[8], tb[16];
    int dr = r && r != a, dm = rem && rem != a;
    lp sp = dr ? z_room(r, sn) : sb, tp = dm ? z_room(rem, n) : rem ? tb : NULL;
    rn = an_sqrtrem(sp, tp, a->d, n);
    if (r) {
      if (!dr) { lp p = z_room(r, sn);  sz i;  Fi(sn, p[i] = sb[i]); }
      r->n = (ptrdiff_t) sn;
    }
    if (rem) {
      if (!dm) { lp p = z_room(rem, rn);  sz i;  Fi(rn, p[i] = tb[i]); }
      rem->n = (ptrdiff_t) rn;
    }
    return;
  }
  TMP_MARK;
  s = TMP_LIMBS(sn);
  t = rem ? TMP_LIMBS(n) : NULL;
  rn = an_sqrtrem(s, t, a->d, n);
  if (r) z_setmag(r, s, sn, 0);
  if (rem) z_setmag(rem, t, rn, 0);
  TMP_FREE;
}

static void sqrtrem(az_ptr r, az_ptr rem, az_srcptr a) {
  ptrdiff_t n = a->n;
  if ((size_t) n - 1 < 2 && r != a && rem != a && (!r || r->cap) &&
      (!rem || rem->cap >= 2)) {
    limb sb;
    sz rn = an_sqrtrem(r ? r->d : &sb, rem ? rem->d : NULL, a->d, (sz) n);
    if (r) r->n = 1;
    if (rem) rem->n = (ptrdiff_t) rn;
    return;
  }
  sqrtrem_any(r, rem, a);
}

void az_sqrt(az_ptr r, az_srcptr a) { sqrtrem(r, NULL, a); }
void az_sqrtrem(az_ptr r, az_ptr rem, az_srcptr a) {
  if (r == rem) { sqrtrem(NULL, rem, a);  return; }
  sqrtrem(r, rem, a);
}

static sz pow_n(lp r, lp t, clp b, sz bn, u64 e) {
  lp x = r;
  sz rn = bn;
  int i;
  if (e == 2) { an_sqr(r, b, bn);  return an_norm(r, 2 * bn); }
  an_copy(x, b, bn);
  for (i = arb_ilog2(e) - 1; i >= 0; i--) {
    an_sqr(t, x, rn);
    rn = an_norm(t, 2 * rn);
    if (!((e >> i) & 1)) SWAP(lp, x, t);
    else if (bn == 1) {
      t[rn] = an_mul_1(t, t, rn, b[0]);  rn += t[rn] != 0;  SWAP(lp, x, t);
    } else {
      if (rn >= bn) an_mul(x, t, rn, b, bn);
      else an_mul(x, b, bn, t, rn);
      rn = an_norm(x, rn + bn);
    }
  }
  if (x != r) an_copy(r, x, rn);
  return rn;
}

static sz shr_bits(lp r, clp a, sz an, u64 b) {
  sz w = (sz) (b / LB);
  unsigned c = (unsigned) (b % LB);
  if (w >= an) return 0;
  if (c) an_rshift(r, a + w, an - w, c);
  else an_copy(r, a + w, an - w);
  return an_norm(r, an - w);
}

static sz shl_bits(lp r, clp a, sz an, u64 b) {
  sz w = (sz) (b / LB);
  unsigned c = (unsigned) (b % LB);
  if (!an) return 0;
  an_zero(r, w);
  if (!c) { an_copy(r + w, a, an);  return an + w; }
  r[an + w] = an_lshift(r + w, a, an, c);
  return an + w + (r[an + w] != 0);
}

static u64 nbits_n(clp a, sz an) {
  return an ? (u64) an * LB - (u64) arb_clz(a[an - 1]) : 0;
}

static sz root_up_n(lp x, clp a, sz an, u64 k) {
  u64 nb = nbits_n(a, an), g = (u64) arb_ilog2(k) + 6, S[64], h[64],
    R = (nb - 1) / k + 1, R0 = R, B = 46;
  int L = 0, j;
  sz xn, cap, pn, qn, tn, yn;
  lp y, p, t, q, d, z;
  TMP_DECL;
  S[0] = 0;
#if LDBL_MANT_DIG == 64
  if (k <= 256) B = 58;
#endif
  while (R > B) {
    h[L] = R > g + 2 ? (R - g) / 2 : 1;
    S[L + 1] = S[L] + h[L];
    L++;
    R = (nb - k * S[L] - 1) / k + 1;
  }
  { u64 e = nb - k * S[L];
    unsigned c = (unsigned) arb_clz(a[an - 1]);
    double f;
#if LB == 64
    u64 top = a[an - 1] << c;
    if (c && an > 1) top |= a[an - 2] >> (LB - c);
#else
    u64 top = (u64) a[an - 1] << (32 + c);
    if (an > 1) top |= (u64) a[an - 2] << c;
    if (c && an > 2) top |= a[an - 3] >> (LB - c);
#endif
    f = ldexp(pow(ldexp((double) top, (int) (e % k) - 64), 1.0 / (double) k),
              (int) (e / k));
#if LDBL_MANT_DIG == 64
    if (R > 46) {
      long double A = ldexpl((long double) top, (int) e - 64),
     x0 = floorl((long double) f + 0.5L), w = 1, b = x0;
      u64 m = k - 1;
      while (m) {
        if (m & 1) w *= b;
        m >>= 1;
        if (m) b *= b;
      }
      xn = z_u64(x, (u64) floorl(x0 - (w * x0 - A) / ((long double) k * w) +
                                 0.125L));
    } else
#endif
    xn = z_u64(x, (u64) floor(f + 0.0625));
  }
  if (!L) return xn;
  TMP_MARK;
  cap = (sz) (((k - 1) * (R0 + 2)) / LB) + 4;
  y = TMP_LIMBS(R0 / LB + 4);  p = TMP_LIMBS(cap);
  t = TMP_LIMBS(MAX(cap, an + 1));
  d = TMP_LIMBS(R0 / LB + 4);  q = TMP_LIMBS(an + 2);
  z = TMP_LIMBS(cap + R0 / LB + 8);
  for (j = L - 1; j >= 0; j--) {
    u64 kh = (k - 1) * h[j], C, cw, s1 = 0, yb, top;
    i64 sh;
    sz zn, en, wn;
    clp ps;
    limb c;
    an_copy(y, x, xn);
    c = an_add_1(y, y, xn, 1);
    yn = xn;
    if (c) y[yn++] = c;
    pn = pow_n(p, t, y, yn, k - 1);
    cw = nbits_n(p, pn);
    cw = cw > h[j] + g + 8 ? cw - (h[j] + g + 8) : 0;
    C = cw + kh;
    wn = shr_bits(d, p, pn, cw);
    c = an_mul_1(d, d, wn, (limb) k);
    if (c) d[wn++] = c;
    if (cw) { c = an_add_1(d, d, wn, (limb) k);  if (c) d[wn++] = c; }
    yb = nbits_n(y, yn);
    top = C + h[j] + 1;
    if (top > k * h[j] + yb) s1 = top - k * h[j] - yb;
    if (s1 >= nbits_n(p, pn)) s1 = 0;
    ps = p;  tn = pn;
    if (s1) { tn = shr_bits(t, p, pn, s1);  ps = t; }
    if (tn >= yn) an_mul(z, ps, tn, y, yn);
    else an_mul(z, y, yn, ps, tn);
    zn = an_norm(z, tn + yn);
    sh = (i64) (s1 + k * h[j]) - (i64) C;
    tn = sh >= 0 ? shl_bits(t, z, zn, (u64) sh) : shr_bits(t, z, zn, (u64) -sh);
    qn = shr_bits(q, a, an, k * S[j] + C);
    en = 0;
    if (an_cmp2(t, tn, q, qn) > 0) {
      an_sub(t, t, tn, q, qn);
      an_sub_1(t, t, tn, 1);
      en = an_norm(t, tn);
    }
    if (en >= wn) {
      qn = en - wn + 1;
      an_div_q(z, t, en, d, wn);
      qn = an_norm(z, qn);
    } else qn = 0;
    xn = shl_bits(x, y, yn, h[j]);
    if (qn) an_sub(x, x, xn, z, qn);
    an_sub_1(x, x, xn, 1);
    xn = an_norm(x, xn);
  }
  TMP_FREE;
  return xn;
}

#if ARB_DLIMB && LB == 64
static dlimb pow_sat(limb x, u64 k) {
  dlimb p = 1, m = ~(dlimb) 0;
  for (; k; k--) {
    if (x && p > m / x) return m;
    p *= x;
  }
  return p;
}
#endif

static int root_any(az_ptr r, az_ptr rem, az_srcptr a, u64 k) {
  sz n = ZN(a), xn, pn, cap;
  int neg = ZNEG(a), c;
  lp x, p, t;
  TMP_DECL;
  if (!n) { if (r) r->n = 0;  if (rem) rem->n = 0;  return 1; }
#if ARB_DLIMB && LB == 64
  if (n <= 2) {
    dlimb v = n == 2 ? (dlimb) a->d[1] << 64 | a->d[0] : a->d[0], q;
    limb y = (limb) (pow((double) v, 1.0 / (double) k) + 0.5);
    while ((q = pow_sat(y, k)) > v) y--;
    for (;;) {
      dlimb q1 = pow_sat(y + 1, k);
      if (q1 > v) break;
      y++;  q = q1;
    }
    c = v == q;
    if (rem) {
      v -= q;
      z_need(rem, 2);
      rem->d[0] = (limb) v;  rem->d[1] = (limb) (v >> 64);
      z_fix(rem, 2, neg);
    }
    if (r) { az_set_u64(r, y);  if (neg) r->n = -r->n; }
    return c;
  }
#endif
  TMP_MARK;
  cap = n + (sz) k + 3;
  x = TMP_LIMBS(cap);  p = TMP_LIMBS(cap);  t = TMP_LIMBS(cap);
  if (k >= nbits_n(a->d, n)) { x[0] = 1;  xn = 1; }
  else if (!rem && n > 2 * (sz) k) {
    xn = shl_bits(t, a->d, n, 16 * k);
    xn = root_up_n(x, t, xn, k);
    c = (x[0] & 0xffff) < 2;
    an_rshift(x, x, xn, 16);
    xn = an_norm(x, xn);
    if (!c) {
      if (r) z_setmag(r, x, xn, neg);
      TMP_FREE;
      return 0;
    }
    c = an_add_1(x, x, xn, 1);
    if (c) x[xn++] = c;
  } else xn = root_up_n(x, a->d, n, k);
  for (;;) {
    pn = pow_n(p, t, x, xn, k);
    c = an_cmp2(p, pn, a->d, n);
    if (c <= 0) break;
    an_sub_1(x, x, xn, 1);
    xn = an_norm(x, xn);
  }
  if (rem) {
    an_sub(p, a->d, n, p, pn);
    z_setmag(rem, p, n, neg);
  }
  if (r) z_setmag(r, x, xn, neg);
  TMP_FREE;
  return c == 0;
}

int az_root(az_ptr r, az_srcptr a, u64 k) {
  az_t p;
  int exact;
  if (!k) arb_fatal("az_root: k = 0");
  if (ZNEG(a) && !(k & 1)) arb_fatal("az_root: even root of a negative number");
  if (k == 1 || !a->n) { az_set(r, a);  return 1; }
  if (k > 2) return root_any(r, NULL, a, k);
  az_init(p);
  az_sqrtrem(r, p, a);
  exact = p->n == 0;
  az_clear(p);
  return exact;
}

void az_rootrem(az_ptr r, az_ptr rem, az_srcptr a, u64 k) {
  if (!k) arb_fatal("az_root: k = 0");
  if (ZNEG(a) && !(k & 1)) arb_fatal("az_root: even root of a negative number");
  if (k == 1) { az_set(r, a);  rem->n = 0;  return; }
  if (k == 2) { az_sqrtrem(r, rem, a);  return; }
  root_any(r, rem, a, k);
}

int az_perfect_square_p(az_srcptr a) {
  ptrdiff_t n = a->n;
  if (n <= 0) return !n;
  if (!((UINT64_C(0x0202021202030213) >> (a->d[0] & 63)) & 1)) return 0;
  return an_perfect_square_p(a->d, (sz) n);
}

int az_perfect_power_p(az_srcptr a) {
  sz n = ZN(a);
  int res = 0;
  u64 k, bits;
  az_t r;
  if (!n || (n == 1 && a->d[0] == 1)) return 1;
  if (az_perfect_square_p(a)) return 1;
  bits = nbits_n(a->d, n);
  az_init(r);
  for (k = 3; k < bits && !res; k += 2) res = az_root(r, a, k);
  az_clear(r);
  return res;
}

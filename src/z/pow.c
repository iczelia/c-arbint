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

#if LDBL_MANT_DIG == 64 && defined(HAVE_LDEXPL) && defined(HAVE_FLOORL)
#define POW_LDBL 1
#else
#define POW_LDBL 0
#endif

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

void az_powm(az_ptr r, az_srcptr b, az_srcptr e, az_srcptr m) {
  sz mn = ZN(m), bn = ZN(b), en = ZN(e);
  lp rp;
  clp bp = b->d;
  az_t bb;
  az_struct am;
  TMP_DECL;
  if (!mn) ARB_DIV0();
  if (mn == 1 && (m->d[0] & 1) && e->n > 0) {
    limb mv = m->d[0],
     bv = bn == 1 ? b->d[0] % mv : bn ? an_mod_1(b->d, bn, mv) : 0;
    if (b->n < 0 && bv) bv = mv - bv;
    az_set_u64(r, an_powm_1(bv, e->d, en, mv));
    return;
  }
  am = *m;
  if (am.n < 0) am.n = -am.n;
  az_init(bb);
  if (e->n < 0) {
    if (!az_invert(bb, b, &am)) arb_fatal("az_powm: base not invertible");
    bp = bb->d;  bn = ZN(bb);
  } else if (b->n < 0 || an_cmp2(b->d, bn, m->d, mn) >= 0) {
    az_mod(bb, b, &am);
    bp = bb->d;  bn = ZN(bb);
  }
  TMP_MARK;
  rp = TMP_LIMBS(mn);
  if (!bn) {
    if (!en) { an_zero(rp, mn);  rp[0] = mn > 1 || m->d[0] != 1; }
    else an_zero(rp, mn);
  } else an_powm(rp, bp, bn, e->d, en, m->d, mn);
  z_setmag(r, rp, mn, 0);
  TMP_FREE;
  az_clear(bb);
}

void az_powm_u64(az_ptr r, az_srcptr b, u64 e, az_srcptr m) {
  Z_U64(t, e);
  az_powm(r, b, t, m);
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
#if POW_LDBL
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
#if POW_LDBL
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

static const u8 pp_q[53] = {
  3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73,
  79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157,
  163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239,
  241, 251
};

static const u64 pp_inv[53] = {
  UINT64_C(0xaaaaaaaaaaaaaaab), UINT64_C(0xcccccccccccccccd),
  UINT64_C(0x6db6db6db6db6db7), UINT64_C(0x2e8ba2e8ba2e8ba3),
  UINT64_C(0x4ec4ec4ec4ec4ec5), UINT64_C(0xf0f0f0f0f0f0f0f1),
  UINT64_C(0x86bca1af286bca1b), UINT64_C(0xd37a6f4de9bd37a7),
  UINT64_C(0x34f72c234f72c235), UINT64_C(0xef7bdef7bdef7bdf),
  UINT64_C(0x14c1bacf914c1bad), UINT64_C(0x8f9c18f9c18f9c19),
  UINT64_C(0x82fa0be82fa0be83), UINT64_C(0x51b3bea3677d46cf),
  UINT64_C(0x21cfb2b78c13521d), UINT64_C(0xcbeea4e1a08ad8f3),
  UINT64_C(0x4fbcda3ac10c9715), UINT64_C(0xf0b7672a07a44c6b),
  UINT64_C(0x193d4bb7e327a977), UINT64_C(0x7e3f1f8fc7e3f1f9),
  UINT64_C(0x9b8b577e613716af), UINT64_C(0xa3784a062b2e43db),
  UINT64_C(0xf47e8fd1fa3f47e9), UINT64_C(0xa3a0fd5c5f02a3a1),
  UINT64_C(0x3a4c0a237c32b16d), UINT64_C(0xdab7ec1dd3431b57),
  UINT64_C(0x77a04c8f8d28ac43), UINT64_C(0xa6c0964fda6c0965),
  UINT64_C(0x90fdbc090fdbc091), UINT64_C(0x7efdfbf7efdfbf7f),
  UINT64_C(0x03e88cb3c9484e2b), UINT64_C(0xe21a291c077975b9),
  UINT64_C(0x3aef6ca970586723), UINT64_C(0xdf5b0f768ce2cabd),
  UINT64_C(0x6fe4dfc9bf937f27), UINT64_C(0x5b4fe5e92c0685b5),
  UINT64_C(0x1f693a1c451ab30b), UINT64_C(0x8d07aa27db35a717),
  UINT64_C(0x882383b30d516325), UINT64_C(0xed6866f8d962ae7b),
  UINT64_C(0x3454dca410f8ed9d), UINT64_C(0x1d7ca632ee936f3f),
  UINT64_C(0x70bf015390948f41), UINT64_C(0xc96bdb9d3d137e0d),
  UINT64_C(0x2697cc8aef46c0f7), UINT64_C(0xc0e8f2a76e68575b),
  UINT64_C(0x687763dfdb43bb1f), UINT64_C(0x1b10ea929ba144cb),
  UINT64_C(0x1d10c4c0478bbced), UINT64_C(0x63fb9aeb1fdcd759),
  UINT64_C(0x64afaa4f437b2e0f), UINT64_C(0xf010fef010fef011),
  UINT64_C(0x28cbfbeb9a020a33)
};

static const u64 pp_lim[53] = {
  UINT64_C(0x5555555555555555), UINT64_C(0x3333333333333333),
  UINT64_C(0x2492492492492492), UINT64_C(0x1745d1745d1745d1),
  UINT64_C(0x13b13b13b13b13b1), UINT64_C(0x0f0f0f0f0f0f0f0f),
  UINT64_C(0x0d79435e50d79435), UINT64_C(0x0b21642c8590b216),
  UINT64_C(0x08d3dcb08d3dcb08), UINT64_C(0x0842108421084210),
  UINT64_C(0x06eb3e45306eb3e4), UINT64_C(0x063e7063e7063e70),
  UINT64_C(0x05f417d05f417d05), UINT64_C(0x0572620ae4c415c9),
  UINT64_C(0x04d4873ecade304d), UINT64_C(0x0456c797dd49c341),
  UINT64_C(0x04325c53ef368eb0), UINT64_C(0x03d226357e16ece5),
  UINT64_C(0x039b0ad12073615a), UINT64_C(0x0381c0e070381c0e),
  UINT64_C(0x033d91d2a2067b23), UINT64_C(0x03159721ed7e7534),
  UINT64_C(0x02e05c0b81702e05), UINT64_C(0x02a3a0fd5c5f02a3),
  UINT64_C(0x0288df0cac5b3f5d), UINT64_C(0x027c45979c95204f),
  UINT64_C(0x02647c69456217ec), UINT64_C(0x02593f69b02593f6),
  UINT64_C(0x0243f6f0243f6f02), UINT64_C(0x0204081020408102),
  UINT64_C(0x01f44659e4a42715), UINT64_C(0x01de5d6e3f8868a4),
  UINT64_C(0x01d77b654b82c339), UINT64_C(0x01b7d6c3dda338b2),
  UINT64_C(0x01b2036406c80d90), UINT64_C(0x01a16d3f97a4b01a),
  UINT64_C(0x01920fb49d0e228d), UINT64_C(0x01886e5f0abb0499),
  UINT64_C(0x017ad2208e0ecc35), UINT64_C(0x016e1f76b4337c6c),
  UINT64_C(0x016a13cd15372904), UINT64_C(0x01571ed3c506b39a),
  UINT64_C(0x015390948f40feac), UINT64_C(0x014cab88725af6e7),
  UINT64_C(0x0149539e3b2d066e), UINT64_C(0x013698df3de07479),
  UINT64_C(0x0125e22708092f11), UINT64_C(0x0120b470c67c0d88),
  UINT64_C(0x011e2ef3b3fb8744), UINT64_C(0x0119453808ca29c0),
  UINT64_C(0x0112358e75d30336), UINT64_C(0x010fef010fef010f),
  UINT64_C(0x0105197f7d734041)
};

static const u8 pp_ix[128] = {
  0, 1, 2, 3, 0, 4, 5, 0, 6, 7, 0, 8, 0, 0, 9, 10, 0, 0, 11, 0, 12, 13,
  0, 14, 0, 0, 15, 0, 0, 16, 17, 0, 0, 18, 0, 19, 20, 0, 0, 21, 0, 22, 0, 0,
  23, 0, 0, 0, 24, 0, 25, 26, 0, 27, 28, 0, 29, 0, 0, 0, 0, 0, 0, 30, 0, 31,
  0, 0, 32, 33, 0, 0, 0, 0, 34, 35, 0, 0, 36, 0, 0, 37, 0, 38, 0, 0, 39, 0,
  0, 40, 41, 0, 0, 0, 0, 42, 43, 0, 44, 45, 0, 0, 0, 0, 0, 46, 0, 0, 0, 0,
  0, 47, 0, 48, 49, 0, 50, 0, 0, 51, 52, 0, 0, 0, 0, 53, 0, 0
};

static const u16 pp_l64[54] = {
  101, 148, 179, 221, 236, 261, 271, 289, 310, 317, 333, 342, 347, 355,
  366, 376, 379, 388, 393, 396, 403, 408, 414, 422, 426, 427, 431, 433,
  436, 447, 450, 454, 455, 462, 463, 466, 470, 472, 475, 478, 479, 484,
  485, 487, 488, 494, 499, 500, 501, 503, 505, 506, 510, 512
};

#if LB == 64
static const limb pp_g[] = {
  UINT64_C(0xe221f97c30e94e1d), UINT64_C(0x6329899ea9f2714b),
  UINT64_C(0x58edcb4c9ed39c8b), UINT64_C(0x09966ff94fd516fb),
  UINT64_C(0x3bd7632c1f36eb51), UINT64_C(0x0000000000dc9a05)
};
static const u8 pp_ge[] = { 15, 25, 34, 42, 50, 53 };
static const u8 pp_gi[53] =
    { 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
      2, 2, 2, 2, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3, 4, 4, 4, 4, 4, 4, 4, 4,
      5, 5, 5 };
#else
static const limb pp_g[] = {
  0xc0cfd797u, 0x05aa381fu, 0x361592b7u, 0xf64d985du,
  0x073b5a0du, 0x0f5a0395u, 0x1d43ffddu, 0x323e7003u,
  0x4e5884b7u, 0x7eb0f0b1u, 0xb72efc93u, 0x000000fbu
};
static const u8 pp_ge[] = { 9, 14, 19, 24, 28, 32, 36, 40, 44, 48, 52, 53 };
static const u8 pp_gi[53] =
    { 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 2, 2, 2, 2, 2, 3, 3, 3, 3, 3, 4,
      4, 4, 4, 5, 5, 5, 5, 6, 6, 6, 6, 7, 7, 7, 7, 8, 8, 8, 8, 9, 9, 9, 9, 10,
      10, 10, 10, 11 };
#endif
#define PP_NG ((sz) ARRAY_LEN(pp_g))

static u64 pp_pow64(u64 x, u64 k) {
  u64 y = 1;
  for (; k; k >>= 1) { if (k & 1) y *= x;  x *= x; }
  return y;
}

static u64 pp_powq(u64 r, u64 e, u64 q) {
  u64 y = 1;
  if (q < 65536) {
    u32 a = (u32) r, b = 1, m = (u32) q;
    for (; e; e >>= 1) { if (e & 1) b = b * a % m;  a = a * a % m; }
    return b;
  }
  for (; e; e >>= 1) { if (e & 1) y = y * r % q;  r = r * r % q; }
  return y;
}

static int pp_prime(u64 q) {
  u64 d;
  sz i;
  Fi(53, d = pp_q[i];  if (d * d > q) return 1;  if (q % d == 0) return 0);
  for (d = 257; d * d <= q; d += 2) if (q % d == 0) return 0;
  return 1;
}

static u64 pp_top(clp m, sz mn) {
  unsigned c = (unsigned) arb_clz(m[mn - 1]);
#if LB == 64
  u64 t = m[mn - 1] << c;
  if (c && mn > 1) t |= m[mn - 2] >> (LB - c);
#else
  u64 t = ((u64) m[mn - 1] << 32 | (mn > 1 ? m[mn - 2] : 0)) << c;
  if (c && mn > 2) t |= m[mn - 3] >> (LB - c);
#endif
  return t;
}

static void pp_mods(u32 * r, const u32 * q, sz nq, clp m, sz mn) {
  sz i = 0, nw = 0, j, z, pn, tn;
  lp w, p, t;
  sz * e;
  clp u = m;
  TMP_DECL;
  TMP_MARK;
  w = TMP_LIMBS(nq + 1);
  e = (sz *) TMP_BYTES((nq + 2) * sizeof (sz));
  e[0] = 0;
  while (i < nq) {
    limb v = 1;
    int bits = 0;
    while (i < nq && bits + arb_ilog2(q[i]) + 1 <= LB) {
      v *= q[i];  bits += arb_ilog2(q[i]) + 1;  i++;
    }
    w[nw++] = v;  e[nw] = i;
  }
  tn = mn;
  if (nw >= 8 && mn >= 2 * nw) {
    limb c;
    p = TMP_LIMBS(nw);  t = TMP_LIMBS(mn + 1);
    p[0] = w[0];  pn = 1;
    for (j = 1; j < (sz) nw; j++) {
      c = an_mul_1(p, p, pn, w[j]);  if (c) p[pn++] = c;
    }
    an_tdiv_qr(t + pn, t, m, mn, p, pn);
    tn = an_norm(t, pn);
    u = t;
  }
  Fj(nw,
    limb R = !tn ? 0 : tn == 1 ? u[0] % w[j] : an_mod_1(u, tn, w[j]);
    for (z = e[j]; z < e[j + 1]; z++) r[z] = (u32) (R % q[z]));
  TMP_FREE;
}

static int pp_check(clp m, sz mn, clp b, sz bn, u64 k) {
  sz cap = (sz) (k * nbits_n(b, bn) / LB) + 3, pn;
  lp p, t;
  int res;
  TMP_DECL;
  TMP_MARK;
  p = TMP_LIMBS(cap);  t = TMP_LIMBS(cap);
  pn = pow_n(p, t, b, bn, k);
  res = pn == mn && !an_cmp(p, m, mn);
  TMP_FREE;
  return res;
}

static void pp_powlo(lp r, clp a, sz n, u64 e, lp t) {
  int i;
  an_copy(r, a, n);
  for (i = arb_ilog2(e) - 1; i >= 0; i--) {
    an_sqr(t, r, n);
    if ((e >> i) & 1) an_mullo(r, t, a, n);
    else an_copy(r, t, n);
  }
}

static int pp_exact(clp m, sz mn, u64 f, u64 k) {
  u64 b = (f - 1) / k + 1, ki = arb_binv((limb) k), r0 = m[0];
  sz w = (sz) ((b + LB - 1) / LB), st[64], ns = 0, p, np, h, xn, j;
  lp r, t, u, mm;
  int i, res;
  TMP_DECL;
  for (i = 0; i < 5; i++)
    r0 = r0 * (k + 1 - z_low64(m, mn) * pp_pow64(r0, k)) * (u64) ki;
  if (LB == 32) r0 = r0 * (k + 1 - z_low64(m, mn) * pp_pow64(r0, k)) * (u64) ki;
  TMP_MARK;
  r = TMP_LIMBS(w);  u = TMP_LIMBS(w);  t = TMP_LIMBS(2 * w);
  mm = TMP_LIMBS(w);
  an_copy(mm, m, MIN(mn, w));
  if (mn < w) an_zero(mm + mn, w - mn);
  r[0] = (limb) r0;
  for (p = w; p > 1; p = (p + 1) / 2) st[ns++] = p;
  p = 1;
  while (ns) {
    np = st[--ns];  h = np - p;
    an_zero(r + p, h);
    pp_powlo(u, r, np, k, t);
    an_mullo(u, u, mm, np);
    Fj(h, u[p + j] = ~u[p + j]);
    an_add_1(u + p, u + p, h, 1);
    an_mullo(t, r, u + p, h);
    an_bdiv_1(r + p, t, h, (limb) k);
    p = np;
  }
  pp_powlo(u, r, w, k - 1, t);
  an_mullo(r, u, mm, w);
  if (b % LB) r[w - 1] &= ((limb) 1 << (b % LB)) - 1;
  xn = an_norm(r, w);
  res = xn && pp_check(m, mn, r, xn, k);
  TMP_FREE;
  return res;
}

static int pp_long(clp m, sz mn, u64 f, u64 k, const limb * R, int c,
                   const u32 * xq, const u32 * xr, sz na) {
  sz i;
  u64 q, r;
  for (q = 2 * k + 1; c && q < 256; q += 2 * k) {
    unsigned j = pp_ix[q >> 1];
    if (!j) continue;
    c--;
    r = R[pp_gi[j - 1]] % q;
    if (r && pp_powq(r, (q - 1) / k, q) != 1) return 0;
  }
  Fi(na,
    r = xr[i];
      q = xq[i];
      if (r && pp_powq(r, (q - 1) / k, q) != 1) return 0);
  return pp_exact(m, mn, f, k);
}

static u64 pp_nextk(clp sv, u64 k, u64 n) {
  for (k += 2; k <= n; k += 2) if (!(sv[k / 2 / LB] >> (k / 2 % LB) & 1))
    return k;
  return n + 1;
}

static int pp_nfilt(u64 k, int c) {
  int n = 0;
  u64 q;
  for (q = 2 * k + 1; n < c && q < 256; q += 2 * k) n += pp_ix[q >> 1] != 0;
  return n;
}

int az_perfect_power_p(az_srcptr a) {
  sz n = ZN(a), z, mn, ng, i, j, nk = 0, nq = 0, w;
  int neg = ZNEG(a), res = 0, stale = 0;
  u64 s, g, f, ub, km, E, lo, k, fac[64];
  int nf = 0, fi;
  limb R[PP_NG];
  lp m, mt, sv = NULL;
  u32 * kq = NULL, * xq = NULL, * xr = NULL;
  u8 * kc = NULL;
  double l, tol;
  TMP_DECL;
  if (!n || (n == 1 && a->d[0] == 1)) return 1;
  for (z = 0; !a->d[z]; z++) ;
  s = (u64) z * LB + (u64) arb_ctz(a->d[z]);
  if (s == 1) return 0;
  if (z == n - 1 && !(a->d[z] & (a->d[z] - 1))) return !(neg && !(s & (s - 1)));
  TMP_MARK;
  mn = n - z;
  m = TMP_LIMBS(mn);  mt = TMP_LIMBS(mn);
  if (s % LB) an_rshift(m, a->d + z, mn, (unsigned) (s % LB));
  else an_copy(m, a->d + z, mn);
  mn = an_norm(m, mn);
  g = s;
  ng = mn * LB <= 128 ? 2 : PP_NG;
  for (i = 0; i < ng; i++) {
    R[i] = mn == 1 ? m[0] % pp_g[i] : an_mod_1(m, mn, pp_g[i]);
    for (j = i ? pp_ge[i - 1] : 0; j < pp_ge[i]; j++) {
      limb q = pp_q[j];
      u64 e = 0;
      if ((u64) R[i] * pp_inv[j] > pp_lim[j]) continue;
      if ((mn == 1 ? m[0] % (q * q) : an_mod_1(m, mn, q * q)) != 0) goto out;
      an_divexact_1(m, m, mn, q * q);
      mn = an_norm(m, mn);
      e = 2;
      for (;;) {
        if (mn == 1 ? m[0] % q : an_divrem_1(mt, m, mn, q)) break;
        if (mn == 1) m[0] /= q;
        else an_copy(m, mt, mn);
        mn = an_norm(m, mn);
        e++;
      }
      while (e) { u64 t = g % e;  g = e;  e = t; }
      if (g == 1) goto out;
      if (mn == 1 && m[0] == 1) { res = !(neg && !(g & (g - 1)));  goto out; }
      stale = 1;
    }
  }
  if (stale) Fi(ng, R[i] = mn == 1 ? m[0] % pp_g[i] : an_mod_1(m, mn, pp_g[i]));
  f = nbits_n(m, mn);
  ub = f * 64 / pp_l64[pp_ge[ng - 1]];
  if (ub < 2) goto out;
  if (!neg && !(g & 1) && an_perfect_square_p(m, mn)) { res = 1;  goto out; }
  if (g) {
    u64 h = g;
    while (!(h & 1)) h >>= 1;
    for (k = 3; k * k <= h; k += 2) if (h % k == 0) {
      fac[nf++] = k;  while (h % k == 0) h /= k;
    }
    if (h > 1) fac[nf++] = h;
  } else {
    w = (sz) (ub / 2 / LB) + 1;
    sv = TMP_LIMBS(w);
    an_zero(sv, w);
    for (k = 3; k * k <= ub; k += 2)
      if (!(sv[k / 2 / LB] >> (k / 2 % LB) & 1))
        for (E = k * k; E <= ub; E += 2 * k) sv[E / 2 / LB] |= (limb)
          1 << (E / 2 % LB);
  }
#define PP_NEXT(k) (g ? (++fi < nf ? fac[fi] : ub + 1) : pp_nextk(sv, k, ub))
#define PP_FIRST() (fi = -1, PP_NEXT(1))
  km = MIN(ub, (f - 1) / 46);
  if (km >= 3) {
    sz cap = (sz) (g ? (u64) nf : km / 2 + 1), qa;
    u64 T = (u64) 1 << MIN(16, 6 + 3 * arb_ilog2(mn) / 2);
    kq = (u32 *) TMP_BYTES((cap + 1) * sizeof (u32));
    kc = TMP_BYTES(cap + 1);
    xq = (u32 *) TMP_BYTES((11 * cap + 1) * sizeof (u32));
    for (k = PP_FIRST(); k <= km; k = PP_NEXT(k)) {
      u64 t = 1, q;
      int c = 0, need = 0;
      while (t < T) { t *= k;  need++; }
      c = pp_nfilt(k, need);
      kc[nk] = (u8) c;
      kq[nk++] = (u32) nq;
      for (q = 2 * k + 1, need -= c; need > 0; q += 2 * k)
        if (q > 251 && pp_prime(q)) { xq[nq++] = (u32) q;  need--; }
    }
    kq[nk] = (u32) nq;
    xr = (u32 *) TMP_BYTES((nq + 1) * sizeof (u32));
    if (nq) pp_mods(xr, xq, nq, m, mn);
    for (k = PP_FIRST(), qa = 0; k <= km; k = PP_NEXT(k), qa++)
      if (pp_long(m, mn, f, k, R, kc[qa], xq + kq[qa], xr + kq[qa],
                  (sz) (kq[qa + 1] - kq[qa]))) {
        res = 1;  goto out;
      }
  }
  E = f - 1;
  l = log2(ldexp((double) pp_top(m, mn), -63));
  lo = z_low64(m, mn);
  tol = ldexp(1.0, -49);
  for (k = PP_FIRST(); k <= ub; k = PP_NEXT(k)) {
    u64 qk = E / k, x;
    double sc, y, d;
    if (qk > 45) continue;
    sc = (double) ((u64) 1 << qk);
    y = exp2(((double) (E % k) + l) / (double) k) * sc;
    x = (u64) (y + 0.5);
    d = y - (double) x;
    if (d < 0) d = -d;
    if (d > sc * tol || !(x & 1) || pp_pow64(x, k) != lo) continue;
    { limb xb[2];
      if (pp_check(m, mn, xb, z_u64(xb, x), k)) { res = 1;  goto out; }
    }
  }
#undef PP_NEXT
#undef PP_FIRST
out:
  TMP_FREE;
  return res;
}

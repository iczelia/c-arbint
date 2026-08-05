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

int az_perfect_square_p(az_srcptr a) {
  ptrdiff_t n = a->n;
  if (n <= 0) return !n;
  if (!((UINT64_C(0x0202021202030213) >> (a->d[0] & 63)) & 1)) return 0;
  return an_perfect_square_p(a->d, (sz) n);
}

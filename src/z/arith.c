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

static NOINLINE void copy_out(lp r, clp a, sz n) { z_copy(r, a, n); }

static void aors(az_ptr r, az_srcptr a, az_srcptr b, int flip) {
  ptrdiff_t as = a->n, bs = flip ? -b->n : b->n;
  sz an, bn, n;
  clp ap = a->d, bp = b->d;
  lp rp;
  an = ZN(a);  bn = ZN(b);
  if (an < bn) {
    SWAP(clp, ap, bp);  SWAP(ptrdiff_t, as, bs);  SWAP(sz, an, bn);
  }
  if (!bn) {
    if (r->d != ap) an_copy(z_room(r, an), ap, an);
    r->n = as;
    return;
  }
  if (UNLIKELY(r->cap <= (size_t) an)) {
    lp o = r->d;
    rp = z_need(r, an + 1);
    if (ap == o) ap = rp;
    if (bp == o) bp = rp;
  } else rp = r->d;
  if ((as ^ bs) >= 0) {
    limb c = an_add(rp, ap, an, bp, bn);
    rp[an] = c;
    n = an + (sz) c;
    r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
  } else {
    if (an > bn || an_cmp(ap, bp, an) >= 0) an_sub(rp, ap, an, bp, bn);
    else { an_sub(rp, bp, an, ap, an);  as = bs; }
    n = an_norm(rp, an);
    r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
  }
}

void az_add(az_ptr r, az_srcptr a, az_srcptr b) { aors(r, a, b, 0); }
void az_sub(az_ptr r, az_srcptr a, az_srcptr b) { aors(r, a, b, 1); }

#if LB == 64
static INLINE void aors_1(az_ptr r, az_srcptr a, limb b, int sub) {
  ptrdiff_t as = a->n;
  sz an = ZN(a), n, i;
  int neg = as < 0;
  lp rp = r->d;
  clp ap = a->d;
  limb x, c;
  if (LIKELY(neg == sub && an)) {
    rp[an - 1] = ap[an - 1];
    x = ap[0] + b;  rp[0] = x;  c = x < b;
    for (i = 1; UNLIKELY(c) && i < an; i++) {
      x = ap[i] + 1;  rp[i] = x;  c = !x;
    }
    rp[an] = c;
    n = an + (sz) c;
  } else if (LIKELY(an > 1 || (an && ap[0] >= b))) {
    rp[an - 1] = ap[an - 1];
    x = ap[0];  rp[0] = x - b;  c = x < b;
    for (i = 1; c && i < an; i++) { x = ap[i];  rp[i] = x - 1;  c = !x; }
    n = an - (i == an && !rp[an - 1]);
  } else if (!an) {
    if (!b) { r->n = 0;  return; }
    rp[0] = b;
    r->n = sub ? -1 : 1;
    return;
  } else {
    rp[0] = b - ap[0];
    r->n = neg ? 1 : -1;
    return;
  }
  r->n = neg ? -(ptrdiff_t) n : (ptrdiff_t) n;
  if (rp != ap && i + 1 < an) {
    if (an - i <= 9) z_copy_few(rp + i, ap + i, an - 1 - i);
    else copy_out(rp + i, ap + i, an - 1 - i);
  }
}

static NOINLINE void aors_1_grow(az_ptr r, az_srcptr a, limb b, int sub) {
  z_need(r, ZN(a) + 1);
  aors_1(r, a, b, sub);
}

void az_add_u64(az_ptr r, az_srcptr a, u64 b) {
  if (UNLIKELY(r->cap <= (size_t) ZN(a))) { aors_1_grow(r, a, b, 0);  return; }
  aors_1(r, a, b, 0);
}

void az_sub_u64(az_ptr r, az_srcptr a, u64 b) {
  if (UNLIKELY(r->cap <= (size_t) ZN(a))) { aors_1_grow(r, a, b, 1);  return; }
  aors_1(r, a, b, 1);
}
#else
void az_add_u64(az_ptr r, az_srcptr a, u64 b) {
  sz an = ZN(a);
  if (a->n > 0 && b <= LMAX) {
    lp rp = z_need(r, an + 1);
    limb c = an_add_1(rp, a->d, an, (limb) b);
    rp[an] = c;
    r->n = (ptrdiff_t) (an + (sz) c);
    return;
  }
  { Z_U64(t, b);
    aors(r, a, t, 0);
  }
}

void az_sub_u64(az_ptr r, az_srcptr a, u64 b) {
  sz an = ZN(a);
  if (a->n > 0 && b <= LMAX && (an > 1 || a->d[0] >= (limb) b)) {
    lp rp = z_need(r, an);
    an_sub_1(rp, a->d, an, (limb) b);
    r->n = (ptrdiff_t) (an - (rp[an - 1] == 0));
    return;
  }
  { Z_U64(t, b);
    aors(r, a, t, 1);
  }
}
#endif

void az_u64_sub(az_ptr r, u64 a, az_srcptr b) {
  Z_U64(t, a);
  aors(r, t, b, 1);
}

void az_add_i64(az_ptr r, az_srcptr a, i64 b) {
  if (b >= 0) az_add_u64(r, a, (u64) b);
  else az_sub_u64(r, a, -(u64) b);
}

void az_neg(az_ptr r, az_srcptr a) {
  ptrdiff_t n = a->n;
  if (r != a) z_copy(z_room(r, ZN(a)), a->d, ZN(a));
  r->n = -n;
}

void az_abs(az_ptr r, az_srcptr a) {
  ptrdiff_t n = a->n;
  if (r != a) z_copy(z_room(r, ZN(a)), a->d, ZN(a));
  r->n = n < 0 ? -n : n;
}

static NOINLINE void mul_rest(az_ptr r, az_srcptr a, az_srcptr b);

void az_mul(az_ptr r, az_srcptr a, az_srcptr b) { mul_rest(r, a, b); }

static NOINLINE void mul_rest(az_ptr r, az_srcptr a, az_srcptr b) {
  sz an = ZN(a), bn = ZN(b), rn;
  int neg = (a->n ^ b->n) < 0;
  lp rp;
  TMP_DECL;
  if (!an || !bn) { r->n = 0;  return; }
  if (an < bn) { az_srcptr t = a;  a = b;  b = t;  SWAP(sz, an, bn); }
  rn = an + bn;
#if LB != 64
  if (an == 1) {
    limb h, l;
    UMUL(h, l, a->d[0], b->d[0]);
    rp = z_need(r, 2);
    rp[0] = l;  rp[1] = h;
    rn = 1 + (h != 0);
    r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    return;
  }
  if (bn == 1 && an == 2) {
    limb x0 = a->d[0], x1 = a->d[1], y = b->d[0], h0, l0, h1, l1;
    UMUL(h0, l0, x0, y);  UMUL(h1, l1, x1, y);
    l1 += h0;  h1 += l1 < h0;
    rp = z_need(r, 3);
    rp[0] = l0;  rp[1] = l1;  rp[2] = h1;
    rn = 2 + (h1 != 0);
    r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    return;
  }
  if (bn == 1) {
    limb c, y = b->d[0];
    rp = z_need(r, rn);
    r->n = neg ? -(ptrdiff_t) an : (ptrdiff_t) an;
    c = an_mul_1(rp, a->d, an, y);
    if (c) {
      an = ZN(r);
      r->d[an] = c;
      r->n += r->n < 0 ? -1 : 1;
    }
    return;
  }
#endif
#if ARB_DLIMB
  if (an == 2 && bn == 2) {
    limb x0 = a->d[0], x1 = a->d[1], y0 = b->d[0], y1 = b->d[1], m1, m2;
    dlimb p = (dlimb) x0 * y0, q = (dlimb) x1 * y0 + (limb) (p >> LB);
    m1 = (limb) q;  m2 = (limb) (q >> LB);
    q = (dlimb) x0 * y1 + m1;
    rp = z_need(r, 4);
    rp[0] = (limb) p;  rp[1] = (limb) q;
    p = (dlimb) x1 * y1 + m2 + (limb) (q >> LB);
    rp[2] = (limb) p;  rp[3] = (limb) (p >> LB);
    rn = 4 - (rp[3] == 0);
    r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    return;
  }
#endif
  if (r != a && r != b) {
    int z = arb_clz(a->d[an - 1]) + arb_clz(b->d[bn - 1]);
    rp = z_room(r, rn);
    if (z != LB - 1) {
      rn -= z >= LB;
      r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
      if (a == b) an_sqr(rp, a->d, an);
      else an_mul(rp, a->d, an, b->d, bn);
      return;
    }
    if (a == b) an_sqr(rp, a->d, an);
    else an_mul(rp, a->d, an, b->d, bn);
  } else {
    lp t;
    TMP_MARK;
    t = TMP_LIMBS(rn);
    if (a == b) an_sqr(t, a->d, an);
    else an_mul(t, a->d, an, b->d, bn);
    rp = z_room(r, rn);
    an_copy(rp, t, rn);
    TMP_FREE;
  }
  rn -= rp[rn - 1] == 0;
  r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
}

void az_sqr(az_ptr r, az_srcptr a) {
  sz an = ZN(a), rn = 2 * an;
  lp rp;
  TMP_DECL;
  if (!an) { r->n = 0;  return; }
  if (r != a) {
    rp = z_room(r, rn);
    an_sqr(rp, a->d, an);
  } else {
    lp t;
    TMP_MARK;
    t = TMP_LIMBS(rn);
    an_sqr(t, a->d, an);
    rp = z_room(r, rn);
    an_copy(rp, t, rn);
    TMP_FREE;
  }
  r->n = (ptrdiff_t) (rn - (rp[rn - 1] == 0));
}

#if LB == 64
static NOINLINE void mul_u64_short(az_ptr r, az_srcptr a, u64 b, int neg) {
  ptrdiff_t as = a->n;
  sz an = ZN(a);
  limb c, l, x0, x1, h1, l1;
  lp rp;
  if (!an || !b) { r->n = 0;  return; }
  x0 = a->d[0];
  if (an == 1) {
    UMUL(c, l, x0, b);
    rp = z_need(r, 2);
    rp[0] = l;  rp[1] = c;
    an = 1 + (c != 0);
    r->n = (as < 0) ^ neg ? -(ptrdiff_t) an : (ptrdiff_t) an;
    return;
  }
  x1 = a->d[1];
  UMUL(c, l, x0, b);
  UMUL(h1, l1, x1, b);
  l1 += c;  h1 += l1 < c;
  rp = z_need(r, 3);
  rp[0] = l;  rp[1] = l1;  rp[2] = h1;
  an = an == 1 ? 1 + (l1 != 0) : 2 + (h1 != 0);
  r->n = (as < 0) ^ neg ? -(ptrdiff_t) an : (ptrdiff_t) an;
}
#endif

#if LB == 64
static INLINE void mul_u64(az_ptr r, az_srcptr a, u64 b, int neg) {
  sz an = ZN(a);
  limb c;
  lp rp;
  if (an <= 2 || !b) { mul_u64_short(r, a, b, neg);  return; }
  neg ^= a->n < 0;
  rp = z_need(r, an + 1);
  r->n = neg ? -(ptrdiff_t) an - 1 : (ptrdiff_t) an + 1;
  rp += an;
  c = an_mul_1(rp - an, a->d, an, b);
  *rp = c;
  if (UNLIKELY(!c)) r->n += r->n < 0 ? 1 : -1;
}

void az_mul_u64(az_ptr r, az_srcptr a, u64 b) { mul_u64(r, a, b, 0); }
void az_mul_i64(az_ptr r, az_srcptr a, i64 b) {
  mul_u64(r, a, b < 0 ? -(u64) b : (u64) b, b < 0);
}
#else
void az_mul_u64(az_ptr r, az_srcptr a, u64 b) {
  Z_U64(t, b);
  az_mul(r, a, t);
}

void az_mul_i64(az_ptr r, az_srcptr a, i64 b) {
  az_mul_u64(r, a, b < 0 ? -(u64) b : (u64) b);
  if (b < 0) r->n = -r->n;
}
#endif

static NOINLINE void mul_2exp_any(az_ptr r, az_srcptr a, sz w, unsigned s) {
  sz an = ZN(a), rn = an + w;
  lp rp;
  ptrdiff_t as = a->n;
  if (an <= 2 && s) {
    limb x = a->d[0], y = an > 1 ? a->d[1] : 0;
    rp = z_need(r, rn + 1);
    rp[w] = x << s;
    if (an > 1) rp[w + 1] = (y << s) | (x >> (LB - s));
    rp[rn] = (an > 1 ? y : x) >> (LB - s);
    rn += rp[rn] != 0;
    an_zero(rp, w);
    r->n = as < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    return;
  }
  rp = z_need(r, rn + 1);
  if (s) {
    limb c = an_lshift(rp + w, a->d, an, s);
    rp[rn] = c;
    rn += c != 0;
  } else if (w) memmove(rp + w, a->d, an * sizeof (limb));
  else if (rp != a->d) an_copy(rp, a->d, an);
  an_zero(rp, w);
  r->n = as < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
}

void az_mul_2exp(az_ptr r, az_srcptr a, u64 k) {
  sz an = ZN(a);
  unsigned s = (unsigned) k;
  if (k < LB && k && an && an <= 4) {
    limb x = a->d[0], y = an > 1 ? a->d[1] : 0, t;
    ptrdiff_t as = a->n;
    lp rp;
    if (an < 3) {
      rp = z_need(r, 3);
      rp[0] = x << s;
      rp[1] = (y << s) | (x >> (LB - s));
      rp[2] = t = y >> (LB - s);
      an += (an > 1 ? t : rp[1]) != 0;
    } else if (an == 3) {
      limb w = a->d[2];
      rp = z_need(r, 4);
      rp[0] = x << s;
      rp[1] = (y << s) | (x >> (LB - s));
      rp[2] = (w << s) | (y >> (LB - s));
      rp[3] = t = w >> (LB - s);
      an += t != 0;
    } else {
      limb w = a->d[2], v = a->d[3];
      rp = z_need(r, 5);
      rp[0] = x << s;
      rp[1] = (y << s) | (x >> (LB - s));
      rp[2] = (w << s) | (y >> (LB - s));
      rp[3] = (v << s) | (w >> (LB - s));
      rp[4] = t = v >> (LB - s);
      an += t != 0;
    }
    r->n = as < 0 ? -(ptrdiff_t) an : (ptrdiff_t) an;
    return;
  }
  if (LIKELY(k < LB && k && an > 2)) {
    ptrdiff_t as = a->n;
    lp rp = z_need(r, an + 1);
    clp ap = a->d;
    limb c = ap[an - 1] >> (LB - s);
    sz rn = an + (c != 0);
    rp[an] = c;
    r->n = as < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    an_lshift(rp, ap, an, s);
    return;
  }
  if (!an) { r->n = 0;  return; }
  mul_2exp_any(r, a, (sz) (k / LB), (unsigned) (k % LB));
}

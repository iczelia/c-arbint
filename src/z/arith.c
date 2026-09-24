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

static INLINE limb add_few(lp r, clp a, sz an, clp b, sz bn) {
  limb c = an_add_n_few(r, a, b, bn);
  sz i;
  for (i = bn; c && i < an; i++) { limb s = a[i] + 1;  c = !s;  r[i] = s; }
  if (r != a && i < an) z_copy_few(r + i, a + i, an - i);
  return c;
}

static INLINE void sub_few(lp r, clp a, sz an, clp b, sz bn) {
  limb c = an_sub_n_few(r, a, b, bn);
  sz i;
  for (i = bn; c && i < an; i++) { limb x = a[i];  r[i] = x - 1;  c = !x; }
  if (r != a && i < an) z_copy_few(r + i, a + i, an - i);
}

#define FEW 8

#define MID an_k.aors_mid
static NOINLINE void aors_long(az_ptr r, clp ap, ptrdiff_t as, clp bp,
                               ptrdiff_t bs);

static NOINLINE void copy_out(lp r, clp a, sz n) { z_copy(r, a, n); }

static INLINE void tail_copy(lp rp, clp ap, sz i, sz an) {
  if (an - i <= 8) z_copy_few(rp + i, ap + i, an - i);
  else copy_out(rp + i, ap + i, an - i);
}

static NOINLINE void aors_odd(az_ptr r, clp ap, ptrdiff_t as, clp bp,
                              ptrdiff_t bs) {
  sz an = (sz) (as < 0 ? -as : as);
  lp o = r->d, rp;
  if (!bs) {
    if (o != ap) an_copy(z_room(r, an), ap, an);
    r->n = as;
    return;
  }
  rp = z_need(r, an + 1);
  if (ap == o) ap = rp;
  if (bp == o) bp = rp;
  aors_long(r, ap, as, bp, bs);
}

static NOINLINE void sub_long(az_ptr r, clp ap, ptrdiff_t as, clp bp,
                              ptrdiff_t bs) {
  sz an = (sz) (as < 0 ? -as : as), bn = (sz) (bs < 0 ? -bs : bs);
  lp rp = r->d;
  if (an > bn || an_cmp(ap, bp, an) >= 0) an_sub(rp, ap, an, bp, bn);
  else { an_sub_n(rp, bp, ap, an);  as = bs; }
  an = an_norm(rp, an);
  r->n = as < 0 ? -(ptrdiff_t) an : (ptrdiff_t) an;
}

static NOINLINE void add_long(az_ptr r, clp ap, ptrdiff_t as, clp bp,
                              ptrdiff_t bs) {
  sz an = (sz) (as < 0 ? -as : as), bn = (sz) (bs < 0 ? -bs : bs), n;
  lp rp = r->d;
  limb c = an_add(rp, ap, an, bp, bn);
  rp[an] = c;
  n = an + (sz) c;
  r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static NOINLINE void aors_long(az_ptr r, clp ap, ptrdiff_t as, clp bp,
                               ptrdiff_t bs) {
  sz an = (sz) (as < 0 ? -as : as), bn = (sz) (bs < 0 ? -bs : bs), n, i;
  lp rp;
  limb c;
  if (an < bn) { aors_long(r, bp, bs, ap, as);  return; }
  if (UNLIKELY(r->cap <= (size_t) an || !bn)) {
    aors_odd(r, ap, as, bp, bs);  return;
  }
  rp = r->d;
  if ((as ^ bs) < 0) {
    if (an > MID || (an == bn && ap[an - 1] == bp[an - 1])) {
      sub_long(r, ap, as, bp, bs);  return;
    }
    if (an > bn || ap[an - 1] > bp[an - 1]) {
      c = an_sub_n_mid(rp, ap, bp, bn);
      for (i = bn; c && i < an; i++) {
        limb x = ap[i];  rp[i] = x - 1;  c = !x;
      }
      if (rp != ap) tail_copy(rp, ap, i, an);
    } else { an_sub_n_mid(rp, bp, ap, an);  as = bs; }
    n = an_norm(rp, an);
    r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
    return;
  }
  if (an > MID) { add_long(r, ap, as, bp, bs);  return; }
  c = an_add_n_mid(rp, ap, bp, bn);
  for (i = bn; c && i < an; i++) { limb x = ap[i] + 1;  c = !x;  rp[i] = x; }
  if (rp != ap) tail_copy(rp, ap, i, an);
  rp[an] = c;
  n = an + (sz) c;
  r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static NOINLINE void add_eq(az_ptr r, clp ap, clp bp, ptrdiff_t as) {
  sz n = (sz) (as < 0 ? -as : as);
  lp rp = r->d;
  limb c = an_add_n_mid(rp, ap, bp, n);
  rp[n] = c;
  n += (sz) c;
  r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static NOINLINE void sub_eq(az_ptr r, clp ap, clp bp, ptrdiff_t as) {
  sz n = (sz) (as < 0 ? -as : as);
  lp rp = r->d;
  an_sub_n_mid(rp, ap, bp, n);
  n = an_norm(rp, n);
  r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static NOINLINE void aors_l1(az_ptr r, clp ap, ptrdiff_t as, limb b,
                             ptrdiff_t bs) {
  sz an = (sz) (as < 0 ? -as : as), i, n;
  lp o = r->d, rp = z_need(r, an + 1);
  limb x, c;
  if (ap == o) ap = rp;
  if ((as ^ bs) >= 0) {
    x = ap[0] + b;  rp[0] = x;  c = x < b;
    for (i = 1; c && i < an; i++) { x = ap[i] + 1;  rp[i] = x;  c = !x; }
    if (rp != ap) tail_copy(rp, ap, i, an);
    rp[an] = c;
    n = an + (sz) c;
  } else {
    x = ap[0];  rp[0] = x - b;  c = x < b;
    for (i = 1; c && i < an; i++) { x = ap[i];  rp[i] = x - 1;  c = !x; }
    if (rp != ap) tail_copy(rp, ap, i, an);
    n = an - !rp[an - 1];
  }
  r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
}

static NOINLINE void aors_big(az_ptr r, clp ap, ptrdiff_t as, clp bp,
                              ptrdiff_t bs) {
  sz m = (sz) (as < 0 ? -as : as);
  if (bs == 1 || bs == -1) { aors_l1(r, ap, as, bp[0], bs);  return; }
  if (as == 1 || as == -1) { aors_l1(r, bp, bs, ap[0], as);  return; }
  if ((as == bs || as == -bs) && m <= MID && r->cap > (size_t) m) {
    if (as == bs) { add_eq(r, ap, bp, as);  return; }
    if (ap[m - 1] > bp[m - 1]) { sub_eq(r, ap, bp, as);  return; }
    if (ap[m - 1] < bp[m - 1]) { sub_eq(r, bp, ap, bs);  return; }
  }
  aors_long(r, ap, as, bp, bs);
}

static void aors(az_ptr r, az_srcptr a, az_srcptr b, int flip) {
  ptrdiff_t as = a->n, bs = flip ? -b->n : b->n;
  sz an, bn, n;
  clp ap = a->d, bp = b->d;
  lp rp;
  if ((size_t) (as + FEW) > 2 * FEW || (size_t) (bs + FEW) > 2 * FEW) {
    aors_big(r, ap, as, bp, bs);  return;
  }
  an = ZN(a);  bn = ZN(b);
  if (an == 1 && bn == 1) {
    limb x = ap[0], y = bp[0], v;
    rp = z_need(r, 2);
    if ((as ^ bs) >= 0) {
      v = x + y;  rp[0] = v;  rp[1] = 1;
      n = 1 + (v < x);
      r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
    } else if (x >= y) { rp[0] = x - y;  r->n = x == y ? 0 : as < 0 ? -1 : 1; }
    else { rp[0] = y - x;  r->n = bs < 0 ? -1 : 1; }
    return;
  }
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
    limb c = add_few(rp, ap, an, bp, bn);
    rp[an] = c;
    n = an + (sz) c;
    r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
  } else {
    if (bn == 1) {
      limb x = ap[0], y = bp[0];
      sz i;
      rp[an - 1] = ap[an - 1];  rp[0] = x - y;
      for (i = 1; x < y && i < an; i++) { x = ap[i];  rp[i] = x - 1;  y = 1; }
      if (rp != ap && i + 1 < an) z_copy_few(rp + i, ap + i, an - 1 - i);
      n = an - !rp[an - 1];
      r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
      return;
    }
    if (an > bn || an_cmp_s(ap, bp, an) >= 0) sub_few(rp, ap, an, bp, bn);
    else { sub_few(rp, bp, an, ap, an);  as = bs; }
    n = an_norm(rp, an);
    r->n = as < 0 ? -(ptrdiff_t) n : (ptrdiff_t) n;
  }
}

void az_add(az_ptr r, az_srcptr a, az_srcptr b) { aors(r, a, b, 0); }
void az_sub(az_ptr r, az_srcptr a, az_srcptr b) { aors(r, a, b, 1); }

void z_addmag(az_ptr r, clp b, sz bn, int neg) {
  az_struct v;
  z_view(&v, b, bn, neg);
  aors(r, r, &v, 0);
}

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
#if LB == 64
static NOINLINE void mul_word(az_ptr r, az_srcptr a, u64 b, int neg);
#endif

static NOINLINE void mul_small(az_ptr r, az_srcptr a, az_srcptr b) {
#if LB == 64
  ptrdiff_t as = a->n, bs = b->n;
  sz an = (sz) (as < 0 ? -as : as), bn = (sz) (bs < 0 ? -bs : bs), rn;
  if (an == 1 && bn == 1) {
    limb h, l;
    lp rp;
    UMUL(h, l, a->d[0], b->d[0]);
    rp = z_need(r, 2);
    rp[0] = l;  rp[1] = h;
    rn = 1 + (h != 0);
    r->n = (as ^ bs) < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    return;
  }
  if (an < bn) {
    az_srcptr t = a;  a = b;  b = t;  SWAP(sz, an, bn);
    SWAP(ptrdiff_t, as, bs);
  }
  if (bn == 1) {
    limb y = b->d[0], x0 = a->d[0], h0, l0;
    lp rp;
    int neg = (as ^ bs) < 0;
    UMUL(h0, l0, x0, y);
    if (an == 2) {
      limb h1, l1;
      UMUL(h1, l1, a->d[1], y);
      l1 += h0;  h1 += l1 < h0;
      rp = z_need(r, 3);
      rp[0] = l0;  rp[1] = l1;  rp[2] = h1;
      rn = 2 + (h1 != 0);
    } else { mul_word(r, a, y, bs < 0);  return; }
    r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    return;
  }
#endif
  mul_rest(r, a, b);
}

static NOINLINE void mul_tab(az_ptr r, az_srcptr a, az_srcptr b, sz an, sz bn,
                             ptrdiff_t sn) {
  clp ap = a->d, bp = b->d;
  int z;
  r->n = sn;
  z = arb_clz(ap[an - 1]) + arb_clz(bp[bn - 1]);
  if (z == LB - 1) { mul_rest(r, a, b);  return; }
  if (z >= LB) r->n += sn < 0 ? 1 : -1;
  if (an <= AN_MUL_TAB) an_k.mul_tab[an](r->d, ap, an, bp, bn);
  else an_k.mul_bc(r->d, ap, an, bp, bn);
}

#if LB == 64
static NOINLINE void mul_21(az_ptr r, az_srcptr x, az_srcptr y, int neg) {
  limb x0 = x->d[0], x1 = x->d[1], v = y->d[0], h0, l0, h1, l1;
  lp rp = r->d;
  sz rn;
  UMUL(h0, l0, x0, v);  UMUL(h1, l1, x1, v);
  l1 += h0;  h1 += l1 < h0;
  rp[0] = l0;  rp[1] = l1;  rp[2] = h1;
  rn = 2 + (h1 != 0);
  r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
}
#endif

void az_mul(az_ptr r, az_srcptr a, az_srcptr b) {
  ptrdiff_t as = a->n, bs = b->n;
  sz an = (sz) (as < 0 ? -as : as), bn = (sz) (bs < 0 ? -bs : bs), rn = an + bn;
#if LB == 64
  if (bn == 1 && an > 2) { mul_word(r, a, b->d[0], bs < 0);  return; }
  if (an == 1 && bn > 2) { mul_word(r, b, a->d[0], as < 0);  return; }
  if (rn == 2 && an == 1 && r->cap >= 2) {
    limb h, l;
    lp rp = r->d;
    UMUL(h, l, a->d[0], b->d[0]);
    rp[0] = l;  rp[1] = h;
    rn = 1 + (h != 0);
    r->n = (as ^ bs) < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
    return;
  }
  if (rn == 3 && an - 1 < 2 && r->cap >= 3) {
    if (an == 2) mul_21(r, a, b, (as ^ bs) < 0);
    else mul_21(r, b, a, (as ^ bs) < 0);
    return;
  }
#endif
  if (an >= bn && bn >= 2 && (an <= AN_MUL_TAB || bn < an_k.mul2) &&
      r != a && r != b && a != b && r->cap >= (size_t) rn) {
    mul_tab(r, a, b, an, bn, (as ^ bs) < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn);
    return;
  }
  mul_small(r, a, b);
}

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

static NOINLINE void mul_word(az_ptr r, az_srcptr a, u64 b, int neg) {
  mul_u64(r, a, b, neg);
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

static void addmul_gen(az_ptr r, az_srcptr a, az_srcptr b, int sub) {
  sz an = ZN(a), bn = ZN(b), tn, rn;
  int neg = ((a->n ^ b->n) < 0) ^ sub, big;
  limb sb[16];
  lp t = sb, rp;
  TMP_DECL;
  if (!an || !bn) return;
  if (an < bn) { az_srcptr x = a;  a = b;  b = x;  SWAP(sz, an, bn); }
  tn = an + bn;
  big = tn > 16;
  if (big) { TMP_MARK;  t = TMP_LIMBS(tn); }
  if (bn == 1) t[an] = an_mul_1(t, a->d, an, b->d[0]);
  else an_mul(t, a->d, an, b->d, bn);
  tn -= t[tn - 1] == 0;
  rn = ZN(r);
  if (rn > tn) {
    if ((r->n < 0) == neg) {
      limb c;
      rp = z_need(r, rn + 1);
      c = an_add(rp, rp, rn, t, tn);
      rp[rn] = c;
      rn += c != 0;
    } else {
      rp = r->d;
      an_sub(rp, rp, rn, t, tn);
      while (!rp[rn - 1]) rn--;
    }
    r->n = r->n < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
  } else z_addmag(r, t, tn, neg);
  if (big) TMP_FREE;
}

static NOINLINE void addmul_u64_any(az_ptr r, az_srcptr a, u64 b, int sub) {
  Z_U64(t, b);
  addmul_gen(r, a, t, sub);
}

#if LB == 64
static INLINE void addmul_fin(az_ptr r, lp rp, sz an, sz rn, limb c) {
  if (rn > an) c = an_add_1(rp + an, rp + an, rn - an, c);
  rp[rn] = c;
  rn += c != 0;
  r->n = r->n < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
}

static INLINE void submul_fin(az_ptr r, lp rp, sz an, sz rn, limb c) {
  c = an_sub_1(rp + an, rp + an, rn - an, c);
  if (UNLIKELY(c)) {
    sz i;
    for (i = 0; !rp[i]; i++) {}
    rp[i] = -rp[i];
    for (i++; i < rn; i++) rp[i] = ~rp[i];
    r->n = -r->n;
  }
  while (!rp[rn - 1]) if (!--rn) break;
  r->n = r->n < 0 ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
}
#endif

static NOINLINE void addmul_u64_gen(az_ptr r, az_srcptr a, u64 b, int sub) {
#if LB == 64
  sz an = ZN(a), rn = ZN(r);
  int neg = (a->n < 0) ^ sub;
  lp rp;
  limb c, h, l, x;
  sz i;
  if (an && b && r != a && rn > an && ((r->n < 0) != neg)) {
    rp = r->d;
    if (an <= 3) {
      c = 0;
      for (i = 0; i < an; i++) {
        UMUL(h, l, a->d[i], b);
        l += c;  h += l < c;
        x = rp[i];  rp[i] = x - l;  c = h + (x < l);
      }
    } else {
      c = an_submul_1(rp, a->d, an, b);
      rp = r->d;  rn = ZN(r);
    }
    submul_fin(r, rp, an, rn, c);
    return;
  }
  if (an && b && r != a && rn >= an && ((r->n < 0) == neg)) {
    rp = z_need(r, rn + 1);
    if (an <= 3) {
      c = 0;
      for (i = 0; i < an; i++) {
        UMUL(h, l, a->d[i], b);
        l += c;  h += l < c;
        x = rp[i];  l += x;  h += l < x;
        rp[i] = l;  c = h;
      }
    } else {
      c = an_addmul_1(rp, a->d, an, b);
      rp = r->d;  rn = ZN(r);
    }
    addmul_fin(r, rp, an, rn, c);
    return;
  }
#endif
  addmul_u64_any(r, a, b, sub);
}

#if LB == 64
static NOINLINE void addmul_kern(az_ptr r, az_srcptr a, sz an, u64 b) {
  limb c = an_addmul_1(r->d, a->d, an, b);
  addmul_fin(r, r->d, an, ZN(r), c);
}

static NOINLINE void submul_kern(az_ptr r, az_srcptr a, sz an, sz rn, u64 b) {
  limb c = an_submul_1(r->d, a->d, an, b);
  submul_fin(r, r->d, an, rn, c);
}

static NOINLINE void addmul_12(az_ptr r, az_srcptr a, sz an, sz rn, u64 b) {
  lp rp = r->d;
  limb c, h, l, x;
  UMUL(c, l, a->d[0], b);
  x = rp[0];  l += x;  c += l < x;  rp[0] = l;
  if (an > 1) {
    UMUL(h, l, a->d[1], b);
    l += c;  h += l < c;
    x = rp[1];  l += x;  h += l < x;  rp[1] = l;  c = h;
  }
  addmul_fin(r, rp, an, rn, c);
}

static NOINLINE void submul_12(az_ptr r, az_srcptr a, sz an, sz rn, u64 b) {
  lp rp = r->d;
  limb c, h, l, x;
  UMUL(c, l, a->d[0], b);
  x = rp[0];  rp[0] = x - l;  c += x < l;
  if (an > 1) {
    UMUL(h, l, a->d[1], b);
    l += c;  h += l < c;
    x = rp[1];  rp[1] = x - l;  c = h + (x < l);
  }
  submul_fin(r, rp, an, rn, c);
}
#endif

void az_addmul_u64(az_ptr r, az_srcptr a, u64 b) {
#if LB == 64
  sz an = ZN(a), rn = ZN(r);
  if (LIKELY(an && b && r != a)) {
    if ((r->n ^ a->n) >= 0) {
      if (LIKELY(rn >= an && r->cap > rn)) {
        if (an < 3) addmul_12(r, a, an, rn, b);
        else addmul_kern(r, a, an, b);
        return;
      }
    } else if (LIKELY(rn > an || (rn == an && r->cap > rn))) {
      if (rn == an) r->d[rn++] = 0;
      if (an < 3) submul_12(r, a, an, rn, b);
      else submul_kern(r, a, an, rn, b);
      return;
    }
  }
#endif
  addmul_u64_gen(r, a, b, 0);
}

void az_submul_u64(az_ptr r, az_srcptr a, u64 b) {
#if LB == 64
  sz an = ZN(a), rn = ZN(r);
  if (LIKELY(an && b && r != a)) {
    if ((r->n ^ a->n) >= 0) {
      if (LIKELY(rn > an || (rn == an && r->cap > rn))) {
        if (rn == an) r->d[rn++] = 0;
        if (an < 3) submul_12(r, a, an, rn, b);
        else submul_kern(r, a, an, rn, b);
        return;
      }
    } else if (LIKELY(rn >= an && r->cap > rn)) {
      if (an < 3) addmul_12(r, a, an, rn, b);
      else addmul_kern(r, a, an, b);
      return;
    }
  }
#endif
  addmul_u64_gen(r, a, b, 1);
}

static void addmul(az_ptr r, az_srcptr a, az_srcptr b, int sub) {
  if (b->n == 1 || b->n == -1) {
    if (sub ^ (b->n < 0)) az_submul_u64(r, a, b->d[0]);
    else az_addmul_u64(r, a, b->d[0]);
  } else if (a->n == 1 || a->n == -1) {
    if (sub ^ (a->n < 0)) az_submul_u64(r, b, a->d[0]);
    else az_addmul_u64(r, b, a->d[0]);
  } else addmul_gen(r, a, b, sub);
}

void az_addmul(az_ptr r, az_srcptr a, az_srcptr b) { addmul(r, a, b, 0); }
void az_submul(az_ptr r, az_srcptr a, az_srcptr b) { addmul(r, a, b, 1); }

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

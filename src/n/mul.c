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
#include <math.h>
#include "sys/cpu.h"

static void mul_rec(lp r, clp a, sz an, clp b, sz bn);
static void sqr_rec(lp r, clp a, sz n);

static int absdiff(lp d, clp x, sz h, clp y, sz s) {
  if (s == h || an_zero_p(x + s, h - s)) {
    if (an_cmp(x, y, s) < 0) {
      an_sub_n(d, y, x, s);  an_zero(d + s, h - s);  return 1;
    }
  }
  an_sub(d, x, h, y, s);
  return 0;
}

static void toom2(lp r, clp a, sz an, clp b, sz bn, int sqr) {
  sz h = (an + 1) / 2, s = an - h, t = sqr ? s : bn - h, u = s + t - h;
  limb cy, cy2;
  int neg;
  lp m;
  TMP_DECL;
  TMP_MARK;
  m = TMP_LIMBS(2 * h);
  neg = absdiff(r, a, h, a + h, s);
  if (sqr) {
    sqr_rec(m, r, h);
    sqr_rec(r, a, h);  sqr_rec(r + 2 * h, a + h, s);
    neg = 0;
  } else {
    neg ^= absdiff(r + h, b, h, b + h, t);
    mul_rec(m, r, h, r + h, h);
    mul_rec(r, a, h, b, h);
    if (s >= t) mul_rec(r + 2 * h, a + h, s, b + h, t);
    else mul_rec(r + 2 * h, b + h, t, a + h, s);
  }
  cy = an_add_n(r + 2 * h, r + h, r + 2 * h, h);
  cy2 = cy + an_add_n(r + h, r + 2 * h, r, h);
  if (u) cy += an_add(r + 2 * h, r + 2 * h, h, r + 3 * h, u);
  if (neg) cy += an_add_n(r + h, r + h, m, 2 * h);
  else cy -= an_sub_n(r + h, r + h, m, 2 * h);
  an_add_1(r + 2 * h, r + 2 * h, s + t, cy2);
  if (u) {
    if (cy >> (LB - 1)) an_sub_1(r + 3 * h, r + 3 * h, u, -cy);
    else an_add_1(r + 3 * h, r + 3 * h, u, cy);
  }
  TMP_FREE;
}

#if ARB_X64 && LB == 64
static void divexact_dbm1(lp q, clp x, sz n, limb d) {
  limb h = 0, bd = LMAX / d;
  __asm__ volatile(
    "1:\n\t"
    "movq (%[x]), %%rax\n\t"
    "mulq %[bd]\n\t"
    "subq %%rax, %[h]\n\t"
    "movq %[h], (%[q])\n\t"
    "sbbq %%rdx, %[h]\n\t"
    "leaq 8(%[x]), %[x]\n\t"
    "leaq 8(%[q]), %[q]\n\t"
    "decq %[n]\n\t"
    "jnz 1b\n"
    : [h] "+r" (h), [x] "+r" (x), [q] "+r" (q), [n] "+r" (n)
    : [bd] "r" (bd)
    : "rax", "rdx", "cc", "memory");
}
#else
static void divexact_dbm1(lp q, clp x, sz n, limb d) {
  limb h = 0, p1, p0, cy, bd = LMAX / d;
  sz i;
  Fi(n,
    UMUL(p1, p0, x[i], bd);
    cy = h < p0;  h -= p0;  q[i] = h;  h = h - p1 - cy);
}
#endif

static int eval3(lp p1, lp m1, lp p2, clp x, sz xn, sz n) {
  sz k1 = MIN(n, xn - n), k2 = xn > 2 * n ? xn - 2 * n : 0;
  int neg;
  p1[n] = an_add(p1, x, n, x + 2 * n, k2);
  if (p1[n] || !an_zero_p(p1 + k1, n - k1) || an_cmp(p1, x + n, k1) >= 0) {
    an_sub(m1, p1, n + 1, x + n, k1);  neg = 0;
  } else { an_sub_n(m1, x + n, p1, k1);  an_zero(m1 + k1, n + 1 - k1);
          neg = 1; }
  p1[n] += an_add(p1, p1, n, x + n, k1);
  an_add(p2, p1, n + 1, x + 2 * n, k2);
  an_lshift(p2, p2, n + 1, 1);
  an_sub(p2, p2, n + 1, x, n);
  return neg;
}

static INLINE void zext(lp d, clp x, sz k, sz m) {
  an_copy(d, x, k);  an_zero(d + k, m - k);
}

static void interp5(lp r, sz n, sz rn, lp v1, lp vm1, lp v2, clp vinf, sz e,
                    int neg) {
  sz w = 2 * n + 1;
  limb top;
  if (neg) an_add_n(v2, v2, vm1, w); else an_sub_n(v2, v2, vm1, w);
  divexact_dbm1(v2, v2, w, 3);
  if (neg) an_add_n(vm1, v1, vm1, w); else an_sub_n(vm1, v1, vm1, w);
  an_rshift(vm1, vm1, w, 1);
  an_sub(v1, v1, w, r, 2 * n);
  an_sub_n(v2, v2, v1, w);
  an_rshift(v2, v2, w, 1);
  an_sub_n(v1, v1, vm1, w);
  if (e) {
    an_sub(v1, v1, w, vinf, e);  an_sub(v2, v2, w, vinf, e);
    an_sub(v2, v2, w, vinf, e);
  }
  an_sub_n(vm1, vm1, v2, w);
  if (v1 != r + 2 * n) an_copy(r + 2 * n, v1, MIN(w, rn - 2 * n));
  top = w <= rn - 2 * n ? r[4 * n] : 0;
  if (e) an_copy(r + 4 * n, vinf, e);
  an_zero(r + 4 * n + e, rn - 4 * n - e);
  an_add_1(r + 4 * n, r + 4 * n, rn - 4 * n, top);
  an_add(r + n, r + n, rn - n, vm1, w);
  an_add(r + 3 * n, r + 3 * n, rn - 3 * n, v2, MIN(w, rn - 3 * n));
}

static void toom3(lp r, clp a, sz an, clp b, sz bn, int sqr) {
  sz n = (an + 2) / 3, w = 2 * n + 1, s = an - 2 * n,
   t = sqr ? s : (bn > 2 * n ? bn - 2 * n : 0);
  sz rn = an + bn, e = t ? s + t : 0;
  lp as1, asm1, as2, bs1, bsm1, bs2, vm1, v2, vinf, v1;
  int neg;
  TMP_DECL;
  TMP_MARK;
  as1 = TMP_LIMBS(n + 1);  asm1 = TMP_LIMBS(n + 1);  as2 = TMP_LIMBS(n + 1);
  vm1 = TMP_LIMBS(w + 1);  v2 = TMP_LIMBS(w + 1);  vinf = TMP_LIMBS(e ? e : 1);
  v1 = rn >= 4 * n + 2 ? r + 2 * n : TMP_LIMBS(w + 1);
  neg = eval3(as1, asm1, as2, a, an, n);
  if (sqr) {
    sqr_rec(vm1, asm1, n + 1);  sqr_rec(v2, as2, n + 1);
    sqr_rec(v1, as1, n + 1);
    sqr_rec(r, a, n);
    if (s) sqr_rec(vinf, a + 2 * n, s);
    neg = 0;
  } else {
    bs1 = TMP_LIMBS(n + 1);  bsm1 = TMP_LIMBS(n + 1);  bs2 = TMP_LIMBS(n + 1);
    neg ^= eval3(bs1, bsm1, bs2, b, bn, n);
    mul_rec(vm1, asm1, n + 1, bsm1, n + 1);
    mul_rec(v2, as2, n + 1, bs2, n + 1);
    mul_rec(v1, as1, n + 1, bs1, n + 1);
    mul_rec(r, a, n, b, n);
    if (t) {
      if (s >= t) mul_rec(vinf, a + 2 * n, s, b + 2 * n, t);
      else mul_rec(vinf, b + 2 * n, t, a + 2 * n, s);
    }
  }
  interp5(r, n, rn, v1, vm1, v2, vinf, e, neg);
  TMP_FREE;
}

static void toom42(lp r, clp a, sz an, clp b, sz bn) {
  sz n = MAX((an + 3) / 4, (bn + 1) / 2), m = n + 1, w = 2 * n + 1,
   s = an - 3 * n, t = bn - n, rn = an + bn, e = s + t;
  lp as1, asm1, as2, bs1, bsm1, bs2, vm1, v2, vinf, v1;
  int neg = 0;
  TMP_DECL;
  TMP_MARK;
  as1 = TMP_LIMBS(m);  asm1 = TMP_LIMBS(m);  as2 = TMP_LIMBS(m);
  bs1 = TMP_LIMBS(m);  bsm1 = TMP_LIMBS(m);  bs2 = TMP_LIMBS(m);
  vm1 = TMP_LIMBS(w + 1);  v2 = TMP_LIMBS(w + 1);  vinf = TMP_LIMBS(e);
  v1 = rn >= 4 * n + 2 ? r + 2 * n : TMP_LIMBS(w + 1);
  as2[n] = an_add_n(as2, a, a + 2 * n, n);
  asm1[n] = an_add(asm1, a + n, n, a + 3 * n, s);
  an_add_n(as1, as2, asm1, m);
  if (an_cmp(as2, asm1, m) >= 0) an_sub_n(asm1, as2, asm1, m);
  else { an_sub_n(asm1, asm1, as2, m);  neg = 1; }
  zext(as2, a + 3 * n, s, m);
  an_lshift(as2, as2, m, 1);  an_add(as2, as2, m, a + 2 * n, n);
  an_lshift(as2, as2, m, 1);  an_add(as2, as2, m, a + n, n);
  an_lshift(as2, as2, m, 1);  an_add(as2, as2, m, a, n);
  bs1[n] = an_add(bs1, b, n, b + n, t);
  neg ^= absdiff(bsm1, b, n, b + n, t);  bsm1[n] = 0;
  an_add(bs2, bs1, m, b + n, t);
  mul_rec(vm1, asm1, m, bsm1, m);  mul_rec(v2, as2, m, bs2, m);
  mul_rec(v1, as1, m, bs1, m);
  mul_rec(r, a, n, b, n);
  if (s >= t) mul_rec(vinf, a + 3 * n, s, b + n, t);
  else mul_rec(vinf, b + n, t, a + 3 * n, s);
  interp5(r, n, rn, v1, vm1, v2, vinf, e, neg);
  TMP_FREE;
}

static void mul_chunks(lp r, clp a, sz an, clp b, sz bn, sz c) {
  lp t;
  sz off, l;
  TMP_DECL;
  TMP_MARK;
  t = TMP_LIMBS(c + bn);
  mul_rec(r, a, c, b, bn);
  for (off = c; off < an; off += l) {
    limb cy;
    l = MIN(c, an - off);
    if (l >= bn) mul_rec(t, a + off, l, b, bn);
    else mul_rec(t, b, bn, a + off, l);
    cy = an_add_n(r + off, r + off, t, bn);
    an_copy(r + off + bn, t + bn, l);
    an_add_1(r + off + bn, r + off + bn, l, cy);
  }
  TMP_FREE;
}

static void mul_rec(lp r, clp a, sz an, clp b, sz bn) {
  if (bn < an_k.mul2) { an_k.mul_bc(r, a, an, b, bn);  return; }
  if (an > bn + bn / 2) {
    sz c = MAX((an + 3) / 4, (bn + 1) / 2);
    if (4 * bn < 3 * an_k.mul3) mul_chunks(r, a, an, b, bn, bn);
    else if (2 * an > 5 * bn) mul_chunks(r, a, an, b, bn, 2 * bn);
    else if (an > 3 * c && bn > c) toom42(r, a, an, b, bn);
    else mul_chunks(r, a, an, b, bn, bn);
    return;
  }
  if (bn < an_k.mul3) toom2(r, a, an, b, bn, 0);
  else toom3(r, a, an, b, bn, 0);
}

static void sqr_rec(lp r, clp a, sz n) {
  if (n < an_k.sqr2) { an_k.sqr_bc(r, a, n);  return; }
  if (n < an_k.sqr3) toom2(r, a, n, a, n, 1);
  else toom3(r, a, n, a, n, 1);
}

void an_mul_any(lp r, clp a, sz an, clp b, sz bn) {
  if (bn == 1) { r[an] = an_mul_1(r, a, an, b[0]);  return; }
  if (a == b && an == bn) { sqr_rec(r, a, an);  return; }
  mul_rec(r, a, an, b, bn);
}

void an_sqr_any(lp r, clp a, sz n) { sqr_rec(r, a, n); }

void an_mul_n(lp r, clp a, clp b, sz n) {
  if (a == b) sqr_rec(r, a, n);
  else mul_rec(r, a, n, b, n);
}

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

static unsigned eval4(lp p1, lp m1, lp p2, lp m2, lp ph, lp t, clp x, sz xn,
                      sz n) {
  sz k[4], i, m = n + 1;
  unsigned sg = 0;
  Fi(4, k[i] = i * n >= xn ? 0 : MIN(n, xn - i * n));
  t[n] = an_add(t, x, n, x + 2 * n, k[2]);
  zext(p1, x + n, k[1], m);  an_add(p1, p1, m, x + 3 * n, k[3]);
  if (an_cmp(t, p1, m) >= 0) an_sub_n(m1, t, p1, m);
  else { an_sub_n(m1, p1, t, m);  sg |= 1; }
  an_add_n(p1, t, p1, m);
  zext(ph, x + 2 * n, k[2], m);  an_lshift(ph, ph, m, 2);
  an_add(t, ph, m, x, n);
  zext(ph, x + 3 * n, k[3], m);  an_lshift(ph, ph, m, 2);
  an_add(ph, ph, m, x + n, k[1]);
  an_lshift(ph, ph, m, 1);
  if (an_cmp(t, ph, m) >= 0) an_sub_n(m2, t, ph, m);
  else { an_sub_n(m2, ph, t, m);  sg |= 2; }
  an_add_n(p2, t, ph, m);
  ph[n] = an_lshift(ph, x, n, 1);  an_add(ph, ph, m, x + n, k[1]);
  an_lshift(ph, ph, m, 1);  an_add(ph, ph, m, x + 2 * n, k[2]);
  an_lshift(ph, ph, m, 1);  an_add(ph, ph, m, x + 3 * n, k[3]);
  return sg;
}

static void toom4(lp r, clp a, sz an, clp b, sz bn, int sqr) {
  sz n = (an + 3) / 4, w = 2 * n + 2, m = n + 1, rn = an + bn;
  sz s = an - 3 * n, t3 = sqr ? s : (bn > 3 * n ? bn - 3 * n : 0),
   e = t3 ? s + t3 : 0;
  lp ea, eb, v1, vm1, v2, vm2, vh, t, u, c0 = r, c6 = r + 6 * n;
  unsigned sa, sb;
  TMP_DECL;
  TMP_MARK;
  ea = TMP_LIMBS(6 * m);  eb = sqr ? ea : TMP_LIMBS(6 * m);
  v1 = TMP_LIMBS(w);  vm1 = TMP_LIMBS(w);  v2 = TMP_LIMBS(w);
  vm2 = TMP_LIMBS(w);
  vh = TMP_LIMBS(w);  t = TMP_LIMBS(w);  u = TMP_LIMBS(w + 1);
  sa = eval4(ea, ea + m, ea + 2 * m, ea + 3 * m, ea + 4 * m, ea + 5 * m, a, an,
             n);
  if (sqr) {
    sqr_rec(v1, ea, m);  sqr_rec(vm1, ea + m, m);  sqr_rec(v2, ea + 2 * m, m);
    sqr_rec(vm2, ea + 3 * m, m);  sqr_rec(vh, ea + 4 * m, m);
    sqr_rec(c0, a, n);
    if (e) sqr_rec(c6, a + 3 * n, s);
    sa = 0;
  } else {
    sb = eval4(eb, eb + m, eb + 2 * m, eb + 3 * m, eb + 4 * m, eb + 5 * m, b,
               bn, n);
    sa ^= sb;
    mul_rec(v1, ea, m, eb, m);  mul_rec(vm1, ea + m, m, eb + m, m);
    mul_rec(v2, ea + 2 * m, m, eb + 2 * m, m);
    mul_rec(vm2, ea + 3 * m, m, eb + 3 * m, m);
    mul_rec(vh, ea + 4 * m, m, eb + 4 * m, m);
    mul_rec(c0, a, n, b, n);
    if (e) {
      if (s >= t3) mul_rec(c6, a + 3 * n, s, b + 3 * n, t3);
      else mul_rec(c6, b + 3 * n, t3, a + 3 * n, s);
    }
  }
  if (!e) an_zero(c6, rn - 6 * n);
  if (sa & 1) { an_sub_n(t, v1, vm1, w);  an_add_n(vm1, v1, vm1, w); }
  else { an_add_n(t, v1, vm1, w);  an_sub_n(vm1, v1, vm1, w); }
  an_rshift(vm1, vm1, w, 1);
  an_rshift(t, t, w, 1);  an_sub(t, t, w, c0, 2 * n);  an_sub(v1, t, w, c6, e);
  if (sa & 2) { an_sub_n(t, v2, vm2, w);  an_add_n(vm2, v2, vm2, w); }
  else { an_add_n(t, v2, vm2, w);  an_sub_n(vm2, v2, vm2, w); }
  an_rshift(vm2, vm2, w, 2);
  an_rshift(t, t, w, 1);  an_sub(t, t, w, c0, 2 * n);
  if (e) { u[e] = an_lshift(u, c6, e, 6);  an_sub(t, t, w, u, e + 1); }
  an_rshift(t, t, w, 2);
  an_sub_n(v2, t, v1, w);  divexact_dbm1(v2, v2, w, 3);
  an_sub_n(v1, v1, v2, w);
  u[2 * n] = an_lshift(u, c0, 2 * n, 6);  an_sub(vh, vh, w, u, 2 * n + 1);
  an_lshift(u, v1, w, 4);  an_sub_n(vh, vh, u, w);
  an_lshift(u, v2, w, 2);  an_sub_n(vh, vh, u, w);
  an_sub(vh, vh, w, c6, e);
  an_rshift(vh, vh, w, 1);
  an_sub_n(vh, vh, vm2, w);  divexact_dbm1(vh, vh, w, 15);
  an_sub_n(t, vm2, vm1, w);  divexact_dbm1(t, t, w, 3);
  an_sub_n(u, vm1, vh, w);
  an_sub_n(t, t, u, w);  divexact_dbm1(t, t, w, 3);
  an_sub_n(u, u, t, w);  an_sub_n(u, u, t, w);
  an_add_n(vh, vh, t, w);
  an_copy(r + 2 * n, v1, w);
  an_zero(r + 4 * n + 2, 2 * n - 2);
  an_add(r + 4 * n, r + 4 * n, rn - 4 * n, v2, MIN(w, rn - 4 * n));
  an_add(r + n, r + n, rn - n, vh, w);
  an_add(r + 3 * n, r + 3 * n, rn - 3 * n, u, MIN(w, rn - 3 * n));
  an_add(r + 5 * n, r + 5 * n, rn - 5 * n, t, MIN(w, rn - 5 * n));
  TMP_FREE;
}

#if LB == 64
static const struct { i64 c[4];  unsigned z;  limb o; } T8[13] = {
  { { 365568, -1360, 1, 0 }, 5, 722925 },
  { { -1344768, 4420, -1, 0 }, 7, 34425 },
  { { 4296768, -5140, 1, 0 }, 7, 42525 },
  { { -349184, 1360, -2, 0 }, 7, 739552275 },
  { { 1328384, -4420, 2, 0 }, 11, 2168775 },
  { { -4280384, 5140, -2, 0 }, 13, 127575 },
  { { -379912192, 1833216, -2856, 1 }, 4, 46591793325 },
  { { 1435844608, -6743616, 8994, -1 }, 8, 130509225 },
  { { -4657057792, 19520016, -10506, 1 }, 10, 6506325 },
  { { 9518391808, -22472016, 10794, -1 }, 10, 8037225 },
  { { -1134848, 2600, -1, 0 }, 4, 48070897875 },
  { { 4473920, -8738, 1, 0 }, 8, 147910455 },
  { { -16863248, 10250, -1, 0 }, 10, 10843875 }
};

static INLINE void horner(lp r, sz n, unsigned s, clp x, sz xn) {
  an_lshift(r, r, n, s);  an_add(r, r, n, x, xn);
}

static unsigned eval8(lp v, lp t, clp x, sz xn, sz m) {
  sz n = m + 1, k[8], i, j;
  lp e = t, o = t + n;
  unsigned sg = 0;
  Fi(8, k[i] = i < 7 ? m : xn - 7 * m);
  Fj(6,
    unsigned h = j < 4 ? (unsigned) j : (unsigned) j - 3, s2 = 2 * h;
    if (!j) {
      e[m] = an_add_n(e, x, x + 2 * m, m);  an_add(e, e, n, x + 4 * m, m);
      an_add(e, e, n, x + 6 * m, m);
      o[m] = an_add_n(o, x + m, x + 3 * m, m);  an_add(o, o, n, x + 5 * m, m);
      an_add(o, o, n, x + 7 * m, k[7]);
    } else if (j < 4) {
      zext(e, x + 6 * m, m, n);  horner(e, n, s2, x + 4 * m, m);
      horner(e, n, s2, x + 2 * m, m);  horner(e, n, s2, x, m);
      zext(o, x + 7 * m, k[7], n);  horner(o, n, s2, x + 5 * m, m);
      horner(o, n, s2, x + 3 * m, m);  horner(o, n, s2, x + m, m);
      an_lshift(o, o, n, h);
    } else {
      zext(e, x + m, m, n);  horner(e, n, s2, x + 3 * m, m);
      horner(e, n, s2, x + 5 * m, m);  horner(e, n, s2, x + 7 * m, k[7]);
      zext(o, x, m, n);  horner(o, n, s2, x + 2 * m, m);
      horner(o, n, s2, x + 4 * m, m);  horner(o, n, s2, x + 6 * m, m);
      an_lshift(o, o, n, h);
    }
    if (an_cmp(e, o, n) >= 0)
      an_k.sumdiff_n(v + 2 * j * n, v + (2 * j + 1) * n, e, o, n);
    else { an_k.sumdiff_n(v + 2 * j * n, v + (2 * j + 1) * n, o, e, n);
          sg |= 1u << j; });
  e = v + 12 * n;
  zext(e, x, m, n);
  for (i = 1; i < 8; i++) horner(e, n, 3, x + i * m, k[i]);
  return sg;
}

static INLINE void subsh(lp r, sz n, clp x, sz xn, unsigned s, lp t) {
  limb h = an_lshift(t, x, xn, s);
  if (xn < n) { t[xn] = h;  an_sub(r, r, n, t, xn + 1); }
  else an_sub_n(r, r, t, n);
}

static INLINE void pair8(lp * a, lp * b, lp * t, sz w, int neg) {
  lp u = *t;
  an_k.sumdiff_n(u, *a, *a, *b, w);
  *t = *b;
  if (neg) *b = u;  else { *b = *a;  *a = u; }
}

static INLINE void sd8(lp * a, lp * b, lp * t, sz w) {
  lp u = *t;
  an_k.sumdiff_n(u, *a, *a, *b, w);
  *t = *b;  *b = *a;  *a = u;
}

static void bdiv8(lp * q, const limb * d, unsigned k, sz w) {
  limb h0 = 0, h1 = 0, h2 = 0, h3 = 0, b0 = 0, b1 = 0, b2 = 0, b3 = 0, x, l, t;
  limb i0 = arb_binv(d[0]), i1 = arb_binv(d[1]), i2 = arb_binv(d[2]),
     i3 = k > 3 ? arb_binv(d[3]) : 0;
  limb d0 = d[0], d1 = d[1], d2 = d[2], d3 = k > 3 ? d[3] : 0;
  lp q0 = q[0], q1 = q[1], q2 = q[2], q3 = q[k > 3 ? 3 : 2];
  sz i;
#define BD(j) \
  x = q##j[i];  l = x - b##j;  b##j = x < b##j;  b##j += l < h##j;  l -= h##j; \
    l *= i##j;  q##j[i] = l;  UMUL(h##j, t, l, d##j);  (void) t
  if (k > 3) for (i = 0; i < w; i++) { BD(0);  BD(1);  BD(2);  BD(3); }
  else for (i = 0; i < w; i++) { BD(0);  BD(1);  BD(2); }
#undef BD
}

static void comb8(lp q, lp * row, int k, sz w) {
  const i64 * c = T8[k].c;
  unsigned i, f = 0;
  while (c[f] <= 0) f++;
  an_mul_1(q, row[f], w, (limb) c[f]);
  for (i = 0; i < 4 && c[i]; i++)
    if (i == f) continue;
    else if (c[i] == 1) an_add_n(q, q, row[i], w);
    else if (c[i] == -1) an_sub_n(q, q, row[i], w);
    else if (c[i] > 0) an_k.addmul_1(q, row[i], w, (limb) c[i]);
    else an_k.submul_1(q, row[i], w, (limb) -c[i]);
}

static void solve8(lp q, lp * row, int k0, unsigned nr, sz w, int sh) {
  lp qs[4];
  limb ds[4], sg;
  unsigned i, z;
  Fi(nr,
    qs[i] = q + i * w;  ds[i] = T8[k0 + i].o;
    comb8(qs[i], row, k0 + (int) i, w));
  bdiv8(qs, ds, nr, w);
  for (i = 0; i < nr && sh; i++) {
    z = T8[k0 + i].z;  sg = qs[i][w - 1] >> (LB - 1);
    an_rshift(qs[i], qs[i], w, z);
    qs[i][w - 1] |= -sg << (LB - z);
  }
}

static void toom8(lp r, clp a, sz an, clp b, sz bn, int sqr) {
  sz m = (an + 7) / 8, n = m + 1, w = 2 * n, rn = an + bn, i, j;
  sz s = an - 7 * m, t = sqr ? s : bn - 7 * m, e = s + t;
  lp ea, eb, pv[13], o, tmp, sc, c0 = r, c14 = r + 14 * m, rw[4];
  unsigned sa, sb;
  limb top;
  TMP_DECL;
  TMP_MARK;
  ea = TMP_LIMBS(15 * n);  eb = sqr ? ea : TMP_LIMBS(15 * n);
  o = TMP_LIMBS(15 * w + 1);  tmp = o + 13 * w;  sc = tmp + w;
  Fi(13, pv[i] = TMP_LIMBS(w));
  sa = eval8(ea, ea + 13 * n, a, an, m);
  if (sqr) {
    Fi(13, sqr_rec(pv[i], ea + i * n, n));
    sqr_rec(c0, a, m);  sqr_rec(c14, a + 7 * m, s);
  } else {
    sb = eval8(eb, eb + 13 * n, b, bn, m);
    sa ^= sb;
    Fi(13, mul_rec(pv[i], ea + i * n, n, eb + i * n, n));
    mul_rec(c0, a, m, b, m);
    if (s >= t) mul_rec(c14, a + 7 * m, s, b + 7 * m, t);
    else mul_rec(c14, b + 7 * m, t, a + 7 * m, s);
  }
  if (sqr) sa = 0;
  Fj(6, pair8(&pv[2 * j], &pv[2 * j + 1], &tmp, w, (sa >> j) & 1));
  Fj(4,
    subsh(pv[2 * j], w, c0, 2 * m, 1, sc);
    subsh(pv[2 * j], w, c14, e, 1 + 14 * (unsigned) j, sc));
  for (j = 1; j < 3; j++) {
    subsh(pv[6 + 2 * j], w, c14, e, 1, sc);
    subsh(pv[6 + 2 * j], w, c0, 2 * m, 1 + 14 * (unsigned) j, sc);
  }
  for (j = 1; j < 3; j++) sd8(&pv[2 * j], &pv[6 + 2 * j], &tmp, w);
  rw[0] = pv[0];  rw[1] = pv[2];  rw[2] = pv[4];
  solve8(o, rw, 0, 3, w, 0);
  Fi(3,
    an_k.submul_1(pv[6], o + i * w, w,
                  (((limb) 1 << 6 * (i + 1)) + ((limb) 1 << (36 - 6 * i))) >>
                      T8[i].z));
  rw[0] = pv[8];  rw[1] = pv[10];  rw[2] = pv[6];
  solve8(o + 3 * w, rw, 3, 3, w, 0);
  Fi(3,
    unsigned z = T8[3 + i].z;
    an_lshift(o + i * w, o + i * w, w, z - T8[i].z);
    an_k.sumdiff_n(tmp, o + i * w, o + i * w, o + (3 + i) * w, w);
    an_rshift(o + (3 + i) * w, o + i * w, w, z + 1);
    an_rshift(o + i * w, tmp, w, z + 1));
  an_lshift(pv[12], pv[12], w, 1);
  subsh(pv[12], w, c0, 2 * m, 43, sc);
  Fi(3, subsh(pv[12], w, o + i * w, w, 37 - 6 * (unsigned) i, sc));
  Fi(3, subsh(pv[12], w, o + (3 + i) * w, w, 7 + 6 * (unsigned) i, sc));
  subsh(pv[12], w, c14, e, 1, sc);
  for (j = 1; j < 4; j++) {
    sd8(&pv[2 * j + 1], j < 3 ? &pv[8 + 2 * j - 1] : &pv[12], &tmp, w);
  }
  rw[0] = pv[1];  rw[1] = pv[3];  rw[2] = pv[5];  rw[3] = pv[7];
  solve8(o + 6 * w, rw, 6, 4, w, 0);
  rw[0] = pv[9];  rw[1] = pv[11];  rw[2] = pv[12];
  solve8(o + 10 * w, rw, 10, 3, w, 0);
  an_rshift(o + 9 * w, o + 9 * w, w, T8[9].z);
  Fi(3,
    unsigned z = T8[6 + i].z;
    an_k.sumdiff_n(tmp, o + (6 + i) * w, o + (6 + i) * w, o + (10 + i) * w, w);
    an_rshift(o + (10 + i) * w, o + (6 + i) * w, w, z + 1);
    an_rshift(o + (6 + i) * w, tmp, w, z + 1));
  { static const unsigned ix[13] = { 6, 0, 7, 1, 8, 2, 9, 5, 12, 4, 11, 3, 10 };
    for (j = 2; j <= 12; j += 2) an_copy(r + j * m, o + ix[j - 1] * w, 2 * m);
    for (j = 2; j <= 12; j += 2) {
      top = o[ix[j - 1] * w + 2 * m];
      if (top)
        an_add_1(r + (j + 2) * m, r + (j + 2) * m, rn - (j + 2) * m, top);
    }
    for (j = 1; j <= 13; j += 2)
      an_add(r + j * m, r + j * m, rn - j * m, o + ix[j - 1] * w,
             MIN(2 * m + 1, rn - j * m));
  }
  TMP_FREE;
}
#endif

static double tcost(double n) { return n * log2(n); }

int an_mul_trunc(lp r, clp a, sz an, clp b, sz bn, sz n) {
  sz rn = an + bn, c, m, k;
  lp t, ak, bk;
  TMP_DECL;
  c = n & (n - 1) ? n / 3 * 2 : n / 4 * 3;
  if (c < 256) return 0;
  m = c / 16 * 13;  k = rn - m;
  if (k <= 0 || an > m || bn > m) return 0;
  if (tcost((double) c) + (an == bn ? 1 : 1.5) *
      tcost((double) (2 * k) * 64 / 52) > 0.95 * tcost((double) n)) return 0;
  TMP_MARK;
  t = TMP_LIMBS(k);
  an_mul_wrap(r, m, a, an, b, bn);
  ak = (lp) a;  bk = (lp) b;
  if (an < k) {
    ak = TMP_LIMBS(k);  an_copy(ak, a, an);  an_zero(ak + an, k - an);
  }
  if (bn < k) {
    bk = TMP_LIMBS(k);  an_copy(bk, b, bn);  an_zero(bk + bn, k - bn);
  }
  an_mullo(t, ak, bk, k);
  an_sub_n(r + m, r, t, k);
  if (an_cmp2(r, an_norm(r, m), r + m, an_norm(r + m, k)) >= 0)
    an_sub(r, r, m, r + m, k);
  else {
    an_sub_1(r + m, r + m, k, 1);
    an_sub(r, r, m, r + m, k);
    an_sub_1(r, r, m, 1);
  }
  TMP_FREE;
  return 1;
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
    sz c;
    if (an + bn < 2 * an_k.mulfft) {
      c = MAX((an + 3) / 4, (bn + 1) / 2);
      if (4 * bn < 3 * an_k.mul3) mul_chunks(r, a, an, b, bn, bn);
      else if (2 * an > 5 * bn) mul_chunks(r, a, an, b, bn, 2 * bn);
      else if (an > 3 * c && bn > c) toom42(r, a, an, b, bn);
      else mul_chunks(r, a, an, b, bn, bn);
      return;
    }
    if (an <= 4 * bn || (an_k.mul_big == an_mul_ssa && bn >= an_k.mulfft)) {
      an_k.mul_big(r, a, an, b, bn);  return;
    }
    c = (an + 4 * bn - 1) / (4 * bn);
    mul_chunks(r, a, an, b, bn, (an + c - 1) / c);
    return;
  }
  if (bn >= an_k.mulfft) { an_k.mul_big(r, a, an, b, bn);  return; }
  if (bn < an_k.mul3) toom2(r, a, an, b, bn, 0);
  else if (bn < an_k.mul4 || an < 4) toom3(r, a, an, b, bn, 0);
#if LB == 64
  else if (bn >= an_k.mul8 && bn > 7 * ((an + 7) / 8))
    toom8(r, a, an, b, bn, 0);
#endif
  else toom4(r, a, an, b, bn, 0);
}

static void sqr_rec(lp r, clp a, sz n) {
  if (n < an_k.sqr2) { an_k.sqr_bc(r, a, n);  return; }
  if (n >= an_k.sqrfft) { an_k.sqr_big(r, a, n);  return; }
  if (n < an_k.sqr3) toom2(r, a, n, a, n, 1);
  else if (n < an_k.sqr4) toom3(r, a, n, a, n, 1);
#if LB == 64
  else if (n >= an_k.sqr8) toom8(r, a, n, a, n, 1);
#endif
  else toom4(r, a, n, a, n, 1);
}

void an_mul_any(lp r, clp a, sz an, clp b, sz bn) {
  if (an <= 2) {
    limb h, l, c;
    if (bn == 1) {
      UMUL(r[1], r[0], a[0], b[0]);
      if (an == 2) {
        UMUL(h, l, a[1], b[0]);  l += r[1];  h += l < r[1];  r[1] = l;
        r[2] = h;
      }
      return;
    }
    UMUL(r[1], r[0], a[0], b[0]);
    UMUL(r[3], r[2], a[1], b[1]);
    UMUL(h, l, a[0], b[1]);
    r[1] += l;  c = r[1] < l;  h += c;  c = h < c;
    r[2] += h;  c += r[2] < h;  r[3] += c;
    UMUL(h, l, a[1], b[0]);
    r[1] += l;  c = r[1] < l;  h += c;  c = h < c;
    r[2] += h;  c += r[2] < h;  r[3] += c;
    return;
  }
  if (bn == 1) { r[an] = an_mul_1(r, a, an, b[0]);  return; }
  if (a == b && an == bn) { sqr_rec(r, a, an);  return; }
  mul_rec(r, a, an, b, bn);
}

void an_sqr_any(lp r, clp a, sz n) { sqr_rec(r, a, n); }

void an_mul_n(lp r, clp a, clp b, sz n) {
  if (a == b) sqr_rec(r, a, n);
  else mul_rec(r, a, n, b, n);
}

#define MULLO_MIN 20
#define MULLO_MAX 1500

void an_mullo(lp r, clp a, clp b, sz n) {
  lp t, u;
  sz h, l;
  TMP_DECL;
  TMP_MARK;
  if (n < MULLO_MIN || n > MULLO_MAX ||
      (an_k.tier >= CPU_AVX512 && n < (sz) an_k.mul2)) {
    t = TMP_LIMBS(2 * n);
    an_mul_n(t, a, b, n);
    an_copy(r, t, n);
    TMP_FREE;
    return;
  }
  h = n < (sz) an_k.mul2 ? n - n / 2 : n - n * 3 / 10;
  l = n - h;
  t = TMP_LIMBS(2 * h);  u = TMP_LIMBS(2 * l);
  an_mul_n(t, a, b, h);
  an_mullo(u, a + h, b, l);
  an_mullo(u + l, a, b + h, l);
  an_add_n(t + h, t + h, u, l);
  an_add_n(t + h, t + h, u + l, l);
  an_copy(r, t, n);
  TMP_FREE;
}

#define WRAP_HALF_MIN 48

#define FERMAT_MIN 320

sz an_wrap_size_c(sz m) {
  sz s = 1;
  if (m < WRAP_HALF_MIN) return 0;
  while (s < 8 && m / s >= WRAP_HALF_MIN) s *= 2;
  if (m >= 2 * FERMAT_MIN) {
    s = 32;
    while (m >= 1024 && s * s < 4 * m) s *= 2;
  }
  return (m + s - 1) / s * s;
}

static void fold_m(lp r, clp a, sz an, sz h) {
  if (an <= h) { an_copy(r, a, an);  an_zero(r + an, h - an);  return; }
  if (an_add(r, a, h, a + h, an - h)) an_add_1(r, r, h, 1);
}

static void fold_p(lp r, clp a, sz an, sz h) {
  r[h] = 0;
  if (an <= h) { an_copy(r, a, an);  an_zero(r + an, h - an);  return; }
  if (an_sub(r, a, h, a + h, an - h)) r[h] = an_add_1(r, r, h, 1);
}

void an_mul_wrap_c(lp r, sz m, clp a, sz an, clp b, sz bn) {
  lp t;
  sz tn = an + bn, i, h = m / 2;
  limb c;
  TMP_DECL;
  TMP_MARK;
  if (!(m & 1) && m >= WRAP_HALF_MIN && tn > m) {
    int sq = a == b && an == bn;
    lp af, bf, x1, x2;
    t = TMP_LIMBS(2 * h);  af = TMP_LIMBS(h + 1);
    bf = sq ? af : TMP_LIMBS(h + 1);
    x1 = TMP_LIMBS(h);  x2 = TMP_LIMBS(h + 1);
    fold_m(af, a, an, h);
    if (!sq) fold_m(bf, b, bn, h);
    an_mul_wrap_c(x1, h, af, h, bf, h);
    fold_p(af, a, an, h);
    if (!sq) fold_p(bf, b, bn, h);
    an_zero(x2, h + 1);
    if (af[h] | bf[h]) {
      clp v = af[h] ? bf : af;
      x2[0] = 1;
      if (!(af[h] & bf[h])) {
        if (an_zero_p(v, h)) x2[0] = 0;
        else { x2[h] = 1;  an_sub_n(x2, x2, v, h + 1); }
      }
    } else if (h < FERMAT_MIN || !an_mul_fermat(x2, h, af, bf)) {
      if (sq) an_sqr(t, af, h);  else an_mul_n(t, af, bf, h);
      if (an_sub_n(x2, t, t + h, h)) x2[h] = an_add_1(x2, x2, h, 1);
    }
    an_add_1(t, x2, h, x2[h]);
    if (an_sub_n(t, x1, t, h)) an_sub_1(t, t, h, 1);
    for (i = 0; i < h && t[i] == LMAX; i++) ;
    if (i == h) an_zero(t, h);
    c = t[0] & 1;
    an_rshift(t, t, h, 1);
    t[h - 1] |= c << (LB - 1);
    an_copy(r, t, h);  an_copy(r + h, t, h);
    an_add(r, r, m, x2, h + 1);
    TMP_FREE;
    return;
  }
  t = TMP_LIMBS(tn);
  if (an >= bn) an_mul(t, a, an, b, bn);
  else an_mul(t, b, bn, a, an);
  if (tn <= m) { an_copy(r, t, tn);  an_zero(r + tn, m - tn); }
  else {
    c = an_add(r, t, m, t + m, tn - m);
    while (c) c = an_add_1(r, r, m, c);
    for (i = 0; i < m && r[i] == LMAX; i++) ;
    if (i == m) an_zero(r, m);
  }
  TMP_FREE;
}

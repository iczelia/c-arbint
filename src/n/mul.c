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
  if (an > bn + bn / 2) { mul_chunks(r, a, an, b, bn, bn);  return; }
  toom2(r, a, an, b, bn, 0);
}

static void sqr_rec(lp r, clp a, sz n) {
  if (n < an_k.sqr2) { an_k.sqr_bc(r, a, n);  return; }
  toom2(r, a, n, a, n, 1);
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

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

static void mul_rec(lp r, clp a, sz an, clp b, sz bn) {
  an_k.mul_bc(r, a, an, b, bn);
}

static void sqr_rec(lp r, clp a, sz n) {
  an_k.sqr_bc(r, a, n);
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

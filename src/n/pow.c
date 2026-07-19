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
#include "sys/cpu.h"

void an_copy_c(lp r, clp a, sz n) { memmove(r, a, n * sizeof (limb)); }

int an_cmp_c(clp a, clp b, sz n) { return an_cmp_s(a, b, n); }

void an_logic_c(lp r, clp a, clp b, sz n, int op) {
  sz i;
  switch (op) {
  case AN_AND: Fi(n, r[i] = a[i] & b[i]);  break;
  case AN_IOR: Fi(n, r[i] = a[i] | b[i]);  break;
  case AN_XOR: Fi(n, r[i] = a[i] ^ b[i]);  break;
  case AN_ANDN: Fi(n, r[i] = a[i] & ~b[i]);  break;
  case AN_IORN: Fi(n, r[i] = a[i] | ~b[i]);  break;
  default: Fi(n, r[i] = ~a[i]);  break;
  }
}

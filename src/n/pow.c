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

void an_redc_c(lp r, lp t, clp m, sz n, limb minv) {
  sz j;
  limb cy;
  Fj(n,
    limb q = t[j] * minv;
    t[j] = an_addmul_1(t + j, m, n, q));
  cy = an_add_n(r, t + n, t, n);
  if (cy || an_cmp(r, m, n) >= 0) an_sub_n(r, r, m, n);
}

void an_redcl_c(lp r, lp t, clp m, sz n, limb minv) {
  sz j;
  Fj(n,
    limb q = t[j] * minv;
    t[j] = an_addmul_1(t + j, m, n, q));
  if (an_add_n(r, t + n, t, n)) an_sub_n(r, r, m, n);
}

#if LB == 64
#define POPC_BYTES(x) do { \
  x -= (x >> 1) & UINT64_C(0x5555555555555555); \
  x = (x & UINT64_C(0x3333333333333333)) + \
      ((x >> 2) & UINT64_C(0x3333333333333333)); \
  x = (x + (x >> 4)) & UINT64_C(0x0F0F0F0F0F0F0F0F); } while (0)
#define POPC_FOLD(s) \
  ((sz) (((((s) & UINT64_C(0x00FF00FF00FF00FF)) + \
           (((s) >> 8) & UINT64_C(0x00FF00FF00FF00FF))) * \
          UINT64_C(0x0001000100010001)) >> 48))
#define POPC_RUN(expr) do { \
  sz c = 0, i, j; \
  for (i = 0; i < n; i = j) { \
    limb s = 0; \
    for (j = i; j < n && j < i + 31; j++) { \
      limb x = (expr);  POPC_BYTES(x);  s += x; \
    } \
    c += POPC_FOLD(s); \
  } \
  return c; } while (0)
sz an_popcount_c(clp a, sz n) { POPC_RUN(a[j]); }
sz an_hamdist_c(clp a, clp b, sz n) { POPC_RUN(a[j] ^ b[j]); }
#undef POPC_RUN
#undef POPC_FOLD
#undef POPC_BYTES
#else
sz an_popcount_c(clp a, sz n) {
  sz c = 0, i;
  Fi(n, c += (sz) arb_popc(a[i]));
  return c;
}

sz an_hamdist_c(clp a, clp b, sz n) {
  sz c = 0, i;
  Fi(n, c += (sz) arb_popc(a[i] ^ b[i]));
  return c;
}
#endif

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

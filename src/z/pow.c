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

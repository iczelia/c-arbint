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

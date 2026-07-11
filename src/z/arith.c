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

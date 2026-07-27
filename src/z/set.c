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
#include <math.h>

void az_set(az_ptr r, az_srcptr a) {
  sz n;
  if (r == a) return;
  n = ZN(a);
  z_copy(z_room(r, n), a->d, n);
  r->n = a->n;
}

void az_set_u64(az_ptr r, u64 v) {
#if LB == 64
  if (!v) { r->n = 0;  return; }
  z_room(r, 1)[0] = v;
  r->n = 1;
#else
  limb t[2];
  sz n = z_u64(t, v);
  an_copy(z_room(r, 2), t, n);
  r->n = (ptrdiff_t) n;
#endif
}

void az_set_i64(az_ptr r, i64 v) {
  u64 m = v < 0 ? -(u64) v : (u64) v;
  az_set_u64(r, m);
  if (v < 0) r->n = -r->n;
}

void az_set_d(az_ptr r, double v) {
#if LB == 64
  u64 u, m;
  int e;
  sz n, w, i;
  unsigned s;
  lp rp;
  memcpy(&u, &v, 8);
  e = (int) (u >> 52 & 0x7ff);
  if (e == 0x7ff) arb_fatal("az_set_d: not finite");
  if (e < 1023) { r->n = 0;  return; }
  m = (u & ((UINT64_C(1) << 52) - 1)) | UINT64_C(1) << 52;
  e -= 1075;
  if (e <= 0) { z_room(r, 1)[0] = m >> -e;  n = 1; }
  else {
    w = e / LB;  s = (unsigned) (e % LB);
    n = w + 1 + (s > 11);
    rp = z_room(r, n);
    Fi(w, rp[i] = 0);
    rp[w] = m << s;
    if (s > 11) rp[w + 1] = m >> (LB - s);
  }
  r->n = u >> 63 ? -(ptrdiff_t) n : (ptrdiff_t) n;
#else
  int e, neg = v < 0;
  double m;
  if (v != v || v == HUGE_VAL || v == -HUGE_VAL)
    arb_fatal("az_set_d: not finite");
  if (neg) v = -v;
  if (v < 1) { r->n = 0;  return; }
  m = frexp(v, &e);
  { u64 bits = (u64) ldexp(m, 53);
    if (e >= 53) {
      az_set_u64(r, bits);
      az_mul_2exp(r, r, (u64) (e - 53));
    } else az_set_u64(r, bits >> (53 - e));
  }
  if (neg) r->n = -r->n;
#endif
}

void az_init_set(az_ptr r, az_srcptr a) { az_init(r);  az_set(r, a); }
void az_init_set_u64(az_ptr r, u64 v) { az_init(r);  az_set_u64(r, v); }
void az_init_set_i64(az_ptr r, i64 v) { az_init(r);  az_set_i64(r, v); }

void az_set_limbs(az_ptr r, const az_limb * p, size_t n, int neg) {
  z_setmag(r, p, (sz) n, neg);
}

u64 (az_get_u64)(az_srcptr a) {
  u64 v = z_low64(a->d, ZN(a));
  return ZNEG(a) ? -v : v;
}

i64 (az_get_i64)(az_srcptr a) { return (i64) az_get_u64(a); }

int (az_fits_u64)(az_srcptr a) {
  return a->n >= 0 && (sz) a->n <= 64 / LB;
}

int (az_fits_i64)(az_srcptr a) {
  sz n = ZN(a);
  u64 v;
  if (n > 64 / LB) return 0;
  v = z_low64(a->d, n);
  return ZNEG(a) ? v <= (u64) 1 << 63 : v < (u64) 1 << 63;
}

static INLINE int cmp_top(clp a, clp b, sz n) {
  if (!n) return 0;
  n--;
  if (a[n] != b[n]) return a[n] > b[n] ? 1 : -1;
  return an_cmp(a, b, n);
}

int az_cmp(az_srcptr a, az_srcptr b) {
  if (a->n != b->n) return a->n > b->n ? 1 : -1;
  if (a->n < 0) { az_srcptr t = a;  a = b;  b = t; }
  return cmp_top(a->d, b->d, ZN(a));
}

int az_cmpabs(az_srcptr a, az_srcptr b) {
  ptrdiff_t x = a->n, y = b->n, mx = -(ptrdiff_t) (x < 0),
            my = -(ptrdiff_t) (y < 0);
  sz an = (sz) ((x ^ mx) - mx), bn = (sz) ((y ^ my) - my);
  if (an != bn) return an < bn ? -1 : 1;
  return cmp_top(a->d, b->d, an);
}

int az_cmpabs_u64(az_srcptr a, u64 b) {
  limb t[2];
  sz bn = z_u64(t, b);
  return an_cmp2(a->d, ZN(a), t, bn);
}

int (az_cmp_u64)(az_srcptr a, u64 b) {
  if (a->n < 0) return -1;
  return az_cmpabs_u64(a, b);
}

int az_cmp_i64(az_srcptr a, i64 b) {
  if (b >= 0) return az_cmp_u64(a, (u64) b);
  if (a->n >= 0) return 1;
  return -az_cmpabs_u64(a, -(u64) b);
}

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

static u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }

void az_rand_init(az_rand_t * g, u64 seed) {
  int i;
  for (i = 0; i < 4; i++) {
    u64 z = (seed += UINT64_C(0x9E3779B97F4A7C15));
    z = (z ^ (z >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
    z = (z ^ (z >> 27)) * UINT64_C(0x94D049BB133111EB);
    g->s[i] = z ^ (z >> 31);
  }
}

u64 az_rand_u64(az_rand_t * g) {
  u64 * s = g->s, r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
  s[2] ^= s[0];  s[3] ^= s[1];  s[1] ^= s[2];  s[0] ^= s[3];
  s[2] ^= t;  s[3] = rotl(s[3], 45);
  return r;
}

void az_urandomb(az_ptr r, az_rand_t * g, size_t bits) {
  sz n = (sz) ((bits + LB - 1) / LB), i;
  lp p = z_room(r, n);
#if LB == 64
  Fi(n, p[i] = az_rand_u64(g));
#else
  Fi(n, p[i] = (limb) (az_rand_u64(g) >> 32));
#endif
  if (bits % LB) p[n - 1] &= ((limb) 1 << (bits % LB)) - 1;
  z_fix(r, n, 0);
}

void az_urandomm(az_ptr r, az_rand_t * g, az_srcptr n) {
  size_t bits = az_nbits(n);
  az_t t;
  if (n->n <= 0) arb_fatal("az_urandomm: bound not positive");
  az_init(t);
  do az_urandomb(t, g, bits); while (az_cmpabs(t, n) >= 0);
  az_swap(r, t);
  az_clear(t);
}

void az_rrandomb(az_ptr r, az_rand_t * g, size_t bits) {
  sz n = (sz) ((bits + LB - 1) / LB);
  size_t pos = bits;
  int one = 1;
  lp p;
  if (!bits) { r->n = 0;  return; }
  p = z_room(r, n);
  an_zero(p, n);
  while (pos) {
    size_t len = (size_t) (az_rand_u64(g) % (bits < 64 ? bits : 64)) + 1, k;
    if (len > pos) len = pos;
    if (one) for (k = pos - len; k < pos; k++) p[k / LB] |= (limb)
      1 << (k % LB);
    pos -= len;
    one ^= 1;
  }
  z_fix(r, n, 0);
}

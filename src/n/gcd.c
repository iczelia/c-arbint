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

limb an_gcd_11(limb u, limb v) {
#if ARB_X64 && ARB_GNU
  limb t, d;
  __asm__(
    "mov %[u], %[d]\n\t"
    "sub %[v], %[d]\n\t"
    "jz 2f\n"
    "1:\n\t"
    "tzcnt %[d], %%rcx\n\t"
    "mov %[v], %[t]\n\t"
    "sub %[u], %[t]\n\t"
    "cmovc %[d], %[t]\n\t"
    "cmovc %[v], %[u]\n\t"
    "shr %%cl, %[t]\n\t"
    "mov %[t], %[v]\n\t"
    "mov %[u], %[d]\n\t"
    "sub %[v], %[d]\n\t"
    "jnz 1b\n"
    "2:\n"
    : [u] "+r" (u), [v] "+r" (v), [t] "=&r" (t), [d] "=&r" (d)
    :
    : "rcx", "cc");
  return u;
#else
  for (;;) {
    limb d = u - v, m = -(limb) (u < v);
    if (!d) return u;
    v = (v & ~m) | (u & m);
    u = ((d ^ m) - m) >> arb_ctz(d);
  }
#endif
}

void an_gcd_22(lp g, limb u1, limb u0, limb v1, limb v0) {
  limb t0, t1;
#if ARB_X64 && ARB_GNU
  limb s0, s1;
  for (;;) {
    __asm__(
      "1:\n\t"
      "mov %[v0], %[t0]\n\t"
      "sub %[u0], %[t0]\n\t"
      "jz 3f\n\t"
      "mov %[v1], %[t1]\n\t"
      "sbb %[u1], %[t1]\n\t"
      "tzcnt %[t0], %%rcx\n\t"
      "mov %[u0], %[s0]\n\t"
      "mov %[u1], %[s1]\n\t"
      "sub %[v0], %[u0]\n\t"
      "sbb %[v1], %[u1]\n\t"
      "cmovc %[t0], %[u0]\n\t"
      "cmovc %[t1], %[u1]\n\t"
      "cmovc %[s0], %[v0]\n\t"
      "cmovc %[s1], %[v1]\n\t"
      "shrd %%cl, %[u1], %[u0]\n\t"
      "shr %%cl, %[u1]\n\t"
      "mov %[v1], %[t1]\n\t"
      "or %[u1], %[t1]\n\t"
      "jnz 1b\n"
      "3:\n"
      : [u0] "+r" (u0), [u1] "+r" (u1), [v0] "+r" (v0), [v1] "+r" (v1),
        [t0] "=&r" (t0), [t1] "=&r" (t1), [s0] "=&r" (s0), [s1] "=&r" (s1)
      :
      : "rcx", "cc");
    if (!(u1 | v1)) break;
    if (u1 == v1) { g[0] = u0;  g[1] = u1;  return; }
    if (u1 < v1) { t1 = v1 - u1;  v1 = u1;  v0 = u0; } else t1 = u1 - v1;
    u0 = t1 >> arb_ctz(t1);  u1 = 0;
  }
#else
  while (u1 | v1) {
    int c;
    if (u1 == v1 && u0 == v0) { g[0] = u0;  g[1] = u1;  return; }
    if (u1 < v1 || (u1 == v1 && u0 < v0)) {
      SWAP(limb, u1, v1);  SWAP(limb, u0, v0);
    }
    SUB2(t1, t0, u1, u0, v1, v0);
    c = t0 ? arb_ctz(t0) : LB + arb_ctz(t1);
    if (c >= LB) { u0 = t1 >> (c - LB);  u1 = 0; }
    else { u0 = (t0 >> c) | (c ? t1 << (LB - c) : 0);  u1 = t1 >> c; }
  }
#endif
  g[0] = an_gcd_11(u0, v0);  g[1] = 0;
}

limb an_gcd_1(clp a, sz n, limb b) {
  int tb = arb_ctz(b), s;
  limb r;
  n = an_norm(a, n);
  if (!n) return b;
  s = a[0] ? MIN(arb_ctz(a[0]), tb) : tb;
  b >>= tb;
  r = (n > 1 || a[0] >= b) ? an_mod_1(a, n, b) : a[0];
  if (!r) return b << s;
  r >>= arb_ctz(r);
  return an_gcd_11(r, b) << s;
}

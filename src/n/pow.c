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

void an_powm_odd_c(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn) {
  limb minv = -arb_binv(m[0]);
  u64 ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]);
  int w = an_win_bits(ebits), i;
  sz tsz = (sz) 1 << (w - 1);
  lp tab, t, x, q, num;
  TMP_DECL;
  TMP_MARK;
#define REDC(r, t) an_redcl(r, t, m, mn, minv)
  tab = TMP_LIMBS(tsz * mn);
  t = TMP_LIMBS(2 * mn);
  x = TMP_LIMBS(mn);
  num = TMP_LIMBS(bn + mn);
  q = TMP_LIMBS(bn + 1);
  an_zero(num, mn);
  an_copy(num + mn, b, bn);
  an_tdiv_qr(q, tab, num, bn + mn, m, mn);
  if (tsz > 1) {
    an_sqr(t, tab, mn);
    REDC(x, t);
    for (i = 1; i < (int) tsz; i++) {
      an_mul_n(t, tab + (i - 1) * mn, x, mn);
      REDC(tab + i * mn, t);
    }
  }
  { u64 pos = ebits;
    int first = 1;
    while (pos > 0) {
      limb bit = an_ebits(e, en, pos - 1, 1);
      if (!bit) {
        an_sqr(t, x, mn);
        REDC(x, t);
        pos--;
        continue;
      }
      { int k = (int) MIN((u64) w, pos), z;
        limb v = an_ebits(e, en, pos - (u64) k, k);
        z = arb_ctz(v);
        v >>= z;  k -= z;
        if (first) { an_copy(x, tab + (v >> 1) * mn, mn);  first = 0; }
        else {
          Fi(k, an_sqr(t, x, mn);  REDC(x, t));
          an_mul_n(t, x, tab + (v >> 1) * mn, mn);
          REDC(x, t);
        }
        pos -= (u64) k;
      }
    }
  }
  an_copy(t, x, mn);
  an_zero(t + mn, mn);
  an_redc(r, t, m, mn, minv);
#undef REDC
  TMP_FREE;
}

static INLINE limb mulb_mod(limb b, limb m) {
#if ARB_X64
  limb q, r;
  __asm__("divq %4" : "=a" (q), "=d" (r) : "a" ((limb) 0), "d" (b), "rm" (m)
          : "cc");
  (void) q;
  return r;
#else
  limb t[2];
  t[0] = 0;  t[1] = b;
  return an_mod_1(t, 2, m);
#endif
}

#define REDC0(r, u1, u0) do { limb q0_ = (u0) * mi, p1_, p0_, u1_ = (u1); \
  UMUL(p1_, p0_, q0_, m);  (void) p0_; \
  (r) = u1_ - p1_ + (u1_ < p1_ ? m : 0); } while (0)

limb an_powm_1(limb b, clp e, sz en, limb m) {
  limb mi = arb_binv(m), x, tab[32], h, l;
  u64 ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]), pos = ebits;
  int w = MIN(an_win_bits(ebits), 6), first = 1;
  sz tsz = (sz) 1 << (w - 1), i;
  if (m == 1) return 0;
  if (b >= m) b %= m;
  if (!b) return 0;
  x = tab[0] = mulb_mod(b, m);
  if (b == 2) {
    for (pos = ebits - 1; pos-- > 0;) {
      UMUL(h, l, x, x);  REDC0(x, h, l);
      if (an_ebits(e, en, pos, 1)) x = x >= m - x ? x - (m - x) : x + x;
    }
    REDC0(x, 0, x);
    return x;
  }
  if (tsz > 1) {
    limb b2;
    UMUL(h, l, x, x);  REDC0(b2, h, l);
    for (i = 1; i < tsz; i++) {
      UMUL(h, l, tab[i - 1], b2);  REDC0(tab[i], h, l);
    }
  }
  while (pos > 0) {
    int k, z;
    limb v;
    if (!an_ebits(e, en, pos - 1, 1)) {
      UMUL(h, l, x, x);  REDC0(x, h, l);  pos--;  continue;
    }
    k = (int) MIN((u64) w, pos);
    v = an_ebits(e, en, pos - (u64) k, k);
    z = arb_ctz(v);
    v >>= z;  k -= z;
    pos -= (u64) k;
    if (first) { x = tab[v >> 1];  first = 0; }
    else {
      while (k-- > 0) { UMUL(h, l, x, x);  REDC0(x, h, l); }
      UMUL(h, l, x, tab[v >> 1]);  REDC0(x, h, l);
    }
  }
  REDC0(x, 0, x);
  return x;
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

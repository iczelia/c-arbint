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

void an_mmul_c(lp r, clp a, clp b, clp m, sz n, limb minv, lp t) {
  if (a == b) an_sqr(t, a, n);  else an_mul_n(t, a, b, n);
  an_redc(r, t, m, n, minv);
}

void an_binv(lp inv, clp a, sz n) {
  lp t, u;
  sz k = 1;
  TMP_DECL;
  TMP_MARK;
  t = TMP_LIMBS(2 * n);  u = TMP_LIMBS(2 * n);
  an_zero(inv, n);
  inv[0] = arb_binv(a[0]);
  while (k < n) {
    sz k2 = MIN(2 * k, n), i;
    an_zero(u, k2);
    an_copy(u, a, MIN(k2, n));
    an_mullo(t, u, inv, k2);
    Fi(k2, t[i] = ~t[i]);
    an_add_1(t, t, k2, 3);
    an_mullo(u, inv, t, k2);
    an_copy(inv, u, k2);
    k = k2;
  }
  TMP_FREE;
}

void an_redc_n(lp r, clp t, clp m, sz n, clp mi) {
  sz rn = n >= an_k.redc_wrap ? an_wrap_size(n) : 0;
  lp q, p;
  TMP_DECL;
  TMP_MARK;
  q = TMP_LIMBS(n);
  p = TMP_LIMBS(2 * n);
  an_mullo(q, t, mi, n);
  if (rn && rn < 2 * n) {
    an_mul_wrap(p, rn, q, n, m, n);
    an_sub_1(p + 2 * n - rn, p + 2 * n - rn, rn,
             an_sub_n(p + rn, p, t, 2 * n - rn));
  } else an_mul_n(p, q, m, n);
  if (an_sub_n(r, t + n, p + n, n)) an_add_n(r, r, m, n);
  TMP_FREE;
}

#define POWM_PM_MIN 5
#define POWM_PM_IFMA_LO 16
#define POWM_PM_IFMA_HI 32
#define POWM_B2_MIN 5
#define POWM_B2_IFMA_LO 8
#define POWM_B2_IFMA_HI 103

void an_powm_odd_c(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn) {
  limb minv = -arb_binv(m[0]);
  u64 ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]);
  int w = an_win_bits(ebits), i;
  sz tsz = (sz) 1 << (w - 1);
  lp tab, t, x, q, num, mi = NULL;
  TMP_DECL;
  TMP_MARK;
  if (mn >= an_k.redc_n) { mi = TMP_LIMBS(mn);  an_binv(mi, m, mn); }
#define REDC(r, t) \
  do { if (mi) an_redc_n(r, t, m, mn, mi); \
      else an_redcl(r, t, m, mn, minv); } while (0)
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
  if (mi) an_redc_n(r, t, m, mn, mi);
  else an_redc(r, t, m, mn, minv);
#undef REDC
  TMP_FREE;
}

#define SN 2

#if !ARB_DLIMB
static INLINE void mredc_s(lp r, clp a, clp b, clp m, limb minv, sz n) {
  limb t[2 * SN + 1], c, h, l;
  sz i, j;
  Fi(2 * n + 1, t[i] = 0);
  Fi(n,
    c = 0;
    Fj(n,
      UMUL(h, l, a[j], b[i]);  l += c;  h += l < c;
      t[i + j] += l;  h += t[i + j] < l;  c = h);
    t[i + n] = c);
  Fi(n,
    limb q = t[i] * minv;
    c = 0;
    Fj(n,
      UMUL(h, l, q, m[j]);  l += c;  h += l < c;
      t[i + j] += l;  h += t[i + j] < l;  c = h);
    for (j = i + n; c; j++) { t[j] += c;  c = t[j] < c; });
  if (!t[2 * n]) {
    for (i = n; i-- > 0;) if (t[n + i] != m[i]) break;
    if (i != (sz) -1 && t[n + i] < m[i]) { Fi(n, r[i] = t[n + i]);  return; }
  }
  c = 0;
  Fi(n,
    l = t[n + i] - m[i];  h = l > t[n + i];  r[i] = l - c;  c = h | (r[i] > l));
}
#endif

#if ARB_DLIMB && !(ARB_X64 && LB == 64)
static INLINE void man_redc(lp r, clp a, clp b, clp m, limb minv) {
  dlimb p = (dlimb) a[0] * b[0], s;
  limb q = (limb) p * minv;
  s = (dlimb) (limb) (p >> LB) + (limb) (((dlimb) q * m[0]) >> LB) +
      ((limb) p != 0);
  s -= s >= m[0] ? m[0] : 0;
  r[0] = (limb) s;
}

static INLINE void mredc_2(lp r, clp a, clp b, clp m, limb minv) {
  limb a0 = a[0], a1 = a[1], b0 = b[0], b1 = b[1], m0 = m[0], m1 = m[1];
  limb t0, t1, t2, t3, q, s0, s1, br, mask;
  dlimb p;
  p = (dlimb) a0 * b0;  t0 = (limb) p;
  p = (dlimb) a1 * b0 + (limb) (p >> LB);  t1 = (limb) p;
  t2 = (limb) (p >> LB);
  q = t0 * minv;
  p = (dlimb) q * m0 + t0;
  p = (dlimb) q * m1 + t1 + (limb) (p >> LB);  t0 = (limb) p;
  p = (dlimb) t2 + (limb) (p >> LB);  t1 = (limb) p;  t2 = (limb) (p >> LB);
  p = (dlimb) a0 * b1 + t0;  t0 = (limb) p;
  p = (dlimb) a1 * b1 + t1 + (limb) (p >> LB);  t1 = (limb) p;
  p = (dlimb) t2 + (limb) (p >> LB);  t2 = (limb) p;  t3 = (limb) (p >> LB);
  q = t0 * minv;
  p = (dlimb) q * m0 + t0;
  p = (dlimb) q * m1 + t1 + (limb) (p >> LB);  t0 = (limb) p;
  p = (dlimb) t2 + (limb) (p >> LB);  t1 = (limb) p;
  t2 = t3 + (limb) (p >> LB);
  s0 = t0 - m0;  br = t0 < m0;
  s1 = t1 - m1 - br;  br = (t1 < m1) | ((t1 == m1) & br);
  mask = -(limb) (br > t2);
  r[0] = (s0 & ~mask) | (t0 & mask);
  r[1] = (s1 & ~mask) | (t1 & mask);
}
#define MREDC(r, a, b, m, minv, n) \
  ((n) == 1 ? man_redc((r), (a), (b), (m), (minv)) : \
   mredc_2((r), (a), (b), (m), (minv)))
#elif !(ARB_X64 && LB == 64)
#define MREDC mredc_s
#endif

#if ARB_X64 && LB == 64
#define MRED2 \
  "movq %[t0], %%rax\n\t" "mulq %[mi0]\n\t" \
  "movq %[t0], %[h]\n\t" "imulq %[mi1], %[h]\n\t" \
  "movq %[t1], %[q1]\n\t" "imulq %[mi0], %[q1]\n\t" \
  "addq %%rdx, %[q1]\n\t" "addq %[h], %[q1]\n\t" \
  "movq %%rax, %[h]\n\t" "mulq %[m0]\n\t" \
  "movq %%rdx, %[u]\n\t" "movq %[h], %%rax\n\t" "mulq %[m1]\n\t" \
  "negq %[t0]\n\t" "adcq %[u], %[t1]\n\t" "adcq %%rdx, %[t2]\n\t" \
    "adcq %[z], %[t3]\n\t" \
  "setc %b[z]\n\t" "addq %%rax, %[t1]\n\t" "adcq $0, %[t2]\n\t" \
    "adcq $0, %[t3]\n\t" "adcq $0, %[z]\n\t" \
  "movq %[q1], %%rax\n\t" "mulq %[m0]\n\t" \
  "addq %%rax, %[t1]\n\t" "adcq %%rdx, %[t2]\n\t" "adcq $0, %[t3]\n\t" \
    "adcq $0, %[z]\n\t" \
  "movq %[q1], %%rax\n\t" "mulq %[m1]\n\t" \
  "addq %%rax, %[t2]\n\t" "adcq %%rdx, %[t3]\n\t" "adcq $0, %[z]\n\t" \
  "movq %[t2], %[h]\n\t" "movq %[t3], %[u]\n\t" \
  "subq %[m0], %[h]\n\t" "sbbq %[m1], %[u]\n\t" "sbbq $0, %[z]\n\t" \
  "cmovncq %[h], %[t2]\n\t" "cmovncq %[u], %[t3]\n\t"
#define MRED2_OUT \
  [t0] "=&r" (t0), [t1] "=&r" (t1), [t2] "=&r" (t2), [t3] "=&r" (t3), \
  [u] "=&r" (u), [q1] "=&r" (q1), [h] "=&r" (h), [z] "=&r" (z)
#define MRED2_IN \
  [m0] "rm" (m[0]), [m1] "rm" (m[1]), [mi0] "rm" (mi0), [mi1] "rm" (mi1)

static INLINE void msqr_2(lp x, clp m, limb mi0, limb mi1) {
  limb t0, t1, t2, t3, u, q1, h, z;
  __asm__(
    "movq %[a0], %%rax\n\t" "mulq %%rax\n\t" "movq %%rax, %[t0]\n\t"
      "movq %%rdx, %[t1]\n\t"
    "movq %[a1], %%rax\n\t" "mulq %%rax\n\t" "movq %%rax, %[t2]\n\t"
      "movq %%rdx, %[t3]\n\t"
    "movq %[a0], %%rax\n\t" "mulq %[a1]\n\t" "xorl %k[z], %k[z]\n\t"
    "addq %%rax, %%rax\n\t" "adcq %%rdx, %%rdx\n\t" "adcq %[z], %[t3]\n\t"
    "addq %%rax, %[t1]\n\t" "adcq %%rdx, %[t2]\n\t" "adcq %[z], %[t3]\n\t"
    MRED2
    : MRED2_OUT
    : [a0] "rm" (x[0]), [a1] "rm" (x[1]), MRED2_IN
    : "rax", "rdx", "cc");
  x[0] = t2;  x[1] = t3;
}

static INLINE void mmul_2(lp x, clp y, clp m, limb mi0, limb mi1) {
  limb t0, t1, t2, t3, u, q1, h, z;
  __asm__(
    "movq %[a0], %%rax\n\t" "mulq %[b0]\n\t" "movq %%rax, %[t0]\n\t"
      "movq %%rdx, %[t1]\n\t"
    "movq %[a1], %%rax\n\t" "mulq %[b1]\n\t" "movq %%rax, %[t2]\n\t"
      "movq %%rdx, %[t3]\n\t"
    "xorl %k[z], %k[z]\n\t"
    "movq %[a0], %%rax\n\t" "mulq %[b1]\n\t"
    "addq %%rax, %[t1]\n\t" "adcq %%rdx, %[t2]\n\t" "adcq %[z], %[t3]\n\t"
    "movq %[a1], %%rax\n\t" "mulq %[b0]\n\t"
    "addq %%rax, %[t1]\n\t" "adcq %%rdx, %[t2]\n\t" "adcq %[z], %[t3]\n\t"
    MRED2
    : MRED2_OUT
    : [a0] "rm" (x[0]), [a1] "rm" (x[1]), [b0] "rm" (y[0]), [b1] "rm" (y[1]),
    MRED2_IN
    : "rax", "rdx", "cc");
  x[0] = t2;  x[1] = t3;
}
#define MSQR2(x) msqr_2((x), m, minv, mi1)
#define MMUL2(x, y) mmul_2((x), (y), m, minv, mi1)
#else
#define MSQR2(x) MREDC((x), (x), (x), m, minv, 2)
#define MMUL2(x, y) MREDC((x), (x), (y), m, minv, 2)
#endif

static void powm_2(lp r, clp b, sz bn, clp e, sz en, clp m) {
  limb x0 = arb_binv(m[0]), minv = -x0, x[2], tab[128 * 2], one[2], mi1, h, l;
  u64 ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]), pos = ebits;
  int w = an_win_bits(ebits), first = 1;
  sz tsz = (sz) 1 << (w - 1), i;
  UMUL(h, l, m[0], x0);  (void) l;
  mi1 = x0 * (h + m[1] * x0) - 1;
  (void) mi1;
  { lp num, q;
    TMP_DECL;
    TMP_MARK;
    num = TMP_LIMBS(bn + 2);  q = TMP_LIMBS(bn + 1);
    an_zero(num, 2);  an_copy(num + 2, b, bn);
    an_tdiv_qr(q, tab, num, bn + 2, m, 2);
    TMP_FREE;
  }
  x[0] = tab[0];  x[1] = tab[1];
  if (bn == 1 && b[0] == 2) {
    for (pos = ebits - 1; pos-- > 0;) {
      MSQR2(x);
      if (an_ebits(e, en, pos, 1)) {
        limb c = x[1] >> (LB - 1), y0 = x[0] << 1,
     y1 = (x[1] << 1) | (x[0] >> (LB - 1));
        limb s0 = y0 - m[0], br = y0 < m[0], s1 = y1 - m[1] - br, mask;
        br = (y1 < m[1]) | ((y1 == m[1]) & br);
        mask = -(limb) (br > c);
        x[0] = (s0 & ~mask) | (y0 & mask);
        x[1] = (s1 & ~mask) | (y1 & mask);
      }
    }
  } else {
    if (tsz > 1) {
      MSQR2(x);
      for (i = 1; i < tsz; i++) {
        tab[2 * i] = tab[2 * i - 2];  tab[2 * i + 1] = tab[2 * i - 1];
        MMUL2(tab + 2 * i, x);
      }
    }
    while (pos > 0) {
      int k, z;
      limb v;
      if (!an_ebits(e, en, pos - 1, 1)) { MSQR2(x);  pos--;  continue; }
      k = (int) MIN((u64) w, pos);
      v = an_ebits(e, en, pos - (u64) k, k);
      z = arb_ctz(v);
      v >>= z;  k -= z;
      pos -= (u64) k;
      if (first) {
        x[0] = tab[(v >> 1) * 2];  x[1] = tab[(v >> 1) * 2 + 1];  first = 0;
      } else {
        while (k-- > 0) MSQR2(x);
        MMUL2(x, tab + (v >> 1) * 2);
      }
    }
  }
  one[0] = 1;  one[1] = 0;
  MMUL2(x, one);
  r[0] = x[0];  r[1] = x[1];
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

static void powm_pm(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn, limb c) {
  u64 ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]), pos = ebits;
  int w = an_win_bits(ebits), i, first = 1;
  sz tsz = (sz) 1 << (w - 1);
  lp tab, t, h, x;
  TMP_DECL;
  TMP_MARK;
#define PMRED(r) an_pm_fold(r, t, 2 * mn, h, m, mn, c)
  tab = TMP_LIMBS(tsz * mn);
  t = TMP_LIMBS(MAX(2 * mn, bn) + 2);
  h = TMP_LIMBS(2 * mn + 2);
  x = TMP_LIMBS(mn);
  if (bn <= 2 * mn) { an_copy(t, b, bn);  an_pm_fold(tab, t, bn, h, m, mn, c); }
  else { lp q = TMP_LIMBS(bn - mn + 1);  an_tdiv_qr(q, tab, b, bn, m, mn); }
  if (tsz > 1) {
    an_sqr(t, tab, mn);
    PMRED(x);
    for (i = 1; i < (int) tsz; i++) {
      an_mul_n(t, tab + (i - 1) * mn, x, mn);
      PMRED(tab + i * mn);
    }
  }
  while (pos > 0) {
    if (!an_ebits(e, en, pos - 1, 1)) {
      an_sqr(t, x, mn);
      PMRED(x);
      pos--;
      continue;
    }
    { int k = (int) MIN((u64) w, pos), z;
      limb v = an_ebits(e, en, pos - (u64) k, k);
      z = arb_ctz(v);
      v >>= z;  k -= z;
      if (first) { an_copy(x, tab + (v >> 1) * mn, mn);  first = 0; }
      else {
        Fi(k, an_sqr(t, x, mn);  PMRED(x));
        an_mul_n(t, x, tab + (v >> 1) * mn, mn);
        PMRED(x);
      }
      pos -= (u64) k;
    }
  }
#undef PMRED
  an_copy(r, x, mn);
  TMP_FREE;
}

static void powm_b2(lp r, clp e, sz en, clp m, sz mn) {
  limb minv = -arb_binv(m[0]), c;
  u64 ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]), pos;
  int k = (int) MIN(ebits, (u64) arb_ilog2(LB));
  lp x, t, mi = NULL;
  TMP_DECL;
  TMP_MARK;
  if (mn >= an_k.redc_n) { mi = TMP_LIMBS(mn);  an_binv(mi, m, mn); }
  x = TMP_LIMBS(mn);  t = TMP_LIMBS(2 * mn + 2);
  pos = ebits - (u64) k;
  an_zero(t, mn);  t[mn] = (limb) 1 << an_ebits(e, en, pos, k);
  an_tdiv_qr(t + mn + 1, x, t, mn + 1, m, mn);
  while (pos-- > 0) {
    if (mi) { an_sqr(t, x, mn);  an_redc_n(x, t, m, mn, mi); }
    else an_mmul(x, x, x, m, mn, minv, t);
    if (an_ebits(e, en, pos, 1)) {
      c = an_add_n(x, x, x, mn);
      if (c || an_cmp(x, m, mn) >= 0) an_sub_n(x, x, m, mn);
    }
  }
  an_copy(t, x, mn);  an_zero(t + mn, mn);
  an_redc(r, t, m, mn, minv);
  TMP_FREE;
}

static void powm_any(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn) {
  limb c;
  if (mn == 1)
    r[0] = an_powm_1(bn == 1 ? b[0] : an_mod_1(b, bn, m[0]), e, en, m[0]);
  else if (mn == 2) powm_2(r, b, bn, e, en, m);
  else if (mn >= POWM_PM_MIN &&
           !(an_k.tier >= CPU_AVX512 && mn >= POWM_PM_IFMA_LO &&
             mn <= POWM_PM_IFMA_HI)
           && (c = an_pm_c(m, mn))) powm_pm(r, b, bn, e, en, m, mn, c);
  else if (bn == 1 && b[0] == 2 && mn >= POWM_B2_MIN
           && !(an_k.tier >= CPU_AVX512 && mn >= POWM_B2_IFMA_LO &&
                mn <= POWM_B2_IFMA_HI))
    powm_b2(r, e, en, m, mn);
  else an_k.powm_odd(r, b, bn, e, en, m, mn);
}

static void powm_2exp(lp r, clp b, sz bn, clp e, sz en, u64 k) {
  sz rn = (sz) ((k + LB - 1) / LB);
  u64 ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]), pos;
  lp x, t, bb;
  TMP_DECL;
  if (rn == 1) {
    limb y = b[0], z = y;
    for (pos = ebits - 1; pos-- > 0 && z;) {
      z *= z;  if (an_ebits(e, en, pos, 1)) z *= y;
    }
    if (k % LB) z &= ((limb) 1 << (k % LB)) - 1;
    r[0] = z;
    return;
  }
  TMP_MARK;
  x = TMP_LIMBS(rn);  t = TMP_LIMBS(2 * rn);  bb = TMP_LIMBS(rn);
  an_zero(bb, rn);
  an_copy(bb, b, MIN(bn, rn));
  an_copy(x, bb, rn);
  for (pos = ebits - 1; pos-- > 0;) {
    an_sqr(t, x, rn);
    an_copy(x, t, rn);
    if (an_ebits(e, en, pos, 1)) { an_mul_n(t, x, bb, rn);  an_copy(x, t, rn); }
  }
  if (k % LB) x[rn - 1] &= ((limb) 1 << (k % LB)) - 1;
  an_copy(r, x, rn);
  TMP_FREE;
}

void an_powm(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn) {
  u64 tz = 0;
  sz zl, on, kn;
  lp mo, r1, r2, mi, t, u;
  TMP_DECL;
  en = an_norm(e, en);
  bn = an_norm(b, bn);
  if (mn == 1 && m[0] == 1) { r[0] = 0;  return; }
  if (!en) { an_zero(r, mn);  r[0] = 1;  return; }
  if (!bn) { an_zero(r, mn);  return; }
  if (m[0] & 1) { powm_any(r, b, bn, e, en, m, mn);  return; }
  zl = 0;
  while (!m[zl]) zl++;
  tz = (u64) zl * LB + (u64) arb_ctz(m[zl]);
  TMP_MARK;
  mo = TMP_LIMBS(mn);
  if (tz % LB) an_rshift(mo, m + zl, mn - zl, (unsigned) (tz % LB));
  else an_copy(mo, m + zl, mn - zl);
  on = an_norm(mo, mn - zl);
  kn = (sz) ((tz + LB - 1) / LB);
  r2 = TMP_LIMBS(kn);
  powm_2exp(r2, b, bn, e, en, tz);
  if (on == 1 && mo[0] == 1) {
    an_zero(r, mn);
    an_copy(r, r2, kn);
    TMP_FREE;
    return;
  }
  r1 = TMP_LIMBS(on);
  powm_any(r1, b, bn, e, en, mo, on);
  mi = TMP_LIMBS(kn);
  t = TMP_LIMBS(kn + on + 1);
  u = TMP_LIMBS(2 * kn);
  { lp mk = TMP_LIMBS(kn), dk = TMP_LIMBS(kn);
    an_zero(mk, kn);  an_copy(mk, mo, MIN(on, kn));
    an_binv(mi, mk, kn);
    an_zero(dk, kn);  an_copy(dk, r1, MIN(on, kn));
    an_sub_n(dk, r2, dk, kn);
    an_mullo(u, dk, mi, kn);
    if (tz % LB) u[kn - 1] &= ((limb) 1 << (tz % LB)) - 1;
    { sz un = an_norm(u, kn);
      an_zero(r, mn);
      if (un) {
        if (on >= un) an_mul(t, mo, on, u, un);
        else an_mul(t, u, un, mo, on);
        an_copy(r, t, MIN(mn, on + un));
      }
      an_add(r, r, mn, r1, on);
    }
  }
  TMP_FREE;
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

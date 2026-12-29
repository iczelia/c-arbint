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

#ifndef ARB_N_H
#define ARB_N_H

#include "sys/common.h"
#include "sys/mem.h"

typedef limb (* an_aors_fn)(lp r, clp a, clp b, sz n);
typedef limb (* an_mul1_fn)(lp r, clp a, sz n, limb b);
typedef limb (* an_shift_fn)(lp r, clp a, sz n, unsigned s);
typedef void (* an_mulbc_fn)(lp r, clp a, sz an, clp b, sz bn);
typedef void (* an_sqrbc_fn)(lp r, clp a, sz n);
typedef limb (* an_div1_fn)(lp q, clp a, sz n, limb d);
typedef limb (* an_mod1_fn)(clp a, sz n, limb d);

#define AN_MUL_TAB 16
#define AN_SQR_TAB 30
#define AN_MSUM 16
#define AN_SPAN ((sz) 1 << 31)
#define AN_RD(p) (*(const limb (*)[AN_SPAN]) (p))
#define AN_WR(p) (*(limb (*)[AN_SPAN]) (p))

/*  add_n, sub_n: r may be a or b.  mul_1: r may be a.
    lshift: r >= a.  rshift: r <= a.  addmul_1, submul_1: r apart from a.  */
typedef struct {
  an_aors_fn add_n, sub_n;
  an_mul1_fn mul_1, addmul_1, submul_1;
  an_shift_fn lshift, rshift;
  an_mulbc_fn mul_bc;
  an_sqrbc_fn sqr_bc;
  an_div1_fn divrem_1;
  an_mod1_fn mod_1;
  void (* mul_big)(lp r, clp a, sz an, clp b, sz bn);
  void (* sqr_big)(lp r, clp a, sz n);
  /*  r = a b mod B^m - 1, m from wrap_size, an, bn <= m, r apart from both.  */
  void (* mul_wrap)(lp r, sz m, clp a, sz an, clp b, sz bn);
  /*  0 if a full product is as fast.  */
  sz (* wrap_size)(sz n);
  /*  q = t / d mod B^qn, dm = -1 / d mod B.  Destroys t.  */
  void (* bdiv_rows)(lp q, lp t, sz qn, clp d, sz dn, limb dm);
  void (* redc)(lp r, lp t, clp m, sz n, limb minv);
  void (* redcl)(lp r, lp t, clp m, sz n, limb minv);
  /*  m odd, mn >= 3, r apart from all.  */
  void (* powm_odd)(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn);
  void (* mmul)(lp r, clp a, clp b, clp m, sz n, limb minv, lp t);
  /*  r = u11 a - u01 b, b = u00 b - u10 a.  r may be a.  */
  void (* mat22)(lp r, clp a, lp b, sz n, const limb * u);
  /*  r = u11 a + u01 b, b = u10 a + u00 b, n + 1 limbs each.  r may be a.  */
  void (* mat22a)(lp r, clp a, lp b, sz n, const limb * u);
  sz (* popcount)(clp a, sz n);
  sz (* hamdist)(clp a, clp b, sz n);
  /*  r may be a or b.  AN_COM does not read b.  */
  void (* logic)(lp r, clp a, clp b, sz n, int op);
  /*  n >= 1.  May overlap.  */
  void (* copy)(lp r, clp a, sz n);
  int (* cmp)(clp a, clp b, sz n);
  /*  s = a + b, d = a - b.  Returns 2 carry + borrow.
      s or d may be a, not b.  */
  limb (* sumdiff_n)(lp s, lp d, clp a, clp b, sz n);
  /*  For np <= AN_MSUM primes p in (2^49, 2^50), each above m >= 1:
      r = c^-1 sum over j <= m of j^e w_j mod p, e >= 1, c = 1 when c is
      NULL, w_j = (-1)^(m-j) / j! (m-j)!, or with bell w_j = the sum of
      (-1)^i / j! i! over i <= m - j.  fa[2 j], fa[2 j + 1]: factors of
      j > 1, 0 when j is prime.  t has room for 2 AN_MSUM (m + 1) words,
      aligned to 32 bytes.  */
  void (* msum)(u64 * r, const u64 * p, const u64 * c, sz np, u64 e, sz m,
                int bell, const u32 * fa, u64 * t);
  sz mul2, mul3, mul4, mulfft;
  sz sqr2, sqr3, sqr4, sqrfft;
  sz div_dc, div_mu, div_muh, divq_sb, inv_newton;
  sz gcd_dc, gcdext_dc, sqrt_dc, sqrt_root, sqrt_appr, divq_appr, str_dc;
  sz redc_n, redc_wrap;
  sz aors_mid;
  sz bdiv_dc;
  sz sb_comp;
  sz mul8, sqr8;
  int tier;
  an_mulbc_fn mul_tab[AN_MUL_TAB + 1];
  an_sqrbc_fn sqr_tab[AN_SQR_TAB + 1];
} an_kern;

extern an_kern an_k;
void an_init(void);
void an_kern_generic(an_kern * k);
void an_kern_x64(an_kern * k);
void an_kern_avx2(an_kern * k);
void an_kern_fft256(an_kern * k);
void an_kern_avx512(an_kern * k);
const char * an_kern_name(void);

#define an_add_n(r, a, b, n) an_k.add_n((r), (a), (b), (n))
#define an_sub_n(r, a, b, n) an_k.sub_n((r), (a), (b), (n))
#define an_mul_1(r, a, n, b) an_k.mul_1((r), (a), (n), (b))
#define an_addmul_1(r, a, n, b) an_k.addmul_1((r), (a), (n), (b))
#define an_submul_1(r, a, n, b) an_k.submul_1((r), (a), (n), (b))
#define an_lshift(r, a, n, s) an_k.lshift((r), (a), (n), (s))
#define an_rshift(r, a, n, s) an_k.rshift((r), (a), (n), (s))
#define an_divrem_1(q, a, n, d) an_k.divrem_1((q), (a), (n), (d))
#define an_mod_1(a, n, d) an_k.mod_1((a), (n), (d))
#define an_popcount(a, n) an_k.popcount((a), (n))
#define an_hamdist(a, b, n) an_k.hamdist((a), (b), (n))
#define an_logic(r, a, b, n, op) an_k.logic((r), (a), (b), (n), (op))

enum { AN_AND, AN_IOR, AN_XOR, AN_ANDN, AN_IORN, AN_COM };

limb an_add_n_c(lp r, clp a, clp b, sz n);
limb an_sub_n_c(lp r, clp a, clp b, sz n);
limb an_mul_1_c(lp r, clp a, sz n, limb b);
limb an_addmul_1_c(lp r, clp a, sz n, limb b);
limb an_submul_1_c(lp r, clp a, sz n, limb b);
limb an_lshift_c(lp r, clp a, sz n, unsigned s);
limb an_rshift_c(lp r, clp a, sz n, unsigned s);
void an_mul_bc_c(lp r, clp a, sz an, clp b, sz bn);
void an_sqr_bc_c(lp r, clp a, sz n);
void an_msum_c(u64 * r, const u64 * p, const u64 * c, sz np, u64 e, sz m,
               int bell, const u32 * fa, u64 * t);
void an_msum_fma(u64 * r, const u64 * p, const u64 * c, sz np, u64 e, sz m,
                 int bell, const u32 * fa, u64 * t);
limb an_divrem_1_c(lp q, clp a, sz n, limb d);
limb an_mod_1_c(clp a, sz n, limb d);
void an_bdiv_rows_c(lp q, lp t, sz qn, clp d, sz dn, limb dm);
void an_mat22_c(lp r, clp a, lp b, sz n, const limb * u);
void an_mat22a_c(lp r, clp a, lp b, sz n, const limb * u);
sz an_popcount_c(clp a, sz n);
sz an_hamdist_c(clp a, clp b, sz n);
#define AN_POPC_VMIN 40
sz an_popcount_x64(clp a, sz n);
void an_logic_c(lp r, clp a, clp b, sz n, int op);
void an_copy_c(lp r, clp a, sz n);
#define AN_PAGES(r, n) \
  (((uintptr_t) (r) ^ ((uintptr_t) ((r) + (n)) - 1)) >> 12)
#define AN_PAGESX(r, n) \
  (AN_PAGES(r, n) && (((uintptr_t) (r) | (uintptr_t) (n) << 3) & 31))
int an_cmp_c(clp a, clp b, sz n);
limb an_sumdiff_n_c(lp s, lp d, clp a, clp b, sz n);

typedef struct { limb d, dn, di, b[10];  int s, k; } an_mod1;
void an_mod1_init(an_mod1 * m, limb d, int k);
const an_mod1 * an_mod1_get(limb d, int k);
const an_mod1 * an_mod1_seen(limb d);
extern ARB_TLS an_mod1 an_mod1_last;
static INLINE const an_mod1 * an_mod1_peek(limb d) {
  return LIKELY(an_mod1_last.d == d) ? &an_mod1_last : an_mod1_seen(d);
}

/*  Needs (k + 1) d < B.  */
void an_mod1_fold(const an_mod1 * m, clp a, sz k, limb * rh, limb * rl);
#define AN_MOD1_PAR 64
limb an_mod_1_par(clp a, sz n, const an_mod1 * m);
limb an_mod1_join(const an_mod1 * m, sz len, const limb * r);

static INLINE limb an_mod1_reduce(const an_mod1 * m, limb rh, limb rl) {
  limb h, l, q, r;
  int s = m->s;
  UMUL(h, l, rh, m->b[1]);
  l += rl;  h += l < rl;
  if (s) { h = (h << s) | (l >> (LB - s));  l <<= s; }
  if (h >= m->dn) h -= m->dn;
  DIV21(q, r, h, l, m->dn, m->di);
  (void) q;
  return r >> s;
}

#if ARB_X64
#define AORS_FEW(name, op, opc, fb) \
static INLINE limb name(lp r, clp a, clp b, sz n) { \
  limb t, c; \
  __asm__ volatile( \
    "mov (%[a]), %[t]\n\t" op " (%[b]), %[t]\n\t" "mov %[t], (%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 8(%[a]), %[t]\n\t" opc " 8(%[b]), %[t]\n\t" "mov %[t], 8(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 16(%[a]), %[t]\n\t" opc " 16(%[b]), %[t]\n\t" \
      "mov %[t], 16(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 24(%[a]), %[t]\n\t" opc " 24(%[b]), %[t]\n\t" \
      "mov %[t], 24(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 32(%[a]), %[t]\n\t" opc " 32(%[b]), %[t]\n\t" \
      "mov %[t], 32(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 40(%[a]), %[t]\n\t" opc " 40(%[b]), %[t]\n\t" \
      "mov %[t], 40(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 48(%[a]), %[t]\n\t" opc " 48(%[b]), %[t]\n\t" \
      "mov %[t], 48(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 56(%[a]), %[t]\n\t" opc " 56(%[b]), %[t]\n\t" "mov %[t], 56(%[r])\n" \
    "1:\n\t" "sbb %[c], %[c]" \
    : [t] "=&r" (t), [c] "=r" (c), [n] "+r" (n) \
    : [r] "r" (r), [a] "r" (a), [b] "r" (b) \
    : "cc", "memory"); \
  return c & 1; \
}
#define AORS_FEWC(name, opc) \
static INLINE limb name(lp r, clp a, clp b, sz n, limb c) { \
  limb t; \
  __asm__ volatile( \
    "bt $0, %[c]\n\t" "mov (%[a]), %[t]\n\t" opc " (%[b]), %[t]\n\t" \
      "mov %[t], (%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 8(%[a]), %[t]\n\t" opc " 8(%[b]), %[t]\n\t" "mov %[t], 8(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 16(%[a]), %[t]\n\t" opc " 16(%[b]), %[t]\n\t" \
      "mov %[t], 16(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 24(%[a]), %[t]\n\t" opc " 24(%[b]), %[t]\n\t" \
      "mov %[t], 24(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 32(%[a]), %[t]\n\t" opc " 32(%[b]), %[t]\n\t" \
      "mov %[t], 32(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 40(%[a]), %[t]\n\t" opc " 40(%[b]), %[t]\n\t" \
      "mov %[t], 40(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 48(%[a]), %[t]\n\t" opc " 48(%[b]), %[t]\n\t" \
      "mov %[t], 48(%[r])\n\t" \
    "dec %[n]\n\t" "jz 1f\n\t" \
    "mov 56(%[a]), %[t]\n\t" opc " 56(%[b]), %[t]\n\t" "mov %[t], 56(%[r])\n" \
    "1:\n\t" "sbb %[c], %[c]" \
    : [t] "=&r" (t), [c] "+r" (c), [n] "+r" (n) \
    : [r] "r" (r), [a] "r" (a), [b] "r" (b) \
    : "cc", "memory"); \
  return c & 1; \
}
#else
#define AORS_FEW(name, op, opc, fb) \
static INLINE limb name(lp r, clp a, clp b, sz n) { return fb(r, a, b, n); }
#endif
AORS_FEW(an_add_n_few, "add", "adc", an_add_n)
AORS_FEW(an_sub_n_few, "sub", "sbb", an_sub_n)
#if ARB_X64
AORS_FEWC(an_add_nc_few, "adc")
AORS_FEWC(an_sub_nc_few, "sbb")
#define AORS_N_X64_BODY(op) \
  limb t1, t2, t3 = n >> 3; \
  sz k = n & 3, q = n & 4; \
  __asm__ volatile( \
    "bt $0, %[t0]\n\t" \
    "jrcxz 2f\n\t" \
    "mov (%[a]), %[t0]\n\t" \
    "mov 8(%[a]), %[t1]\n\t" \
    op " (%[b]), %[t0]\n\t" \
    op " 8(%[b]), %[t1]\n\t" \
    "mov %[t0], (%[r])\n\t" \
    "mov 16(%[a]), %[t0]\n\t" \
    "mov %[t1], 8(%[r])\n\t" \
    "mov 24(%[a]), %[t1]\n\t" \
    op " 16(%[b]), %[t0]\n\t" \
    op " 24(%[b]), %[t1]\n\t" \
    "mov %[t0], 16(%[r])\n\t" \
    "mov %[t1], 24(%[r])\n\t" \
    "lea 32(%[a]), %[a]\n\t" \
    "lea 32(%[b]), %[b]\n\t" \
    "lea 32(%[r]), %[r]\n" \
    "2:\n\t" \
    "mov %[t3], %[q]\n\t" \
    "jrcxz 4f\n" \
    "1:\n\t" \
    "mov (%[a]), %[t0]\n\t" \
    "mov 8(%[a]), %[t1]\n\t" \
    "mov 16(%[a]), %[t2]\n\t" \
    "mov 24(%[a]), %[t3]\n\t" \
    op " (%[b]), %[t0]\n\t" \
    op " 8(%[b]), %[t1]\n\t" \
    op " 16(%[b]), %[t2]\n\t" \
    op " 24(%[b]), %[t3]\n\t" \
    "mov %[t0], (%[r])\n\t" \
    "mov %[t1], 8(%[r])\n\t" \
    "mov %[t2], 16(%[r])\n\t" \
    "mov %[t3], 24(%[r])\n\t" \
    "mov 32(%[a]), %[t0]\n\t" \
    "mov 40(%[a]), %[t1]\n\t" \
    "mov 48(%[a]), %[t2]\n\t" \
    "mov 56(%[a]), %[t3]\n\t" \
    op " 32(%[b]), %[t0]\n\t" \
    op " 40(%[b]), %[t1]\n\t" \
    op " 48(%[b]), %[t2]\n\t" \
    op " 56(%[b]), %[t3]\n\t" \
    "mov %[t0], 32(%[r])\n\t" \
    "mov %[t1], 40(%[r])\n\t" \
    "mov %[t2], 48(%[r])\n\t" \
    "mov %[t3], 56(%[r])\n\t" \
    "lea 64(%[a]), %[a]\n\t" \
    "lea 64(%[b]), %[b]\n\t" \
    "lea 64(%[r]), %[r]\n\t" \
    "dec %[q]\n\t" \
    "jnz 1b\n" \
    "4:\n\t" \
    "inc %[k]\n\t" \
    "dec %[k]\n\t" \
    "jz 3f\n\t" \
    "mov (%[a]), %[t0]\n\t" \
    op " (%[b]), %[t0]\n\t" \
    "mov %[t0], (%[r])\n\t" \
    "dec %[k]\n\t" \
    "jz 3f\n\t" \
    "mov 8(%[a]), %[t0]\n\t" \
    op " 8(%[b]), %[t0]\n\t" \
    "mov %[t0], 8(%[r])\n\t" \
    "dec %[k]\n\t" \
    "jz 3f\n\t" \
    "mov 16(%[a]), %[t0]\n\t" \
    op " 16(%[b]), %[t0]\n\t" \
    "mov %[t0], 16(%[r])\n" \
    "3:\n\t" \
    "sbb %[k], %[k]\n" \
    : [r] "+&r" (r), [a] "+&r" (a), [b] "+&r" (b), [k] "+&r" (k), \
    [q] "+&c" (q), \
      [t0] "+&r" (t0), [t1] "=&r" (t1), [t2] "=&r" (t2), [t3] "+&r" (t3) \
    : \
    : "cc", "memory"); \
  return k & 1;
static INLINE limb an_add_n_mid(lp r, clp a, clp b, sz n) {
  limb t0 = 0;  AORS_N_X64_BODY("adc")
}

static INLINE limb an_sub_n_mid(lp r, clp a, clp b, sz n) {
  limb t0 = 0;  AORS_N_X64_BODY("sbb")
}
#else
static INLINE limb an_add_n_mid(lp r, clp a, clp b, sz n) {
  return an_add_n(r, a, b, n);
}

static INLINE limb an_sub_n_mid(lp r, clp a, clp b, sz n) {
  return an_sub_n(r, a, b, n);
}
#endif
void an_mul_bc_adx(lp r, clp a, sz an, clp b, sz bn);
limb an_add_n_x64(lp r, clp a, clp b, sz n);
limb an_sub_n_x64(lp r, clp a, clp b, sz n);
limb an_add_n_x64c(lp r, clp a, clp b, sz n, limb c);
limb an_sub_n_x64c(lp r, clp a, clp b, sz n, limb c);
void an_sqr_bc_adx(lp r, clp a, sz n);
void an_mul_bc_ifma(lp r, clp a, sz an, clp b, sz bn);
void an_sqr_bc_ifma(lp r, clp a, sz n);
void an_mul_fft256(lp r, clp a, sz an, clp b, sz bn);
void an_sqr_fft256(lp r, clp a, sz n);
void an_mul_wrap_fft256(lp r, sz m, clp a, sz an, clp b, sz bn);
sz an_wrap_size_fft256(sz m);
void an_mul_fft512(lp r, clp a, sz an, clp b, sz bn);
void an_sqr_fft512(lp r, clp a, sz n);
void an_mul_wrap_fft512(lp r, sz m, clp a, sz an, clp b, sz bn);
sz an_wrap_size_fft512(sz m);

static INLINE void an_copy(lp r, clp a, sz n) {
  if (n == 1) r[0] = a[0];
  else if (n) an_k.copy(r, a, n);
}

static INLINE void an_zero(lp r, sz n) {
  if (n <= 2) { if (n) { r[0] = 0;  r[n - 1] = 0; } }
  else memset(r, 0, n * sizeof (limb));
}

static INLINE sz an_norm(clp a, sz n) {
  while (n && !a[n - 1]) n--;
  return n;
}

#define AN_CMP_LONG 11
static INLINE int an_cmp_s(clp a, clp b, sz n) {
  if (n & 1) {
    n--;
    if (a[n] != b[n]) return a[n] > b[n] ? 1 : -1;
  }
  for (; n; n -= 2) {
    if (a[n - 1] != b[n - 1]) return a[n - 1] > b[n - 1] ? 1 : -1;
    if (a[n - 2] != b[n - 2]) return a[n - 2] > b[n - 2] ? 1 : -1;
  }
  return 0;
}

static INLINE int an_cmp(clp a, clp b, sz n) {
  if (n > AN_CMP_LONG) {
    if (a[n - 1] != b[n - 1]) return a[n - 1] > b[n - 1] ? 1 : -1;
    return an_k.cmp(a, b, n - 1);
  }
  return an_cmp_s(a, b, n);
}

static INLINE int an_cmp2(clp a, sz an, clp b, sz bn) {
  if (an != bn) return an > bn ? 1 : -1;
  return an_cmp(a, b, an);
}

static INLINE int an_zero_p(clp a, sz n) {
  while (n--) if (a[n]) return 0;
  return 1;
}

static INLINE limb an_add_1(lp r, clp a, sz n, limb b) {
  sz i;
  for (i = 0; i < n; i++) {
    limb s = a[i] + b;
    r[i] = s;
    if (s >= b) {
      if (r != a) an_copy(r + i + 1, a + i + 1, n - i - 1);
      return 0;
    }
    b = 1;
  }
  return b;
}

static INLINE limb an_sub_1(lp r, clp a, sz n, limb b) {
  sz i;
  for (i = 0; i < n; i++) {
    limb x = a[i];
    r[i] = x - b;
    if (x >= b) {
      if (r != a) an_copy(r + i + 1, a + i + 1, n - i - 1);
      return 0;
    }
    b = 1;
  }
  return b;
}

/*  an_incr and an_decr: the carry must stop inside the number.  */
static INLINE void an_incr(lp r, limb b) {
  limb x = *r + b;
  *r = x;
  if (x < b) while (++*++r == 0) ;
}

static INLINE void an_decr(lp r, limb b) {
  limb x = *r;
  *r = x - b;
  if (x < b) while ((*++r)-- == 0) ;
}

/*  an >= bn.  r may be a or b.  */
static INLINE limb an_add(lp r, clp a, sz an, clp b, sz bn) {
  limb c = bn ? an_add_n(r, a, b, bn) : 0;
  if (an > bn) c = an_add_1(r + bn, a + bn, an - bn, c);
  return c;
}

static INLINE limb an_sub(lp r, clp a, sz an, clp b, sz bn) {
  limb c = bn ? an_sub_n(r, a, b, bn) : 0;
  if (an > bn) c = an_sub_1(r + bn, a + bn, an - bn, c);
  return c;
}

void an_mul_any(lp r, clp a, sz an, clp b, sz bn);
void an_sqr_any(lp r, clp a, sz n);

/*  an >= bn >= 1.  r apart from a and b.  */
static INLINE void an_mul(lp r, clp a, sz an, clp b, sz bn) {
  if (LIKELY(an <= AN_MUL_TAB)) an_k.mul_tab[an](r, a, an, b, bn);
  else an_mul_any(r, a, an, b, bn);
}

static INLINE void an_sqr(lp r, clp a, sz n) {
  if (LIKELY(n <= AN_SQR_TAB)) an_k.sqr_tab[n](r, a, n);
  else an_sqr_any(r, a, n);
}

void an_mul_n(lp r, clp a, clp b, sz n);
/*  The low n limbs of a b.  r may be a or b.  */
void an_mullo(lp r, clp a, clp b, sz n);
/*  r = t / B^n mod m, m odd, minv = -1 / m mod B, t < m B^n of 2n limbs.
    Destroys t.  r apart from t.  */
#define an_redc(r, t, m, n, minv) an_k.redc((r), (t), (m), (n), (minv))
void an_redc_c(lp r, lp t, clp m, sz n, limb minv);
/*  The same with t < B^2n and r < B^n.  */
#define an_redcl(r, t, m, n, minv) an_k.redcl((r), (t), (m), (n), (minv))
void an_redcl_c(lp r, lp t, clp m, sz n, limb minv);
/*  r = a b / B^n mod m, a, b < m, scratch t of 2n limbs.  r may be a or b.  */
#define an_mmul(r, a, b, m, n, minv, t) \
  an_k.mmul((r), (a), (b), (m), (n), (minv), (t))
void an_mmul_c(lp r, clp a, clp b, clp m, sz n, limb minv, lp t);
/*  inv = 1 / a mod B^n, a odd.  inv apart from a.  */
void an_binv(lp inv, clp a, sz n);
/*  As an_redc with mi from an_binv.  Keeps t.  */
void an_redc_n(lp r, clp t, clp m, sz n, clp mi);
void an_mul_wrap_c(lp r, sz m, clp a, sz an, clp b, sz bn);
sz an_wrap_size_c(sz m);
#define an_mul_wrap(r, m, a, an, b, bn) \
  an_k.mul_wrap((r), (m), (a), (an), (b), (bn))
#define an_wrap_size(n) an_k.wrap_size(n)
void an_mul_fft(lp r, clp a, sz an, clp b, sz bn);
void an_sqr_fft(lp r, clp a, sz n);
void an_mul_ssa(lp r, clp a, sz an, clp b, sz bn);
void an_sqr_ssa(lp r, clp a, sz n);
void an_mul_wrap_ssa(lp r, sz m, clp a, sz an, clp b, sz bn);
/*  r = a b mod B^h + 1, h + 1 limbs.  Returns 0 if h does not fit.  */
int an_mul_fermat(lp r, sz h, clp a, clp b);
/*  Returns 0 if not used.  */
int an_mul_trunc(lp r, clp a, sz an, clp b, sz bn, sz n);
sz an_wrap_size_ssa(sz m);
sz an_fft_size(sz n);

/*  nn >= dn >= 1, d[dn - 1] != 0.  q has nn - dn + 1 limbs.  r may be n.  */
void an_tdiv_qr(lp q, lp r, clp n, sz nn, clp d, sz dn);
/*  Returns 1 if the remainder is nonzero.  q has nn - dn + 2 limbs.  */
int an_div_q(lp q, clp n, sz nn, clp d, sz dn);
/*  d normalised, dn >= 2.  The remainder replaces n.
    Returns the top limb of q.  */
limb an_div_qr_norm(lp q, lp n, sz nn, clp d, sz dn);
#define AN_APPR_ERR 64
/*  q is at most AN_APPR_ERR too large.  Destroys n.  */
limb an_div_appr(lp q, lp n, sz nn, clp d, sz dn);
/*  n must be a multiple of d.  */
void an_divexact(lp q, clp n, sz nn, clp d, sz dn);
void an_divexact_1(lp q, clp a, sz n, limb d);
/*  q = a / d mod B^n, d odd.  q may be a.  */
void an_bdiv_1(lp q, clp a, sz n, limb d);
int an_divisible(clp n, sz nn, clp d, sz dn);
/*  d = 2^k - c, 3 <= dn <= nn <= 2 dn.  r may be n.
    Returns 0 for any other d.  */
int an_mod_pm(lp r, clp n, sz nn, clp d, sz dn);
limb an_pm_c(clp d, sz dn);
/*  Destroys w of wn + 2 limbs.  h has wn + 2 limbs.  */
void an_pm_fold(lp r, lp w, sz wn, lp h, clp d, sz dn, limb c);
limb an_divrem_2(lp q, lp r, clp n, sz nn, clp d);
/*  inv is about B^2n / d - B^n, d normalised.  */
void an_invert(lp inv, clp d, sz n);
limb an_mod_1_any(clp a, sz n, limb d);

limb an_sb_div_qr(lp q, lp n, sz nn, clp d, sz dn, limb dinv);
limb an_dc_div_qr(lp q, lp n, sz nn, clp d, sz dn, limb dinv);

/*  g has max(an, bn) + 1 limbs.  Returns the size of g.  */
sz an_gcd(lp g, lp a, sz an, lp b, sz bn);
limb an_gcd_1(clp a, sz n, limb b);

/*  +-a / B^n mod d, d odd, di = 1 / d mod B.  0 or d if d divides a.  */
static INLINE limb an_bmod_1(clp a, sz n, limb d, limb di) {
#if ARB_X64 && LB == 64
  limb x = a[0], c = 0, b = 0;
  sd i = 1 - (sd) n;
  clp e = a + n;
  __asm__("testq %[i], %[i]\n\t"
          "jz 2f\n"
          "1:\n\t"
          "subq %%rdx, %%rax\n\t"
          "adcq $0, %[b]\n\t"
          "imulq %[di], %%rax\n\t"
          "mulq %[d]\n\t"
          "movq (%[e],%[i],8), %%rax\n\t"
          "subq %[b], %%rax\n\t"
          "setc %b[b]\n\t"
          "incq %[i]\n\t"
          "jnz 1b\n"
          "2:\n\t"
          "subq %%rdx, %%rax\n\t"
          "adcq $0, %[b]\n\t"
          "imulq %[di], %%rax\n\t"
          "mulq %[d]"
          : "+a" (x), "+d" (c), [b] "+&r" (b), [i] "+&r" (i)
          : [e] "r" (e), [di] "r" (di), [d] "r" (d),
            "m" (AN_RD(a))
          : "cc");
  return c + b;
#else
  limb c = 0, h, l;
  sz i;
  Fi(n,
    limb x = a[i], y = x - c;  c = x < c;  UMUL(h, l, y * di, d);
    c += h);
  (void) l;
  return c;
#endif
}

/*  b odd.  */
int an_jacobi(clp a, sz an, clp b, sz bn);
limb an_gcd_11(limb a, limb b);
/*  g[0] = gcd(a, b), g[1] = gcd(c, d), all odd.  */
void an_gcd_11x2(lp g, limb a, limb b, limb c, limb d);
/*  g[0..1] = gcd(x[0..1], x[2..3]), g[2..3] = gcd(x[4..5], x[6..7]), all odd.  */
void an_gcd_22x2(lp g, const limb * x);
void an_gcd_22(lp g, limb u1, limb u0, limb v1, limb v0);
/*  a >= b > 0 of n limbs, b zero-padded, n - p > 2.  Runs Euclid on the top
    n - p limbs and updates the cofactor magnitudes sa, sb of *cn limbs,
    which have room for n + 1 limbs.  a and b may change order.  Returns
    their new size, at least p + (n - p) / 2 + 1, or 0 if there was no
    progress.  */
sz an_hgcd_cof(lp a, lp b, sz n, sz p, lp sa, lp sb, sz * cn);
/*  The same with one matrix from the top two limbs, n >= 2.  a and b may
    change order.  Returns 0 if the top limbs gave no matrix.  */
sz an_lehmer_cof(lp a, lp b, sz n, lp sa, lp sb, sz * cn);
/*  a/b and c/d positive, unequal, of *xn and *yn limbs, with room for one
    more.  Divides out the partial quotients they share, leaving both
    positive, and sets m[0..3] = m00, m01, m10, m11 of *mn limbs, room for
    *xn + *yn + 2, with (a; b) = m (a'; b') and the same for c, d.  */
/*  Half-gcd of the top n - p limbs of a and b, n limbs with room for one
    more, reducing them as an_hgcd_cof does.  Sets m[0..3] = m00, m01, m10,
    m11 of *mn limbs, room for (n - p + 1) / 2 + 1, with (a; b) = m (a'; b').
    Returns the new size or 0.  */
sz an_hgcd_mat(lp a, lp b, sz n, sz p, lp * m, sz * mn);
/*  One half-gcd step on a, b of n limbs, 0 if none; adds the quotients that
    reduce a to sp and those that reduce b to sm, each of room n + 1.  */
sz an_hgcd_sum(lp a, lp b, sz n, lp sp, sz * spn, lp sm, sz * smn);
void an_cf_common(lp a, lp b, sz * xn, lp c, lp d, sz * yn, lp * m, sz * mn);
/*  a s = g mod b.  g and s have max(an, bn) + 2 limbs.  *sn < 0 if s < 0.  */
void an_gcdext(lp g, sz * gn, lp s, sd * sn, clp a, sz an, clp b, sz bn);

/*  a[n - 1] != 0.  rem may be NULL.  Returns the size of rem.  */
sz an_sqrtrem(lp s, lp rem, clp a, sz n);
int an_perfect_square_p(clp a, sz n);

sz an_get_str(char * s, int base, const char * tab, lp a, sz n);
/*  s holds digit values, not characters.  */
sz an_set_str(lp r, const u8 * s, sz len, int base);
/*  base <= 10.  */
sz an_set_str_text(lp r, const char * s, sz len, int base);
sz an_sizeinbase(clp a, sz n, int base);

/*  b < m.  */
void an_powm(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn);
void an_powm_odd_c(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn);
void an_powm_odd_ifma(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn);
static INLINE int an_win_bits(u64 ebits) {
  static const u64 lim[] = { 7, 25, 81, 241, 673, 1793, 4609 };
  int w = 1;
  while (w <= 7 && ebits > lim[w - 1]) w++;
  return w;
}

static INLINE limb an_ebits(clp e, sz en, u64 lo, int k) {
  sz w = (sz) (lo / LB);
  unsigned o = (unsigned) (lo % LB);
  limb v = e[w] >> o;
  if (o + (unsigned) k > LB && w + 1 < en) v |= e[w + 1] << (LB - o);
  return v & (((limb) 1 << k) - 1);
}

limb an_powm_1(limb b, clp e, sz en, limb m);

#endif

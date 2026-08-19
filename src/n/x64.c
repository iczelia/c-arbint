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
#include <emmintrin.h>
#include <immintrin.h>

#if ARB_X64

#define AORS_N_X64(name, op) \
limb name##c(lp r, clp a, clp b, sz n, limb t0) { AORS_N_X64_BODY(op) } \
limb name(lp r, clp a, clp b, sz n) { limb t0 = 0;  AORS_N_X64_BODY(op) }

AORS_N_X64(an_add_n_x64, "adc")
AORS_N_X64(an_sub_n_x64, "sbb")

#define POPCNT(x) __asm__("popcnt %0, %0" : "+r" (x))

#define PCM(o, t) "popcnt " #o "(%[p]), %[" #t "]\n\t"
#define PCO [c0] "+r" (c0), [c1] "+r" (c1), [t0] "=&r" (t0), \
  [t1] "=&r" (t1), [t2] "=&r" (t2), [t3] "=&r" (t3)
sz an_popcount_x64(clp a, sz n) {
  limb c0 = 0, c1 = 0, t0, t1, t2, t3;
  clp e;
  if (n & 1) {
    __asm__(PCM(0, t0) "add %[t0], %[c0]" : PCO
            : [p] "r" (a), "m" (*a) : "cc");
    a++;
  }
  if (n & 2) {
    __asm__(PCM(0, t0) PCM(8, t1) "add %[t0], %[c0]\n\t" "add %[t1], %[c1]"
            : PCO : [p] "r" (a), "m" (*(const limb (*)[2]) a) : "cc");
    a += 2;
  }
  if (n & 4) {
    __asm__(PCM(0, t0) PCM(8, t1) PCM(16, t2) PCM(24, t3)
            "add %[t0], %[c0]\n\t" "add %[t1], %[c1]\n\t"
            "add %[t2], %[c0]\n\t" "add %[t3], %[c1]"
            : PCO : [p] "r" (a), "m" (*(const limb (*)[4]) a) : "cc");
    a += 4;
  }
  for (e = a + (n & ~(sz) 7); a != e; a += 8)
    __asm__(PCM(0, t0) PCM(8, t1) PCM(16, t2) PCM(24, t3)
            "add %[t1], %[t0]\n\t" "add %[t3], %[t2]\n\t"
            "add %[t0], %[c0]\n\t" "add %[t2], %[c1]\n\t"
            PCM(32, t0) PCM(40, t1) PCM(48, t2) PCM(56, t3)
            "add %[t1], %[t0]\n\t" "add %[t3], %[t2]\n\t"
            "add %[t0], %[c0]\n\t" "add %[t2], %[c1]"
            : PCO : [p] "r" (a), "m" (*(const limb (*)[8]) a) : "cc");
  return (sz) (c0 + c1);
}
#undef PCO
#undef PCM

static sz hamdist_x64(clp a, clp b, sz n) {
  limb c0 = 0, c1 = 0, t0, t1, t2, t3, x;
  clp e = a + (n & ~(sz) 3);
  for (; a != e; a += 4, b += 4)
    __asm__("mov (%[a]), %[t0]\n\t" "mov 8(%[a]), %[t1]\n\t"
            "mov 16(%[a]), %[t2]\n\t" "mov 24(%[a]), %[t3]\n\t"
            "xor (%[b]), %[t0]\n\t" "xor 8(%[b]), %[t1]\n\t"
            "xor 16(%[b]), %[t2]\n\t" "xor 24(%[b]), %[t3]\n\t"
            "popcnt %[t0], %[t0]\n\t" "popcnt %[t1], %[t1]\n\t"
            "popcnt %[t2], %[t2]\n\t" "popcnt %[t3], %[t3]\n\t"
            "add %[t1], %[t0]\n\t" "add %[t3], %[t2]\n\t"
            "add %[t0], %[c0]\n\t" "add %[t2], %[c1]"
            : [c0] "+r" (c0), [c1] "+r" (c1), [t0] "=&r" (t0),
              [t1] "=&r" (t1), [t2] "=&r" (t2), [t3] "=&r" (t3)
            : [a] "r" (a), [b] "r" (b), "m" (*(const limb (*)[4]) a),
              "m" (*(const limb (*)[4]) b)
            : "cc");
  if (n & 2) {
    t0 = a[0] ^ b[0];  t1 = a[1] ^ b[1];  POPCNT(t0);  POPCNT(t1);
    c0 += t0;  c1 += t1;  a += 2;  b += 2;
  }
  if (n & 1) { x = a[0] ^ b[0];  POPCNT(x);  c0 += x; }
  return (sz) (c0 + c1);
}
#undef POPCNT

#define ROW4(OP) \
  "1:\n\t" \
  "movq (%[a]), %%rax\n\t" "mulq %[b]\n\t" "movq %%rax, %[l0]\n\t" \
    "movq %%rdx, %[h0]\n\t" \
  "movq 8(%[a]), %%rax\n\t" "mulq %[b]\n\t" "movq %%rax, %[l1]\n\t" \
    "movq %%rdx, %[h1]\n\t" \
  "movq 16(%[a]), %%rax\n\t" "mulq %[b]\n\t" "movq %%rax, %[l2]\n\t" \
    "movq %%rdx, %[h2]\n\t" \
  "movq 24(%[a]), %%rax\n\t" "mulq %[b]\n\t" \
  "addq %[c], %[l0]\n\t" "adcq %[h0], %[l1]\n\t" "adcq %[h1], %[l2]\n\t" \
    "adcq %[h2], %%rax\n\t" "adcq $0, %%rdx\n\t" \
  OP \
  "movq %%rdx, %[c]\n\t" \
  "leaq 32(%[a]), %[a]\n\t" "leaq 32(%[r]), %[r]\n\t" \
  "decq %[k]\n\t" "jnz 1b"
#define ROW4_STORE \
  "movq %[l0], (%[r])\n\t" "movq %[l1], 8(%[r])\n\t" \
    "movq %[l2], 16(%[r])\n\t" "movq %%rax, 24(%[r])\n\t"
#define ROW4_AORS(op1, op) \
  "addq $-1, %[d]\n\t" \
  op1 " %[l0], (%[r])\n\t" op " %[l1], 8(%[r])\n\t" op " %[l2], 16(%[r])\n\t" \
    op " %%rax, 24(%[r])\n\t" \
  "sbbq %[d], %[d]\n\t"
#define ROW4_IO \
  : [c] "+&r" (c), [d] "+&r" (d), [l0] "=&r" (l0), [h0] "=&r" (h0), \
  [l1] "=&r" (l1), [h1] "=&r" (h1), \
    [l2] "=&r" (l2), [h2] "=&r" (h2), [a] "+&r" (a), [r] "+&r" (r), \
    [k] "+&r" (k) \
  : [b] "r" (b) \
  : "rax", "rdx", "cc", "memory"

#define TAIL1(OP) \
  __asm__ volatile( \
    "1:\n\t" \
    "movq (%[a]), %%rax\n\t" "mulq %[b]\n\t" "addq %[c], %%rax\n\t" \
      "adcq $0, %%rdx\n\t" \
    OP \
    "movq %%rdx, %[c]\n\t" "leaq 8(%[a]), %[a]\n\t" "leaq 8(%[r]), %[r]\n\t" \
    "decq %[m]\n\t" "jnz 1b" \
    : [c] "+&r" (c), [a] "+&r" (a), [r] "+&r" (r), [m] "+&r" (m) \
    : [b] "r" (b) : "rax", "rdx", "cc", "memory")

#define SR_P1(i) \
  "movq " i "(%[a]), %%rax\n\t" "mulq %[b]\n\t" "addq %[c], %%rax\n\t" \
    "adcq $0, %%rdx\n\t"
#define SR_P2(i, j) \
  "movq " i "(%[a]), %%rax\n\t" "mulq %[b]\n\t" "movq %%rax, %[l]\n\t" \
    "movq %%rdx, %[h]\n\t" \
  "movq " j "(%[a]), %%rax\n\t" "mulq %[b]\n\t" "addq %[c], %[l]\n\t" \
    "adcq %[h], %%rax\n\t" "adcq $0, %%rdx\n\t"
#define SR_F1(i) "movq " i "(%[a]), %%rax\n\t" "mulq %[b]\n\t"
#define SR_F2(i, j) \
  "movq " i "(%[a]), %%rax\n\t" "mulq %[b]\n\t" "movq %%rax, %[l]\n\t" \
    "movq %%rdx, %[h]\n\t" \
  "movq " j "(%[a]), %%rax\n\t" "mulq %[b]\n\t" "addq %[h], %%rax\n\t" \
    "adcq $0, %%rdx\n\t"
#define SR_E "movq %%rdx, %[c]\n\t"
#define SR_MOV1(i) "movq %%rax, " i "(%[r])\n\t"
#define SR_MOV2(i, j) "movq %[l], " i "(%[r])\n\t" "movq %%rax, " j "(%[r])\n\t"
#define SR_ADD1(i) "addq %%rax, " i "(%[r])\n\t" "adcq $0, %%rdx\n\t"
#define SR_ADD2(i, j) \
  "addq %[l], " i "(%[r])\n\t" "adcq %%rax, " j "(%[r])\n\t" \
    "adcq $0, %%rdx\n\t"
#define SR_SUB1(i) "subq %%rax, " i "(%[r])\n\t" "adcq $0, %%rdx\n\t"
#define SR_SUB2(i, j) \
  "subq %[l], " i "(%[r])\n\t" "sbbq %%rax, " j "(%[r])\n\t" \
    "adcq $0, %%rdx\n\t"
#define SR_1(T, i) SR_P1(i) T##1(i) SR_E
#define SR_2(T, i, j) SR_P2(i, j) T##2(i, j) SR_E
#define SR_01(T) SR_F1("0") T##1("0") SR_E
#define SR_02(T) SR_F2("0", "8") T##2("0", "8") SR_E
#define SR_IO \
  : [c] "=&r" (c), [l] "=&r" (l0), [h] "=&r" (h0) \
  : [a] "r" (a), [r] "r" (r), [b] "r" (b) : "rax", "rdx", "cc", "memory"
#define SMALL_ROWS(T) \
  switch (n) { \
  case 1: __asm__ volatile(SR_01(T) SR_IO);  return c; \
  case 2: __asm__ volatile(SR_01(T) SR_1(T, "8") SR_IO);  return c; \
  case 3: \
    __asm__ volatile(SR_01(T) SR_1(T, "8") SR_1(T, "16") SR_IO); \
    return c; \
  case 4: \
    __asm__ volatile(SR_01(T) SR_1(T, "8") SR_1(T, "16") SR_1(T, "24") \
                     SR_IO); \
    return c; \
  case 5: \
    __asm__ volatile(SR_01(T) SR_2(T, "8", "16") SR_2(T, "24", "32") \
                     SR_IO); \
    return c; \
  case 6: \
    __asm__ volatile(SR_02(T) SR_2(T, "16", "24") SR_2(T, "32", "40") \
                     SR_IO); \
    return c; \
  case 7: \
    __asm__ volatile(SR_01(T) SR_2(T, "8", "16") SR_2(T, "24", "32") \
                     SR_2(T, "40", "48") SR_IO); \
    return c; \
  case 8: \
    __asm__ volatile(SR_02(T) SR_2(T, "16", "24") SR_2(T, "32", "40") \
                     SR_2(T, "48", "56") SR_IO); \
    return c; \
  }

static limb mul_1_x64(lp r, clp a, sz n, limb b) {
  limb c = 0, d = 0, l0, h0, l1, h1, l2, h2;
  sz k = n >> 2, m = n & 3;
  SMALL_ROWS(SR_MOV)
  if (k) __asm__ volatile(ROW4(ROW4_STORE) ROW4_IO);
  if (m) TAIL1("movq %%rax, (%[r])\n\t");
  return c;
}

static limb addmul_1_x64(lp r, clp a, sz n, limb b) {
  limb c = 0, d = 0, l0, h0, l1, h1, l2, h2;
  sz k = n >> 2, m = n & 3;
  SMALL_ROWS(SR_ADD)
  if (k) { __asm__ volatile(ROW4(ROW4_AORS("adcq", "adcq")) ROW4_IO);  c -= d; }
  if (m) TAIL1("addq %%rax, (%[r])\n\t" "adcq $0, %%rdx\n\t");
  return c;
}

static limb submul_1_x64(lp r, clp a, sz n, limb b) {
  limb c = 0, d = 0, l0, h0, l1, h1, l2, h2;
  sz k = n >> 2, m = n & 3;
  SMALL_ROWS(SR_SUB)
  if (k) { __asm__ volatile(ROW4(ROW4_AORS("sbbq", "sbbq")) ROW4_IO);  c -= d; }
  if (m) TAIL1("subq %%rax, (%[r])\n\t" "adcq $0, %%rdx\n\t");
  return c;
}
#undef SMALL_ROWS
#undef SR_IO
#undef SR_02
#undef SR_01
#undef SR_2
#undef SR_1
#undef SR_SUB2
#undef SR_SUB1
#undef SR_ADD2
#undef SR_ADD1
#undef SR_MOV2
#undef SR_MOV1
#undef SR_E
#undef SR_F2
#undef SR_F1
#undef SR_P2
#undef SR_P1
#undef ROW4_IO
#undef ROW4_AORS
#undef ROW4_STORE
#undef ROW4

#undef TAIL1

#define LD(p) _mm_loadu_si128((const __m128i *) (const void *) (p))
#define ST(p, x) _mm_storeu_si128((__m128i *) (void *) (p), (x))
static limb lshift_x64(lp r, clp a, sz n, unsigned s) {
  __m128i cl = _mm_cvtsi32_si128((int) s),
        cr = _mm_cvtsi32_si128((int) (LB - s)), x0, x1;
  limb out = a[n - 1] >> (LB - s);
  sz i = n - 1;
  for (; i >= 4; i -= 4) {
    x0 = _mm_or_si128(_mm_sll_epi64(LD(a + i - 1), cl),
                      _mm_srl_epi64(LD(a + i - 2), cr));
    x1 = _mm_or_si128(_mm_sll_epi64(LD(a + i - 3), cl),
                      _mm_srl_epi64(LD(a + i - 4), cr));
    ST(r + i - 1, x0);  ST(r + i - 3, x1);
  }
  for (; i > 0; i--) r[i] = (a[i] << s) | (a[i - 1] >> (LB - s));
  r[0] = a[0] << s;
  return out;
}

static limb rshift_x64(lp r, clp a, sz n, unsigned s) {
  __m128i cr = _mm_cvtsi32_si128((int) s),
        cl = _mm_cvtsi32_si128((int) (LB - s)), x0, x1;
  limb out = a[0] << (LB - s);
  sz i = 0;
  for (; i + 4 < n; i += 4) {
    x0 = _mm_or_si128(_mm_srl_epi64(LD(a + i), cr),
                      _mm_sll_epi64(LD(a + i + 1), cl));
    x1 = _mm_or_si128(_mm_srl_epi64(LD(a + i + 2), cr),
                      _mm_sll_epi64(LD(a + i + 3), cl));
    ST(r + i, x0);  ST(r + i + 2, x1);
  }
  for (; i + 1 < n; i++) r[i] = (a[i] >> s) | (a[i + 1] << (LB - s));
  r[n - 1] = a[n - 1] >> s;
  return out;
}
#undef ST
#undef LD

#define LOGIC_S(v, s) { \
    if (((uintptr_t) r & 8) && n >= 4) { r[0] = s(a[0], b[0]);  i = 1; } \
    for (; i + 4 <= n; i += 4) { \
      __m128i x0 = _mm_loadu_si128((const __m128i *) (a + i)), \
        x1 = _mm_loadu_si128((const __m128i *) (a + i + 2)), \
        y0 = _mm_loadu_si128((const __m128i *) (b + i)), \
        y1 = _mm_loadu_si128((const __m128i *) (b + i + 2)); \
      _mm_storeu_si128((__m128i *) (r + i), v(x0, y0)); \
      _mm_storeu_si128((__m128i *) (r + i + 2), v(x1, y1)); \
      (void) y0;  (void) y1; \
    } \
    if (i + 2 <= n) { \
      __m128i x0 = _mm_loadu_si128((const __m128i *) (a + i)), \
        y0 = _mm_loadu_si128((const __m128i *) (b + i)); \
      _mm_storeu_si128((__m128i *) (r + i), v(x0, y0));  i += 2; \
      (void) y0; \
    } \
    if (i < n) r[i] = s(a[i], b[i]); \
    break; }
#define V_AND(x, y) _mm_and_si128(x, y)
#define V_IOR(x, y) _mm_or_si128(x, y)
#define V_XOR(x, y) _mm_xor_si128(x, y)
#define V_ANDN(x, y) _mm_andnot_si128(y, x)
#define V_IORN(x, y) _mm_or_si128(x, _mm_xor_si128(y, ones))
#define V_COM(x, y) _mm_xor_si128(x, ones)
#define S_AND(x, y) ((x) & (y))
#define S_IOR(x, y) ((x) | (y))
#define S_XOR(x, y) ((x) ^ (y))
#define S_ANDN(x, y) ((x) & ~(y))
#define S_IORN(x, y) ((x) | ~(y))
#define S_COM(x, y) (~(x))
static void logic_sse2(lp r, clp a, clp b, sz n, int op) {
  __m128i ones = _mm_set1_epi64x(-1);
  sz i = 0;
  if (op == AN_COM) b = a;
  switch (op) {
  case AN_AND: LOGIC_S(V_AND, S_AND)
  case AN_IOR: LOGIC_S(V_IOR, S_IOR)
  case AN_XOR: LOGIC_S(V_XOR, S_XOR)
  case AN_ANDN: LOGIC_S(V_ANDN, S_ANDN)
  case AN_IORN: LOGIC_S(V_IORN, S_IORN)
  default: LOGIC_S(V_COM, S_COM)
  }
}
#undef S_COM
#undef S_IORN
#undef S_ANDN
#undef S_XOR
#undef S_IOR
#undef S_AND
#undef V_COM
#undef V_IORN
#undef V_ANDN
#undef V_XOR
#undef V_IOR
#undef V_AND
#undef LOGIC_S

void an_kern_x64(an_kern * k) {
  k->add_n = an_add_n_x64;  k->sub_n = an_sub_n_x64;
  k->logic = logic_sse2;
  if (arb_cpu_flags() & CPU_POPCNT) {
    k->popcount = an_popcount_x64;  k->hamdist = hamdist_x64;
  }
  k->mul_1 = mul_1_x64;  k->addmul_1 = addmul_1_x64;
  k->submul_1 = submul_1_x64;
  k->lshift = lshift_x64;  k->rshift = rshift_x64;
  k->mul2 = 18;  k->sqr2 = 30;  k->mul3 = 110;  k->sqr3 = 130;  k->mul4 = 240;
  k->mulfft = 2700;  k->sqrfft = 2400;
  k->redc_n = 72;  k->div_dc = 24;  k->div_mu = 2000;  k->div_muh = 5000;
  k->divq_sb = 100;  k->bdiv_dc = 160;
  k->sb_comp = (sz) 1 << 40;
  if (arb_cpu_tier() >= CPU_AVX2) {
    k->bdiv_rows = an_bdiv_rows_c;
    k->div_dc = 32;  k->divq_sb = 150;  k->bdiv_dc = 250;  k->sb_comp = 10;
  }
  if (arb_cpu_tier() >= CPU_AVX2 && (arb_cpu_flags() & CPU_ADX)) {
    k->powm_odd = an_powm_odd_c;  k->mmul = an_mmul_c;
    k->mul2 = 22;  k->mul3 = 128;  k->mul4 = 224;
    k->sqr2 = 31;  k->sqr3 = 200;  k->sqr4 = 300;
    k->div_dc = 18;  k->divq_sb = 100;  k->sb_comp = 6;
  }
}

#else

void an_kern_x64(an_kern * k) { (void) k; }

#endif

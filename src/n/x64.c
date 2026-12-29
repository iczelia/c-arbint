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

#if ARB_X64
#include <emmintrin.h>
#include <immintrin.h>

#define AORS_N_X64(name, op) \
limb name##c(lp r, clp a, clp b, sz n, limb t0) { AORS_N_X64_BODY(op) } \
limb name(lp r, clp a, clp b, sz n) { limb t0 = 0;  AORS_N_X64_BODY(op) }

AORS_N_X64(an_add_n_x64, "adc")
AORS_N_X64(an_sub_n_x64, "sbb")

#define ST_MUL(off, X, Y) \
  "mulx " off "(%[a]), %[l], %[" Y "]\n\t" \
  "adcx %[" X "], %[l]\n\t" \
  "mov %[l], " off "(%[r])\n\t"
#define ST_ADDMUL(off, X, Y) \
  "mulx " off "(%[a]), %[l], %[" Y "]\n\t" \
  "adcx %[" X "], %[l]\n\t" \
  "adox " off "(%[r]), %[l]\n\t" \
  "mov %[l], " off "(%[r])\n\t"
#define ST_SUBMUL(off, X, Y) \
  "mulx " off "(%[a]), %[l], %[" Y "]\n\t" \
  "adcx %[" X "], %[l]\n\t" \
  "not %[l]\n\t" \
  "adox " off "(%[r]), %[l]\n\t" \
  "mov %[l], " off "(%[r])\n\t"

#define INIT_0 "xor %k[z], %k[z]\n\t" "mov %[z], %[c]\n\t" "mov %[z], %[h]\n\t"
#define INIT_1 "mov $-1, %[c]\n\t" "mov $1, %[h]\n\t" "xor %k[z], %k[z]\n\t" \
  "adox %[h], %[c]\n\t" "mov %[z], %[h]\n\t"

#define ENTRY(k, off, st, INIT) \
    #k ":\n\t" "lea -" #off "(%[a]), %[a]\n\t" \
      "lea -" #off "(%[r]), %[r]\n\t" INIT "jmp " #st "f\n"
#define LOOP8(INIT, ST) \
    "cmp $4, %[m]\n\t" "jae 44f\n\t" \
    "cmp $2, %[m]\n\t" "jae 42f\n\t" \
    "test %[m], %[m]\n\t" "jnz 21f\n\t" \
    INIT "jmp 10f\n" \
    "42:\n\t" "je 22f\n\t" "jmp 23f\n" \
    "44:\n\t" "cmp $6, %[m]\n\t" "jae 46f\n\t" "cmp $4, %[m]\n\t" "je 24f\n\t" \
      "jmp 25f\n" \
    "46:\n\t" "je 26f\n\t" "jmp 27f\n" \
    ENTRY(21, 56, 17, INIT) ENTRY(22, 48, 16, INIT) ENTRY(23, 40, 15, INIT) \
    ENTRY(24, 32, 14, INIT) ENTRY(25, 24, 13, INIT) ENTRY(26, 16, 12, INIT) \
    ENTRY(27, 8, 11, INIT) \
    ".p2align 5\n" "10:\n\t" ST("0", "c", "h") \
    "11:\n\t" ST("8", "h", "c") \
    "12:\n\t" ST("16", "c", "h") \
    "13:\n\t" ST("24", "h", "c") \
    "14:\n\t" ST("32", "c", "h") \
    "15:\n\t" ST("40", "h", "c") \
    "16:\n\t" ST("48", "c", "h") \
    "17:\n\t" ST("56", "h", "c") \
    "lea 64(%[a]), %[a]\n\t" \
    "lea 64(%[r]), %[r]\n\t" \
    "lea -1(%[n]), %[n]\n\t" \
    "jrcxz 30f\n\t" \
    "jmp 10b\n" \
    "30:\n\t"

#define LOOP8_OUT [r] "+r" (r), [a] "+r" (a), [n] "+c" (it), [c] "=&r" (c), \
  [h] "=&r" (h), [l] "=&r" (l), [z] "=&r" (z)

#define ST5(ST) \
  ST("0", "c", "h") ST("8", "h", "c") ST("16", "c", "h") ST("24", "h", "c") \
  ST("32", "c", "h")
#define ST6(ST) ST5(ST) ST("40", "h", "c")
#define ST7(ST) ST6(ST) ST("48", "c", "h")
#define ST8(ST) ST7(ST) ST("56", "h", "c")
#define MID_OUT [c] "=&r" (c), [h] "=&r" (h), [l] "=&r" (l), [z] "=&r" (z)
#define MID_IN [r] "r" (r), [a] "r" (a), "d" (b)
#define MID_MUL(STN, HI) \
  __asm__ volatile(INIT_0 STN(ST_MUL) "adcx %[z], %[" HI "]\n" : MID_OUT \
                   : MID_IN : "cc", "memory")
#define MID_ADDMUL(STN, HI) \
  __asm__ volatile(INIT_0 STN(ST_ADDMUL) "adcx %[z], %[" HI "]\n\t" \
                   "adox %[z], %[" HI "]\n" : MID_OUT : MID_IN : "cc", "memory")
#define MID_SUBMUL(STN, HI, LO) \
  __asm__ volatile(INIT_1 STN(ST_SUBMUL) "adcx %[z], %[" HI "]\n\t" \
                   "mov %[z], %[" LO "]\n\t" "adox %[z], %[" LO "]\n" \
                   : MID_OUT : MID_IN : "cc", "memory")

static INLINE limb aorsmul_1_short(lp r, clp a, sz n, limb b, int op) {
  limb l0, h0, l1, h1, l2, h2;
  switch (n) {
  case 0:
    return 0;
  case 1:
    __asm__("mulx (%[a]), %[l0], %[h0]\n\t" : [l0] "=&r" (l0), [h0] "=&r" (h0)
            : [a] "r" (a), "m" (*a), "d" (b));
    if (!op) { r[0] = l0;  return h0; }
    if (op > 0) __asm__("add %[l0], (%[r])\n\t" "adc $0, %[h0]\n\t"
                        : [h0] "+r" (h0) : [l0] "r" (l0), [r] "r" (r)
                        : "cc", "memory");
    else __asm__("sub %[l0], (%[r])\n\t" "adc $0, %[h0]\n\t" : [h0] "+r" (h0)
                 : [l0] "r" (l0), [r] "r" (r) : "cc", "memory");
    return h0;
  case 2:
    __asm__("mulx (%[a]), %[l0], %[h0]\n\t" "mulx 8(%[a]), %[l1], %[h1]\n\t"
            "add %[h0], %[l1]\n\t" "adc $0, %[h1]\n\t"
            : [l0] "=&r" (l0), [h0] "=&r" (h0), [l1] "=&r" (l1), [h1] "=&r" (h1)
            : [a] "r" (a), "m" (*(const limb (*)[2]) a), "d" (b) : "cc");
    if (!op) { r[0] = l0;  r[1] = l1;  return h1; }
    if (op > 0)
      __asm__("add %[l0], (%[r])\n\t" "adc %[l1], 8(%[r])\n\t"
              "adc $0, %[h1]\n\t"
                        : [h1] "+r" (h1)
                        : [l0] "r" (l0), [l1] "r" (l1), [r] "r" (r)
                        : "cc", "memory");
    else __asm__("sub %[l0], (%[r])\n\t" "sbb %[l1], 8(%[r])\n\t"
                 "adc $0, %[h1]\n\t"
                 : [h1] "+r" (h1) : [l0] "r" (l0), [l1] "r" (l1), [r] "r" (r)
                 : "cc", "memory");
    return h1;
  case 3:
    __asm__("mulx (%[a]), %[l0], %[h0]\n\t" "mulx 8(%[a]), %[l1], %[h1]\n\t"
            "mulx 16(%[a]), %[l2], %[h2]\n\t"
            "add %[h0], %[l1]\n\t" "adc %[h1], %[l2]\n\t" "adc $0, %[h2]\n\t"
            : [l0] "=&r" (l0), [h0] "=&r" (h0), [l1] "=&r" (l1),
            [h1] "=&r" (h1), [l2] "=&r" (l2), [h2] "=&r" (h2)
            : [a] "r" (a), "m" (*(const limb (*)[3]) a), "d" (b) : "cc");
    if (!op) { r[0] = l0;  r[1] = l1;  r[2] = l2;  return h2; }
    if (op > 0)
      __asm__("add %[l0], (%[r])\n\t" "adc %[l1], 8(%[r])\n\t"
              "adc %[l2], 16(%[r])\n\t" "adc $0, %[h2]\n\t"
                        : [h2] "+r" (h2)
                        : [l0] "r" (l0), [l1] "r" (l1), [l2] "r" (l2),
                        [r] "r" (r) : "cc", "memory");
    else __asm__("sub %[l0], (%[r])\n\t" "sbb %[l1], 8(%[r])\n\t"
                 "sbb %[l2], 16(%[r])\n\t" "adc $0, %[h2]\n\t"
                 : [h2] "+r" (h2)
                 : [l0] "r" (l0), [l1] "r" (l1), [l2] "r" (l2), [r] "r" (r)
                 : "cc", "memory");
    return h2;
  default:
    __builtin_unreachable();
  }
}

static INLINE limb aorsmul_1_4(lp r, clp a, limb b, int op) {
  limb l0, h0, l1, h1, l2, h2, l3, h3;
  __asm__("mulx (%[a]), %[l0], %[h0]\n\t" "mulx 8(%[a]), %[l1], %[h1]\n\t"
          "mulx 16(%[a]), %[l2], %[h2]\n\t" "mulx 24(%[a]), %[l3], %[h3]\n\t"
          "add %[h0], %[l1]\n\t" "adc %[h1], %[l2]\n\t" "adc %[h2], %[l3]\n\t"
            "adc $0, %[h3]\n\t"
          : [l0] "=&r" (l0), [h0] "=&r" (h0), [l1] "=&r" (l1), [h1] "=&r" (h1),
          [l2] "=&r" (l2), [h2] "=&r" (h2),
            [l3] "=&r" (l3), [h3] "=&r" (h3)
          : [a] "r" (a), "m" (*(const limb (*)[4]) a), "d" (b) : "cc");
  if (!op) { r[0] = l0;  r[1] = l1;  r[2] = l2;  r[3] = l3;  return h3; }
  if (op > 0)
    __asm__("add %[l0], (%[r])\n\t" "adc %[l1], 8(%[r])\n\t"
            "adc %[l2], 16(%[r])\n\t"
                      "adc %[l3], 24(%[r])\n\t" "adc $0, %[h3]\n\t"
                      : [h3] "+r" (h3)
                      : [l0] "r" (l0), [l1] "r" (l1), [l2] "r" (l2),
                      [l3] "r" (l3), [r] "r" (r)
                      : "cc", "memory");
  else __asm__("sub %[l0], (%[r])\n\t" "sbb %[l1], 8(%[r])\n\t"
               "sbb %[l2], 16(%[r])\n\t"
               "sbb %[l3], 24(%[r])\n\t" "adc $0, %[h3]\n\t"
               : [h3] "+r" (h3)
               : [l0] "r" (l0), [l1] "r" (l1), [l2] "r" (l2), [l3] "r" (l3),
               [r] "r" (r)
               : "cc", "memory");
  return h3;
}

static NOINLINE limb mul_1_4(lp r, clp a, limb b) {
  return aorsmul_1_4(r, a, b, 0);
}

static NOINLINE limb addmul_1_4(lp r, clp a, limb b) {
  return aorsmul_1_4(r, a, b, 1);
}

static NOINLINE limb submul_1_4(lp r, clp a, limb b) {
  return aorsmul_1_4(r, a, b, -1);
}

static NOINLINE limb mul_1_mid(lp r, clp a, sz n, limb b) {
  limb c, h, l, z;
  switch (n) {
  case 5: MID_MUL(ST5, "h");  return h;
  case 6: MID_MUL(ST6, "c");  return c;
  case 7: MID_MUL(ST7, "h");  return h;
  default: MID_MUL(ST8, "c");  return c;
  }
}

static NOINLINE limb addmul_1_mid(lp r, clp a, sz n, limb b) {
  limb c, h, l, z;
  switch (n) {
  case 5: MID_ADDMUL(ST5, "h");  return h;
  case 6: MID_ADDMUL(ST6, "c");  return c;
  case 7: MID_ADDMUL(ST7, "h");  return h;
  default: MID_ADDMUL(ST8, "c");  return c;
  }
}

static NOINLINE limb submul_1_mid(lp r, clp a, sz n, limb b) {
  limb c, h, l, z;
  switch (n) {
  case 5: MID_SUBMUL(ST5, "h", "c");  return h + 1 - c;
  case 6: MID_SUBMUL(ST6, "c", "h");  return c + 1 - h;
  case 7: MID_SUBMUL(ST7, "h", "c");  return h + 1 - c;
  default: MID_SUBMUL(ST8, "c", "h");  return c + 1 - h;
  }
}

static limb mul_1_adx(lp r, clp a, sz n, limb b) {
  limb c, h, l, z;
  sz it = (n + 7) / 8, m = n & 7;
  if (n < 4) return aorsmul_1_short(r, a, n, b, 0);
  if (n == 4) return mul_1_4(r, a, b);
  if (n < 9) return mul_1_mid(r, a, n, b);
  __asm__ volatile(
    LOOP8(INIT_0, ST_MUL)
    "adcx %[z], %[c]\n"
    : LOOP8_OUT
    : [m] "r" (m), "d" (b)
    : "cc", "memory");
  return c;
}

#define DST(o, o1, P, Q, X, Y) \
  "mulx " o1 "(%[a]), %[" Q "], %[" Y "]\n\t" \
  "adcx %[" X "], %[" Q "]\n\t" \
  "adox " o "(%[r]), %[" P "]\n\t" \
  "mov %[" P "], " o "(%[r])\n\t"
#define DSTS(o, o1, P, Q, X, Y) \
  "mulx " o1 "(%[a]), %[" Q "], %[" Y "]\n\t" \
  "adcx %[" X "], %[" Q "]\n\t" \
  "not %[" Q "]\n\t" \
  "adox " o "(%[r]), %[" P "]\n\t" \
  "mov %[" P "], " o "(%[r])\n\t"
#define DENTRY(s, off, P, H) \
  "2" #s ":\n\t" "lea -" #off "(%[a]), %[a]\n\t" \
    "lea -" #off "(%[r]), %[r]\n\t" \
  "xor %k[z], %k[z]\n\t" "mulx " #off "(%[a]), %[" P "], %[" H "]\n\t" \
    "jmp 1" #s "f\n"

#define DS2(D) D("0", "8", "l", "k", "h", "c")
#define DS3(D) DS2(D) D("8", "16", "k", "l", "c", "h")
#define DS4(D) DS3(D) D("16", "24", "l", "k", "h", "c")
#define DS5(D) DS4(D) D("24", "32", "k", "l", "c", "h")
#define DS6(D) DS5(D) D("32", "40", "l", "k", "h", "c")
#define DS7(D) DS6(D) D("40", "48", "k", "l", "c", "h")
#define DS8(D) DS7(D) D("48", "56", "l", "k", "h", "c")
#define DS9(D) DS8(D) D("56", "64", "k", "l", "c", "h")
#define DS10(D) DS9(D) D("64", "72", "l", "k", "h", "c")
#define DS11(D) DS10(D) D("72", "80", "k", "l", "c", "h")
#define DS12(D) DS11(D) D("80", "88", "l", "k", "h", "c")
#define DS13(D) DS12(D) D("88", "96", "k", "l", "c", "h")
#define DS14(D) DS13(D) D("96", "104", "l", "k", "h", "c")
#define DS15(D) DS14(D) D("104", "112", "k", "l", "c", "h")
#define DS16(D) DS15(D) D("112", "120", "l", "k", "h", "c")
#define DS17(D) DS16(D) D("120", "128", "k", "l", "c", "h")
#define DS18(D) DS17(D) D("128", "136", "l", "k", "h", "c")
#define DS19(D) DS18(D) D("136", "144", "k", "l", "c", "h")
#define DS20(D) DS19(D) D("144", "152", "l", "k", "h", "c")
#define DS21(D) DS20(D) D("152", "160", "k", "l", "c", "h")
#define DS22(D) DS21(D) D("160", "168", "l", "k", "h", "c")
#define DS23(D) DS22(D) D("168", "176", "k", "l", "c", "h")
#define DS24(D) DS23(D) D("176", "184", "l", "k", "h", "c")
#define DS25(D) DS24(D) D("184", "192", "k", "l", "c", "h")
#define DS26(D) DS25(D) D("192", "200", "l", "k", "h", "c")
#define DS27(D) DS26(D) D("200", "208", "k", "l", "c", "h")
#define DS28(D) DS27(D) D("208", "216", "l", "k", "h", "c")
#define DS29(D) DS28(D) D("216", "224", "k", "l", "c", "h")
#define DS30(D) DS29(D) D("224", "232", "l", "k", "h", "c")
#define DS31(D) DS30(D) D("232", "240", "k", "l", "c", "h")
#define DS32(D) DS31(D) D("240", "248", "l", "k", "h", "c")
#define DMID(DSN, off, P, X) \
  __asm__ volatile("xor %k[z], %k[z]\n\t" "mulx (%[a]), %[l], %[h]\n\t" DSN \
                   "adox " off "(%[r]), %[" P "]\n\t" \
                     "mov %[" P "], " off "(%[r])\n\t" \
                   "adcx %[z], %[" X "]\n\t" "adox %[z], %[" X "]\n" \
                   : [c] "=&r" (c), [h] "=&r" (h), [l] "=&r" (l), \
                   [k] "=&r" (k), [z] "=&r" (z) \
                   : MID_IN : "cc", "memory")

static NOINLINE limb addmul_1_32(lp r, clp a, sz n, limb b) {
  limb c, h, l, k, z;
  switch (n) {
  case 9: DMID(DS9(DST), "64", "l", "h");  return h;
  case 10: DMID(DS10(DST), "72", "k", "c");  return c;
  case 11: DMID(DS11(DST), "80", "l", "h");  return h;
  case 12: DMID(DS12(DST), "88", "k", "c");  return c;
  case 13: DMID(DS13(DST), "96", "l", "h");  return h;
  case 14: DMID(DS14(DST), "104", "k", "c");  return c;
  case 15: DMID(DS15(DST), "112", "l", "h");  return h;
  case 16: DMID(DS16(DST), "120", "k", "c");  return c;
  case 17: DMID(DS17(DST), "128", "l", "h");  return h;
  case 18: DMID(DS18(DST), "136", "k", "c");  return c;
  case 19: DMID(DS19(DST), "144", "l", "h");  return h;
  case 20: DMID(DS20(DST), "152", "k", "c");  return c;
  case 21: DMID(DS21(DST), "160", "l", "h");  return h;
  case 22: DMID(DS22(DST), "168", "k", "c");  return c;
  case 23: DMID(DS23(DST), "176", "l", "h");  return h;
  case 24: DMID(DS24(DST), "184", "k", "c");  return c;
  case 25: DMID(DS25(DST), "192", "l", "h");  return h;
  case 26: DMID(DS26(DST), "200", "k", "c");  return c;
  case 27: DMID(DS27(DST), "208", "l", "h");  return h;
  case 28: DMID(DS28(DST), "216", "k", "c");  return c;
  case 29: DMID(DS29(DST), "224", "l", "h");  return h;
  case 30: DMID(DS30(DST), "232", "k", "c");  return c;
  case 31: DMID(DS31(DST), "240", "l", "h");  return h;
  default: DMID(DS32(DST), "248", "k", "c");  return c;
  }
}

#define DMIDS(DSN, off, P, X) \
  __asm__ volatile("xor %k[z], %k[z]\n\t" "mov $-1, %[l]\n\t" \
                   "adox %[l], %[l]\n\t" \
                   "mulx (%[a]), %[l], %[h]\n\t" "not %[l]\n\t" DSN \
                   "adox " off "(%[r]), %[" P "]\n\t" \
                     "mov %[" P "], " off "(%[r])\n\t" \
                   "adcx %[z], %[" X "]\n\t" "mov %[z], %[" P "]\n\t" \
                     "adox %[z], %[" P "]\n" \
                   : [c] "=&r" (c), [h] "=&r" (h), [l] "=&r" (l), \
                   [k] "=&r" (k), [z] "=&r" (z) \
                   : MID_IN : "cc", "memory")

static NOINLINE limb submul_1_16(lp r, clp a, sz n, limb b) {
  limb c, h, l, k, z;
  switch (n) {
  case 9: DMIDS(DS9(DSTS), "64", "l", "h");  return h + 1 - l;
  case 10: DMIDS(DS10(DSTS), "72", "k", "c");  return c + 1 - k;
  case 11: DMIDS(DS11(DSTS), "80", "l", "h");  return h + 1 - l;
  case 12: DMIDS(DS12(DSTS), "88", "k", "c");  return c + 1 - k;
  case 13: DMIDS(DS13(DSTS), "96", "l", "h");  return h + 1 - l;
  case 14: DMIDS(DS14(DSTS), "104", "k", "c");  return c + 1 - k;
  case 15: DMIDS(DS15(DSTS), "112", "l", "h");  return h + 1 - l;
  default: DMIDS(DS16(DSTS), "120", "k", "c");  return c + 1 - k;
  }
}

static limb addmul_1_adx(lp r, clp a, sz n, limb b) {
  limb c, h, l, k, z;
  sz it = (n + 6) / 8, m = n & 7;
  if (n < 4) return aorsmul_1_short(r, a, n, b, 1);
  if (n == 4) return addmul_1_4(r, a, b);
  if (n < 9) return addmul_1_mid(r, a, n, b);
  if (n <= 32) return addmul_1_32(r, a, n, b);
  __asm__ volatile(
    "cmp $4, %[m]\n\t" "jae 44f\n\t"
    "cmp $2, %[m]\n\t" "jae 42f\n\t"
    "test %[m], %[m]\n\t" "jz 22f\n\t" "jmp 21f\n"
    "42:\n\t" "je 28f\n\t" "jmp 27f\n"
    "44:\n\t" "cmp $6, %[m]\n\t" "jae 46f\n\t" "cmp $4, %[m]\n\t" "je 26f\n\t"
      "jmp 25f\n"
    "46:\n\t" "je 24f\n\t" "jmp 23f\n"
    "21:\n\t" "xor %k[z], %k[z]\n\t" "mulx (%[a]), %[l], %[h]\n\t" "jmp 11f\n"
    DENTRY(2, 8, "k", "c") DENTRY(3, 16, "l", "h") DENTRY(4, 24, "k", "c")
    DENTRY(5, 32, "l", "h") DENTRY(6, 40, "k", "c") DENTRY(7, 48, "l", "h")
    DENTRY(8, 56, "k", "c")
    "30:\n\t"
    "adox (%[r]), %[l]\n\t"
    "mov %[l], (%[r])\n\t"
    "adcx %[z], %[h]\n\t"
    "adox %[z], %[h]\n\t"
    "jmp 40f\n"
    ".p2align 5\n"
    "10:\n\t"
    "adox -8(%[r]), %[k]\n\t"
    "adcx %[c], %[l]\n\t"
    "mov %[k], -8(%[r])\n\t"
    "jrcxz 30b\n"
    "11:\n\t" DST("0", "8", "l", "k", "h", "c")
    "12:\n\t" DST("8", "16", "k", "l", "c", "h")
    "13:\n\t" DST("16", "24", "l", "k", "h", "c")
    "14:\n\t" DST("24", "32", "k", "l", "c", "h")
    "15:\n\t" DST("32", "40", "l", "k", "h", "c")
    "16:\n\t" DST("40", "48", "k", "l", "c", "h")
    "17:\n\t" DST("48", "56", "l", "k", "h", "c")
    "18:\n\t"
    "mulx 64(%[a]), %[l], %[h]\n\t"
    "lea 64(%[a]), %[a]\n\t"
    "lea 64(%[r]), %[r]\n\t"
    "lea -1(%[n]), %[n]\n\t"
    "jmp 10b\n"
    "40:\n"
    : [r] "+&r" (r), [a] "+&r" (a), [n] "+&c" (it), [c] "=&r" (c),
    [h] "=&r" (h), [l] "=&r" (l),
      [k] "=&r" (k), [z] "=&r" (z)
    : [m] "r" (m), "d" (b)
    : "cc", "memory");
  return h;
}

static limb submul_1_adx(lp r, clp a, sz n, limb b) {
  limb c, h, l, z;
  sz it = (n + 7) / 8, m = n & 7;
  if (n < 4) return aorsmul_1_short(r, a, n, b, -1);
  if (n == 4) return submul_1_4(r, a, b);
  if (n < 9) return submul_1_mid(r, a, n, b);
  if (n <= 16) return submul_1_16(r, a, n, b);
  __asm__ volatile(
    LOOP8(INIT_1, ST_SUBMUL)
    "adcx %[z], %[c]\n\t"
    "mov %[z], %[h]\n\t"
    "adox %[z], %[h]\n"
    : LOOP8_OUT
    : [m] "r" (m), "d" (b)
    : "cc", "memory");
  return c + 1 - h;
}

static void mat22_adx(lp r, clp a, lp b, sz n, const limb * u) {
  limb p0, p1, q0, s0, s1, c1 = 0, c2 = 0;
  __asm__ volatile(
    "1:\n\t"
    "movq (%[b]), %%rdx\n\t"
    "mulxq 8(%[u]), %[s0], %[s1]\n\t"
    "mulxq (%[u]), %[p0], %[p1]\n\t"
    "movq (%[a]), %%rdx\n\t"
    "mulxq 16(%[u]), %[q0], %%rdx\n\t"
    "subq %[q0], %[p0]\n\t"
    "sbbq %%rdx, %[p1]\n\t"
    "movq %[c2], %[q0]\n\t"
    "sarq $63, %[q0]\n\t"
    "addq %[c2], %[p0]\n\t"
    "adcq %[q0], %[p1]\n\t"
    "movq %[p0], (%[b])\n\t"
    "movq %[p1], %[c2]\n\t"
    "movq (%[a]), %%rdx\n\t"
    "mulxq 24(%[u]), %[p0], %[p1]\n\t"
    "subq %[s0], %[p0]\n\t"
    "sbbq %[s1], %[p1]\n\t"
    "movq %[c1], %[q0]\n\t"
    "sarq $63, %[q0]\n\t"
    "addq %[c1], %[p0]\n\t"
    "adcq %[q0], %[p1]\n\t"
    "movq %[p0], (%[r])\n\t"
    "movq %[p1], %[c1]\n\t"
    "leaq 8(%[a]), %[a]\n\t"
    "leaq 8(%[b]), %[b]\n\t"
    "leaq 8(%[r]), %[r]\n\t"
    "decq %[n]\n\t"
    "jnz 1b\n"
    : [r] "+r" (r), [a] "+r" (a), [b] "+r" (b), [n] "+r" (n), [p0] "=&r" (p0),
    [p1] "=&r" (p1),
      [q0] "=&r" (q0), [s0] "=&r" (s0), [s1] "=&r" (s1), [c1] "+r" (c1),
      [c2] "+r" (c2)
    : [u] "r" (u)
    : "rdx", "cc", "memory");
}

static void mat22a_adx(lp r, clp a, lp b, sz n, const limb * u) {
  limb p0, p1, q0, s0, s1, c1 = 0, c2 = 0;
  __asm__ volatile(
    "1:\n\t"
    "movq (%[b]), %%rdx\n\t"
    "mulxq 8(%[u]), %[s0], %[s1]\n\t"
    "mulxq (%[u]), %[p0], %[p1]\n\t"
    "movq (%[a]), %%rdx\n\t"
    "mulxq 16(%[u]), %[q0], %%rdx\n\t"
    "addq %[q0], %[p0]\n\t"
    "adcq %%rdx, %[p1]\n\t"
    "addq %[c2], %[p0]\n\t"
    "adcq $0, %[p1]\n\t"
    "movq %[p0], (%[b])\n\t"
    "movq %[p1], %[c2]\n\t"
    "movq (%[a]), %%rdx\n\t"
    "mulxq 24(%[u]), %[p0], %[p1]\n\t"
    "addq %[s0], %[p0]\n\t"
    "adcq %[s1], %[p1]\n\t"
    "addq %[c1], %[p0]\n\t"
    "adcq $0, %[p1]\n\t"
    "movq %[p0], (%[r])\n\t"
    "movq %[p1], %[c1]\n\t"
    "leaq 8(%[a]), %[a]\n\t"
    "leaq 8(%[b]), %[b]\n\t"
    "leaq 8(%[r]), %[r]\n\t"
    "decq %[n]\n\t"
    "jnz 1b\n\t"
    "movq %[c1], (%[r])\n\t"
    "movq %[c2], (%[b])\n"
    : [r] "+r" (r), [a] "+r" (a), [b] "+r" (b), [n] "+r" (n), [p0] "=&r" (p0),
    [p1] "=&r" (p1),
      [q0] "=&r" (q0), [s0] "=&r" (s0), [s1] "=&r" (s1), [c1] "+r" (c1),
      [c2] "+r" (c2)
    : [u] "r" (u)
    : "rdx", "cc", "memory");
}

#include "n/x64-mul.inc"

#include "n/x64-bdiv.inc"

static void bdiv_rows_adx(lp q, lp t, sz qn, clp d, sz dn, limb dm) {
  sz i, k = qn - MIN(qn, BDIV_SMALL_MAX);
  limb e[BDIV_SMALL_MAX];
  if (2 * dn < qn - k) k = qn;
  for (i = 0; i < k; i++) {
    limb qi = t[i] * dm, cy;
    sz l = MIN(dn, qn - i);
    q[i] = ~qi;
    cy = addmul_1_adx(t + i, d, l, qi);
    if (UNLIKELY(l < qn - i)) {
      sz j = i + l;
      limb x = t[j] + cy;
      t[j] = x;
      if (x < cy) while (++j < qn && !++t[j]) {}
    }
  }
  if (k < qn) {
    if (dn < qn - k) {
      Fi(qn - k, e[i] = i < dn ? d[i] : 0);
      d = e;
    }
    bdiv_small_adx(q + k, t + k, qn - k, d, dm);
  }
  for (i = 0; i < qn && !++q[i]; i++) {}
}

#include "n/x64-redc.inc"

static NOINLINE void redc_rows_adx(lp t, clp m, sz n, limb minv);

static void redc_adx(lp r, lp t, clp m, sz n, limb minv) {
  limb cy;
  if (n >= 2 && n <= REDC_SMALL_MAX) {
    redc_small_adx(r, t, m, n, minv);  return;
  }
  if (n == 1) t[0] = addmul_1_adx(t, m, 1, t[0] * minv);
  else redc_rows_adx(t, m, n, minv);
  cy = an_add_n(r, t + n, t, n);
  if (cy || an_cmp(r, m, n) >= 0) an_sub_n(r, r, m, n);
}

static void redcl_adx(lp r, lp t, clp m, sz n, limb minv) {
  if (n >= 2 && n <= REDC_SMALL_MAX) {
    redcl_small_adx(r, t, m, n, minv);  return;
  }
  if (n == 1) t[0] = addmul_1_adx(t, m, 1, t[0] * minv);
  else redc_rows_adx(t, m, n, minv);
  if (an_add_n(r, t + n, t, n)) an_sub_n(r, r, m, n);
}

#define SEL(k) "lea " #k "f(%%rip), %[l]\n\t" "mov %[l], %[e]\n\t" "jmp 50f\n"
static NOINLINE void mul_rows_adx(lp r, clp a, sz an, clp b, sz bn) {
  limb c, h, l, z;
  lp rp = r, rb = r;
  clp ap = a, bp = b;
  sz it = (an + 7) / 8, m = an & 7, n = 0, j = bn - 1;
  const void * e;
  r[an] = mul_1_adx(r, a, an, b[0]);
  if (bn == 1) return;
  __asm__ volatile(
    "cmpq $4, %[m]\n\t" "jae 44f\n\t"
    "cmpq $2, %[m]\n\t" "jae 42f\n\t"
    "cmpq $0, %[m]\n\t" "jne 41f\n\t"
    SEL(20)
    "41:\n\t" SEL(21)
    "42:\n\t" "je 43f\n\t" SEL(23)
    "43:\n\t" SEL(22)
    "44:\n\t" "cmpq $6, %[m]\n\t" "jae 46f\n\t" "cmpq $4, %[m]\n\t"
      "je 45f\n\t" SEL(25)
    "45:\n\t" SEL(24)
    "46:\n\t" "je 47f\n\t" SEL(27)
    "47:\n\t" SEL(26)
    "20:\n\t" INIT_0 "jmp 10f\n"
    ENTRY(21, 56, 17, INIT_0) ENTRY(22, 48, 16, INIT_0)
    ENTRY(23, 40, 15, INIT_0)
    ENTRY(24, 32, 14, INIT_0) ENTRY(25, 24, 13, INIT_0)
    ENTRY(26, 16, 12, INIT_0)
    ENTRY(27, 8, 11, INIT_0)
    "10:\n\t" ST_ADDMUL("0", "c", "h")
    "11:\n\t" ST_ADDMUL("8", "h", "c")
    "12:\n\t" ST_ADDMUL("16", "c", "h")
    "13:\n\t" ST_ADDMUL("24", "h", "c")
    "14:\n\t" ST_ADDMUL("32", "c", "h")
    "15:\n\t" ST_ADDMUL("40", "h", "c")
    "16:\n\t" ST_ADDMUL("48", "c", "h")
    "17:\n\t" ST_ADDMUL("56", "h", "c")
    "lea 64(%[a]), %[a]\n\t"
    "lea 64(%[r]), %[r]\n\t"
    "lea -1(%[n]), %[n]\n\t"
    "jrcxz 30f\n\t"
    "jmp 10b\n"
    "30:\n\t"
    "adcx %[z], %[c]\n\t"
    "adox %[z], %[c]\n\t"
    "mov %[c], (%[r])\n\t"
    "decq %[j]\n\t"
    "jz 60f\n"
    "50:\n\t"
    "lea 8(%[rb]), %[rb]\n\t"
    "lea 8(%[bp]), %[bp]\n\t"
    "mov (%[bp]), %%rdx\n\t"
    "mov %[rb], %[r]\n\t"
    "mov %[a0], %[a]\n\t"
    "mov %[it], %[n]\n\t"
    "jmp *%[e]\n"
    "60:\n"
    : [r] "+&r" (rp), [a] "+&r" (ap), [n] "+&c" (n), [c] "=&r" (c),
    [h] "=&r" (h), [l] "=&r" (l),
      [z] "=&r" (z), [rb] "+&r" (rb), [bp] "+&r" (bp), [j] "+m" (j),
      [e] "=m" (e)
    : [a0] "r" (a), [it] "m" (it), [m] "m" (m)
    : "rdx", "cc", "memory");
}
#undef SEL

#define SELR(k) "lea " #k "f(%%rip), %[l]\n\t" "mov %[l], %[e]\n\t" "jmp 51f\n"
static NOINLINE void redc_rows_adx(lp t, clp m, sz n, limb minv) {
  limb c, h, l, k, z;
  lp rp = t, rb = t;
  clp ap = m;
  sz it = (n + 6) / 8, mm = n & 7, cnt = 0, j = n;
  const void * e;
  __asm__ volatile(
    "cmpq $4, %[mm]\n\t" "jae 44f\n\t"
    "cmpq $2, %[mm]\n\t" "jae 42f\n\t"
    "cmpq $0, %[mm]\n\t" "jne 41f\n\t"
    SELR(22)
    "41:\n\t" SELR(21)
    "42:\n\t" "je 43f\n\t" SELR(27)
    "43:\n\t" SELR(28)
    "44:\n\t" "cmpq $6, %[mm]\n\t" "jae 46f\n\t" "cmpq $4, %[mm]\n\t"
      "je 45f\n\t" SELR(25)
    "45:\n\t" SELR(26)
    "46:\n\t" "je 47f\n\t" SELR(23)
    "47:\n\t" SELR(24)
    "21:\n\t" "xor %k[z], %k[z]\n\t" "mulx (%[a]), %[l], %[h]\n\t" "jmp 11f\n"
    DENTRY(2, 8, "k", "c") DENTRY(3, 16, "l", "h") DENTRY(4, 24, "k", "c")
    DENTRY(5, 32, "l", "h") DENTRY(6, 40, "k", "c") DENTRY(7, 48, "l", "h")
    DENTRY(8, 56, "k", "c")
    "30:\n\t"
    "adox (%[r]), %[l]\n\t"
    "mov %[l], (%[r])\n\t"
    "adcx %[z], %[h]\n\t"
    "adox %[z], %[h]\n\t"
    "mov %[h], (%[rb])\n\t"
    "decq %[j]\n\t"
    "jz 60f\n\t"
    "lea 8(%[rb]), %[rb]\n"
    "51:\n\t"
    "mov (%[rb]), %%rdx\n\t"
    "imul %[mi], %%rdx\n\t"
    "mov %[rb], %[r]\n\t"
    "mov %[a0], %[a]\n\t"
    "mov %[it], %[n]\n\t"
    "jmp *%[e]\n"
    ".p2align 5\n"
    "10:\n\t"
    "adox -8(%[r]), %[k]\n\t"
    "adcx %[c], %[l]\n\t"
    "mov %[k], -8(%[r])\n\t"
    "jrcxz 30b\n"
    "11:\n\t" DST("0", "8", "l", "k", "h", "c")
    "12:\n\t" DST("8", "16", "k", "l", "c", "h")
    "13:\n\t" DST("16", "24", "l", "k", "h", "c")
    "14:\n\t" DST("24", "32", "k", "l", "c", "h")
    "15:\n\t" DST("32", "40", "l", "k", "h", "c")
    "16:\n\t" DST("40", "48", "k", "l", "c", "h")
    "17:\n\t" DST("48", "56", "l", "k", "h", "c")
    "18:\n\t"
    "mulx 64(%[a]), %[l], %[h]\n\t"
    "lea 64(%[a]), %[a]\n\t"
    "lea 64(%[r]), %[r]\n\t"
    "lea -1(%[n]), %[n]\n\t"
    "jmp 10b\n"
    "60:\n"
    : [r] "+&r" (rp), [a] "+&r" (ap), [n] "+&c" (cnt), [c] "=&r" (c),
    [h] "=&r" (h), [l] "=&r" (l),
      [k] "=&r" (k), [z] "=&r" (z), [rb] "+&r" (rb), [j] "+m" (j), [e] "=m" (e)
    : [a0] "r" (m), [mi] "r" (minv), [it] "m" (it), [mm] "m" (mm)
    : "rdx", "cc", "memory");
}
#undef SELR

void an_mul_bc_adx(lp r, clp a, sz an, clp b, sz bn) {
  if (LIKELY(an <= MUL_SMALL_MAX)) {
    mul_tab_adx[an](r, a, an, b, bn);  return;
  }
  mul_rows_adx(r, a, an, b, bn);
}

#include "n/x64-sqr.inc"

static void sqr_diag_adx(lp r, clp a, sz n) {
  limb l, h, t, z;
  __asm__ volatile(
    "xorl %k[z], %k[z]\n"
    "1:\n\t"
    "movq (%[a]), %%rdx\n\t"
    "mulxq %%rdx, %[l], %[h]\n\t"
    "movq (%[r]), %[t]\n\t"
    "adcxq %[t], %[t]\n\t"
    "adoxq %[l], %[t]\n\t"
    "movq %[t], (%[r])\n\t"
    "movq 8(%[r]), %[t]\n\t"
    "adcxq %[t], %[t]\n\t"
    "adoxq %[h], %[t]\n\t"
    "movq %[t], 8(%[r])\n\t"
    "leaq 8(%[a]), %[a]\n\t"
    "leaq 16(%[r]), %[r]\n\t"
    "leaq -1(%[n]), %[n]\n\t"
    "jrcxz 2f\n\t"
    "jmp 1b\n"
    "2:\n"
    : [r] "+r" (r), [a] "+r" (a), [n] "+c" (n), [l] "=&r" (l), [h] "=&r" (h),
    [t] "=&r" (t), [z] "=&r" (z)
    :
    : "rdx", "cc", "memory");
}

static NOINLINE void sqr_rows_adx(lp r, clp a, sz n) {
  limb c, h, l, z;
  lp rp = r, rb = r + 1;
  clp ap = a, ab = a;
  sz L = n - 1, it = 0, rows = n - 2;
  r[0] = 0;
  r[n] = mul_1_adx(r + 1, a + 1, n - 1, a[0]);
  if (n >= 3) __asm__ volatile(
    "50:\n\t"
    "lea 16(%[rb]), %[rb]\n\t"
    "lea 8(%[ab]), %[ab]\n\t"
    "dec %[L]\n\t"
    "mov (%[ab]), %%rdx\n\t"
    "lea 8(%[ab]), %[a]\n\t"
    "mov %[rb], %[r]\n\t"
    "lea 7(%[L]), %[n]\n\t"
    "shr $3, %[n]\n\t"
    "mov %[L], %[c]\n\t"
    "and $7, %[c]\n\t"
    "lea 90f(%%rip), %[h]\n\t"
    "movslq (%[h], %[c], 4), %[c]\n\t"
    "add %[h], %[c]\n\t"
    "jmp *%[c]\n\t"
    ".p2align 2\n"
    "90:\n\t"
    ".long 20f - 90b, 21f - 90b, 22f - 90b, 23f - 90b, 24f - 90b, 25f - 90b, 26"
    "f - 90b, 27f - 90b\n"
    "20:\n\t" INIT_0 "jmp 10f\n"
    ENTRY(21, 56, 17, INIT_0) ENTRY(22, 48, 16, INIT_0)
    ENTRY(23, 40, 15, INIT_0)
    ENTRY(24, 32, 14, INIT_0) ENTRY(25, 24, 13, INIT_0)
    ENTRY(26, 16, 12, INIT_0)
    ENTRY(27, 8, 11, INIT_0)
    "10:\n\t" ST_ADDMUL("0", "c", "h")
    "11:\n\t" ST_ADDMUL("8", "h", "c")
    "12:\n\t" ST_ADDMUL("16", "c", "h")
    "13:\n\t" ST_ADDMUL("24", "h", "c")
    "14:\n\t" ST_ADDMUL("32", "c", "h")
    "15:\n\t" ST_ADDMUL("40", "h", "c")
    "16:\n\t" ST_ADDMUL("48", "c", "h")
    "17:\n\t" ST_ADDMUL("56", "h", "c")
    "lea 64(%[a]), %[a]\n\t"
    "lea 64(%[r]), %[r]\n\t"
    "lea -1(%[n]), %[n]\n\t"
    "jrcxz 30f\n\t"
    "jmp 10b\n"
    "30:\n\t"
    "adcx %[z], %[c]\n\t"
    "adox %[z], %[c]\n\t"
    "mov %[c], (%[r])\n\t"
    "decq %[rows]\n\t"
    "jnz 50b\n"
    : [r] "+&r" (rp), [a] "+&r" (ap), [n] "+&c" (it), [c] "=&r" (c),
    [h] "=&r" (h), [l] "=&r" (l),
      [z] "=&r" (z), [rb] "+&r" (rb), [ab] "+&r" (ab), [L] "+&r" (L),
      [rows] "+m" (rows)
    :
    : "rdx", "cc", "memory");
  r[2 * n - 1] = 0;
  sqr_diag_adx(r, a, n);
}

static limb addlsh1_adx(lp r, clp t, sz n) {
  limb x, y, z, c;
  sz k = (n + 1) / 2;
  __asm__ volatile(
    "xorl %k[z], %k[z]\n\t"
    "testb $1, %b[o]\n\t"
    "jz 1f\n\t"
    "leaq -8(%[t]), %[t]\n\t"
    "leaq -8(%[r]), %[r]\n\t"
    "xorl %k[z], %k[z]\n\t"
    "jmp 3f\n"
    "1:\n\t"
    "movq (%[t]), %[x]\n\t"
    "adcxq %[x], %[x]\n\t"
    "adoxq (%[r]), %[x]\n\t"
    "movq %[x], (%[r])\n"
    "3:\n\t"
    "movq 8(%[t]), %[y]\n\t"
    "adcxq %[y], %[y]\n\t"
    "adoxq 8(%[r]), %[y]\n\t"
    "movq %[y], 8(%[r])\n\t"
    "leaq 16(%[t]), %[t]\n\t"
    "leaq 16(%[r]), %[r]\n\t"
    "leaq -1(%[n]), %[n]\n\t"
    "jrcxz 2f\n\t"
    "jmp 1b\n"
    "2:\n\t"
    "movl $0, %k[c]\n\t"
    "adcxq %[z], %[c]\n\t"
    "adoxq %[z], %[c]\n"
    : [r] "+r" (r), [t] "+r" (t), [n] "+c" (k), [x] "=&r" (x), [y] "=&r" (y),
    [z] "=&r" (z), [c] "=&r" (c)
    : [o] "q" (n)
    : "cc", "memory");
  return c;
}

static NOINLINE void sqr_split_adx(lp r, clp a, sz n) {
  sz h = n / 2, k = n - h;
  limb t[2 * SQR_SMALL_MAX], c;
  sqr_tab_adx[h](r, a, h);
  sqr_tab_adx[k](r + 2 * h, a + h, k);
  mul_tab_adx[k](t, a + h, k, a, h);
  c = addlsh1_adx(r + h, t, n);
  an_add_1(r + h + n, r + h + n, k, c);
}

void an_sqr_bc_adx(lp r, clp a, sz n) {
  if (LIKELY(n <= SQR_SMALL_MAX)) { sqr_tab_adx[n](r, a, n);  return; }
  if (n <= 2 * SQR_SMALL_MAX) { sqr_split_adx(r, a, n);  return; }
  sqr_rows_adx(r, a, n);
}

static INLINE void div1n_loop(lp q, clp x, sz jn, limb * pu0, limb * pu1,
                              limb * pu2,
                              limb * pq0, limb * pqh, const limb c[3]) {
  limb u0 = *pu0, u1 = *pu1, u2 = *pu2, q0 = *pq0, qh = *pqh, p0, p1, t1, t2,
     ra, rd;
  sz j = jn - 1;
  __asm__ volatile(
    "1:\n\t"
    "movq %[u1], %%rax\n\t"
    "mulq %[b2]\n\t"
    "movq %%rax, %[p0]\n\t"
    "movq %%rdx, %[p1]\n\t"
    "movq %[u1], %%rax\n\t"
    "mulq %[di]\n\t"
    "movq %[u0], %[t1]\n\t"
    "addq %[b2d], %[t1]\n\t"
    "movq %[u2], %[t2]\n\t"
    "andq %[b2], %[t2]\n\t"
    "addq %[t2], %[u0]\n\t"
    "cmovcq %[t1], %[u0]\n\t"
    "adcq $0, %%rdx\n\t"
    "movq %[u2], %[t2]\n\t"
    "negq %[t2]\n\t"
    "movq %[di], %[t1]\n\t"
    "andq %[u2], %[t1]\n\t"
    "addq %[u1], %[t1]\n\t"
    "adcq $0, %[t2]\n\t"
    "addq %[q0], %[t1]\n\t"
    "adcq $0, %[t2]\n\t"
    "movq %%rax, %[q0]\n\t"
    "addq %%rdx, %[t1]\n\t"
    "adcq $0, %[t2]\n\t"
    "addq %[t2], %[qh]\n\t"
    "jc 3f\n"
    "2:\n\t"
    "movq %[qh], 16(%[q],%[j],8)\n\t"
    "movq %[t1], %[qh]\n\t"
    "movq (%[x],%[j],8), %%rax\n\t"
    "addq %[p0], %%rax\n\t"
    "adcq %[p1], %[u0]\n\t"
    "sbbq %[u2], %[u2]\n\t"
    "movq %[u0], %[u1]\n\t"
    "movq %%rax, %[u0]\n\t"
    "subq $1, %[j]\n\t"
    "jnc 1b\n\t"
    "jmp 4f\n"
    "3:\n\t"
    "leaq 24(%[q],%[j],8), %[t2]\n"
    "5:\n\t"
    "addq $1, (%[t2])\n\t"
    "leaq 8(%[t2]), %[t2]\n\t"
    "jc 5b\n\t"
    "jmp 2b\n"
    "4:\n"
    : [u0] "+r" (u0), [u1] "+r" (u1), [u2] "+r" (u2), [q0] "+r" (q0),
    [qh] "+r" (qh),
      [j] "+r" (j), [p0] "=&r" (p0), [p1] "=&r" (p1), [t1] "=&r" (t1),
      [t2] "=&r" (t2),
      "=&a" (ra), "=&d" (rd)
    : [q] "r" (q), [x] "r" (x), [di] "m" (c[0]), [b2] "m" (c[1]),
    [b2d] "m" (c[2])
    : "cc", "memory");
  *pu0 = u0;  *pu1 = u1;  *pu2 = u2;  *pq0 = q0;  *pqh = qh;
}

static INLINE void mod1n_loop(clp x, sz jn, limb * pu0, limb * pu1, limb * pu2,
                              const limb c[3]) {
  limb u0 = *pu0, u1 = *pu1, u2 = *pu2, t1, t2, ra, rd;
  sz j = jn - 1;
  __asm__ volatile(
    "1:\n\t"
    "movq %[u1], %%rax\n\t"
    "mulq %[b2]\n\t"
    "movq %[u0], %[t1]\n\t"
    "addq %[b2d], %[t1]\n\t"
    "movq %[u2], %[t2]\n\t"
    "andq %[b2], %[t2]\n\t"
    "addq %[t2], %[u0]\n\t"
    "cmovcq %[t1], %[u0]\n\t"
    "movq (%[x],%[j],8), %[t1]\n\t"
    "addq %%rax, %[t1]\n\t"
    "adcq %%rdx, %[u0]\n\t"
    "sbbq %[u2], %[u2]\n\t"
    "movq %[u0], %[u1]\n\t"
    "movq %[t1], %[u0]\n\t"
    "subq $1, %[j]\n\t"
    "jnc 1b\n"
    : [u0] "+r" (u0), [u1] "+r" (u1), [u2] "+r" (u2), [j] "+r" (j),
      [t1] "=&r" (t1), [t2] "=&r" (t2), "=&a" (ra), "=&d" (rd)
    : [x] "r" (x), [b2] "m" (c[1]), [b2d] "m" (c[2])
    : "cc", "memory");
  *pu0 = u0;  *pu1 = u1;  *pu2 = u2;
}

static INLINE void mod1u_loop(clp a, sz jn, unsigned s, limb * pu0, limb * pu1,
                              limb * pu2, const limb c[3]) {
  limb u0 = *pu0, u1 = *pu1, u2 = *pu2, t1, t2, t3, t4, ra, rd;
  sz j = jn - 1;
  __asm__ volatile(
    "1:\n\t"
    "movq 8(%[x],%[j],8), %[t3]\n\t"
    "movq (%[x],%[j],8), %[t4]\n\t"
    "shldq %%cl, %[t4], %[t3]\n\t"
    "movq %[u1], %%rax\n\t"
    "mulq %[b2]\n\t"
    "movq %[u0], %[t1]\n\t"
    "addq %[b2d], %[t1]\n\t"
    "movq %[u2], %[t2]\n\t"
    "andq %[b2], %[t2]\n\t"
    "addq %[t2], %[u0]\n\t"
    "cmovcq %[t1], %[u0]\n\t"
    "addq %%rax, %[t3]\n\t"
    "adcq %%rdx, %[u0]\n\t"
    "sbbq %[u2], %[u2]\n\t"
    "movq %[u0], %[u1]\n\t"
    "movq %[t3], %[u0]\n\t"
    "subq $1, %[j]\n\t"
    "jnc 1b\n"
    : [u0] "+r" (u0), [u1] "+r" (u1), [u2] "+r" (u2), [j] "+r" (j),
      [t1] "=&r" (t1), [t2] "=&r" (t2), [t3] "=&r" (t3), [t4] "=&r" (t4),
      "=&a" (ra), "=&d" (rd)
    : [x] "r" (a), "c" (s), [b2] "m" (c[1]), [b2d] "m" (c[2])
    : "cc", "memory");
  *pu0 = u0;  *pu1 = u1;  *pu2 = u2;
}

static INLINE void mod1n_step(limb x, limb * pu0, limb * pu1, limb * pu2,
                              const limb c[3]) {
  limb ph, pl, t1 = *pu0 + c[2], t2 = *pu2 & c[1], v = *pu0 + t2, lo, cy, hi,
     c2;
  UMUL(ph, pl, *pu1, c[1]);
  if (v < t2) v = t1;
  lo = x + pl;  cy = lo < pl;
  hi = v + ph;  c2 = hi < ph;
  hi += cy;  c2 |= hi < cy;
  *pu1 = hi;  *pu0 = lo;  *pu2 = -c2;
}

static INLINE limb div1n_tail(limb * qt, limb u0, limb u1, limb u2, limb d,
                              limb di) {
  limb q1 = u2 != 0, t, r;
  u1 -= (-q1) & d;
  t = u1 >= d;  q1 += t;  u1 -= (-t) & d;
  DIV21(t, r, u1, u0, d, di);
  qt[0] = t;  qt[1] = q1;
  return r;
}

static limb div1n_x64(lp q, clp x, sz n, limb u1, limb d, limb di) {
  limb c[3], u0, u2, q0, q1, qh, p0, p1, t, qt[2];
  if (n == 1) { DIV21(q[0], u1, u1, x[0], d, di);  return u1; }
  c[0] = di;  c[1] = -d * di;  c[2] = c[1] - d;
  UMUL(q1, q0, di, u1);
  UMUL(p1, p0, c[1], u1);
  qh = q1 + u1;
  u0 = x[n - 1];
  t = x[n - 2];
  ADD_MSS(u2, u1, u0, u0, t, p1, p0);
  if (n > 2) div1n_loop(q, x, n - 2, &u0, &u1, &u2, &q0, &qh, c);
  t = div1n_tail(qt, u0, u1, u2, d, di);
  q0 += qt[0];  q1 = qt[1] + (q0 < qt[0]);
  qh += q1;
  q[0] = q0;  q[1] = qh;
  if (UNLIKELY(qh < q1)) { sz k = 2;  while (!++q[k]) k++; }
  return t;
}

static limb mod1n_x64(clp x, sz n, limb u1, limb d, limb di) {
  limb c[3], u0, u2, p0, p1, t, qt[2];
  if (n == 1) { DIV21(t, u1, u1, x[0], d, di);  (void) t;  return u1; }
  c[0] = di;  c[1] = -d * di;  c[2] = c[1] - d;
  UMUL(p1, p0, c[1], u1);
  u0 = x[n - 1];
  t = x[n - 2];
  ADD_MSS(u2, u1, u0, u0, t, p1, p0);
  if (n > 2) mod1n_loop(x, n - 2, &u0, &u1, &u2, c);
  return div1n_tail(qt, u0, u1, u2, d, di);
}

static INLINE limb div_hw(lp q, clp a, sz n, limb d) {
  limb r = 0, lo;
  sz i = n;
  if (a[n - 1] < d) { r = a[n - 1];  i--;  if (q) q[i] = 0; }
  while (i--) {
    lo = a[i];
    __asm__("divq %[d]" : "+d" (r), "+a" (lo) : [d] "r" (d) : "cc");
    if (q) q[i] = lo;
  }
  return r;
}

#define MOD1N_DIV_MAX 2
#define MOD1N_HW_MAX 4
#define MOD1U_DIV_MAX 5
#define DIV1N_DIV_MIN 6
#define DIV1U_DIV_MIN 8
#define DIV1N_DIV_MAX 6
#define DIV1U_DIV_MAX 10

static NOINLINE limb div1_h4(lp q, clp a, sz n, limb d);

#define DIV1_H4_MIN 96

static limb divrem_1_x64(lp q, clp a, sz n, limb d) {
  const an_mod1 * m;
  int s;
  limb r, t;
  lp x;
  TMP_DECL;
  if (!q) return an_k.mod_1(a, n, d);
  if (n == 1) { r = a[0];  q[0] = r / d;  return r % d; }
  if (n >= DIV1_H4_MIN && d <= LMAX >> 3 &&
      (q == a || q + n <= a || a + n <= q)) return div1_h4(q, a, n, d);
  s = arb_clz(d);
  if (n <= (s ? DIV1U_DIV_MIN : DIV1N_DIV_MIN)) return div_hw(q, a, n, d);
  m = an_mod1_peek(d);
  if (!m) {
    if (n <= (s ? DIV1U_DIV_MAX : DIV1N_DIV_MAX)) return div_hw(q, a, n, d);
    m = an_mod1_get(d, 0);
  }
  if (!s) {
    r = a[n - 1];  t = r >= d;  r -= (-t) & d;
    q[n - 1] = t;
    return div1n_x64(q, a, n - 1, r, d, m->di);
  }
  TMP_MARK;
  x = TMP_LIMBS(n);
  r = an_lshift(x, a, n, (unsigned) s);
  r = div1n_x64(q, x, n, r, m->dn, m->di) >> s;
  TMP_FREE;
  return r;
}

static void fold8_x64(const an_mod1 * m, clp a, sz n, limb * rh, limb * rl) {
  limb h = *rh, l = *rl, pl, ph, ra, rd;
  sz j = n - 8;
  __asm__ volatile(
    "1:\n\t"
    "movq 8(%[a],%[j],8), %%rax\n\t"
    "mulq %[b1]\n\t"
    "movq %%rax, %[pl]\n\t"
    "movq %%rdx, %[ph]\n\t"
    "addq (%[a],%[j],8), %[pl]\n\t"
    "adcq $0, %[ph]\n\t"
#define FOLD_TERM(o, b) \
    "movq " #o "(%[a],%[j],8), %%rax\n\t" \
    "mulq %[" #b "]\n\t" \
    "addq %%rax, %[pl]\n\t" \
    "adcq %%rdx, %[ph]\n\t"
    FOLD_TERM(16, b2) FOLD_TERM(24, b3) FOLD_TERM(32, b4)
    FOLD_TERM(40, b5) FOLD_TERM(48, b6) FOLD_TERM(56, b7)
    "movq %[l], %%rax\n\t"
    "mulq %[b8]\n\t"
    "addq %%rax, %[pl]\n\t"
    "adcq %%rdx, %[ph]\n\t"
    "movq %[h], %%rax\n\t"
    "mulq %[b9]\n\t"
    "addq %[pl], %%rax\n\t"
    "adcq %[ph], %%rdx\n\t"
    "movq %%rax, %[l]\n\t"
    "movq %%rdx, %[h]\n\t"
    "subq $8, %[j]\n\t"
    "jnc 1b\n"
    : [h] "+r" (h), [l] "+r" (l), [j] "+r" (j), [pl] "=&r" (pl),
    [ph] "=&r" (ph),
      "=&a" (ra), "=&d" (rd)
    : [a] "r" (a), [b1] "m" (m->b[1]), [b2] "m" (m->b[2]), [b3] "m" (m->b[3]),
      [b4] "m" (m->b[4]), [b5] "m" (m->b[5]), [b6] "m" (m->b[6]),
      [b7] "m" (m->b[7]),
      [b8] "m" (m->b[8]), [b9] "m" (m->b[9])
    : "cc", "memory");
  *rh = h;  *rl = l;
}

static void fold4_x64(const an_mod1 * m, clp a, sz n, limb * rh, limb * rl) {
  limb h = *rh, l = *rl, pl, ph, ra, rd;
  sz j = n - 4;
  __asm__ volatile(
    "1:\n\t"
    "movq 8(%[a],%[j],8), %%rax\n\t"
    "mulq %[b1]\n\t"
    "movq %%rax, %[pl]\n\t"
    "movq %%rdx, %[ph]\n\t"
    "addq (%[a],%[j],8), %[pl]\n\t"
    "adcq $0, %[ph]\n\t"
    FOLD_TERM(16, b2) FOLD_TERM(24, b3)
    "movq %[l], %%rax\n\t"
    "mulq %[b4]\n\t"
    "addq %%rax, %[pl]\n\t"
    "adcq %%rdx, %[ph]\n\t"
    "movq %[h], %%rax\n\t"
    "mulq %[b5]\n\t"
    "addq %[pl], %%rax\n\t"
    "adcq %[ph], %%rdx\n\t"
    "movq %%rax, %[l]\n\t"
    "movq %%rdx, %[h]\n\t"
    "subq $4, %[j]\n\t"
    "jnc 1b\n"
#undef FOLD_TERM
    : [h] "+r" (h), [l] "+r" (l), [j] "+r" (j), [pl] "=&r" (pl),
    [ph] "=&r" (ph),
      "=&a" (ra), "=&d" (rd)
    : [a] "r" (a), [b1] "m" (m->b[1]), [b2] "m" (m->b[2]), [b3] "m" (m->b[3]),
      [b4] "m" (m->b[4]), [b5] "m" (m->b[5])
    : "cc", "memory");
  *rh = h;  *rl = l;
}

#define FOLD8_MIN 32
#define FOLD4_MIN 16
#define FOLDK_MIN 4

static NOINLINE limb mod1u_x64(clp a, sz n, const an_mod1 * m) {
  limb dn = m->dn, di = m->di, c[3], u0, u1, u2, p0, p1, t, qt[2];
  int s = m->s;
  unsigned rs = LB - (unsigned) s;
  c[0] = di;  c[1] = -dn * di;  c[2] = c[1] - dn;
  u1 = a[n - 1] >> rs;
  UMUL(p1, p0, c[1], u1);
  u0 = (a[n - 1] << s) | (a[n - 2] >> rs);
  t = (a[n - 2] << s) | (a[n - 3] >> rs);
  ADD_MSS(u2, u1, u0, u0, t, p1, p0);
  if (n > 3) mod1u_loop(a, n - 3, (unsigned) s, &u0, &u1, &u2, c);
  mod1n_step(a[0] << s, &u0, &u1, &u2, c);
  return div1n_tail(qt, u0, u1, u2, dn, di) >> s;
}

static INLINE limb mod1_fold4(const an_mod1 * m, limb x3, limb x2, limb x1,
                              limb x0) {
  limb h, l, ph, pl;
  UMUL(h, l, x3, m->b[3]);
  UMUL(ph, pl, x2, m->b[2]);
  ADD2(h, l, h, l, ph, pl);
  UMUL(ph, pl, x1, m->b[1]);
  ADD2(h, l, h, l, ph, pl);
  l += x0;  h += l < x0;
  return an_mod1_reduce(m, h, l);
}

static NOINLINE limb mod_1_34(clp a, sz n, const an_mod1 * m) {
  limb t;
  if (n == 4 && m->d <= LMAX / 3) return mod1_fold4(m, a[3], a[2], a[1], a[0]);
  t = n == 4 ? an_mod1_reduce(m, a[3], a[2]) : a[2];
  if (!m->s) return an_mod1_reduce(m, an_mod1_reduce(m, t, a[1]), a[0]);
  return mod1_fold4(m, 0, t, a[1], a[0]);
}

static NOINLINE limb mod_1_2(clp a, const an_mod1 * m) {
  return an_mod1_reduce(m, a[1], a[0]);
}

static INLINE limb mod_1_short(clp a, sz n, const an_mod1 * m) {
  return n == 2 ? mod_1_2(a, m) : mod_1_34(a, n, m);
}

static NOINLINE limb mod_1_long(clp a, sz n, limb d, const an_mod1 * m);

static limb mod1_from(const an_mod1 * m, clp a, sz n, limb rl, int k) {
  limb rh = 0;
  sz top = n & (sz) (k - 1);
  an_mod1_fold(m, a + n - top, top, &rh, &rl);
  if (n > top) {
    if (k == 8) fold8_x64(m, a, n - top, &rh, &rl);
    else fold4_x64(m, a, n - top, &rh, &rl);
  }
  return an_mod1_reduce(m, rh, rl);
}

static limb mod_1_x64(clp a, sz n, limb d) {
  if (n == 1) return a[0] % d;
  if (n <= MOD1N_HW_MAX && d >> (LB - 1)) return div_hw(NULL, a, n, d);
  if (n <= 4 && LIKELY(an_mod1_last.d == d && an_mod1_last.k >= 3))
    return mod_1_short(a, n, &an_mod1_last);
  return mod_1_long(a, n, d, an_mod1_peek(d));
}

#define PSTEP(rr, xx) \
  __asm__("mov %[r], %%rax\n\t" "mul %[di]\n\t" "add %[x], %%rax\n\t" \
          "lea 1(%[r]), %[r]\n\t" "adc %[r], %%rdx\n\t" \
          "imul %[dn], %%rdx\n\t" "mov %[x], %[r]\n\t" \
          "sub %%rdx, %[r]\n\t" "lea (%[r], %[dn]), %%rdx\n\t" \
          "cmp %[r], %%rax\n\t" "cmovb %%rdx, %[r]\n\t" \
          "cmp %[dn], %[r]\n\t" "jb 1f\n\t" "sub %[dn], %[r]\n" "1:" \
          : [r] "+&r" (rr) : [x] "r" (xx), [di] "r" (di), [dn] "r" (dn) \
          : "rax", "rdx", "cc")

static NOINLINE limb mod1_par_x64(clp a, sz n, const an_mod1 * m) {
  limb dn = m->dn, di = m->di, r0 = 0, r1 = 0, r2 = 0, r3 = 0, r[4];
  sz len = n / 4, i;
  clp a1 = a + len, a2 = a1 + len, a3 = a2 + len;
  for (i = n - 3 * len; i > len; i--) PSTEP(r3, a3[i - 1]);
  for (i = len; i--; ) {
    PSTEP(r0, a[i]);  PSTEP(r1, a1[i]);  PSTEP(r2, a2[i]);  PSTEP(r3, a3[i]);
  }
  r[0] = r0;  r[1] = r1;  r[2] = r2;  r[3] = r3;
  return an_mod1_join(m, len, r);
}
#undef PSTEP

static NOINLINE limb mod_1_long(clp a, sz n, limb d, const an_mod1 * m) {
  limb r;
  int k;
  if (n <= 4 && m) return mod_1_short(a, n, an_mod1_get(d, 3));
  if (!m && n <= (d >> (LB - 1) ? MOD1N_DIV_MAX : MOD1U_DIV_MAX))
    return div_hw(NULL, a, n, d);
  k = d > LMAX >> 3 ? 0 : d <= LMAX >> 4 && n >= FOLD8_MIN ? 8 : 4;
  if (k && n >= (m ? FOLDK_MIN : FOLD4_MIN))
    return mod1_from(an_mod1_get(d, k + 1), a, n, 0, k);
  if (n >= AN_MOD1_PAR) return mod1_par_x64(a, n, an_mod1_get(d, 1));
  if (!m) m = an_mod1_get(d, 0);
  if (!m->s) {
    r = a[n - 1];  r -= (-(limb) (r >= d)) & d;
    return mod1n_x64(a, n - 1, r, d, m->di);
  }
  return mod1u_x64(a, n, m);
}

#define H4X(i, h) (z ? (a[i] >> z) | ((h) << (LB - z)) : a[i])
#define H4STEP(c, i, h) \
  do { limb x_ = H4X(i, h), t_ = x_ - (c), b_ = x_ < (c), q_ = t_ * di, l_; \
    q[i] = q_;  UMUL(c, l_, q_, dd);  (void) l_;  c += b_; } while (0)

static NOINLINE limb div1_h4(lp q, clp a, sz n, limb d) {
  int k = d <= LMAX >> 4 ? 8 : 4;
  const an_mod1 * m = an_mod1_get(d, k + 1);
  unsigned z = (unsigned) arb_ctz(d);
  limb dd = d >> z, di = arb_binv(dd), mask = ((limb) 1 << z) - 1, r, c[4],
     e[4], top[4];
  sz len = n / 4, i, j;
  c[3] = mod1_from(m, a + 3 * len, n - 3 * len, 0, k);
  c[2] = mod1_from(m, a + 2 * len, len, c[3], k);
  c[1] = mod1_from(m, a + len, len, c[2], k);
  c[0] = r = mod1_from(m, a, len, c[1], k);
  Fj(4,
    c[j] = e[j] = (c[j] - (a[j * len] & mask)) >> z;
    top[j] = j < 3 ? a[(j + 1) * len] : 0);
  for (i = 0; i + 1 < len; i++)
    Fj(4, H4STEP(c[j], i + j * len, a[i + j * len + 1]));
  Fj(3, H4STEP(c[j], (j + 1) * len - 1, top[j]));
  for (i = 4 * len - 1; i + 1 < n; i++) H4STEP(c[3], i, a[i + 1]);
  H4STEP(c[3], n - 1, 0);
  for (j = 1; j < 4; j++)
    if (UNLIKELY(c[j - 1] != e[j])) {
      sz end = j < 3 ? (j + 1) * len : n;
      c[j] = c[j - 1];
      for (i = j * len; i + 1 < end; i++) H4STEP(c[j], i, a[i + 1]);
      H4STEP(c[j], end - 1, j < 3 ? top[j] : 0);
    }
  return r;
}
#undef H4X
#undef H4STEP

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

static limb sumdiff_n_x64(lp s, lp d, clp a, clp b, sz n) {
  limb c = 0, w = 0, x0, x1, x2, x3, t0, t1, t2, t3;
  sz k = n >> 2, m = n & 3;
  if (m) __asm__ volatile(
    "1:\n\t"
    "movq (%[a]), %[x0]\n\t" "movq %[x0], %[t0]\n\t"
    "addq $-1, %[c]\n\t" "adcq (%[b]), %[t0]\n\t" "sbbq %[c], %[c]\n\t"
    "addq $-1, %[w]\n\t" "sbbq (%[b]), %[x0]\n\t" "sbbq %[w], %[w]\n\t"
    "movq %[t0], (%[s])\n\t" "movq %[x0], (%[d])\n\t"
    "leaq 8(%[a]), %[a]\n\t" "leaq 8(%[b]), %[b]\n\t" "leaq 8(%[s]), %[s]\n\t"
      "leaq 8(%[d]), %[d]\n\t"
    "decq %[m]\n\t" "jnz 1b"
    : [c] "+&r" (c), [w] "+&r" (w), [x0] "=&r" (x0), [t0] "=&r" (t0),
      [a] "+&r" (a), [b] "+&r" (b), [s] "+&r" (s), [d] "+&r" (d), [m] "+&r" (m)
    : : "cc", "memory");
  if (k) __asm__ volatile(
    "1:\n\t"
    "movq (%[a]), %[x0]\n\t" "movq 8(%[a]), %[x1]\n\t"
      "movq 16(%[a]), %[x2]\n\t" "movq 24(%[a]), %[x3]\n\t"
    "movq %[x0], %[t0]\n\t" "movq %[x1], %[t1]\n\t" "movq %[x2], %[t2]\n\t"
      "movq %[x3], %[t3]\n\t"
    "addq $-1, %[c]\n\t"
    "adcq (%[b]), %[t0]\n\t" "adcq 8(%[b]), %[t1]\n\t"
      "adcq 16(%[b]), %[t2]\n\t" "adcq 24(%[b]), %[t3]\n\t"
    "sbbq %[c], %[c]\n\t"
    "addq $-1, %[w]\n\t"
    "sbbq (%[b]), %[x0]\n\t" "sbbq 8(%[b]), %[x1]\n\t"
      "sbbq 16(%[b]), %[x2]\n\t" "sbbq 24(%[b]), %[x3]\n\t"
    "sbbq %[w], %[w]\n\t"
    "movq %[t0], (%[s])\n\t" "movq %[t1], 8(%[s])\n\t"
      "movq %[t2], 16(%[s])\n\t" "movq %[t3], 24(%[s])\n\t"
    "movq %[x0], (%[d])\n\t" "movq %[x1], 8(%[d])\n\t"
      "movq %[x2], 16(%[d])\n\t" "movq %[x3], 24(%[d])\n\t"
    "leaq 32(%[a]), %[a]\n\t" "leaq 32(%[b]), %[b]\n\t"
      "leaq 32(%[s]), %[s]\n\t" "leaq 32(%[d]), %[d]\n\t"
    "decq %[k]\n\t" "jnz 1b"
    : [c] "+&r" (c), [w] "+&r" (w), [x0] "=&r" (x0), [x1] "=&r" (x1),
    [x2] "=&r" (x2), [x3] "=&r" (x3),
      [t0] "=&r" (t0), [t1] "=&r" (t1), [t2] "=&r" (t2), [t3] "=&r" (t3),
      [a] "+&r" (a), [b] "+&r" (b), [s] "+&r" (s), [d] "+&r" (d), [k] "+&r" (k)
    : : "cc", "memory");
  return (c & 2) + (w & 1);
}

#define ROW4X(J, OP) \
  "1:\n\t" \
  "mulxq (%[a]), %[l0], %[h0]\n\t" "mulxq 8(%[a]), %[l1], %[h1]\n\t" \
  J " %[c], %[l0]\n\t" "adcq %[h0], %[l1]\n\t" \
  "mulxq 16(%[a]), %[l2], %[h0]\n\t" "adcq %[h1], %[l2]\n\t" \
  "mulxq 24(%[a]), %[l3], %[c]\n\t" "adcq %[h0], %[l3]\n\t" \
  OP \
  "leaq 32(%[a]), %[a]\n\t" "leaq 32(%[r]), %[r]\n\t" \
  "decq %[k]\n\t" "jnz 1b\n\t"
#define ROW4X_AORS(op) \
  "adcq $0, %[c]\n\t" "addq $-1, %[d]\n\t" \
  op " %[l0], (%[r])\n\t" op " %[l1], 8(%[r])\n\t" op " %[l2], 16(%[r])\n\t" \
    op " %[l3], 24(%[r])\n\t" \
  "sbbq %[d], %[d]\n\t"
#define ROW4X_IO \
  : [c] "+&r" (c), [d] "+&r" (d), [l0] "=&r" (l0), [h0] "=&r" (h0), \
  [l1] "=&r" (l1), [h1] "=&r" (h1), \
    [l2] "=&r" (l2), [l3] "=&r" (l3), \
    [a] "+&r" (a), [r] "+&r" (r), [k] "+&r" (k) \
  : "d" (b) \
  : "cc", "memory"

#define BOT3(L) \
  "cmpq $2, %[m]\n\t" "jb 5f\n\t" "je 6f\n\t" \
  "clc\n\t" L("0") L("8") L("16") "leaq 24(%[a]), %[a]\n\t" \
    "leaq 24(%[r]), %[r]\n\t" "jmp 4f\n" \
  "6:\n\t" "clc\n\t" L("0") L("8") "leaq 16(%[a]), %[a]\n\t" \
    "leaq 16(%[r]), %[r]\n\t" "jmp 4f\n" \
  "5:\n\t" "clc\n\t" L("0") "leaq 8(%[a]), %[a]\n\t" "leaq 8(%[r]), %[r]\n" \
  "4:\n\t"
#define MUL_L(o) \
  "mulxq " o "(%[a]), %[l0], %[h0]\n\t" "adcq %[c], %[l0]\n\t" \
    "movq %[l0], " o "(%[r])\n\t" "movq %[h0], %[c]\n\t"
#define ADD_L(o) \
  "mulxq " o "(%[a]), %[l0], %[h0]\n\t" "adcq %[c], %[l0]\n\t" \
    "adcq $0, %[h0]\n\t" \
  "addq " o "(%[r]), %[l0]\n\t" "movq %[l0], " o "(%[r])\n\t" \
    "movq %[h0], %[c]\n\t"

#define ST_MULB(off, X, Y) \
  "mulx " off "(%[a]), %[l], %[" Y "]\n\t" "adc %[" X "], %[l]\n\t" \
    "mov %[l], " off "(%[r])\n\t"
#define MID_MULB(STN, HI) \
  __asm__ volatile(INIT_0 STN(ST_MULB) "adc %[z], %[" HI "]\n" : MID_OUT \
                   : MID_IN : "cc", "memory")
#define ST9(ST) ST8(ST) ST("64", "c", "h")
#define ST10(ST) ST9(ST) ST("72", "h", "c")
#define ST11(ST) ST10(ST) ST("80", "c", "h")
#define ST12(ST) ST11(ST) ST("88", "h", "c")
#define ST13(ST) ST12(ST) ST("96", "c", "h")
#define ST14(ST) ST13(ST) ST("104", "h", "c")
#define ST15(ST) ST14(ST) ST("112", "c", "h")
#define ST16(ST) ST15(ST) ST("120", "h", "c")
static NOINLINE limb mul_1_midb(lp r, clp a, sz n, limb b) {
  limb c, h, l, z;
  switch (n) {
  case 5: MID_MULB(ST5, "h");  return h;
  case 6: MID_MULB(ST6, "c");  return c;
  case 7: MID_MULB(ST7, "h");  return h;
  case 8: MID_MULB(ST8, "c");  return c;
  case 9: MID_MULB(ST9, "h");  return h;
  case 10: MID_MULB(ST10, "c");  return c;
  case 11: MID_MULB(ST11, "h");  return h;
  case 12: MID_MULB(ST12, "c");  return c;
  case 13: MID_MULB(ST13, "h");  return h;
  case 14: MID_MULB(ST14, "c");  return c;
  case 15: MID_MULB(ST15, "h");  return h;
  default: MID_MULB(ST16, "c");  return c;
  }
}
#undef MID_MULB
#undef ST_MULB

#define MUL1_PIPE 512
static NOINLINE limb mul_1_bmi_long(lp r, clp a, sz n, limb b) {
  limb c = 0, l0, h0, l1, h1, l2, h2, l3;
  sz k = n >> 2, m = n & 3;
  __asm__ volatile(
    "testq %[m], %[m]\n\t" "jz 4f\n\t"
    BOT3(MUL_L)
    "mulxq (%[a]), %[l0], %[h0]\n\t" "mulxq 8(%[a]), %[l1], %[h1]\n\t"
    "mulxq 16(%[a]), %[l2], %[h2]\n\t" "adcq %[c], %[l0]\n\t"
    "leaq -32(%[r]), %[r]\n\t" "jmp 3f\n"
    ".p2align 5\n"
    "2:\n\t"
    "leaq 32(%[r]), %[r]\n\t" "movq %[l0], (%[r])\n\t" "adcq %[h0], %[l1]\n\t"
    "mulxq (%[a]), %[l0], %[h0]\n\t" "movq %[l1], 8(%[r])\n\t"
      "adcq %[h1], %[l2]\n\t"
    "movq %[l2], 16(%[r])\n\t" "adcq %[h2], %[l3]\n\t"
    "mulxq 8(%[a]), %[l1], %[h1]\n\t" "adcq %[c], %[l0]\n\t"
    "mulxq 16(%[a]), %[l2], %[h2]\n\t" "movq %[l3], 24(%[r])\n"
    "3:\n\t"
    "mulxq 24(%[a]), %[l3], %[c]\n\t" "leaq 32(%[a]), %[a]\n\t"
    "decq %[k]\n\t" "jnz 2b\n\t"
    "leaq 32(%[r]), %[r]\n\t" "movq %[l0], (%[r])\n\t" "adcq %[h0], %[l1]\n\t"
    "movq %[l1], 8(%[r])\n\t" "adcq %[h1], %[l2]\n\t"
    "movq %[l2], 16(%[r])\n\t" "adcq %[h2], %[l3]\n\t"
    "movq %[l3], 24(%[r])\n\t" "adcq $0, %[c]"
    : [c] "+&r" (c), [l0] "=&r" (l0), [h0] "=&r" (h0), [l1] "=&r" (l1),
    [h1] "=&r" (h1),
      [l2] "=&r" (l2), [h2] "=&r" (h2), [l3] "=&r" (l3), [m] "+&r" (m),
      [a] "+&r" (a), [r] "+&r" (r), [k] "+&r" (k)
    : "d" (b)
    : "cc", "memory");
  return c;
}

static limb mul_1_bmi(lp r, clp a, sz n, limb b) {
  limb c = 0, l0, h0, l1;
  sz k = n >> 2, m = n & 3;
  if (n < 4) return aorsmul_1_short(r, a, n, b, 0);
  if (n == 4) return mul_1_4(r, a, b);
  if (n <= 16) return mul_1_midb(r, a, n, b);
  if (n >= MUL1_PIPE) return mul_1_bmi_long(r, a, n, b);
  __asm__ volatile(
    "testq %[m], %[m]\n\t" "jz 4f\n\t"
    BOT3(MUL_L)
    "2:\n\t"
    "mulxq (%[a]), %[l0], %[h0]\n\t" "mulxq 8(%[a]), %[l1], %[m]\n\t"
    "adcq %[c], %[l0]\n\t" "adcq %[h0], %[l1]\n\t"
    "movq %[l0], (%[r])\n\t" "movq %[l1], 8(%[r])\n\t"
    "mulxq 16(%[a]), %[l0], %[h0]\n\t" "mulxq 24(%[a]), %[l1], %[c]\n\t"
    "adcq %[m], %[l0]\n\t" "adcq %[h0], %[l1]\n\t"
    "movq %[l0], 16(%[r])\n\t" "movq %[l1], 24(%[r])\n\t"
    "leaq 32(%[a]), %[a]\n\t" "leaq 32(%[r]), %[r]\n\t"
    "decq %[k]\n\t" "jnz 2b\n\t"
    "adcq $0, %[c]"
    : [c] "+&r" (c), [l0] "=&r" (l0), [h0] "=&r" (h0), [l1] "=&r" (l1),
    [m] "+&r" (m),
      [a] "+&r" (a), [r] "+&r" (r), [k] "+&r" (k)
    : "d" (b)
    : "cc", "memory");
  return c;
}

static limb addmul_1_bmi(lp r, clp a, sz n, limb b) {
  limb c = 0, l0, h0, l1, h1, l2, l3;
  sz k = n >> 2, m = n & 3;
  if (n < 4) return aorsmul_1_short(r, a, n, b, 1);
  if (n == 4) return addmul_1_4(r, a, b);
  if (n <= 8) return addmul_1_x64(r, a, n, b);
  __asm__ volatile(
    "testq %[m], %[m]\n\t" "jz 4f\n\t"
    BOT3(ADD_L)
    "1:\n\t"
    "mulxq (%[a]), %[l0], %[h0]\n\t" "mulxq 8(%[a]), %[l1], %[h1]\n\t"
    "adcq %[c], %[l0]\n\t" "adcq %[h0], %[l1]\n\t"
    "mulxq 16(%[a]), %[l2], %[h0]\n\t" "adcq %[h1], %[l2]\n\t"
    "mulxq 24(%[a]), %[l3], %[c]\n\t" "adcq %[h0], %[l3]\n\t"
      "adcq $0, %[c]\n\t"
    "addq (%[r]), %[l0]\n\t" "adcq 8(%[r]), %[l1]\n\t"
      "adcq 16(%[r]), %[l2]\n\t" "adcq 24(%[r]), %[l3]\n\t"
    "movq %[l0], (%[r])\n\t" "movq %[l1], 8(%[r])\n\t"
      "movq %[l2], 16(%[r])\n\t" "movq %[l3], 24(%[r])\n\t"
    "leaq 32(%[a]), %[a]\n\t" "leaq 32(%[r]), %[r]\n\t"
    "decq %[k]\n\t" "jnz 1b\n\t"
    "adcq $0, %[c]"
    : [c] "+&r" (c), [l0] "=&r" (l0), [h0] "=&r" (h0), [l1] "=&r" (l1),
    [h1] "=&r" (h1),
      [l2] "=&r" (l2), [l3] "=&r" (l3), [m] "+&r" (m),
      [a] "+&r" (a), [r] "+&r" (r), [k] "+&r" (k)
    : "d" (b)
    : "cc", "memory");
  return c;
}
#undef ADD_L
#undef MUL_L
#undef BOT3

static limb submul_1_bmi(lp r, clp a, sz n, limb b) {
  limb c, d = 0, l0, h0, l1, h1, l2, l3;
  sz k = n >> 2, m = n & 3;
  if (n < 4) return aorsmul_1_short(r, a, n, b, -1);
  if (n == 4) return submul_1_4(r, a, b);
  c = 0;
  if (m) { c = aorsmul_1_short(r, a, m, b, -1);  r += m;  a += m; }
  __asm__ volatile(ROW4X("addq", ROW4X_AORS("sbbq")) ROW4X_IO);
  return c - d;
}
#undef ROW4X_IO
#undef ROW4X_AORS
#undef ROW4X
#undef TAIL1

static void sqr_diag_x64(lp r, clp a, sz n) {
  limb t, u, x0, x1, cy;
  r[0] = 0;  r[2 * n - 1] = 0;
  __asm__ volatile(
    "xorl %k[t], %k[t]\n\t" "xorl %k[cy], %k[cy]\n"
    "1:\n\t"
    "movq (%[a]), %%rax\n\t" "mulq %%rax\n\t"
    "movq (%[r]), %[x0]\n\t" "movq 8(%[r]), %[x1]\n\t"
    "movq %[x1], %[u]\n\t" "shrq $63, %[u]\n\t"
    "shldq $1, %[x0], %[x1]\n\t"
    "leaq (%[t], %[x0], 2), %[x0]\n\t"
    "movq %[u], %[t]\n\t"
    "negq %[cy]\n\t"
    "adcq %%rax, %[x0]\n\t" "adcq %%rdx, %[x1]\n\t"
    "sbbq %[cy], %[cy]\n\t"
    "movq %[x0], (%[r])\n\t" "movq %[x1], 8(%[r])\n\t"
    "leaq 8(%[a]), %[a]\n\t" "leaq 16(%[r]), %[r]\n\t"
    "decq %[n]\n\t" "jnz 1b"
    : [t] "=&r" (t), [u] "=&r" (u), [x0] "=&r" (x0), [x1] "=&r" (x1),
    [cy] "=&r" (cy),
      [a] "+&r" (a), [r] "+&r" (r), [n] "+&r" (n)
    :
    : "rax", "rdx", "cc", "memory");
}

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

#ifndef BDIV_COLS_MAX
#define BDIV_COLS_MAX 4
#endif
#define MACB(y) \
  __asm__("mulq %[yy]\n\t" "addq %%rax, %[c0]\n\t" "adcq %%rdx, %[c1]\n\t" \
          "adcq $0, %[c2]" \
  : [c0] "+r" (c0), [c1] "+r" (c1), [c2] "+r" (c2), "+a" (x) : [yy] "rm" (y) \
  : "rdx", "cc")
static void bdiv_rows_x64(lp q, lp t, sz qn, clp d, sz dn, limb dm) {
  limb c0 = 0, c1 = 0, c2 = 0, x;
  sz k, i;
  if (qn > BDIV_COLS_MAX) { an_bdiv_rows_c(q, t, qn, d, dn, dm);  return; }
  for (k = 0; k < qn; k++) {
    __asm__("addq %[tk], %[c0]\n\t" "adcq $0, %[c1]\n\t" "adcq $0, %[c2]"
            : [c0] "+r" (c0), [c1] "+r" (c1), [c2] "+r" (c2) : [tk] "rm" (t[k])
            : "cc");
    for (i = k < dn ? 0 : k - dn + 1; i < k; i++) { x = q[i];  MACB(d[k - i]); }
    x = c0 * dm;
    q[k] = x;
    MACB(d[0]);
    c0 = c1;  c1 = c2;  c2 = 0;
  }
  Fk(qn, q[k] = ~q[k]);
  an_add_1(q, q, qn, 1);
}
#undef MACB

#define SMALL_MAX 8
#define SQR_COLS_MAX 32
#define COLS_MAX 20
#define MAC(y) \
  __asm__("mulq %[yy]\n\t" "addq %%rax, %[c0]\n\t" "adcq %%rdx, %[c1]\n\t" \
          "adcq $0, %[c2]" \
  : [c0] "+r" (c0), [c1] "+r" (c1), [c2] "+r" (c2), "+a" (x) : [yy] "rm" (y) \
  : "rdx", "cc")

static INLINE void mul_cols(lp r, clp a, sz an, clp b, sz bn) {
  limb c0 = 0, c1 = 0, c2 = 0, x;
  sz k, i;
#pragma GCC unroll 64
  for (k = 0; k < an + bn - 1; k++) {
#pragma GCC unroll 32
    for (i = k < bn ? 0 : k - bn + 1; i <= MIN(k, an - 1); i++) {
      x = a[i];  MAC(b[k - i]);
    }
    r[k] = c0;  c0 = c1;  c1 = c2;  c2 = 0;
  }
  r[an + bn - 1] = c0;
}

#define MUL_COLSB(BN) \
static void mul_colsb##BN(lp r, clp a, sz an, clp b) { \
  limb c0 = 0, c1 = 0, c2 = 0, x; \
  sz k, i, j; \
  _Pragma("GCC unroll 16") \
  for (k = 0; k < BN - 1; k++) { \
    _Pragma("GCC unroll 16") \
    for (i = 0; i <= k; i++) { x = a[k - i];  MAC(b[i]); } \
    r[k] = c0;  c0 = c1;  c1 = c2;  c2 = 0; \
  } \
  for (; k < an; k++) { \
    _Pragma("GCC unroll 16") \
    for (i = 0; i < BN; i++) { x = a[k - i];  MAC(b[i]); } \
    r[k] = c0;  c0 = c1;  c1 = c2;  c2 = 0; \
  } \
  _Pragma("GCC unroll 16") \
  for (i = 1; i < BN; i++) { \
    _Pragma("GCC unroll 16") \
    for (j = i; j < BN; j++) { x = a[an - 1 - j + i];  MAC(b[j]); } \
    r[an - 1 + i] = c0;  c0 = c1;  c1 = c2;  c2 = 0; \
  } \
  r[an + BN - 1] = c0; \
}

MUL_COLSB(2) MUL_COLSB(3) MUL_COLSB(4) MUL_COLSB(5) MUL_COLSB(6) MUL_COLSB(7)
MUL_COLSB(8)
MUL_COLSB(9) MUL_COLSB(10) MUL_COLSB(11) MUL_COLSB(12)
#undef MUL_COLSB
#undef MAC
typedef void (* colsb_fn)(lp r, clp a, sz an, clp b);
static const colsb_fn mul_colsb[13] = {
  0, 0, mul_colsb2, mul_colsb3, mul_colsb4, mul_colsb5, mul_colsb6, mul_colsb7,
  mul_colsb8,
  mul_colsb9, mul_colsb10, mul_colsb11, mul_colsb12 };

#define MACD(y) \
  __asm__("mulq %[yy]\n\t" "addq %%rax, %[c0]\n\t" "adcq %%rdx, %[c1]\n\t" \
          "adcq $0, %[c2]" \
  : [c0] "+r" (d0), [c1] "+r" (d1), [c2] "+r" (d2), "+a" (x) : [yy] "rm" (y) \
  : "rdx", "cc")
#define MAC(y) \
  __asm__("mulq %[yy]\n\t" "addq %%rax, %[c0]\n\t" "adcq %%rdx, %[c1]\n\t" \
          "adcq $0, %[c2]" \
  : [c0] "+r" (c0), [c1] "+r" (c1), [c2] "+r" (c2), "+a" (x) : [yy] "rm" (y) \
  : "rdx", "cc")
static INLINE void sqr_cols(lp r, clp a, sz n) {
  limb c0 = 0, c1 = 0, c2 = 0, d0, d1, d2, x;
  sz k, i;
#pragma GCC unroll 64
  for (k = 0; k < 2 * n - 1; k++) {
    d0 = 0;  d1 = 0;  d2 = 0;
#pragma GCC unroll 32
    for (i = k < n ? 0 : k - n + 1; i < k - i; i++) {
      x = a[i];  MACD(a[k - i]);
    }
    __asm__("addq %[d0], %[d0]\n\t" "adcq %[d1], %[d1]\n\t"
            "adcq %[d2], %[d2]\n\t"
            "addq %[d0], %[c0]\n\t" "adcq %[d1], %[c1]\n\t" "adcq %[d2], %[c2]"
            : [c0] "+r" (c0), [c1] "+r" (c1), [c2] "+r" (c2), [d0] "+r" (d0),
            [d1] "+r" (d1), [d2] "+r" (d2) : : "cc");
    if (!(k & 1)) { x = a[k / 2];  MAC(a[k / 2]); }
    r[k] = c0;  c0 = c1;  c1 = c2;  c2 = 0;
  }
  r[2 * n - 1] = c0;
}
#undef MAC
#undef MACD

#define AC(c, x, y, o) \
  ((c) = _addcarry_u64((c), (x), (y), (unsigned long long *) &(o)))

static INLINE void sqr_34(lp r, clp a, sz n) {
  dlimb p;
  limb t1, t2, t3, t4, t5, t6 = 0, t7 = 0, h;
  unsigned char f = 0;
  p = (dlimb) a[0] * a[1];  t1 = (limb) p;  t2 = (limb) (p >> LB);
  p = (dlimb) a[0] * a[2] + t2;  t2 = (limb) p;  t3 = (limb) (p >> LB);
  if (n == 3) {
    p = (dlimb) a[1] * a[2] + t3;  t3 = (limb) p;  t4 = (limb) (p >> LB);
    AC(f, t1, t1, t1);  AC(f, t2, t2, t2);  AC(f, t3, t3, t3);
    AC(f, t4, t4, t4);  t5 = f;
  } else {
    p = (dlimb) a[0] * a[3] + t3;  t3 = (limb) p;  t4 = (limb) (p >> LB);
    p = (dlimb) a[1] * a[2] + t3;  t3 = (limb) p;  h = (limb) (p >> LB);
    p = (dlimb) a[1] * a[3] + t4 + h;  t4 = (limb) p;  t5 = (limb) (p >> LB);
    p = (dlimb) a[2] * a[3] + t5;  t5 = (limb) p;  t6 = (limb) (p >> LB);
    AC(f, t1, t1, t1);  AC(f, t2, t2, t2);  AC(f, t3, t3, t3);
    AC(f, t4, t4, t4);
    AC(f, t5, t5, t5);  AC(f, t6, t6, t6);  t7 = f;
  }
  p = (dlimb) a[0] * a[0];  r[0] = (limb) p;  h = (limb) (p >> LB);  f = 0;
  AC(f, h, t1, r[1]);
  p = (dlimb) a[1] * a[1];  AC(f, (limb) p, t2, r[2]);
  AC(f, (limb) (p >> LB), t3, r[3]);
  p = (dlimb) a[2] * a[2];  AC(f, (limb) p, t4, r[4]);
  AC(f, (limb) (p >> LB), t5, r[5]);
  if (n == 4) {
    p = (dlimb) a[3] * a[3];  AC(f, (limb) p, t6, r[6]);
    AC(f, (limb) (p >> LB), t7, r[7]);
  }
}

static INLINE void sqr_rows(lp r, clp a, sz n) {
  limb t[16], d[16], c = 0;
  dlimb p;
  unsigned char f = 0;
  sz i, j;
  if (n == 3 || n == 4) { sqr_34(r, a, n);  return; }
#pragma GCC unroll 8
  for (j = 1; j < n; j++) {
    p = (dlimb) a[0] * a[j] + c;  t[j] = (limb) p;  c = (limb) (p >> LB);
  }
  t[n] = c;
#pragma GCC unroll 8
  for (i = 1; i + 1 < n; i++) {
    c = 0;
#pragma GCC unroll 8
    for (j = i + 1; j < n; j++) {
      p = (dlimb) a[i] * a[j] + t[i + j] + c;  t[i + j] = (limb) p;
      c = (limb) (p >> LB);
    }
    t[i + n] = c;
  }
#pragma GCC unroll 16
  for (i = 1; i < 2 * n - 1; i++) AC(f, t[i], t[i], t[i]);
  t[2 * n - 1] = f;
#pragma GCC unroll 8
  for (i = 0; i < n; i++) {
    p = (dlimb) a[i] * a[i];  d[2 * i] = (limb) p;
    d[2 * i + 1] = (limb) (p >> LB);
  }
  r[0] = d[0];  f = 0;
#pragma GCC unroll 16
  for (i = 1; i < 2 * n; i++) AC(f, d[i], t[i], r[i]);
}
#undef AC

#define MC(N, M) case M: if (N >= M) mul_cols(r, a, N, b, M);  return;
#define SQR(N) \
  static void sqr_s##N(lp r, clp a, sz n) { (void) n;  sqr_cols(r, a, N); }
#define SQR_ROWS(N) \
  static void sqr_s##N(lp r, clp a, sz n) { (void) n;  sqr_rows(r, a, N); }
#define SMALL_R(N) \
  static void mul_s##N(lp r, clp a, sz an, clp b, sz bn) { \
    (void) an; \
    switch (bn) { \
      MC(N, 1) MC(N, 2) MC(N, 3) MC(N, 4) MC(N, 5) MC(N, 6) MC(N, 7) MC(N, 8) \
    } \
  } \
  SQR_ROWS(N)
SMALL_R(2) SMALL_R(3) SMALL_R(4) SMALL_R(5) SMALL_R(6) SMALL_R(7) SMALL_R(8)
SQR(9) SQR(10) SQR(11) SQR(12) SQR(13) SQR(14) SQR(15) SQR(16) SQR(17) SQR(18)
SQR(19) SQR(20)
SQR(21) SQR(22) SQR(23) SQR(24) SQR(25) SQR(26) SQR(27) SQR(28) SQR(29) SQR(30)
SQR(31) SQR(32)
#undef SQR
#undef SQR_ROWS
#undef SMALL_R
#undef MC
static const an_mulbc_fn mul_small[SMALL_MAX + 1] =
    { 0, 0, mul_s2, mul_s3, mul_s4, mul_s5, mul_s6, mul_s7, mul_s8 };

#define COLS(N) \
  static void mul_c##N(lp r, clp a, clp b) { mul_cols(r, a, N, b, N); }
COLS(9) COLS(10) COLS(11) COLS(12) COLS(13) COLS(14) COLS(15) COLS(16)
COLS(17) COLS(18) COLS(19) COLS(20)
#undef COLS
typedef void (* cols_fn)(lp r, clp a, clp b);
static const cols_fn mul_cols_tab[COLS_MAX - SMALL_MAX] = {
  mul_c9, mul_c10, mul_c11, mul_c12, mul_c13, mul_c14, mul_c15, mul_c16,
  mul_c17, mul_c18, mul_c19, mul_c20 };

#define REDC_ROWS_MAX 8
static INLINE void redc_rows(lp t, clp m, sz n, limb minv) {
  sz i, j;
#pragma GCC unroll 8
  for (j = 0; j < n; j++) {
    limb q = t[j] * minv, c = 0;
    dlimb p;
#pragma GCC unroll 8
    for (i = 0; i < n; i++) {
      p = (dlimb) m[i] * q + t[j + i] + c;  t[j + i] = (limb) p;
      c = (limb) (p >> LB);
    }
    t[j] = c;
  }
}
#define RR(N) \
  static void redc_r##N(lp t, clp m, limb minv) { redc_rows(t, m, N, minv); }
RR(2) RR(3) RR(4) RR(5) RR(6) RR(7) RR(8)
#undef RR
static void (* const redc_tab[REDC_ROWS_MAX + 1])(lp, clp, limb) = {
  0, 0, redc_r2, redc_r3, redc_r4, redc_r5, redc_r6, redc_r7, redc_r8 };

static void redc_x64(lp r, lp t, clp m, sz n, limb minv) {
  if (n < 2 || n > REDC_ROWS_MAX) { an_redc_c(r, t, m, n, minv);  return; }
  redc_tab[n](t, m, minv);
  if (an_add_n_few(r, t + n, t, n) || an_cmp(r, m, n) >= 0)
    an_sub_n_few(r, r, m, n);
}

static void redcl_x64(lp r, lp t, clp m, sz n, limb minv) {
  if (n < 2 || n > REDC_ROWS_MAX) { an_redcl_c(r, t, m, n, minv);  return; }
  redc_tab[n](t, m, minv);
  if (an_add_n_few(r, t + n, t, n)) an_sub_n_few(r, r, m, n);
}

#define MPOW_MAX 16
#define MACX(x0, y, c0, c1, c2) do { limb x_ = (x0); \
    __asm__("mulq %[yy]\n\t" "addq %%rax, %[a0]\n\t" "adcq %%rdx, %[a1]\n\t" \
            "adcq $0, %[a2]" \
      : [a0] "+r" (c0), [a1] "+r" (c1), [a2] "+r" (c2), "+a" (x_) \
      : [yy] "rm" (y) : "rdx", "cc"); } while (0)

#if defined(__has_builtin) && ULONG_MAX == UINT64_MAX
#if __has_builtin(__builtin_subcl)
#define SUBC(a, b, c, o) __builtin_subcl((a), (b), (c), (o))
#endif
#endif
#ifndef SUBC
static INLINE limb subc(limb a, limb b, limb c, limb * o) {
  limb d = a - b;
  *o = (a < b) | (d < c);
  return d - c;
}
#define SUBC(a, b, c, o) subc((a), (b), (c), (o))
#endif

static INLINE void mmul_cols(lp r, clp a, clp b, clp m, limb minv, sz n,
                             int sq) {
  limb c0 = 0, c1 = 0, c2 = 0, q[MPOW_MAX], t[MPOW_MAX], u[MPOW_MAX], d0, d1,
     d2, w = 0;
  sz k, i;
#pragma GCC unroll 32
  for (k = 0; k < 2 * n - 1; k++) {
    sz lo = k < n ? 0 : k - n + 1, hi = k < n ? k : n - 1;
    if (sq) {
      d0 = 0;  d1 = 0;  d2 = 0;
#pragma GCC unroll 16
      for (i = lo; i < k - i; i++) MACX(a[i], a[k - i], d0, d1, d2);
      __asm__("addq %[d0], %[d0]\n\t" "adcq %[d1], %[d1]\n\t"
              "adcq %[d2], %[d2]\n\t"
              "addq %[d0], %[c0]\n\t" "adcq %[d1], %[c1]\n\t"
                "adcq %[d2], %[c2]"
              : [c0] "+r" (c0), [c1] "+r" (c1), [c2] "+r" (c2), [d0] "+r" (d0),
              [d1] "+r" (d1), [d2] "+r" (d2) : : "cc");
      if (!(k & 1)) MACX(a[k / 2], a[k / 2], c0, c1, c2);
    } else {
#pragma GCC unroll 16
      for (i = lo; i <= hi; i++) MACX(a[i], b[k - i], c0, c1, c2);
    }
#pragma GCC unroll 16
    for (i = lo; i <= hi && i < k; i++) MACX(q[i], m[k - i], c0, c1, c2);
    if (k < n) { q[k] = c0 * minv;  MACX(q[k], m[0], c0, c1, c2); }
    else t[k - n] = c0;
    c0 = c1;  c1 = c2;  c2 = 0;
  }
  t[n - 1] = c0;
#pragma GCC unroll 16
  for (i = 0; i < n; i++) u[i] = SUBC(t[i], m[i], w, &w);
  w = w > c1;
#pragma GCC unroll 16
  for (i = 0; i < n; i++) r[i] = w ? t[i] : u[i];
}
#undef MACX

typedef void (* mmul_fn)(lp r, clp a, clp b, clp m, limb minv);
#define MM(N) \
  static void mmul_##N(lp r, clp a, clp b, clp m, limb minv) { \
    mmul_cols(r, a, b, m, minv, N, 0); \
  } \
  static void msqr_##N(lp r, clp a, clp b, clp m, limb minv) { \
    (void) b;  mmul_cols(r, a, a, m, minv, N, 1); \
  }
MM(3) MM(4) MM(5) MM(6) MM(7) MM(8) MM(9) MM(10) MM(11) MM(12) MM(13) MM(14)
MM(15) MM(16)
#undef MM
static const mmul_fn mmul_tab[MPOW_MAX + 1] =
    { 0, 0, 0, mmul_3, mmul_4, mmul_5, mmul_6, mmul_7, mmul_8,
  mmul_9, mmul_10, mmul_11, mmul_12, mmul_13, mmul_14, mmul_15, mmul_16 };
static const mmul_fn msqr_tab[MPOW_MAX + 1] =
    { 0, 0, 0, msqr_3, msqr_4, msqr_5, msqr_6, msqr_7, msqr_8,
  msqr_9, msqr_10, msqr_11, msqr_12, msqr_13, msqr_14, msqr_15, msqr_16 };

static void mpow_n(lp r, clp b, sz bn, clp e, sz en, clp m, sz n) {
  mmul_fn mm = mmul_tab[n], ms = msqr_tab[n];
  limb minv = -arb_binv(m[0]), x[MPOW_MAX], num[2 * MPOW_MAX], q[MPOW_MAX + 1],
     one[MPOW_MAX];
  limb tab[64 * MPOW_MAX];
  u64 ebits = (u64) en * LB - (u64) arb_clz(e[en - 1]), pos = ebits;
  int w = MIN(an_win_bits(ebits), 7), first = 1, i;
  sz tsz = (sz) 1 << (w - 1);
  an_zero(num, n);  an_copy(num + n, b, bn);
  an_tdiv_qr(q, tab, num, bn + n, m, n);
  if (tsz > 1) {
    ms(x, tab, tab, m, minv);
    for (i = 1; i < (int) tsz; i++)
      mm(tab + i * n, tab + (i - 1) * n, x, m, minv);
  }
  while (pos > 0) {
    int k, z;
    limb v;
    if (!an_ebits(e, en, pos - 1, 1)) {
      ms(x, x, x, m, minv);  pos--;  continue;
    }
    k = (int) MIN((u64) w, pos);
    v = an_ebits(e, en, pos - (u64) k, k);
    z = arb_ctz(v);
    v >>= z;  k -= z;
    if (first) { an_copy(x, tab + (v >> 1) * n, n);  first = 0; }
    else {
      Fi(k, ms(x, x, x, m, minv));
      mm(x, x, tab + (v >> 1) * n, m, minv);
    }
    pos -= (u64) k;
  }
  an_zero(one, n);  one[0] = 1;
  mm(r, x, one, m, minv);
}

static void mmul_x64(lp r, clp a, clp b, clp m, sz n, limb minv, lp t) {
  if (n < 3 || n > MPOW_MAX) an_mmul_c(r, a, b, m, n, minv, t);
  else if (a == b) msqr_tab[n](r, a, a, m, minv);
  else mmul_tab[n](r, a, b, m, minv);
}

static void powm_odd_x64(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn) {
  if (mn <= MPOW_MAX) mpow_n(r, b, bn, e, en, m, mn);
  else an_powm_odd_c(r, b, bn, e, en, m, mn);
}

static void mul_bc_x64(lp r, clp a, sz an, clp b, sz bn) {
  sz j;
  if (an <= SMALL_MAX) {
    if (an == 1) UMUL(r[1], r[0], a[0], b[0]);
    else mul_small[an](r, a, an, b, bn);
    return;
  }
  if (an == bn && an <= COLS_MAX) {
    mul_cols_tab[an - SMALL_MAX - 1](r, a, b);  return;
  }
  if (bn >= 2 && bn <= 12 && an <= (bn == 2 ? 10 : bn == 3 ? 14 : 28)) {
    mul_colsb[bn](r, a, an, b);  return;
  }
  r[an] = an_mul_1(r, a, an, b[0]);
  for (j = 1; j < bn; j++) r[an + j] = an_addmul_1(r + j, a, an, b[j]);
}

static void mul_bc_bmi(lp r, clp a, sz an, clp b, sz bn) {
  sz j;
  if (an <= SMALL_MAX) {
    if (an == 1) UMUL(r[1], r[0], a[0], b[0]);
    else mul_small[an](r, a, an, b, bn);
    return;
  }
  if (an == bn && an <= COLS_MAX) {
    mul_cols_tab[an - SMALL_MAX - 1](r, a, b);  return;
  }
  if (an <= 24 && bn >= 4 && bn <= 12) { mul_colsb[bn](r, a, an, b);  return; }
  r[an] = an_mul_1(r, a, an, b[0]);
  for (j = 1; j < bn; j++) r[an + j] = an_addmul_1(r + j, a, an, b[j]);
}

static const an_sqrbc_fn sqr_small[SQR_COLS_MAX + 1] = {
  0, 0, sqr_s2, sqr_s3, sqr_s4, sqr_s5, sqr_s6, sqr_s7, sqr_s8,
  sqr_s9, sqr_s10, sqr_s11, sqr_s12, sqr_s13, sqr_s14, sqr_s15, sqr_s16,
  sqr_s17, sqr_s18, sqr_s19, sqr_s20, sqr_s21, sqr_s22, sqr_s23, sqr_s24,
  sqr_s25, sqr_s26, sqr_s27, sqr_s28, sqr_s29, sqr_s30, sqr_s31, sqr_s32 };

static void sqr_bc_x64(lp r, clp a, sz n) {
  sz i;
  if (n == 1) { UMUL(r[1], r[0], a[0], a[0]);  return; }
  if (n <= SQR_COLS_MAX) { sqr_small[n](r, a, n);  return; }
  r[n] = mul_1_x64(r + 1, a + 1, n - 1, a[0]);
  for (i = 1; i + 1 < n; i++)
    r[n + i] = addmul_1_x64(r + 2 * i + 1, a + i + 1, n - i - 1, a[i]);
  sqr_diag_x64(r, a, n);
}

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
  k->divrem_1 = divrem_1_x64;  k->mod_1 = mod_1_x64;
  if (arb_cpu_flags() & CPU_POPCNT) {
    k->popcount = an_popcount_x64;  k->hamdist = hamdist_x64;
  }
  k->mul_1 = mul_1_x64;  k->addmul_1 = addmul_1_x64;
  k->submul_1 = submul_1_x64;
  k->mul_bc = mul_bc_x64;  k->sqr_bc = sqr_bc_x64;
  k->sumdiff_n = sumdiff_n_x64;
  k->bdiv_rows = bdiv_rows_x64;
  k->redc = redc_x64;  k->redcl = redcl_x64;  k->powm_odd = powm_odd_x64;
  k->mmul = mmul_x64;
  k->lshift = lshift_x64;  k->rshift = rshift_x64;
  k->mul2 = 18;  k->sqr2 = 30;  k->mul3 = 110;  k->sqr3 = 130;  k->mul4 = 240;
  k->mulfft = 2700;  k->sqrfft = 2400;
  k->mul8 = 650;  k->sqr8 = 800;
  { sz i;  for (i = 2; i <= SMALL_MAX; i++) k->mul_tab[i] = mul_small[i];
           for (i = 2; i <= AN_SQR_TAB; i++) k->sqr_tab[i] = sqr_small[i]; }
  k->redc_n = 72;  k->div_dc = 24;  k->div_mu = 2000;  k->div_muh = 5000;
  k->divq_sb = 100;  k->bdiv_dc = 160;
  k->aors_mid = (sz) 1 << 40;
  k->sb_comp = (sz) 1 << 40;
  if (arb_cpu_tier() >= CPU_AVX2) {
    k->mul_1 = mul_1_bmi;  k->addmul_1 = addmul_1_bmi;
    k->submul_1 = submul_1_bmi;
    k->bdiv_rows = an_bdiv_rows_c;  k->mul_bc = mul_bc_bmi;
    k->div_dc = 32;  k->divq_sb = 150;  k->bdiv_dc = 250;  k->sb_comp = 10;
  }
  if (arb_cpu_tier() >= CPU_AVX2 && (arb_cpu_flags() & CPU_ADX)) {
    k->mul_1 = mul_1_adx;  k->addmul_1 = addmul_1_adx;
    k->submul_1 = submul_1_adx;
    k->mul_bc = an_mul_bc_adx;  k->sqr_bc = an_sqr_bc_adx;
    k->bdiv_rows = bdiv_rows_adx;  k->redc = redc_adx;  k->redcl = redcl_adx;
    k->powm_odd = an_powm_odd_c;  k->mmul = an_mmul_c;
    k->mat22 = mat22_adx;  k->mat22a = mat22a_adx;
    memcpy(k->mul_tab, mul_tab_adx, sizeof k->mul_tab);
    memcpy(k->sqr_tab, sqr_tab_adx, sizeof k->sqr_tab);
    k->mul2 = 22;  k->mul3 = 128;  k->mul4 = 224;
    k->sqr2 = 33;  k->sqr3 = 150;  k->sqr4 = 350;
    k->div_dc = 18;  k->divq_sb = 100;  k->sb_comp = 6;
  }
}

typedef char an_mul_tab_size[MUL_SMALL_MAX >= AN_MUL_TAB ? 1 : -1];
typedef char an_sqr_tab_size[SQR_SMALL_MAX >= AN_SQR_TAB &&
                             MUL_SMALL_MAX >= SQR_SMALL_MAX ? 1 : -1];

#else

void an_kern_x64(an_kern * k) { (void) k; }

#endif

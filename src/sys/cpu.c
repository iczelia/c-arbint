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

#include "sys/cpu.h"
#include <stdlib.h>
#include <string.h>

#if ARB_X64
#include <cpuid.h>

static u32 probe(void) {
  unsigned a, b, c, d, lo, hi, maxl, f = 0;
  int os_ymm = 0, os_zmm = 0;
  if (!__get_cpuid(0, &maxl, &b, &c, &d)) return 0;
  if (!__get_cpuid(1, &a, &b, &c, &d)) return 0;
  if (c >> 27 & 1) {
    __asm__ volatile ("xgetbv" : "=a" (lo), "=d" (hi) : "c" (0));
    os_ymm = (lo & 6) == 6;
    os_zmm = (lo & 0xE6) == 0xE6;
  }
  if (os_ymm && (c >> 12 & 1)) f |= CPU_FMA;
  if (c >> 23 & 1) f |= CPU_POPCNT;
  if (maxl >= 7 && __get_cpuid_count(7, 0, &a, &b, &c, &d)) {
    if (b >> 8 & 1) f |= CPU_BMI2;
    if (b >> 19 & 1) f |= CPU_ADX;
    if (os_ymm && (b >> 5 & 1)) f |= CPU_AVX2F;
    if (os_zmm && (b >> 16 & 1)) {
      f |= CPU_AVX512F;
      if (b >> 30 & 1) f |= CPU_AVX512BW;
      if (b >> 31 & 1) f |= CPU_AVX512VL;
      if (b >> 17 & 1) f |= CPU_AVX512DQ;
      if (b >> 21 & 1) f |= CPU_IFMA;
      if (c >> 6 & 1) f |= CPU_VBMI2;
      if (c >> 14 & 1) f |= CPU_VPOPCNT;
    }
  }
  if (__get_cpuid(0x80000001u, &a, &b, &c, &d) && (c >> 5 & 1)) f |= CPU_LZCNT;
  return f;
}
#else
static u32 probe(void) { return 0; }
#endif

static int decided;
static u32 flags;

static void decide(void) {
  if (decided) return;
  flags = probe();
  decided = 1;
}

u32 arb_cpu_flags(void) { decide();  return flags; }

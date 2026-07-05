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

#ifndef ARB_CPU_H
#define ARB_CPU_H

#include "sys/common.h"

enum { CPU_GENERIC = 0, CPU_X64 = 1, CPU_AVX2 = 2, CPU_AVX512 = 3 };

#define CPU_BMI2    0x001u
#define CPU_ADX     0x002u
#define CPU_AVX2F   0x004u
#define CPU_AVX512F 0x008u
#define CPU_AVX512BW 0x010u
#define CPU_AVX512VL 0x020u
#define CPU_AVX512DQ 0x040u
#define CPU_IFMA    0x080u
#define CPU_VBMI2   0x100u
#define CPU_VPOPCNT 0x200u
#define CPU_LZCNT   0x400u
#define CPU_FMA     0x800u
#define CPU_POPCNT  0x1000u

u32 arb_cpu_flags(void);
int arb_cpu_tier(void);
const char * arb_cpu_tier_name(int tier);

#endif

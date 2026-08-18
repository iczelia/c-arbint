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

void an_kern_x64(an_kern * k) {
  k->add_n = an_add_n_x64;  k->sub_n = an_sub_n_x64;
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

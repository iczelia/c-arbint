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

void an_kern_x64(an_kern * k) {
  k->add_n = an_add_n_x64;  k->sub_n = an_sub_n_x64;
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

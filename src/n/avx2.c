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
#include <immintrin.h>

#if LB == 64

static void copy_avx2(lp r, clp a, sz n) {
  __m256i x, y;
  sz i;
  if ((uintptr_t) r - (uintptr_t) a >= n * sizeof (limb)) {
    if ((n > 16 || AN_PAGES(r, n)) && ((uintptr_t) r & 31)) {
      sz k = (sz) ((-(uintptr_t) r & 31) / sizeof (limb));
      Fi(k, r[i] = a[i]);
      r += k;  a += k;  n -= k;
    }
    for (i = 0; i + 8 <= n; i += 8) {
      x = _mm256_loadu_si256((const __m256i *) (a + i));
      y = _mm256_loadu_si256((const __m256i *) (a + i + 4));
      _mm256_storeu_si256((__m256i *) (r + i), x);
      _mm256_storeu_si256((__m256i *) (r + i + 4), y);
    }
    if (i + 4 <= n) {
      x = _mm256_loadu_si256((const __m256i *) (a + i));
      _mm256_storeu_si256((__m256i *) (r + i), x);  i += 4;
    }
    if (i < n && n >= 4 && (uintptr_t) a - (uintptr_t) r >= n * sizeof (limb) &&
        !AN_PAGES(r + n - 4, 4)) {
      x = _mm256_loadu_si256((const __m256i *) (a + n - 4));
      _mm256_storeu_si256((__m256i *) (r + n - 4), x);
      return;
    }
    for (; i < n; i++) r[i] = a[i];
    return;
  }
  if (AN_PAGES(r, n))
    while (n && ((uintptr_t) (r + n) & 31)) { n--;  r[n] = a[n]; }
  for (i = n; i >= 8; ) {
    i -= 8;
    x = _mm256_loadu_si256((const __m256i *) (a + i));
    y = _mm256_loadu_si256((const __m256i *) (a + i + 4));
    _mm256_storeu_si256((__m256i *) (r + i), x);
    _mm256_storeu_si256((__m256i *) (r + i + 4), y);
  }
  if (i >= 4) {
    i -= 4;  x = _mm256_loadu_si256((const __m256i *) (a + i));
    _mm256_storeu_si256((__m256i *) (r + i), x);
  }
  while (i) { i--;  r[i] = a[i]; }
}

static int cmp_avx2(clp a, clp b, sz n) {
  __m256i e0, e1;
  unsigned m;
  sz i;
  if (a[n - 1] != b[n - 1]) return a[n - 1] > b[n - 1] ? 1 : -1;
  for (; n >= 8; n -= 8) {
    e0 = _mm256_cmpeq_epi64(_mm256_loadu_si256((const __m256i *) (a + n - 4)),
                            _mm256_loadu_si256((const __m256i *) (b + n - 4)));
    e1 = _mm256_cmpeq_epi64(_mm256_loadu_si256((const __m256i *) (a + n - 8)),
                            _mm256_loadu_si256((const __m256i *) (b + n - 8)));
    if ((unsigned) _mm256_movemask_epi8(_mm256_and_si256(e0, e1)) !=
        0xffffffffu) {
      m = ~(unsigned) _mm256_movemask_pd(_mm256_castsi256_pd(e0)) & 15;
      i = n - 4;
      if (!m) {
        m = ~(unsigned) _mm256_movemask_pd(_mm256_castsi256_pd(e1)) & 15;
        i = n - 8;
      }
      i += (sz) (LB - 1 - arb_clz((limb) m));
      return a[i] > b[i] ? 1 : -1;
    }
  }
  return an_cmp_s(a, b, n);
}

void an_kern_avx2(an_kern * k) {
  k->copy = copy_avx2;  k->cmp = cmp_avx2;
}

#else

void an_kern_avx2(an_kern * k) { (void) k; }

#endif

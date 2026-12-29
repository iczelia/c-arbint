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

#include "z/z.h"
#include <stdarg.h>

static sz z_cap(sz n) {
  if (n > Z_MAXN) arb_fatal("number too large");
  return n;
}

void z_realloc(az_ptr x, sz n) {
  sz c = MIN(MAX(z_cap(n), (sz) x->cap + (sz) x->cap / 2), Z_MAXN);
  if (c < 4) c = 4;
  x->d = (lp) arb_realloc(x->d, x->cap * sizeof (limb), c * sizeof (limb));
  x->cap = (uint32_t) c;
}

lp z_fresh(az_ptr x, sz n) {
  sz c = MAX(z_cap(n), 4);
  if (x->d) arb_free(x->d, x->cap * sizeof (limb));
  x->d = arb_alloc_limbs(c);
  x->cap = (uint32_t) c;
  return x->d;
}

void az_init(az_ptr x) { x->d = NULL;  x->n = 0;  x->cap = 0; }

void az_inits(az_ptr x, ...) {
  va_list ap;
  va_start(ap, x);
  while (x) { az_init(x);  x = va_arg(ap, az_ptr); }
  va_end(ap);
}

void az_init2(az_ptr x, size_t bits) {
  sz n = z_cap((sz) ((bits + LB - 1) / LB));
  az_init(x);
  if (n) { x->d = arb_alloc_limbs(n);  x->cap = (uint32_t) n; }
}

void az_clear(az_ptr x) {
  if (x->d) arb_free(x->d, x->cap * sizeof (limb));
  x->d = NULL;  x->n = 0;  x->cap = 0;
}

void az_clears(az_ptr x, ...) {
  va_list ap;
  va_start(ap, x);
  while (x) { az_clear(x);  x = va_arg(ap, az_ptr); }
  va_end(ap);
}

void az_reserve(az_ptr x, size_t limbs) {
  if (x->cap < limbs) {
    z_cap((sz) limbs);
    x->d = (lp) arb_realloc(x->d, x->cap * sizeof (limb),
                            limbs * sizeof (limb));
    x->cap = (uint32_t) limbs;
  }
}

void az_shrink(az_ptr x) {
  sz n = ZN(x);
  if (!n) { az_clear(x);  return; }
  if (x->cap > (size_t) n) {
    x->d = (lp) arb_realloc(x->d, x->cap * sizeof (limb),
                            (sz) n * sizeof (limb));
    x->cap = (uint32_t) n;
  }
}

void az_swap(az_ptr a, az_ptr b) {
  az_struct t = *a;
  *a = *b;  *b = t;
}

const char * az_version(void) { return ARB_VERSION; }

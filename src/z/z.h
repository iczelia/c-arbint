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

#ifndef ARB_Z_H
#define ARB_Z_H

#include "n/n.h"
#if ARB_X64
#include <emmintrin.h>
#endif

#define ZN(x) ((sz) ((x)->n < 0 ? -(x)->n : (x)->n))
#define ZNEG(x) ((x)->n < 0)

void z_realloc(az_ptr x, sz n);
lp z_fresh(az_ptr x, sz n);

/*  Keeps the contents.  */
static INLINE lp z_need(az_ptr x, sz n) {
  if (UNLIKELY(x->cap < (size_t) n)) z_realloc(x, n);
  return x->d;
}

/*  Does not keep the contents.  */
static INLINE lp z_room(az_ptr x, sz n) {
  if (UNLIKELY(x->cap < (size_t) n)) return z_fresh(x, n);
  return x->d;
}

#endif

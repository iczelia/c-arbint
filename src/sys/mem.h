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

#ifndef ARB_MEM_H
#define ARB_MEM_H

#include "sys/common.h"

extern az_alloc_fn arb_alloc_fn;
extern az_realloc_fn arb_realloc_fn;
extern az_free_fn arb_free_fn;

void * arb_alloc(sz n);
void * arb_realloc(void * p, sz old_n, sz new_n);
void arb_free(void * p, sz n);
#define arb_alloc_limbs(n) ((lp) arb_alloc((n) * sizeof (limb)))
#define arb_free_limbs(p, n) arb_free((p), (n) * sizeof (limb))

#endif

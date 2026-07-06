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

#ifndef ARB_N_H
#define ARB_N_H

#include "sys/common.h"
#include "sys/mem.h"

typedef limb (* an_aors_fn)(lp r, clp a, clp b, sz n);

/*  add_n, sub_n: r may be a or b.  */
typedef struct {
  an_aors_fn add_n, sub_n;
  int tier;
} an_kern;

extern an_kern an_k;
void an_init(void);
void an_kern_generic(an_kern * k);
const char * an_kern_name(void);

#define an_add_n(r, a, b, n) an_k.add_n((r), (a), (b), (n))
#define an_sub_n(r, a, b, n) an_k.sub_n((r), (a), (b), (n))

limb an_add_n_c(lp r, clp a, clp b, sz n);
limb an_sub_n_c(lp r, clp a, clp b, sz n);

#endif

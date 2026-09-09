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

#include "cc/cc.h"

#include <stdlib.h>

static void compact(func * f) {
  int i, j, k, num = 0;
  Fi(f->b.n,
    block * b = &f->b.p[i];
    k = 0;
    Fj(b->c.n, if (b->c.p[j].op != O_NOP) b->c.p[k++] = b->c.p[j]);
    b->c.n = k;
    b->first = num;
    num += k + 1);
  f->nins = num;
}

static void counts(func * f, int * defs, int * uses) {
  int i, j, k, u[64], m;
  memset(defs, 0, (sz) f->nv * sizeof (int));
  memset(uses, 0, (sz) f->nv * sizeof (int));
  Fi(f->b.n,
    block * b = &f->b.p[i];
    Fj(b->c.n,
      m = cc_defs(&b->c.p[j], u);  Fk(m, defs[u[k]]++);
      m = cc_uses(&b->c.p[j], u);  Fk(m, uses[u[k]]++));
    if (b->k != K_JMP && ISVAR(b->a)) uses[b->a]++;
    if (b->k == K_BR && ISVAR(b->b)) uses[b->b]++);
}

void cc_optimise(func * f, int level) {
  int i;
  int * defs = (int *) cc_alloc((sz) (f->nv + 1) * sizeof (int)),
      * uses = (int *) cc_alloc((sz) (f->nv + 1) * sizeof (int));
  (void) level;
  compact(f);
  counts(f, defs, uses);
  free(f->owned);
  f->owned = (u8 *) cc_alloc((sz) f->nv + 1);
  Fi(f->np, f->owned[i] = defs[i] > 0);
  cc_live(f);
  free(defs);  free(uses);
}

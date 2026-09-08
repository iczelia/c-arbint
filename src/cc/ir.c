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

static void post(func * f, int b, u8 * seen, int * out, int * n) {
  int * st = (int *) cc_alloc((sz) f->b.n * sizeof (int)),
      * it = (int *) cc_alloc((sz) f->b.n * sizeof (int)), top = 0;
  seen[b] = 1;  st[top++] = b;
  while (top) {
    int x = st[top - 1], s = -1;
    block * k = &f->b.p[x];
    while (it[x] < 2 && s < 0) {
      int c = it[x]++;
      int y = k->k == K_RET ? -1 : k->k == K_JMP ? (c == 0 ? k->t : -1) :
          (c == 0 ? k->f : k->t);
      if (y >= 0 && !seen[y]) s = y;
    }
    if (s < 0) { out[(*n)++] = x;  top--;  continue; }
    seen[s] = 1;
    st[top++] = s;
  }
  free(st);
  free(it);
}

static int intersect(func * f, int a, int b) {
  while (a != b) {
    while (a > b) a = f->b.p[a].idom;
    while (b > a) b = f->b.p[b].idom;
  }
  return a;
}

void cc_cfg(func * f) {
  int n = f->b.n, cnt = 0, i, j, changed, num;
  u8 * seen = (u8 *) cc_alloc((sz) n);
  int * po = (int *) cc_alloc((sz) n * sizeof (int)),
      * map = (int *) cc_alloc((sz) n * sizeof (int));
  block * nb;
  post(f, 0, seen, po, &cnt);
  Fi(n, map[i] = -1);
  Fi(cnt, map[po[cnt - 1 - i]] = i);
  nb = (block *) cc_alloc((sz) cnt * sizeof *nb);
  Fi(n,
    if (map[i] < 0) {
      free(f->b.p[i].c.p);  free(f->b.p[i].pred);  free(f->b.p[i].lin);
      free(f->b.p[i].lout);  continue;
    }
    nb[map[i]] = f->b.p[i]);
  free(f->b.p);
  f->b.p = nb;  f->b.n = f->b.cap = cnt;
  Fi(cnt,
    block * k = &nb[i];
    if (k->k != K_RET) k->t = map[k->t];
    if (k->k == K_BR) k->f = map[k->f];
    if (k->k == K_BR && k->t == k->f) k->k = K_JMP;
    free(k->pred);  k->pred = NULL;  k->npred = 0;  k->reach = 1;
    k->header = 0;  k->depth = 0);
  Fi(cnt,
    block * k = &nb[i];
    int s[2], m = k->k == K_RET ? 0 : k->k == K_JMP ? 1 : 2;
    s[0] = k->t;  s[1] = k->f;
    Fj(m,
      block * y = &nb[s[j]];
      y->pred = (int *) realloc(y->pred, (sz) (y->npred + 1) * sizeof (int));
      y->pred[y->npred++] = i));
  { int merged = 0;
    Fi(cnt,
      block * k = &nb[i];
      while (k->k == K_JMP && k->t != i && k->t != 0 && nb[k->t].npred == 1) {
        block * s = &nb[k->t];
        Fj(s->c.n, vpush(k->c, s->c.p[j]));
        s->c.n = 0;
        k->k = s->k;  k->cmp = s->cmp;  k->a = s->a;  k->b = s->b;  k->t = s->t;
        k->f = s->f;
        s->k = K_RET;  s->a = NONE;  s->npred = 0;
        merged = 1;
        if (k->k == K_BR && k->t == k->f) k->k = K_JMP;
      });
    if (merged) {
      free(seen);  free(po);  free(map);
      cc_cfg(f);
      return;
    }
  }
  Fi(cnt, nb[i].idom = -1);
  nb[0].idom = 0;
  do {
    changed = 0;
    for (i = 1; i < cnt; i++) {
      int d = -1;
      Fj(nb[i].npred,
        int p = nb[i].pred[j];
        if (nb[p].idom < 0) continue;
        d = d < 0 ? p : intersect(f, p, d));
      if (d != nb[i].idom) { nb[i].idom = d;  changed = 1; }
    }
  } while (changed);
  Fi(cnt, Fj(nb[i].npred,
    int p = nb[i].pred[j], d = p, top = 0, k;
    int * st;
    u8 * in;
    while (d != i && d != 0) d = nb[d].idom;
    if (d != i) continue;
    nb[i].header = 1;
    st = (int *) cc_alloc((sz) cnt * sizeof (int));
    in = (u8 *) cc_alloc((sz) cnt);
    in[i] = 1;
    if (!in[p]) { in[p] = 1;  st[top++] = p; }
    while (top) {
      int x = st[--top];
      for (k = 0; k < nb[x].npred; k++) {
        int y = nb[x].pred[k];  if (!in[y]) { in[y] = 1;  st[top++] = y; }
      }
    }
    for (k = 0; k < cnt; k++) nb[k].depth += in[k];
    free(st);  free(in)));
  num = 0;
  Fi(cnt, nb[i].first = num;  num += nb[i].c.n + 1);
  f->nins = num;
  free(seen);  free(po);  free(map);
}

void cc_loop(func * f, int h, u8 * in, int * st) {
  block * hb = &f->b.p[h];
  int top = 0, i, k;
  memset(in, 0, (sz) f->b.n);
  in[h] = 1;
  Fi(hb->npred,
    int p = hb->pred[i], d = p;
    while (d != h && d != 0) d = f->b.p[d].idom;
    if (d == h && !in[p]) { in[p] = 1;  st[top++] = p; });
  while (top) {
    int x = st[--top];
    Fk(f->b.p[x].npred,
      int y = f->b.p[x].pred[k];
      if (!in[y]) { in[y] = 1;  st[top++] = y; });
  }
}

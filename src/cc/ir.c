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

prog * cc_prog;
int cc_hasrat;
static prog * P;
static func * F;
static int cur, brk;
static int * vmap;
static ivec * conts;

static int nblock(void) {
  block b;
  memset(&b, 0, sizeof b);
  b.k = K_RET;  b.a = NONE;  b.b = NONE;  b.t = b.f = -1;
  vpush(F->b, b);
  return F->b.n - 1;
}

static void need(void) { if (cur < 0) cur = nblock(); }

static ins * emit(int op, int d, int a, int b) {
  ins i;
  need();
  memset(&i, 0, sizeof i);
  i.op = (u8) op;  i.d = d;  i.e = NONE;  i.a = a;  i.b = b;  i.c = NONE;
  i.fn = -1;
  if (op == O_QDIV) cc_hasrat = 1;
  vpush(F->b.p[cur].c, i);
  return &F->b.p[cur].c.p[F->b.p[cur].c.n - 1];
}

static void jmp(int t) {
  need();
  F->b.p[cur].k = K_JMP;  F->b.p[cur].t = t;
  cur = -1;
}

static void br(int cmp, int a, int b, int t, int f) {
  block * k;
  need();
  k = &F->b.p[cur];
  k->k = K_BR;  k->cmp = (u8) cmp;  k->a = a;  k->b = b;  k->t = t;  k->f = f;
  cur = -1;
}

static void ret(int a) {
  need();
  F->b.p[cur].k = K_RET;  F->b.p[cur].a = a;
  cur = -1;
}

static int tmp(void) {
  vpush(F->vsym, -1);
  return F->nv++;
}

static int lexpr(node * e, int dst);

static void lcond(node * e, int t, int f) {
  int m, a, b;
  i64 v;
  switch (e->k) {
  case N_ANDAND:
    m = nblock();
    lcond(e->a, m, f);
    cur = m;
    lcond(e->b, t, f);
    return;
  case N_OROR:
    m = nblock();
    lcond(e->a, t, m);
    cur = m;
    lcond(e->b, t, f);
    return;
  case N_UN:
    if (e->op == O_LNOT) { lcond(e->a, f, t);  return; }
    break;
  case N_NUM:
    jmp(cst_small(e->cst, &v) && !v ? f : t);
    return;
  case N_BIN:
    if (O_ISCMP(e->op)) {
      a = lexpr(e->a, NONE);
      b = lexpr(e->b, NONE);
      br(e->op, a, b, t, f);
      return;
    }
    break;
  }
  a = lexpr(e, NONE);
  br(O_NE, a, CST(cst_i64(0)), t, f);
}

static int builtin(const char * s) {
  int i;
  Fi(B_COUNT, if (!strcmp(cc_bname[i], s)) return i);
  return -1;
}

static int lexpr(node * e, int dst) {
  int a, b, d, i;
  switch (e->k) {
  case N_NUM: return CST(e->cst);
  case N_VAR:
    if (vmap[e->sym] < 0)
      cc_err(e->line, "unknown variable %s", sym_name(e->sym));
    return vmap[e->sym];
  case N_BIN:
    a = lexpr(e->a, NONE);
    b = lexpr(e->b, NONE);
    d = dst != NONE ? dst : tmp();
    emit(e->op, d, a, b);
    return d;
  case N_UN:
    a = lexpr(e->a, NONE);
    d = dst != NONE ? dst : tmp();
    emit(e->op, d, a, NONE);
    return d;
  case N_ANDAND: case N_OROR: {
    int t = nblock(), f = nblock(), j = nblock();
    d = dst != NONE ? dst : tmp();
    lcond(e, t, f);
    cur = t;  emit(O_MOV, d, CST(cst_i64(1)), NONE);  jmp(j);
    cur = f;  emit(O_MOV, d, CST(cst_i64(0)), NONE);  jmp(j);
    cur = j;
    return d;
  }
  case N_CALL: {
    const char * name = sym_name(e->sym);
    int na = e->cst, bi, fi = -1,
    * args = (int *) cc_alloc((sz) (na + 1) * sizeof (int));
    node * q;
    ins * in;
    Fi(P->f.n, if (P->f.p[i]->sym == e->sym && P->f.p[i] != P->main) fi = i);
    bi = fi < 0 ? builtin(name) : -1;
    i = 0;
    for (q = e->a; q; q = q->next) args[i++] = lexpr(q, NONE);
    d = dst != NONE ? dst : tmp();
    if (fi < 0 && !strcmp(name, "powm")) {
      if (na != 3) cc_err(e->line, "powm takes 3 arguments");
      in = emit(O_POWM, d, args[0], args[1]);
      in->c = args[2];
      free(args);
      return d;
    }
    if (bi >= 0) {
      if (na != cc_barity[bi])
        cc_err(e->line, "%s takes %d argument%s", name, cc_barity[bi],
               cc_barity[bi] == 1 ? "" : "s");
      in = emit(O_BUILTIN, d, args[0], na > 1 ? args[1] : NONE);
      in->fn = bi;
      free(args);
      return d;
    }
    if (fi < 0) cc_err(e->line, "unknown function %s", name);
    if (P->f.p[fi]->np != na)
      cc_err(e->line, "%s takes %d argument%s", name, P->f.p[fi]->np,
             P->f.p[fi]->np == 1 ? "" : "s");
    if (na > F->maxargs) F->maxargs = na;
    in = emit(O_CALL, d, NONE, NONE);
    in->fn = fi;  in->na = na;  in->args = args;
    return d;
  }
  }
  cc_err(e->line, "not an expression");
}

static void lstmt(node * s) {
  node * q;
  int a, i;
  switch (s->k) {
  case N_BLOCK:
    for (q = s->a; q; q = q->next) lstmt(q);
    return;
  case N_ASSIGN: {
    int x = vmap[s->sym];
    if (s->op) { a = lexpr(s->a, NONE);  emit(s->op, x, x, a); }
    else { a = lexpr(s->a, x);  if (a != x) emit(O_MOV, x, a, NONE); }
    return;
  }
  case N_EXPR:
    lexpr(s->a, NONE);
    return;
  case N_PRINT: {
    int n = 0, * args;
    ins * in;
    for (q = s->a; q; q = q->next) n++;
    args = (int *) cc_alloc((sz) n * sizeof (int));
    i = 0;
    for (q = s->a; q; q = q->next) args[i++] = lexpr(q, NONE);
    in = emit(O_PRINT, NONE, NONE, NONE);
    in->na = n;  in->args = args;
    return;
  }
  case N_IF: {
    int t = nblock(), f = s->c ? nblock() : -1, j = nblock();
    lcond(s->a, t, s->c ? f : j);
    cur = t;  lstmt(s->b);  if (cur >= 0) jmp(j);
    if (s->c) { cur = f;  lstmt(s->c);  if (cur >= 0) jmp(j); }
    cur = j;
    return;
  }
  case N_WHILE: case N_FOR: {
    int p, b, x, l, sbrk = brk, iv = -1, end = NONE;
    ivec * scont = conts, mine = { 0 };
    if (s->k == N_FOR) {
      iv = vmap[s->sym];
      a = lexpr(s->a, iv);
      if (a != iv) emit(O_MOV, iv, a, NONE);
      end = lexpr(s->b, NONE);
      if (ISVAR(end) && F->vsym.p[end] >= 0) {
        int t = tmp();  emit(O_MOV, t, end, NONE);  end = t;
      }
    }
    p = nblock();  b = nblock();  x = nblock();
    if (s->k == N_FOR) br(O_LT, iv, end, p, x);
    else lcond(s->a, p, x);
    cur = p;  jmp(b);
    cur = b;  brk = x;  conts = &mine;
    lstmt(s->k == N_FOR ? s->c : s->b);
    l = nblock();
    if (cur >= 0) jmp(l);
    Fi(mine.n, F->b.p[mine.p[i]].t = l);
    free(mine.p);
    cur = l;
    if (s->k == N_FOR) {
      emit(O_ADD, iv, iv, CST(cst_i64(1)));  br(O_LT, iv, end, b, x);
    } else lcond(s->a, b, x);
    cur = x;  brk = sbrk;  conts = scont;
    return;
  }
  case N_RET:
    ret(s->a ? lexpr(s->a, NONE) : CST(cst_i64(0)));
    return;
  case N_BREAK:
    if (brk < 0) cc_err(s->line, "break outside a loop");
    jmp(brk);
    return;
  case N_CONT:
    if (!conts) cc_err(s->line, "continue outside a loop");
    need();
    vpush(*conts, cur);
    jmp(-1);
    return;
  }
  cc_err(s->line, "not a statement");
}

static void scan(node * s) {
  for (; s; s = s->next) {
    if ((s->k == N_ASSIGN || s->k == N_FOR) && vmap[s->sym] < 0) {
      vmap[s->sym] = F->nv++;
      vpush(F->vsym, s->sym);
    }
    if (s->k >= N_ASSIGN) {
      scan(s->b);  scan(s->c);  if (s->k == N_BLOCK) scan(s->a);
    }
  }
}

void cc_lower(prog * p) {
  int k, i;
  P = cc_prog = p;
  vmap = (int *) cc_alloc((sz) (sym_count() + 1) * sizeof (int));
  for (k = 0; k < p->f.n; k++) {
    F = p->f.p[k];
    Fi(sym_count(), vmap[i] = -1);
    Fi(F->np, vmap[F->params[i]] = i;  vpush(F->vsym, F->params[i]));
    F->nv = F->np;
    scan(F->body->a);
    cur = 0;  brk = -1;  conts = NULL;
    nblock();
    lstmt(F->body);
    if (cur >= 0) ret(CST(cst_i64(0)));
    cc_cfg(F);
  }
  free(vmap);
}

int cc_uses(const ins * i, int * out) {
  int n = 0, k;
  if (ISVAR(i->a)) out[n++] = i->a;
  if (ISVAR(i->b)) out[n++] = i->b;
  if (ISVAR(i->c)) out[n++] = i->c;
  if (i->op == O_CALL || i->op == O_PRINT) for (k = 0; k < i->na; k++)
    if (ISVAR(i->args[k])) out[n++] = i->args[k];
  if ((i->op == O_ADDMUL || i->op == O_SUBMUL) && ISVAR(i->d)) out[n++] = i->d;
  return n;
}

int cc_defs(const ins * i, int * out) {
  int n = 0;
  if (i->op == O_NOP || i->op == O_PRINT) return 0;
  if (ISVAR(i->d)) out[n++] = i->d;
  if (i->op == O_DIVMOD && ISVAR(i->e)) out[n++] = i->e;
  if (i->op == O_SWAP && ISVAR(i->a)) out[n++] = i->a;
  return n;
}

int cc_pure(const ins * i) { return i->op != O_CALL && i->op != O_PRINT; }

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

void cc_live(func * f) {
  int n = f->b.n, w = (f->nv + 63) / 64, i, j, k, changed, u[64], m;
  u64 * gen = (u64 *) cc_alloc((sz) (n * w + 1) * 8),
      * kill = (u64 *) cc_alloc((sz) (n * w + 1) * 8);
  f->lw = w;
  Fi(n,
    block * b = &f->b.p[i];
    u64 * g = gen + i * w, * kl = kill + i * w;
    free(b->lin);  free(b->lout);
    b->lin = (u64 *) cc_alloc((sz) (w + 1) * 8);
    b->lout = (u64 *) cc_alloc((sz) (w + 1) * 8);
    if (b->k == K_BR) {
      if (ISVAR(b->a)) g[b->a >> 6] |= (u64) 1 << (b->a & 63);
      if (ISVAR(b->b)) g[b->b >> 6] |= (u64) 1 << (b->b & 63);
    }
    if (b->k == K_RET && ISVAR(b->a)) g[b->a >> 6] |= (u64) 1 << (b->a & 63);
    for (j = b->c.n - 1; j >= 0; j--) {
      ins * in = &b->c.p[j];
      m = cc_defs(in, u);
      Fk(m,
        kl[u[k] >> 6] |= (u64) 1 << (u[k] & 63);
        g[u[k] >> 6] &= ~((u64) 1 << (u[k] & 63)));
      m = cc_uses(in, u);
      Fk(m, g[u[k] >> 6] |= (u64) 1 << (u[k] & 63));
    });
  do {
    changed = 0;
    for (i = n - 1; i >= 0; i--) {
      block * b = &f->b.p[i];
      int s[2], ns = b->k == K_RET ? 0 : b->k == K_JMP ? 1 : 2;
      s[0] = b->t;  s[1] = b->f;
      Fj(w,
        u64 o = 0, in;
        Fk(ns, o |= f->b.p[s[k]].lin[j]);
        in = gen[i * w + j] | (o & ~kill[i * w + j]);
        if (o != b->lout[j] || in != b->lin[j]) {
          b->lout[j] = o;  b->lin[j] = in;  changed = 1;
        });
    }
  } while (changed);
  free(gen);  free(kill);
}

static const char * const oname[O_COUNT] = {
  "nop", "mov", "swap", "add", "sub", "mul", "div", "qdiv", "mod", "pow", "shl",
  "shr", "and", "or", "xor", "eq", "ne", "lt", "le", "gt", "ge", "neg", "not",
  "lnot",
  "addmul", "submul", "powm", "divmod",
  "divlin",
  "call", "builtin", "print"
};

static void dop(FILE * o, func * f, int x) {
  if (x == NONE) { fputs("-", o);  return; }
  if (ISCST(x)) {
    az_srcptr z = cst_get(CST(x));
    if (az_sizeinbase(z, 10) < 40) {
      char * s = az_get_str(NULL, 10, z);  fputs(s, o);  free(s);
    } else fprintf(o, "#%d", CST(x));
    return;
  }
  if (f->vsym.p[x] >= 0) fprintf(o, "%s", sym_name(f->vsym.p[x]));
  else fprintf(o, "t%d", x);
}

void cc_dump(FILE * o, func * f) {
  int i, j, k;
  fprintf(o, "fn %s:\n", sym_name(f->sym));
  Fi(f->b.n,
    block * b = &f->b.p[i];
    fprintf(o, " b%d (depth %d%s, idom b%d, preds", i, b->depth,
            b->header ? ", header" : "", b->idom);
    Fj(b->npred, fprintf(o, " b%d", b->pred[j]));
    fputs("):\n", o);
    Fj(b->c.n,
      ins * in = &b->c.p[j];
      fprintf(o, "   %3d  ", b->first + j);
      if (in->op == O_PRINT) fputs("print", o);
      else {
        dop(o, f, in->d);
        if (in->op == O_DIVMOD) { fputs(", ", o);  dop(o, f, in->e); }
        fprintf(o, " = %s",
                in->op == O_BUILTIN ? cc_bname[in->fn] : oname[in->op]);
      }
      if (in->op == O_CALL)
        fprintf(o, " %s", sym_name(cc_prog->f.p[in->fn]->sym));
      if (in->op == O_CALL || in->op == O_PRINT) {
        Fk(in->na, fputc(' ', o);  dop(o, f, in->args[k]));
      } else {
        if (in->a != NONE) { fputc(' ', o);  dop(o, f, in->a); }
        if (in->op == O_DIVLIN) fprintf(o, " * %d +", in->fn);
        if (in->b != NONE) { fputc(' ', o);  dop(o, f, in->b); }
        if (in->c != NONE) { fputc(' ', o);  dop(o, f, in->c); }
      }
      if (in->f)
        fprintf(o, "   [%s%s%s]", in->f & F_NOOVF ? "w" : "",
                in->f & F_NZ ? "z" : "", in->f & F_NOMIN ? "m" : "");
      fputc('\n', o));
    fprintf(o, "   %3d  ", b->first + b->c.n);
    if (b->k == K_JMP) fprintf(o, "jmp b%d\n", b->t);
    else if (b->k == K_RET) {
      fputs("ret ", o);  dop(o, f, b->a);  fputc('\n', o);
    } else { fprintf(o, "br %s ", oname[b->cmp]);  dop(o, f, b->a);
            fputc(' ', o);  dop(o, f, b->b);
            fprintf(o, " b%d b%d\n", b->t, b->f); });
}

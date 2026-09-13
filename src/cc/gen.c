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
#include "cc/x86.h"

#include <stdlib.h>
#include <sys/mman.h>

#define REGION ((sz) 1 << 30)
static u8 * rbase, * ctop, * dtop;
static void ** rtp;
static slot * cslot;

static void * dalloc(sz n) {
  u8 * p = (u8 *) (((uintptr_t) dtop + 63) & ~(uintptr_t) 63);
  if (p + n > rbase + REGION) cc_die("out of code space");
  dtop = p + n;
  memset(p, 0, n);
  return p;
}

static u8 * calloc_code(sz n) {
  u8 * p = (u8 *) (((uintptr_t) ctop + 63) & ~(uintptr_t) 63);
  if (p + n > rbase + REGION / 2) cc_die("out of code space");
  ctop = p + n;
  return p;
}

void cc_gen_init(prog * p) {
  int i, n = cst_count();
  rbase = (u8 *) mmap(NULL, REGION, PROT_READ | PROT_WRITE | PROT_EXEC,
                      MAP_PRIVATE | MAP_ANONYMOUS | MAP_NORESERVE, -1, 0);
  if (rbase == MAP_FAILED) cc_die("cannot map memory for code");
  ctop = rbase;  dtop = rbase + REGION / 2;
  rtp = (void **) dalloc(R_COUNT * sizeof (void *));
  Fi(R_COUNT, rtp[i] = rt_fns[i]);
  cslot = (slot *) dalloc((sz) (n + 1) * sizeof (slot));
  Fi(n,
    az_srcptr z = cst_get(i);
    if (az_fits_i64(z)) cslot[i].v = az_get_i64(z);
    else { cslot[i].tag = 1;  az_init_set(&cslot[i].z, z); });
  Fi(p->f.n,
    func * f = p->f.p[i];
    fnrt * r = (fnrt *) cc_alloc(sizeof *r);
    int b;
    r->f = f;
    f->rt = r;
    r->entry = (void **) dalloc(sizeof (void *));
    r->calls = (i32 *) dalloc(sizeof (i32));
    *r->calls = cc_o.hot / 4 + 1;
    r->prof = (u8 *) dalloc((sz) f->nv + 1);
    r->ctr = (i32 *) dalloc((sz) (f->b.n + 1) * sizeof (i32));
    for (b = 0; b < f->b.n; b++) r->ctr[b] = cc_o.hot;
    r->lab1 = (void **) cc_alloc((sz) (f->nins + 1) * sizeof (void *));
    r->osr2 = (void **) cc_alloc((sz) (f->b.n + 1) * sizeof (void *));
    r->cls = (u8 *) cc_alloc((sz) f->nv + 1));
}

typedef struct { int lab, num, var, ex1, ex2; } stub;

typedef struct {
  func * f;
  fnrt * r;
  xasm a;
  int t2, exitl, argsz, frame;
  int * blab, * ilab;
  i8 * rg;
  u8 * cls;
  VEC(stub) stubs;
} gen;

#define A (&g->a)
#define RETP(g) ((g)->f->nv * SLOT)
#define ARGP(g) ((g)->f->nv * SLOT + 8)

static xo sl(gen * g, int x, int field) {
  if (ISCST(x)) return xp((u8 *) &cslot[CST(x)] + field);
  return xm(RBX, x * SLOT + field);
}

static void rtcall(gen * g, int k) { xcallm(A, xp(&rtp[k])); }

static int csmall(int x, i64 * v) { return ISCST(x) && cst_small(CST(x), v); }

static int isint(gen * g, int x) {
  if (x == NONE) return 1;
  if (ISCST(x)) return cst_small(CST(x), NULL);
  return g->cls[x] == C_INT;
}

static xo iv(gen * g, int x, int scratch) {
  i64 v;
  if (ISCST(x)) {
    cst_small(CST(x), &v);
    if (fits32(v) || scratch < 0) return xi(v);
    xmov(A, xr(scratch), xi(v));
    return xr(scratch);
  }
  if (g->rg[x] >= 0) return xr(g->rg[x]);
  return xm(RBX, x * SLOT + S_V);
}

static void load(gen * g, int r, int x) {
  xo o = iv(g, x, -1);
  xmov(A, xr(r), o);
}

static void mat(gen * g, int x) {
  if (g->t2 && ISVAR(x) && g->cls[x] == C_INT && g->rg[x] >= 0)
    xmov(A, xm(RBX, x * SLOT + S_V), xr(g->rg[x]));
}

static void matall(gen * g, const ins * in) {
  int u[64], m = cc_uses(in, u), k;
  Fk(m, mat(g, u[k]));
}

static void put(gen * g, int d) {
  if (g->cls[d] == C_INT) {
    if (g->rg[d] >= 0) xmov(A, xr(g->rg[d]), xr(RAX));
    else xmov(A, xm(RBX, d * SLOT + S_V), xr(RAX));
  } else {
    xmov(A, xm(RBX, d * SLOT + S_V), xr(RAX));
    xmov(A, xm(RBX, d * SLOT + S_TAG), xi(0));
  }
}

static void prof(gen * g, int v) {
  if (g->t2 || !ISVAR(v)) return;
  xmov(A, xr(RAX), xm(RBX, v * SLOT + S_TAG));
  xorbal(A, xp(g->r->prof + v));
}

static int deopt(gen * g, int num, int var, int ex1, int ex2) {
  stub s;
  s.lab = xnew(A);  s.num = num;  s.var = var;  s.ex1 = ex1;  s.ex2 = ex2;
  vpush(g->stubs, s);
  return s.lab;
}

static void after(gen * g, int d, int num, int other) {
  if (!ISVAR(d)) return;
  if (!g->t2) { prof(g, d);  return; }
  if (g->cls[d] != C_INT) return;
  xalu(A, A_CMP, xm(RBX, d * SLOT + S_TAG), xi(0));
  xjcc(A, CC_NE, deopt(g, num + 1, d, d, other));
  if (g->rg[d] >= 0) xmov(A, xr(g->rg[d]), xm(RBX, d * SLOT + S_V));
}

static int ccof(int op) {
  switch (op) {
  case O_EQ: return CC_E;
  case O_NE: return CC_NE;
  case O_LT: return CC_L;
  case O_LE: return CC_LE;
  case O_GT: return CC_G;
  }
  return CC_GE;
}

static int rtof(int op) {
  switch (op) {
  case O_ADD: return R_ADD;
  case O_SUB: return R_SUB;
  case O_MUL: return R_MUL;
  case O_DIV: return R_DIV;
  case O_MOD: return R_MOD;
  case O_POW: return R_POW;
  case O_SHL: return R_SHL;
  case O_SHR: return R_SHR;
  case O_AND: return R_AND;
  case O_OR: return R_OR;
  case O_XOR: return R_XOR;
  case O_NEG: return R_NEG;
  case O_NOT: return R_NOT;
  case O_ADDMUL: return R_ADDMUL;
  case O_SUBMUL: return R_SUBMUL;
  }
  return -1;
}

static int tagcheck(gen * g, int x, int slow) {
  if (x == NONE) return 1;
  if (ISCST(x)) {
    if (cst_small(CST(x), NULL)) return 1;
    return 0;
  }
  if (g->t2 && g->cls[x] == C_INT) return 1;
  xalu(A, A_CMP, xm(RBX, x * SLOT + S_TAG), xi(0));
  xjcc(A, CC_NE, slow);
  return 1;
}

static void slot_op(gen * g, ins * in, int num) {
  int op = in->op, d = in->d, a = in->a, b = in->b, slow = xnew(A),
    done = xnew(A), fast, sec = g->a.cs;
  int k = op == O_DIV && in->fn == 1 ? R_DIVX : rtof(op);
  matall(g, in);
  fast = (op == O_ADD || op == O_SUB || op == O_MUL || op == O_AND ||
          op == O_OR || op == O_XOR || O_ISCMP(op) ||
          op == O_NEG || op == O_NOT) && ISVAR(d);
  if (fast) fast = tagcheck(g, a, slow) && tagcheck(g, b, slow);
  if (fast) {
    xo B;
    load(g, RAX, a);
    if (b != NONE) B = iv(g, b, RCX);
    switch (op) {
    case O_ADD: xalu(A, A_ADD, xr(RAX), B);  xjcc(A, CC_O, slow);  break;
    case O_SUB: xalu(A, A_SUB, xr(RAX), B);  xjcc(A, CC_O, slow);  break;
    case O_MUL: ximul(A, RAX, B);  xjcc(A, CC_O, slow);  break;
    case O_AND: xalu(A, A_AND, xr(RAX), B);  break;
    case O_OR: xalu(A, A_OR, xr(RAX), B);  break;
    case O_XOR: xalu(A, A_XOR, xr(RAX), B);  break;
    case O_NEG: xun(A, U_NEG, xr(RAX));  xjcc(A, CC_O, slow);  break;
    case O_NOT: xun(A, U_NOT, xr(RAX));  break;
    default: xalu(A, A_CMP, xr(RAX), B);  xsetal(A, ccof(op));  break;
    }
    put(g, d);
  } else xjmp(A, slow);
  if (sec == 0) { xbind(A, done);  xsec(A, 1); }
  else xjmp(A, done);
  xbind(A, slow);
  if (O_ISCMP(op)) {
    xlea(A, RDI, sl(g, a, 0));  xlea(A, RSI, sl(g, b, 0));
    rtcall(g, R_CMP);
    xaluw(A, A_CMP, 0, xr(RAX), xi(0));
    xsetal(A, ccof(op));
    if (g->t2 && g->cls[d] == C_INT) put(g, d);
    else {
      xmov(A, xm(RBX, d * SLOT + S_V), xr(RAX));
      xmov(A, xm(RBX, d * SLOT + S_TAG), xi(0));
    }
  } else if (op == O_LNOT) {
    int big = xnew(A), st = xnew(A);
    xzero(A, RAX);
    xalu(A, A_CMP, sl(g, a, S_TAG), xi(0));
    xjcc(A, CC_NE, big);
    xalu(A, A_CMP, sl(g, a, S_V), xi(0));
    xsetal(A, CC_E);
    xbind(A, big);
    (void) st;
    if (g->t2 && g->cls[d] == C_INT) put(g, d);
    else {
      xmov(A, xm(RBX, d * SLOT + S_V), xr(RAX));
      xmov(A, xm(RBX, d * SLOT + S_TAG), xi(0));
    }
  } else if (op == O_POWM) {
    xlea(A, RDI, sl(g, d, 0));  xlea(A, RSI, sl(g, a, 0));
    xlea(A, RDX, sl(g, b, 0));  xlea(A, RCX, sl(g, in->c, 0));
    xmov(A, xr(R8), xi(in->fn == 1));
    rtcall(g, R_POWM);
    after(g, d, num, NONE);
  } else if (op == O_DIVLIN) {
    xlea(A, RDI, sl(g, d, 0));  xlea(A, RSI, sl(g, a, 0));
    xlea(A, RDX, sl(g, b, 0));  xlea(A, RCX, sl(g, in->c, 0));
    xmov(A, xr(R8), xi(in->fn));
    rtcall(g, R_DIVLIN);
    after(g, d, num, NONE);
  } else if (op == O_DIVMOD) {
    xlea(A, RDI, sl(g, d, 0));  xlea(A, RSI, sl(g, in->e, 0));
    xlea(A, RDX, sl(g, a, 0));  xlea(A, RCX, sl(g, b, 0));
    rtcall(g, R_DIVMOD);
    if (g->t2) {
      if (ISVAR(d) && g->cls[d] == C_INT) {
        xalu(A, A_CMP, xm(RBX, d * SLOT + S_TAG), xi(0));
        xjcc(A, CC_NE, deopt(g, num + 1, d, d, in->e));
      }
      if (ISVAR(in->e) && g->cls[in->e] == C_INT) {
        xalu(A, A_CMP, xm(RBX, in->e * SLOT + S_TAG), xi(0));
        xjcc(A, CC_NE, deopt(g, num + 1, in->e, d, in->e));
      }
      if (ISVAR(d) && g->cls[d] == C_INT && g->rg[d] >= 0)
        xmov(A, xr(g->rg[d]), xm(RBX, d * SLOT + S_V));
      if (ISVAR(in->e) && g->cls[in->e] == C_INT && g->rg[in->e] >= 0)
        xmov(A, xr(g->rg[in->e]), xm(RBX, in->e * SLOT + S_V));
    } else { prof(g, d);  prof(g, in->e); }
  } else if (op == O_BUILTIN) {
    xlea(A, RDI, sl(g, d, 0));  xlea(A, RSI, sl(g, a, 0));
    if (b != NONE) xlea(A, RDX, sl(g, b, 0));
    else xzero(A, RDX);
    xmov(A, xr(RCX), xi(in->fn));
    rtcall(g, R_BUILTIN);
    after(g, d, num, NONE);
  } else {
    xlea(A, RDI, sl(g, d, 0));  xlea(A, RSI, sl(g, a, 0));
    if (b != NONE) xlea(A, RDX, sl(g, b, 0));
    if (k < 0) cc_die("internal error: no run time for operation %d", op);
    rtcall(g, k);
    after(g, d, num, NONE);
  }
  if (sec == 0) { xjmp(A, done);  xsec(A, 0); }
  else xbind(A, done);
}

static void mov_op(gen * g, ins * in, int num) {
  int d = in->d, a = in->a;
  i64 v;
  if (g->t2 && g->cls[d] == C_INT) {
    if (isint(g, a)) {
      if (csmall(a, &v)) {
        if (g->rg[d] >= 0) xmov(A, xr(g->rg[d]), xi(v));
        else if (fits32(v)) xmov(A, xm(RBX, d * SLOT + S_V), xi(v));
        else { xmov(A, xr(RAX), xi(v));  put(g, d); }
      } else if (g->rg[d] >= 0) load(g, g->rg[d], a);
      else { load(g, RAX, a);  put(g, d); }
      return;
    }
    if (ISCST(a)) { xjmp(A, deopt(g, num, d, NONE, NONE));  return; }
    xalu(A, A_CMP, xm(RBX, a * SLOT + S_TAG), xi(0));
    xjcc(A, CC_NE, deopt(g, num, d, NONE, NONE));
    xmov(A, xr(RAX), xm(RBX, a * SLOT + S_V));
    put(g, d);
    return;
  }
  if (isint(g, a) && (g->t2 || ISCST(a))) {
    if (csmall(a, &v) && fits32(v)) {
      xmov(A, xm(RBX, d * SLOT + S_V), xi(v));
      xmov(A, xm(RBX, d * SLOT + S_TAG), xi(0));
      return;
    }
    load(g, RAX, a);
    put(g, d);
    return;
  }
  if (in->op == O_SWAP && ISVAR(a)) {
    int o;
    for (o = 0; o < SLOT; o += 8) {
      xmov(A, xr(RAX), xm(RBX, d * SLOT + o));
      xmov(A, xr(RCX), xm(RBX, a * SLOT + o));
      xmov(A, xm(RBX, d * SLOT + o), xr(RCX));
      xmov(A, xm(RBX, a * SLOT + o), xr(RAX));
    }
    prof(g, d);
    return;
  }
  { int slow = xnew(A), done = xnew(A);
    if (ISCST(a)) xjmp(A, slow);
    else {
      xalu(A, A_CMP, xm(RBX, a * SLOT + S_TAG), xi(0));
      xjcc(A, CC_NE, slow);
      xmov(A, xr(RAX), xm(RBX, a * SLOT + S_V));
      put(g, d);
    }
    xbind(A, done);
    xsec(A, 1);
    xbind(A, slow);
    xlea(A, RDI, sl(g, d, 0));  xlea(A, RSI, sl(g, a, 0));
    rtcall(g, R_MOV);
    prof(g, d);
    xjmp(A, done);
    xsec(A, 0);
  }
  (void) num;
}

static void call_op(gen * g, ins * in, int num) {
  int k;
  Fk(in->na,
    mat(g, in->args[k]);
    xlea(A, RAX, sl(g, in->args[k], 0));
    xmov(A, xm(RSP, 8 * k), xr(RAX)));
  xlea(A, RDI, sl(g, in->d, 0));
  xmov(A, xr(RSI), xr(RSP));
  xcallm(A, xp(cc_prog->f.p[in->fn]->rt->entry));
  after(g, in->d, num, NONE);
}

static void print_op(gen * g, ins * in) {
  int k;
  Fk(in->na,
    mat(g, in->args[k]);
    xlea(A, RDI, sl(g, in->args[k], 0));
    xmov(A, xr(RSI), xi(k == in->na - 1));
    rtcall(g, R_PRINT));
}

static void ins_op(gen * g, ins * in, int num) {
  switch (in->op) {
  case O_NOP: return;
  case O_MOV: case O_SWAP: mov_op(g, in, num);  return;
  case O_CALL: call_op(g, in, num);  return;
  case O_PRINT: print_op(g, in);  return;
  }
  slot_op(g, in, num);
}

static void branch(gen * g, int cc, int t, int f, int next) {
  if (t == next) xjcc(A, cc ^ 1, g->blab[f]);
  else { xjcc(A, cc, g->blab[t]);  if (f != next) xjmp(A, g->blab[f]); }
}

static void term(gen * g, block * b, int bi, int num) {
  int next = bi + 1;
  if (b->k == K_JMP) { if (b->t != next) xjmp(A, g->blab[b->t]);  return; }
  if (b->k == K_RET) {
    int a = b->a;
    xmov(A, xr(RDI), xm(RBX, RETP(g)));
    if (g->t2 && isint(g, a)) {
      load(g, RAX, a);
      xmov(A, xm(RDI, S_V), xr(RAX));
      xmov(A, xm(RDI, S_TAG), xi(0));
    } else if (ISVAR(a) && (a >= g->f->np || g->f->owned[a])) {
      int o;
      for (o = 0; o < SLOT; o += 8) {
        xmov(A, xr(RAX), xm(RDI, o));
        xmov(A, xr(RCX), xm(RBX, a * SLOT + o));
        xmov(A, xm(RDI, o), xr(RCX));
        xmov(A, xm(RBX, a * SLOT + o), xr(RAX));
      }
    } else {
      xlea(A, RSI, sl(g, a, 0));
      rtcall(g, R_MOV);
    }
    xjmp(A, g->exitl);
    return;
  }
  { int cc = ccof(b->cmp), a = b->a, c = b->b;
    if (g->t2 && isint(g, a) && isint(g, c)) {
      xo A_ = iv(g, a, RAX), B_;
      if (A_.k != XR) { xmov(A, xr(RAX), A_);  A_ = xr(RAX); }
      B_ = iv(g, c, RCX);
      xalu(A, A_CMP, A_, B_);
      branch(g, cc, b->t, b->f, next);
      return;
    }
    { int slow = xnew(A);
      mat(g, a);  mat(g, c);
      if (tagcheck(g, a, slow) && tagcheck(g, c, slow)) {
        load(g, RAX, a);
        xalu(A, A_CMP, xr(RAX), iv(g, c, RCX));
        branch(g, cc, b->t, b->f, -1);
      } else xjmp(A, slow);
      xsec(A, 1);
      xbind(A, slow);
      xlea(A, RDI, sl(g, a, 0));  xlea(A, RSI, sl(g, c, 0));
      rtcall(g, R_CMP);
      xaluw(A, A_CMP, 0, xr(RAX), xi(0));
      branch(g, cc, b->t, b->f, -1);
      xsec(A, 0);
    }
  }
  (void) num;
}

static void prologue(gen * g) {
  func * f = g->f;
  int i, bytes = f->nv * SLOT, o;
  xpush(A, RBP);  xpush(A, RBX);  xpush(A, R12);  xpush(A, R13);  xpush(A, R14);
  xpush(A, R15);
  xalu(A, A_SUB, xr(RSP), xi(g->frame));
  xlea(A, RBX, xm(RSP, g->argsz));
  xmov(A, xm(RBX, RETP(g)), xr(RDI));
  xmov(A, xm(RBX, ARGP(g)), xr(RSI));
  if (bytes <= 1024) {
    if (bytes) xzx0(A);
    for (o = 0; o + 16 <= bytes; o += 16) xstx0(A, xm(RBX, o));
    if (o < bytes) xmov(A, xm(RBX, o), xi(0));
  } else {
    xmov(A, xr(RDI), xr(RBX));
    xmov(A, xr(RCX), xi(bytes / 8));
    xzero(A, RAX);
    xrepstosq(A);
  }
  Fi(f->np,
    xmov(A, xr(RSI), xm(RBX, ARGP(g)));
    xmov(A, xr(RSI), xm(RSI, 8 * i));
    if (!f->owned[i]) {
      xldx0(A, xm(RSI, 0));  xstx0(A, xm(RBX, i * SLOT));
      xldx0(A, xm(RSI, 16));  xstx0(A, xm(RBX, i * SLOT + 16));
      xmov(A, xr(RAX), xm(RSI, 32));  xmov(A, xm(RBX, i * SLOT + 32), xr(RAX));
    } else {
      xlea(A, RDI, xm(RBX, i * SLOT));
      rtcall(g, R_MOV);
    }
    prof(g, i));
}

static void epilogue(gen * g) {
  func * f = g->f;
  int i = 0;
  xbind(A, g->exitl);
  while (i < f->nv) {
    int j = i;
    while (j < f->nv && (j >= f->np || f->owned[j])) j++;
    if (j > i) {
      xlea(A, RDI, xm(RBX, i * SLOT));
      xmov(A, xr(RSI), xi(j - i));
      rtcall(g, R_FREE);
      i = j;
    } else i++;
  }
  xalu(A, A_ADD, xr(RSP), xi(g->frame));
  xpop(A, R15);  xpop(A, R14);  xpop(A, R13);  xpop(A, R12);  xpop(A, RBX);
  xpop(A, RBP);
  xret(A);
}

static void setup(gen * g, fnrt * r, int t2) {
  func * f = r->f;
  int fixed;
  memset(g, 0, sizeof *g);
  g->a.pend = -1;
  g->f = f;  g->r = r;  g->t2 = t2;
  g->argsz = (f->maxargs * 8 + 15) & ~15;
  fixed = g->argsz + f->nv * SLOT + 16;
  g->frame = ((fixed + 8 + 15) & ~15) - 8;
  if (g->frame < fixed) g->frame += 16;
  g->blab = (int *) cc_alloc((sz) (f->b.n + 1) * sizeof (int));
  g->ilab = (int *) cc_alloc((sz) (f->nins + 1) * sizeof (int));
  g->rg = (i8 *) cc_alloc((sz) f->nv + 1);
  g->cls = (u8 *) cc_alloc((sz) f->nv + 1);
  memset(g->rg, -1, (sz) f->nv + 1);
}

static void * finish(gen * g, int * offs, int nofs, void ** out) {
  sz n = xsize(&g->a);
  u8 * p = calloc_code(n);
  int i;
  xlink(&g->a, p);
  Fi(nofs, out[i] = offs[i] >= 0 ? p + xlabpos(&g->a, offs[i]) : NULL);
  if (cc_o.dump_code) {
    FILE * o = fopen(cc_o.dump_code, "ab");
    if (o) { fwrite(p, 1, n, o);  fclose(o); }
  }
  return p;
}

static void cleanup(gen * g) {
  xfree(&g->a);
  free(g->blab);  free(g->ilab);  free(g->rg);  free(g->cls);  free(g->stubs.p);
}

void cc_gen_t1(fnrt * r) {
  gen G, * g = &G;
  func * f = r->f;
  int i, j;
  setup(g, r, 0);
  Fi(f->b.n, g->blab[i] = xnew(A));
  Fi(f->nins, g->ilab[i] = xnew(A));
  g->exitl = xnew(A);
  prologue(g);
  Fi(f->b.n,
    block * b = &f->b.p[i];
    xbind(A, g->blab[i]);
    Fj(b->c.n,
      xbind(A, g->ilab[b->first + j]);
      ins_op(g, &b->c.p[j], b->first + j));
    xbind(A, g->ilab[b->first + b->c.n]);
    term(g, b, i, b->first + b->c.n));
  epilogue(g);
  { void ** out = (void **) cc_alloc((sz) (f->nins + 1) * sizeof (void *));
    r->t1 = finish(g, g->ilab, f->nins, out);
    free(r->lab1);
    r->lab1 = out;
  }
  *r->entry = r->t1;
  cleanup(g);
}

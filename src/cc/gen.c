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

static void magic(u64 c, u64 * m, int * l) {
  int k = 0;
  unsigned __int128 t;
  while (((u64) 1 << k) < c) k++;
  t = ((unsigned __int128) 1 << (63 + k)) / c + 1;
  *m = (u64) t;
  *l = k;
}

static void int_op(gen * g, ins * in, int num) {
  int op = in->op, d = in->d, a = in->a, b = in->b, safe = in->f & F_NOOVF,
    di = g->cls[d] == C_INT;
  int slow = -1, done = xnew(A);
  i64 c;
  xo B;
#define OVF() \
  do { if (!safe) { if (di) xjcc(A, CC_O, deopt(g, num, d, NONE, NONE)); \
  else { if (slow < 0) slow = xnew(A);  xjcc(A, CC_O, slow); } } } while (0)
  switch (op) {
  case O_ADD: case O_SUB: case O_MUL: case O_AND: case O_OR: case O_XOR:
    load(g, RAX, a);
    B = iv(g, b, RCX);
    if (op == O_MUL) ximul(A, RAX, B);
    else xalu(A, op == O_ADD ? A_ADD : op == O_SUB ? A_SUB : op == O_AND ?
              A_AND : op == O_OR ? A_OR : A_XOR, xr(RAX), B);
    if (op == O_ADD || op == O_SUB || op == O_MUL) OVF();
    put(g, d);
    break;
  case O_EQ: case O_NE: case O_LT: case O_LE: case O_GT: case O_GE:
    load(g, RAX, a);
    B = iv(g, b, RCX);
    xalu(A, A_CMP, xr(RAX), B);
    xsetal(A, ccof(op));
    put(g, d);
    break;
  case O_NEG: load(g, RAX, a);  xun(A, U_NEG, xr(RAX));  OVF();  put(g, d);
  break;
  case O_NOT: load(g, RAX, a);  xun(A, U_NOT, xr(RAX));  put(g, d);  break;
  case O_LNOT: load(g, RAX, a);  xtest(A, xr(RAX), xr(RAX));  xsetal(A, CC_E);
  put(g, d);  break;
  case O_ADDMUL: case O_SUBMUL:
    load(g, RAX, a);
    ximul(A, RAX, iv(g, b, RCX));
    OVF();
    load(g, RDX, d);
    xalu(A, op == O_ADDMUL ? A_ADD : A_SUB, xr(RDX), xr(RAX));
    OVF();
    xmov(A, xr(RAX), xr(RDX));
    put(g, d);
    break;
  case O_SHL:
    csmall(b, &c);
    load(g, RAX, a);
    if (safe) xshift(A, SH_SHL, xr(RAX), (int) c);
    else {
      xmov(A, xr(RCX), xr(RAX));
      xshift(A, SH_SHL, xr(RAX), (int) c);
      xmov(A, xr(RDX), xr(RAX));
      xshift(A, SH_SAR, xr(RDX), (int) c);
      xalu(A, A_CMP, xr(RDX), xr(RCX));
      if (di) xjcc(A, CC_NE, deopt(g, num, d, NONE, NONE));
      else { slow = xnew(A);  xjcc(A, CC_NE, slow); }
    }
    put(g, d);
    break;
  case O_SHR:
    if (csmall(b, &c)) {
      load(g, RAX, a);
      xshift(A, SH_SAR, xr(RAX), c > 63 ? 63 : (int) c);
    } else {
      int ok = xnew(A);
      slow = xnew(A);
      load(g, RCX, b);
      xtest(A, xr(RCX), xr(RCX));
      xjcc(A, CC_S, slow);
      xalu(A, A_CMP, xr(RCX), xi(63));
      xjcc(A, CC_BE, ok);
      xmov(A, xr(RCX), xi(63));
      xbind(A, ok);
      load(g, RAX, a);
      xshift(A, SH_SAR, xr(RAX), -1);
    }
    put(g, d);
    break;
  case O_DIV: case O_MOD: case O_DIVMOD: {
    int e = in->e, wantq = op != O_MOD, wantr = op != O_DIV;
    if (csmall(b, &c) && c > 0) {
      u64 uc = (u64) c;
      if (!(uc & (uc - 1))) {
        int k = 0;
        while (((u64) 1 << k) < uc) k++;
        if (wantq) {
          load(g, RAX, a);  if (k) xshift(A, SH_SAR, xr(RAX), k);  put(g, d);
        }
        if (wantr) {
          load(g, RAX, a);
          if (fits32(c - 1)) xalu(A, A_AND, xr(RAX), xi(c - 1));
          else {
            xmov(A, xr(RCX), xi(c - 1));  xalu(A, A_AND, xr(RAX), xr(RCX));
          }
          put(g, op == O_DIVMOD ? e : d);
        }
        break;
      }
      { u64 m;
        int l;
        magic(uc, &m, &l);
        load(g, RAX, a);
        xmov(A, xr(RCX), xr(RAX));
        xshift(A, SH_SAR, xr(RCX), 63);
        xalu(A, A_XOR, xr(RAX), xr(RCX));
        xmov(A, xr(R8), xi((i64) m));
        xun(A, U_MUL, xr(R8));
        if (l > 1) xshift(A, SH_SHR, xr(RDX), l - 1);
        xalu(A, A_XOR, xr(RDX), xr(RCX));
        if (wantq) { xmov(A, xr(RAX), xr(RDX));  put(g, d); }
        if (wantr) {
          if (fits32(c)) ximul(A, RDX, xi(c));
          else { xmov(A, xr(RCX), xi(c));  ximul(A, RDX, xr(RCX)); }
          load(g, RAX, a);
          xalu(A, A_SUB, xr(RAX), xr(RDX));
          put(g, op == O_DIVMOD ? e : d);
        }
      }
      break;
    }
    { int fixed = xnew(A), joined = xnew(A);
      slow = xnew(A);
      load(g, RCX, b);
      load(g, RAX, a);
      if (!(in->f & F_NZ)) { xtest(A, xr(RCX), xr(RCX));  xjcc(A, CC_E, slow); }
      if (!(in->f & F_NOMIN)) {
        int idiv = xnew(A);
        xalu(A, A_CMP, xr(RCX), xi(-1));
        xjcc(A, CC_NE, idiv);
        if (wantq) { xun(A, U_NEG, xr(RAX));  xjcc(A, CC_O, slow); }
        xzero(A, RDX);
        xjmp(A, joined);
        xbind(A, idiv);
      }
      xcqo(A);
      xun(A, U_IDIV, xr(RCX));
      xtest(A, xr(RDX), xr(RDX));
      xjcc(A, CC_E, fixed);
      xmov(A, xr(R8), xr(RDX));
      xalu(A, A_XOR, xr(R8), xr(RCX));
      xjcc(A, CC_NS, fixed);
      xalu(A, A_SUB, xr(RAX), xi(1));
      xalu(A, A_ADD, xr(RDX), xr(RCX));
      xbind(A, fixed);
      xbind(A, joined);
      if (wantq) put(g, d);
      if (wantr) { xmov(A, xr(RAX), xr(RDX));  put(g, op == O_DIVMOD ? e : d); }
    }
    break;
  }
  case O_BUILTIN:
    switch (in->fn) {
    case B_ABS:
      load(g, RAX, a);
      xmov(A, xr(RCX), xr(RAX));
      xun(A, U_NEG, xr(RCX));
      xcmov(A, CC_NS, RAX, xr(RCX));
      xtest(A, xr(RAX), xr(RAX));
      if (di && !safe) xjcc(A, CC_S, deopt(g, num, d, NONE, NONE));
      else if (!safe) { slow = xnew(A);  xjcc(A, CC_S, slow); }
      put(g, d);
      break;
    case B_MIN: case B_MAX:
      load(g, RAX, a);
      load(g, RCX, b);
      xalu(A, A_CMP, xr(RCX), xr(RAX));
      xcmov(A, in->fn == B_MIN ? CC_L : CC_G, RAX, xr(RCX));
      put(g, d);
      break;
    case B_SGN:
      load(g, RAX, a);
      xmov(A, xr(RCX), xr(RAX));
      xshift(A, SH_SAR, xr(RCX), 63);
      xtest(A, xr(RAX), xr(RAX));
      xsetal(A, CC_G);
      xalu(A, A_OR, xr(RAX), xr(RCX));
      put(g, d);
      break;
    case B_GCD: {
      int z = xnew(A), loop = xnew(A), fin = xnew(A);
      load(g, RAX, a);
      load(g, RDX, b);
      xmov(A, xr(RCX), xr(RAX));  xun(A, U_NEG, xr(RCX));
      xcmov(A, CC_NS, RAX, xr(RCX));
      xmov(A, xr(RCX), xr(RDX));  xun(A, U_NEG, xr(RCX));
      xcmov(A, CC_NS, RDX, xr(RCX));
      xtest(A, xr(RAX), xr(RAX));  xcmov(A, CC_E, RAX, xr(RDX));
      xjcc(A, CC_E, fin);
      xtest(A, xr(RDX), xr(RDX));  xjcc(A, CC_E, fin);
      xmov(A, xr(R8), xr(RAX));  xalu(A, A_OR, xr(R8), xr(RDX));
      xtzcnt(A, R8, xr(R8));
      xtzcnt(A, RCX, xr(RAX));  xshift(A, SH_SHR, xr(RAX), -1);
      xbind(A, loop);
      xtzcnt(A, RCX, xr(RDX));  xshift(A, SH_SHR, xr(RDX), -1);
      xmov(A, xr(R9), xr(RDX));  xalu(A, A_SUB, xr(R9), xr(RAX));
      xmov(A, xr(R10), xr(RAX));  xalu(A, A_SUB, xr(R10), xr(RDX));
      xcmov(A, CC_AE, RAX, xr(RDX));
      xcmov(A, CC_B, R10, xr(R9));
      xmov(A, xr(RDX), xr(R10));
      xtest(A, xr(RDX), xr(RDX));
      xjcc(A, CC_NE, loop);
      xmov(A, xr(RCX), xr(R8));  xshift(A, SH_SHL, xr(RAX), -1);
      xbind(A, fin);
      (void) z;
      xtest(A, xr(RAX), xr(RAX));
      if (di && !safe) xjcc(A, CC_S, deopt(g, num, d, NONE, NONE));
      else if (!safe) { slow = xnew(A);  xjcc(A, CC_S, slow); }
      put(g, d);
      break;
    }
    }
    break;
  }
#undef OVF
  xbind(A, done);
  if (slow >= 0) {
    xsec(A, 1);
    xbind(A, slow);
    matall(g, in);
    slot_op(g, in, num);
    xjmp(A, done);
    xsec(A, 0);
  }
}

static int wordable(gen * g, ins * in) {
  i64 c;
  int i;
  switch (in->op) {
  case O_ADD: case O_SUB: case O_MUL: case O_AND: case O_OR: case O_XOR:
  case O_EQ: case O_NE: case O_LT: case O_LE: case O_GT: case O_GE:
  case O_DIV: case O_MOD:
    return isint(g, in->a) && isint(g, in->b);
  case O_DIVMOD:
    return isint(g, in->a) && isint(g, in->b) && g->cls[in->d] == C_INT &&
        g->cls[in->e] == C_INT;
  case O_NEG: case O_NOT: case O_LNOT: return isint(g, in->a);
  case O_ADDMUL: case O_SUBMUL: return isint(g, in->a) && isint(g, in->b) &&
      g->cls[in->d] == C_INT;
  case O_SHL: return isint(g, in->a) && csmall(in->b, &c) && c >= 0 && c < 63;
  case O_SHR: return isint(g, in->a) && isint(g, in->b);
  case O_BUILTIN:
    i = in->fn;
    if (i == B_ABS || i == B_SGN) return isint(g, in->a);
    if (i == B_MIN || i == B_MAX || i == B_GCD) return isint(g, in->a) &&
        isint(g, in->b);
    return 0;
  }
  return 0;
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
  if (g->t2 && wordable(g, in)) int_op(g, in, num);
  else slot_op(g, in, num);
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
  int i, j, tier, back = -1;
  setup(g, r, 0);
  tier = xnew(A);
  Fi(f->b.n, g->blab[i] = xnew(A));
  Fi(f->nins, g->ilab[i] = xnew(A));
  g->exitl = xnew(A);
  if (cc_o.tiers > 1) {
    xaluw(A, A_SUB, 0, xp(r->calls), xi(1));
    xjcc(A, CC_E, tier);
    back = xnew(A);
    xbind(A, back);
  }
  prologue(g);
  Fi(f->b.n,
    block * b = &f->b.p[i];
    xbind(A, g->blab[i]);
    if (b->header && cc_o.tiers > 1) {
      int osr = xnew(A), resume = xnew(A), stay = xnew(A);
      xaluw(A, A_SUB, 0, xp(&r->ctr[i]), xi(1));
      xjcc(A, CC_E, osr);
      xbind(A, resume);
      xsec(A, 1);
      xbind(A, osr);
      xmov(A, xr(RDI), xi((i64) (uintptr_t) r));
      xmov(A, xr(RSI), xr(RBX));
      xmov(A, xr(RDX), xi(i));
      rtcall(g, R_OSR);
      xtest(A, xr(RAX), xr(RAX));
      xjcc(A, CC_E, stay);
      xjmpm(A, xr(RAX));
      xbind(A, stay);
      xjmp(A, resume);
      xsec(A, 0);
    }
    Fj(b->c.n,
      xbind(A, g->ilab[b->first + j]);
      ins_op(g, &b->c.p[j], b->first + j));
    xbind(A, g->ilab[b->first + b->c.n]);
    term(g, b, i, b->first + b->c.n));
  epilogue(g);
  if (cc_o.tiers > 1) {
    xsec(A, 1);
    xbind(A, tier);
    xpush(A, RDI);  xpush(A, RSI);
    xalu(A, A_SUB, xr(RSP), xi(8));
    xmov(A, xr(RDI), xi((i64) (uintptr_t) r));
    rtcall(g, R_TIERUP);
    xalu(A, A_ADD, xr(RSP), xi(8));
    xpop(A, RSI);  xpop(A, RDI);
    xjmpm(A, xp(r->entry));
    xsec(A, 0);
  }
  { void ** out = (void **) cc_alloc((sz) (f->nins + 1) * sizeof (void *));
    r->t1 = finish(g, g->ilab, f->nins, out);
    free(r->lab1);
    r->lab1 = out;
  }
  *r->entry = r->t1;
  cleanup(g);
  (void) back;
}

void cc_gen_t2(fnrt * r) {
  gen G, * g = &G;
  func * f = r->f;
  int i, j, k, nreg = 0;
  static const int regs[] = { R12, R13, R14, R15, RBP };
  u64 * w;
  int * osrl;
  setup(g, r, 1);
  Fi(f->nv,
    g->cls[i] =
        (u8) ((f->proven && f->proven[i]) ||
              (cc_o.spec && r->recompiles < 8 && !r->prof[i]) ? C_INT : C_BIG));
  w = (u64 *) cc_alloc((sz) (f->nv + 1) * sizeof (u64));
  Fi(f->b.n,
    block * b = &f->b.p[i];
    u64 wt = (u64) 1 << (3 * MIN(b->depth, 6));
    int u[64], m;
    Fj(b->c.n,
      m = cc_uses(&b->c.p[j], u);  Fk(m, w[u[k]] += wt);
      m = cc_defs(&b->c.p[j], u);  Fk(m, w[u[k]] += wt));
    if (b->k != K_JMP && ISVAR(b->a)) w[b->a] += wt;
    if (b->k == K_BR && ISVAR(b->b)) w[b->b] += wt);
  while (nreg < (int) ARRAY_LEN(regs)) {
    int best = -1;
    Fi(f->nv,
      if (g->cls[i] == C_INT && g->rg[i] < 0 && w[i] &&
          (best < 0 || w[i] > w[best])) best = i);
    if (best < 0) break;
    g->rg[best] = (i8) regs[nreg++];
  }
  free(w);
  memcpy(r->cls, g->cls, (sz) f->nv);
  Fi(f->b.n, g->blab[i] = xnew(A));
  g->exitl = xnew(A);
  osrl = (int *) cc_alloc((sz) (f->b.n + 1) * sizeof (int));
  prologue(g);
  Fi(f->nv, if (g->rg[i] >= 0) {
    if (i < f->np) xmov(A, xr(g->rg[i]), xm(RBX, i * SLOT + S_V));
    else xzero(A, g->rg[i]);
  });
  Fi(f->np, if (g->cls[i] == C_INT) {
    xalu(A, A_CMP, xm(RBX, i * SLOT + S_TAG), xi(0));
    xjcc(A, CC_NE, deopt(g, 0, i, NONE, NONE));
  });
  Fi(f->b.n,
    block * b = &f->b.p[i];
    xbind(A, g->blab[i]);
    Fj(b->c.n, ins_op(g, &b->c.p[j], b->first + j));
    term(g, b, i, b->first + b->c.n));
  epilogue(g);
  xsec(A, 1);
  Fi(f->b.n,
    osrl[i] = -1;
    if (!f->b.p[i].header) continue;
    osrl[i] = xnew(A);
    xbind(A, osrl[i]);
    Fj(f->nv,
      if (g->cls[j] == C_INT && g->rg[j] >= 0)
        xmov(A, xr(g->rg[j]), xm(RBX, j * SLOT + S_V)));
    xjmp(A, g->blab[i]));
  Fi(g->stubs.n,
    stub * s = &g->stubs.p[i];
    xbind(A, s->lab);
    Fj(f->nv,
       if (g->cls[j] == C_INT && g->rg[j] >= 0 && j != s->ex1 && j != s->ex2)
                xmov(A, xm(RBX, j * SLOT + S_V), xr(g->rg[j])));
    xmov(A, xr(RDI), xi((i64) (uintptr_t) r));
    xmov(A, xr(RSI), xi(s->var));
    rtcall(g, R_DEOPT);
    xjmpabs(A, r->lab1[s->num], 0));
  xsec(A, 0);
  r->t2 = finish(g, osrl, f->b.n, r->osr2);
  free(osrl);
  cleanup(g);
}

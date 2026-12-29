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

#define ZERO CST(cst_i64(0))
#define ONE CST(cst_i64(1))

static void mkmov(ins * i, int d, int a) {
  if (i->op == O_CALL || i->op == O_PRINT) free(i->args);
  i->op = O_MOV;  i->d = d;  i->e = NONE;  i->a = a;  i->b = NONE;  i->c = NONE;
  i->fn = -1;
  i->na = 0;  i->args = NULL;  i->f = 0;
}

static void mknop(ins * i) { mkmov(i, NONE, NONE);  i->op = O_NOP; }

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

#define FOLD_BITS (1 << 16)

static int eval(int op, int fn, az_ptr r, az_srcptr a, az_srcptr b,
                az_srcptr c) {
  switch (op) {
  case O_MOV: az_set(r, a);  return 1;
  case O_ADD: az_add(r, a, b);  return 1;
  case O_SUB: az_sub(r, a, b);  return 1;
  case O_MUL:
    if (az_nbits(a) + az_nbits(b) > FOLD_BITS) return 0;
    az_mul(r, a, b);  return 1;
  case O_DIV: if (!az_cmp_i64(b, 0)) return 0;  az_fdiv_q(r, a, b);  return 1;
  case O_QDIV:
    if (!az_cmp_i64(b, 0) || !az_divisible_p(a, b)) return 0;
    az_divexact(r, a, b);  return 1;
  case O_DIVLIN:
    if (!az_cmp_i64(c, 0)) return 0;
    az_mul_i64(r, a, fn);  az_add(r, r, b);  az_fdiv_q(r, r, c);  return 1;
  case O_MOD: if (!az_cmp_i64(b, 0)) return 0;  az_fdiv_r(r, a, b);  return 1;
  case O_POW:
    if (az_cmp_i64(b, 0) < 0) return 0;
    if (az_cmpabs_u64(a, 1) <= 0) {
      if (!az_cmp_i64(b, 0)) az_set_i64(r, 1);
      else if (az_cmp_i64(a, -1)) az_set(r, a);
      else az_set_i64(r, az_tstbit(b, 0) ? -1 : 1);
      return 1;
    }
    if (!az_fits_u64(b) ||
        (double) az_nbits(a) * (double) az_get_u64(b) > FOLD_BITS) return 0;
    az_pow_u64(r, a, az_get_u64(b));  return 1;
  case O_SHL:
    if (az_cmp_i64(b, 0) < 0) return 0;
    if (!az_cmp_i64(a, 0)) { az_set_i64(r, 0);  return 1; }
    if (!az_fits_u64(b) || az_get_u64(b) + az_nbits(a) > FOLD_BITS) return 0;
    az_mul_2exp(r, a, az_get_u64(b));  return 1;
  case O_SHR:
    if (az_cmp_i64(b, 0) < 0) return 0;
    if (!az_fits_u64(b) || az_get_u64(b) > az_nbits(a)) {
      az_set_i64(r, az_cmp_i64(a, 0) < 0 ? -1 : 0);  return 1;
    }
    az_fdiv_q_2exp(r, a, az_get_u64(b));  return 1;
  case O_AND: az_and(r, a, b);  return 1;
  case O_OR: az_ior(r, a, b);  return 1;
  case O_XOR: az_xor(r, a, b);  return 1;
  case O_EQ: az_set_i64(r, az_cmp(a, b) == 0);  return 1;
  case O_NE: az_set_i64(r, az_cmp(a, b) != 0);  return 1;
  case O_LT: az_set_i64(r, az_cmp(a, b) < 0);  return 1;
  case O_LE: az_set_i64(r, az_cmp(a, b) <= 0);  return 1;
  case O_GT: az_set_i64(r, az_cmp(a, b) > 0);  return 1;
  case O_GE: az_set_i64(r, az_cmp(a, b) >= 0);  return 1;
  case O_NEG: az_neg(r, a);  return 1;
  case O_NOT: az_com(r, a);  return 1;
  case O_LNOT: az_set_i64(r, az_cmp_i64(a, 0) == 0);  return 1;
  case O_POWM:
    if (!az_cmp_i64(c, 0) || az_cmp_i64(b, 0) < 0) return 0;
    { az_t m;
      az_init(m);
      az_abs(m, c);
      az_powm(r, a, b, m);
      if (az_cmp_i64(c, 0) < 0 && az_cmp_i64(r, 0)) az_add(r, r, c);
      az_clear(m);
    }
    return 1;
  case O_BUILTIN:
    switch (fn) {
    case B_GCD: az_gcd(r, a, b);  return 1;
    case B_LCM: az_lcm(r, a, b);  return 1;
    case B_ISQRT: if (az_cmp_i64(a, 0) < 0) return 0;  az_sqrt(r, a);  return 1;
    case B_ABS: az_abs(r, a);  return 1;
    case B_MIN: az_set(r, az_cmp(a, b) <= 0 ? a : b);  return 1;
    case B_MAX: az_set(r, az_cmp(a, b) >= 0 ? a : b);  return 1;
    case B_FAC: if (az_cmp_i64(a, 0) < 0 || az_cmp_i64(a, 3000) > 0) return 0;
    az_fac_u64(r, az_get_u64(a));  return 1;
    case B_FIB: if (az_cmp_i64(a, 0) < 0 || az_cmp_i64(a, 30000) > 0) return 0;
    az_fib_u64(r, az_get_u64(a));  return 1;
    case B_BIN:
      if (az_cmp_i64(b, 0) < 0) { az_set_i64(r, 0);  return 1; }
      if (az_cmp_i64(a, 0) < 0 || az_cmp_i64(a, 3000) > 0) return 0;
      az_bin_uu(r, az_get_u64(a), az_get_u64(b));  return 1;
    case B_ISPRIME: if (az_nbits(a) > 256) return 0;
    az_set_i64(r, az_probab_prime_p(a, 30) > 0);  return 1;
    case B_NEXTPRIME: if (az_nbits(a) > 128) return 0;  az_nextprime(r, a);
    return 1;
    case B_BITS: az_set_u64(r, az_nbits(a));  return 1;
    case B_POPCOUNT: { az_t t;  az_init(t);  az_abs(t, a);
                      az_set_u64(r, az_popcount(t));  az_clear(t);  return 1; }
    case B_SGN: az_set_i64(r, az_cmp_i64(a, 0) > 0 ? 1 : az_cmp_i64(a, 0) < 0 ?
                           -1 : 0);  return 1;
    case B_NUM: case B_FLOOR: case B_CEIL: az_set(r, a);  return 1;
    case B_DEN: az_set_i64(r, 1);  return 1;
    }
    return 0;
  }
  return 0;
}

static int cmp_holds(int cmp, int c) {
  switch (cmp) {
  case O_EQ: return c == 0;
  case O_NE: return c != 0;
  case O_LT: return c < 0;
  case O_LE: return c <= 0;
  case O_GT: return c > 0;
  }
  return c >= 0;
}

#define L_TOP (-2)
#define L_BOT (-1)

static int lval(const int * st, int x) {
  return x == NONE ? L_BOT : ISCST(x) ? CST(x) : st[x];
}

static void transfer(int * st, ins * in, int rewrite) {
  int u[3], k, d[4], nd, r = L_BOT, j, top;
  if (in->op == O_NOP) return;
  u[0] = lval(st, in->a);  u[1] = lval(st, in->b);  u[2] = lval(st, in->c);
  top = u[0] == L_TOP || u[1] == L_TOP || u[2] == L_TOP;
  if ((in->op == O_ADDMUL || in->op == O_SUBMUL) && st[in->d] == L_TOP) top = 1;
  if (in->op == O_CALL || in->op == O_PRINT)
    Fj(in->na, if (ISVAR(in->args[j]) && st[in->args[j]] == L_TOP) top = 1);
  if (top) r = L_TOP;
  else if (in->op == O_ADDMUL || in->op == O_SUBMUL) {
    if (u[0] >= 0 && u[1] >= 0 && st[in->d] >= 0) {
      az_t t, x;
      az_init(t);  az_init(x);
      if (eval(O_MUL, 0, t, cst_get(u[0]), cst_get(u[1]), NULL)) {
        if (in->op == O_ADDMUL) az_add(x, cst_get(st[in->d]), t);
        else az_sub(x, cst_get(st[in->d]), t);
        r = cst_intern(x);
      }
      az_clear(t);  az_clear(x);
    }
  } else if (in->op != O_CALL && in->op != O_PRINT && in->op != O_DIVMOD &&
             in->op != O_SWAP) {
    int ok = (in->a == NONE || u[0] >= 0) && (in->b == NONE || u[1] >= 0) &&
        (in->c == NONE || u[2] >= 0);
    if (ok) {
      az_t x;
      az_init(x);
      if (eval(in->op, in->fn, x, in->a == NONE ? NULL : cst_get(u[0]),
               in->b == NONE ? NULL : cst_get(u[1]),
               in->c == NONE ? NULL : cst_get(u[2]))) r = cst_intern(x);
      az_clear(x);
    }
  }
  if (rewrite) {
    if (ISVAR(in->a) && u[0] >= 0) in->a = CST(u[0]);
    if (ISVAR(in->b) && u[1] >= 0) in->b = CST(u[1]);
    if (ISVAR(in->c) && u[2] >= 0) in->c = CST(u[2]);
    if (in->op == O_CALL || in->op == O_PRINT)
      Fj(in->na,
        if (ISVAR(in->args[j]) && st[in->args[j]] >= 0)
          in->args[j] = CST(st[in->args[j]]));
    if (r >= 0 && in->op != O_MOV) mkmov(in, in->d, CST(r));
  }
  nd = cc_defs(in, d);
  Fk(nd, st[d[k]] = top ? L_TOP : L_BOT);
  if (r >= 0 && ISVAR(in->d)) st[in->d] = r;
}

static void constprop(func * f) {
  int n = f->b.n, nv = f->nv, i, j, k, changed, zero = cst_i64(0);
  int * out = (int *) cc_alloc((sz) (n * nv + 1) * sizeof (int)),
      * st = (int *) cc_alloc((sz) (nv + 1) * sizeof (int));
  u8 * reach = (u8 *) cc_alloc((sz) n), * ex = (u8 *) cc_alloc((sz) n * 2);
  Fi(n * nv, out[i] = L_TOP);
  reach[0] = 1;
  do {
    changed = 0;
    Fi(n,
      block * b = &f->b.p[i];
      int t = 1, e = 1;
      if (!reach[i]) continue;
      if (i == 0) { Fj(nv, st[j] = j < f->np ? L_BOT : zero); }
      else {
        Fj(nv, st[j] = L_TOP);
        Fk(b->npred,
          int p = b->pred[k];
          if (!reach[p] || (!(f->b.p[p].t == i && ex[2 * p])
                            && !(f->b.p[p].k == K_BR && f->b.p[p].f == i &&
                                 ex[2 * p + 1]))) continue;
          Fj(nv,
            int a = st[j], c = out[p * nv + j];
            st[j] = a == L_TOP ? c : c == L_TOP ? a : a == c ? a : L_BOT));
      }
      Fj(b->c.n, transfer(st, &b->c.p[j], 0));
      if (b->k == K_BR) {
        int x = lval(st, b->a), y = lval(st, b->b);
        if (x >= 0 && y >= 0) {
          int h = cmp_holds(b->cmp, az_cmp(cst_get(x), cst_get(y)));  t = h;
          e = !h;
        }
      }
      if (b->k != K_RET) {
        if (t && !ex[2 * i]) { ex[2 * i] = 1;  changed = 1; }
        if (t && !reach[b->t]) { reach[b->t] = 1;  changed = 1; }
        if (b->k == K_BR && e && !ex[2 * i + 1]) {
          ex[2 * i + 1] = 1;  changed = 1;
        }
        if (b->k == K_BR && e && !reach[b->f]) {
          reach[b->f] = 1;  changed = 1;
        }
      }
      Fj(nv,
        if (out[i * nv + j] != st[j]) { out[i * nv + j] = st[j];
                                       changed = 1; }));
  } while (changed);
  Fi(n,
    block * b = &f->b.p[i];
    if (!reach[i]) continue;
    if (i == 0) { Fj(nv, st[j] = j < f->np ? L_BOT : zero); }
    else {
      Fj(nv, st[j] = L_TOP);
      Fk(b->npred,
        int p = b->pred[k];
        if (!reach[p] || (!(f->b.p[p].t == i && ex[2 * p])
                          && !(f->b.p[p].k == K_BR && f->b.p[p].f == i &&
                               ex[2 * p + 1]))) continue;
        Fj(nv,
          int a = st[j], c = out[p * nv + j];
          st[j] = a == L_TOP ? c : c == L_TOP ? a : a == c ? a : L_BOT));
    }
    Fj(b->c.n, transfer(st, &b->c.p[j], 1));
    if (b->k == K_BR || b->k == K_RET) {
      int x = lval(st, b->a), y = b->k == K_BR ? lval(st, b->b) : L_BOT;
      if (ISVAR(b->a) && x >= 0) b->a = CST(x);
      if (b->k == K_BR && ISVAR(b->b) && y >= 0) b->b = CST(y);
      if (b->k == K_BR && ISCST(b->a) && ISCST(b->b)) {
        int h = cmp_holds(b->cmp,
                          az_cmp(cst_get(CST(b->a)), cst_get(CST(b->b))));
        b->k = K_JMP;
        if (!h) b->t = b->f;
        ex[2 * i] = 1;  ex[2 * i + 1] = 0;
      }
    });
  free(out);  free(st);  free(reach);  free(ex);
}

static int pow2(int x, u64 * k) {
  az_srcptr z;
  if (!ISCST(x)) return 0;
  z = cst_get(CST(x));
  if (az_cmp_i64(z, 0) <= 0 || az_popcount(z) != 1) return 0;
  *k = az_nbits(z) - 1;
  return 1;
}

static int isval(int x, i64 v) {
  i64 w;
  return ISCST(x) && cst_small(CST(x), &w) && w == v;
}

static int mirror(int cmp) {
  switch (cmp) {
  case O_LT: return O_GT;
  case O_GT: return O_LT;
  case O_LE: return O_GE;
  case O_GE: return O_LE;
  }
  return cmp;
}

static int ratv(func * f, int x) { return ISVAR(x) && f->rat[x]; }

static int ratdef(func * f, const ins * i) {
  switch (i->op) {
  case O_QDIV: case O_CALL: return 1;
  case O_MOV: case O_NEG: case O_POW: return ratv(f, i->a);
  case O_SWAP: return ratv(f, i->a) || ratv(f, i->d);
  case O_ADD: case O_SUB: case O_MUL: case O_MOD: case O_SHL:
    return ratv(f, i->a) || ratv(f, i->b);
  case O_ADDMUL: case O_SUBMUL:
    return ratv(f, i->a) || ratv(f, i->b) || ratv(f, i->d);
  case O_POWM: return ratv(f, i->a) || ratv(f, i->c);
  case O_BUILTIN:
    if (i->fn == B_ABS) return ratv(f, i->a);
    if (i->fn == B_MIN || i->fn == B_MAX)
      return ratv(f, i->a) || ratv(f, i->b);
    return 0;
  }
  return 0;
}

static int mark(func * f, int x) {
  if (!ISVAR(x) || f->rat[x]) return 0;
  f->rat[x] = 1;
  return 1;
}

void cc_rats(func * f) {
  int i, j, changed;
  free(f->rat);
  f->rat = (u8 *) cc_alloc((sz) f->nv + 1);
  if (!cc_hasrat) return;
  Fi(f->np, f->rat[i] = 1);
  do {
    changed = 0;
    Fi(f->b.n, Fj(f->b.p[i].c.n,
      ins * in = &f->b.p[i].c.p[j];
      if (ratdef(f, in))
        changed |= mark(f, in->d) | (in->op == O_SWAP && mark(f, in->a));
      if (in->op == O_DIVMOD && (ratv(f, in->a) || ratv(f, in->b)))
        changed |= mark(f, in->e)));
  } while (changed);
}

static void simplify(func * f) {
  int i, j;
  u64 k;
  Fi(f->b.n,
    block * b = &f->b.p[i];
    Fj(b->c.n,
      ins * in = &b->c.p[j];
      int op = in->op;
      if ((op == O_ADD || op == O_MUL || op == O_AND || op == O_OR ||
           op == O_XOR || op == O_EQ || op == O_NE ||
           (op == O_BUILTIN &&
            (in->fn == B_GCD || in->fn == B_LCM || in->fn == B_MIN ||
             in->fn == B_MAX))) &&
          ISCST(in->a) && !ISCST(in->b)) SWAP(int, in->a, in->b);
      if (op >= O_LT && op <= O_GE && ISCST(in->a) && !ISCST(in->b)) {
        SWAP(int, in->a, in->b);  in->op = (u8) (op = mirror(op));
      }
      switch (op) {
      case O_ADD: case O_OR: case O_XOR: case O_SHL: case O_SHR:
        if (isval(in->b, 0) && !(op == O_SHR && ratv(f, in->a)))
          mkmov(in, in->d, in->a);
        else if (op == O_XOR && in->a == in->b) mkmov(in, in->d, ZERO);
        else if (op == O_OR && in->a == in->b) mkmov(in, in->d, in->a);
        break;
      case O_SUB:
        if (isval(in->b, 0)) mkmov(in, in->d, in->a);
        else if (isval(in->a, 0)) {
          in->op = O_NEG;  in->a = in->b;  in->b = NONE;
        } else if (in->a == in->b) mkmov(in, in->d, ZERO);
        break;
      case O_MUL:
        if (isval(in->b, 0)) mkmov(in, in->d, ZERO);
        else if (isval(in->b, 1)) mkmov(in, in->d, in->a);
        else if (isval(in->b, -1)) { in->op = O_NEG;  in->b = NONE; }
        else if (pow2(in->b, &k)) {
          in->op = O_SHL;  in->b = CST(cst_i64((i64) k));
        }
        break;
      case O_DIV:
        if (isval(in->b, 1) && !ratv(f, in->a)) mkmov(in, in->d, in->a);
        else if (isval(in->b, -1) && !ratv(f, in->a)) {
          in->op = O_NEG;  in->b = NONE;
        } else if (pow2(in->b, &k)) {
          in->op = O_SHR;  in->b = CST(cst_i64((i64) k));
        }
        break;
      case O_MOD:
        if (ratv(f, in->a)) break;
        if (isval(in->b, 1) || isval(in->b, -1)) mkmov(in, in->d, ZERO);
        else if (pow2(in->b, &k)) {
          az_t m;
          az_init(m);
          az_set_u64(m, 1);  az_mul_2exp(m, m, k);  az_sub_u64(m, m, 1);
          in->op = O_AND;  in->b = CST(cst_intern(m));
          az_clear(m);
        }
        break;
      case O_POW:
        if (isval(in->b, 0)) mkmov(in, in->d, ONE);
        else if (isval(in->b, 1)) mkmov(in, in->d, in->a);
        else if (isval(in->b, 2)) { in->op = O_MUL;  in->b = in->a; }
        else if (isval(in->a, 2)) { in->op = O_SHL;  in->a = ONE; }
        break;
      case O_AND:
        if (isval(in->b, 0)) mkmov(in, in->d, ZERO);
        else if (isval(in->b, -1) || in->a == in->b) mkmov(in, in->d, in->a);
        break;
      case O_BUILTIN:
        if (ratv(f, in->a)) break;
        if (in->fn == B_NUM || in->fn == B_FLOOR || in->fn == B_CEIL)
          mkmov(in, in->d, in->a);
        else if (in->fn == B_DEN) mkmov(in, in->d, ONE);
        break;
      });
    if (b->k == K_BR && ISCST(b->a) && !ISCST(b->b)) {
      SWAP(int, b->a, b->b);  b->cmp = (u8) mirror(b->cmp);
    });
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

static int dominates(func * f, int a, int b) {
  while (b != a && b != 0) b = f->b.p[b].idom;
  return a == b;
}

static void subst(ins * in, int from, int to) {
  int k;
  if (in->a == from) in->a = to;
  if (in->b == from) in->b = to;
  if (in->c == from) in->c = to;
  if (in->op == O_CALL || in->op == O_PRINT)
    Fk(in->na, if (in->args[k] == from) in->args[k] = to);
}

static void copyprop(func * f) {
  int nv = f->nv, i, j, k, m, u[64];
  int * cp = (int *) cc_alloc((sz) (nv + 1) * sizeof (int)),
      * defs = (int *) cc_alloc((sz) (nv + 1) * sizeof (int));
  int * uses = (int *) cc_alloc((sz) (nv + 1) * sizeof (int)),
      * dblk = (int *) cc_alloc((sz) (nv + 1) * sizeof (int));
  int * dpos = (int *) cc_alloc((sz) (nv + 1) * sizeof (int));
  Fi(f->b.n,
    block * b = &f->b.p[i];
    Fk(nv, cp[k] = NONE);
    Fj(b->c.n,
      ins * in = &b->c.p[j];
      int v;
      if (ISVAR(in->a) && cp[in->a] != NONE) in->a = cp[in->a];
      if (ISVAR(in->b) && cp[in->b] != NONE) in->b = cp[in->b];
      if (ISVAR(in->c) && cp[in->c] != NONE) in->c = cp[in->c];
      if (in->op == O_CALL || in->op == O_PRINT)
        Fk(in->na,
          if (ISVAR(in->args[k]) && cp[in->args[k]] != NONE)
            in->args[k] = cp[in->args[k]]);
      m = cc_defs(in, u);
      Fk(m,
        v = u[k];
        cp[v] = NONE;
        { int w;  for (w = 0; w < nv; w++) if (cp[w] == v) cp[w] = NONE; });
      if (in->op == O_MOV && ISVAR(in->d) && in->a != in->d) cp[in->d] = in->a;
      if (in->op == O_MOV && in->a == in->d) in->op = O_NOP);
    if (b->k != K_JMP && ISVAR(b->a) && cp[b->a] != NONE) b->a = cp[b->a];
    if (b->k == K_BR && ISVAR(b->b) && cp[b->b] != NONE) b->b = cp[b->b]);
  counts(f, defs, uses);
  Fi(nv, dblk[i] = -1);
  Fi(f->b.n, Fj(f->b.p[i].c.n,
    m = cc_defs(&f->b.p[i].c.p[j], u);
    Fk(m, dblk[u[k]] = i;  dpos[u[k]] = j)));
  Fi(f->b.n, Fj(f->b.p[i].c.n,
    ins * in = &f->b.p[i].c.p[j];
    int d = in->d, s = in->a, x, y;
    if (in->op != O_MOV || !ISVAR(d) || defs[d] != 1 || !ISVAR(s) || s == d)
      continue;
    if (defs[s] > 1) continue;
    if (defs[s] == 0 && s >= f->np) continue;
    if (defs[s] == 1 &&
        !(dblk[s] == i ? dpos[s] < j : dominates(f, dblk[s], i))) continue;
    for (x = 0; x < f->b.n; x++) {
      block * b = &f->b.p[x];
      if (!dominates(f, i, x)) continue;
      for (y = x == i ? j + 1 : 0; y < b->c.n; y++) subst(&b->c.p[y], d, s);
      if (b->k != K_JMP && b->a == d) b->a = s;
      if (b->k == K_BR && b->b == d) b->b = s;
    }));
  free(cp);  free(defs);  free(uses);  free(dblk);  free(dpos);
}

static void coalesce(func * f) {
  int nv = f->nv, i, j, k, m, u[64];
  int * defs = (int *) cc_alloc((sz) (nv + 1) * sizeof (int)),
      * uses = (int *) cc_alloc((sz) (nv + 1) * sizeof (int));
  counts(f, defs, uses);
  Fi(f->b.n,
    block * b = &f->b.p[i];
    Fj(b->c.n,
      ins * mv = &b->c.p[j];
      int t = mv->a, x = mv->d, p, ok = 1;
      if (mv->op != O_MOV || !ISVAR(t) || !ISVAR(x) || t == x ||
          f->vsym.p[t] >= 0 || t < f->np) continue;
      if (defs[t] != 1 || uses[t] != 1) continue;
      for (p = j - 1; p >= 0; p--) {
        ins * q = &b->c.p[p];
        int dd[4], nd = cc_defs(q, dd), hit = 0;
        Fk(nd, if (dd[k] == t) hit = 1);
        if (hit) break;
        Fk(nd, if (dd[k] == x) ok = 0);
        m = cc_uses(q, u);
        Fk(m, if (u[k] == x) ok = 0);
        if (!ok) break;
      }
      if (p < 0 || !ok) continue;
      { ins * q = &b->c.p[p];
        if (q->op == O_SWAP || q->op == O_DIVMOD || q->op == O_ADDMUL ||
            q->op == O_SUBMUL || q->d != t) continue;
        q->d = x;
        mv->op = O_NOP;
      }));
  free(defs);  free(uses);
  compact(f);
}

static int commutes(const ins * i) {
  return i->op == O_ADD || i->op == O_MUL || i->op == O_AND || i->op == O_OR ||
      i->op == O_XOR ||
         i->op == O_EQ || i->op == O_NE ||
         (i->op == O_BUILTIN &&
          (i->fn == B_GCD || i->fn == B_LCM || i->fn == B_MIN ||
           i->fn == B_MAX));
}

static void cse(func * f) {
  int i, j, k, m, u[64];
  VEC(int) tab = { 0 };
  Fi(f->b.n,
    block * b = &f->b.p[i];
    tab.n = 0;
    Fj(b->c.n,
      ins * in = &b->c.p[j];
      int found = -1, nd, dd[4];
      if (in->op != O_MOV && in->op != O_SWAP && in->op != O_NOP &&
          in->op != O_CALL && in->op != O_PRINT &&
          in->op != O_DIVMOD && in->op != O_ADDMUL && in->op != O_SUBMUL &&
              ISVAR(in->d)) {
        if (commutes(in) && ISVAR(in->a) && ISVAR(in->b) && in->a > in->b)
          SWAP(int, in->a, in->b);
        if (commutes(in) && ISCST(in->a) && !ISCST(in->b))
          SWAP(int, in->a, in->b);
        Fk(tab.n,
          ins * q = &b->c.p[tab.p[k]];
          if (q->op == in->op && q->fn == in->fn && q->a == in->a &&
              q->b == in->b && q->c == in->c) {
            found = tab.p[k];  break;
          });
      }
      if (found >= 0) mkmov(in, in->d, b->c.p[found].d);
      nd = cc_defs(in, dd);
      { int w = 0;
        Fk(tab.n,
          ins * q = &b->c.p[tab.p[k]];
          int x, kill = 0;
          for (x = 0; x < nd; x++)
            if (q->a == dd[x] || q->b == dd[x] || q->c == dd[x] ||
                q->d == dd[x]) kill = 1;
          if (!kill) tab.p[w++] = tab.p[k]);
        tab.n = w;
      }
      if (found < 0 && in->op != O_MOV && in->op != O_SWAP && in->op != O_NOP &&
          cc_pure(in) && in->op != O_DIVMOD &&
          in->op != O_ADDMUL && in->op != O_SUBMUL && ISVAR(in->d) &&
              in->a != in->d && in->b != in->d && in->c != in->d)
        vpush(tab, j);
      (void) m;  (void) u));
  free(tab.p);
}

static int dce(func * f) {
  int i, j, k, m, u[64], removed = 0, any;
  u64 * live;
  do {
    any = 0;
    cc_live(f);
    live = (u64 *) cc_alloc((sz) (f->lw + 1) * 8);
    Fi(f->b.n,
      block * b = &f->b.p[i];
      memcpy(live, b->lout, (sz) f->lw * 8);
      if (b->k != K_JMP && ISVAR(b->a)) live[b->a >> 6] |= (u64)
        1 << (b->a & 63);
      if (b->k == K_BR && ISVAR(b->b)) live[b->b >> 6] |= (u64)
        1 << (b->b & 63);
      for (j = b->c.n - 1; j >= 0; j--) {
        ins * in = &b->c.p[j];
        int dd[4], nd = cc_defs(in, dd), dead = nd > 0;
        if (in->op == O_NOP) continue;
        Fk(nd, if (LIVE(live, dd[k])) dead = 0);
        if (in->op == O_MOV && in->a == in->d) dead = 1;
        if (dead && cc_pure(in)) { mknop(in);  removed++;  any = 1;  continue; }
        if (in->op == O_DIVMOD) {
          if (!LIVE(live, in->d)) {
            in->op = O_MOD;  in->d = in->e;  in->e = NONE;
          } else if (!LIVE(live, in->e)) { in->op = O_DIV;  in->e = NONE; }
        }
        Fk(nd, live[dd[k] >> 6] &= ~((u64) 1 << (dd[k] & 63)));
        m = cc_uses(in, u);
        Fk(m, live[u[k] >> 6] |= (u64) 1 << (u[k] & 63));
      });
    free(live);
    compact(f);
  } while (any);
  return removed;
}

static int untouched(block * b, int from, int to, int v) {
  int p, k, dd[4], nd;
  for (p = from; p < to; p++) {
    nd = cc_defs(&b->c.p[p], dd);
    Fk(nd, if (dd[k] == v) return 0);
  }
  return 1;
}

static int unread(block * b, int from, int to, int v) {
  int p, k, u[64], m;
  for (p = from; p < to; p++) {
    m = cc_uses(&b->c.p[p], u);
    Fk(m, if (u[k] == v) return 0);
  }
  return 1;
}

static void fuse(func * f) {
  int nv = f->nv, i, j, p;
  int * defs = (int *) cc_alloc((sz) (nv + 1) * sizeof (int)),
      * uses = (int *) cc_alloc((sz) (nv + 1) * sizeof (int));
  counts(f, defs, uses);
  Fi(f->b.n,
    block * b = &f->b.p[i];
    Fj(b->c.n,
      ins * in = &b->c.p[j];
      int x = in->d, t = NONE, sub = 0;
      if ((in->op == O_ADD || in->op == O_SUB) && ISVAR(x)) {
        if (in->a == x && ISVAR(in->b)) { t = in->b;  sub = in->op == O_SUB; }
        else if (in->op == O_ADD && in->b == x && ISVAR(in->a)) t = in->a;
        if (t != NONE && t != x && defs[t] == 1 && uses[t] == 1 &&
            f->vsym.p[t] < 0)
          for (p = j - 1; p >= 0; p--) {
            ins * q = &b->c.p[p];
            i64 sh;
            if (q->d == t && q->op == O_SHL && ISVAR(q->a) && ISCST(q->b) &&
                cst_small(CST(q->b), &sh) && sh >= 0 && sh < 62 &&
                untouched(b, p + 1, j, q->a) && q->a != x) {
              in->op = (u8) (sub ? O_SUBMUL : O_ADDMUL);
              in->a = q->a;  in->b = CST(cst_i64((i64) 1 << sh));
              mknop(q);
              break;
            }
            if (q->d == t && q->op == O_MUL) {
              if (untouched(b, p + 1, j, q->a) &&
                  untouched(b, p + 1, j, q->b) && q->a != x && q->b != x) {
                in->op = (u8) (sub ? O_SUBMUL : O_ADDMUL);
                in->a = q->a;  in->b = q->b;
                mknop(q);
              }
              break;
            }
            if (q->d == t || q->e == t) break;
          }
      }
      if (in->op == O_DIV && in->fn != 1 && ISVAR(in->a) && defs[in->a] == 1 &&
          uses[in->a] == 1 && f->vsym.p[in->a] < 0)
        for (p = j - 1; p >= 0; p--) {
          ins * q = &b->c.p[p];
          if (q->d == in->a) {
            int sa = q->a, sb = q->b, m = -1, s, pm;
            i64 kk = 1, c;
            if (q->op != O_ADD || !untouched(b, p + 1, j, sa) ||
                !untouched(b, p + 1, j, sb)) break;
            for (s = 0; s < 2 && m < 0; s++) {
              int u = s ? sb : sa;
              if (!ISVAR(u) || defs[u] != 1 || uses[u] != 1 ||
                  f->vsym.p[u] >= 0) continue;
              for (pm = p - 1; pm >= 0; pm--) {
                ins * r = &b->c.p[pm];
                int v = NONE;
                if (r->d != u && r->e != u) continue;
                if (r->op == O_MUL && ISVAR(r->a) && ISCST(r->b) &&
                    cst_small(CST(r->b), &c) && c >= 0 && c < 1 << 30) v = r->a;
                else if (r->op == O_MUL && ISVAR(r->b) && ISCST(r->a) &&
                         cst_small(CST(r->a), &c)
                         && c >= 0 && c < 1 << 30) v = r->b;
                else if (r->op == O_SHL && ISVAR(r->a) && ISCST(r->b) &&
                         cst_small(CST(r->b), &c)
                         && c >= 0 && c < 30) { v = r->a;  c = (i64) 1 << c; }
                if (v != NONE && untouched(b, pm + 1, j, v)) {
                  m = pm;  kk = c;  sa = v;  sb = s ? q->a : q->b;
                }
                break;
              }
            }
            in->op = O_DIVLIN;  in->c = in->b;  in->a = sa;  in->b = sb;
            in->fn = (int) kk;
            mknop(q);
            if (m >= 0) mknop(&b->c.p[m]);
            break;
          }
          if (q->e == in->a) break;
        }
      if (in->op == O_MOD && ISVAR(in->a) && defs[in->a] == 1 &&
          uses[in->a] == 1 && f->vsym.p[in->a] < 0)
        for (p = j - 1; p >= 0; p--) {
          ins * q = &b->c.p[p];
          if (q->d == in->a && q->op == O_POW) {
            if (untouched(b, p + 1, j, q->a) && untouched(b, p + 1, j, q->b)) {
              in->op = O_POWM;  in->c = in->b;  in->a = q->a;  in->b = q->b;
              in->fn = 1;
              mknop(q);
            }
            break;
          }
          if (q->d == in->a) break;
        }
      if (in->op == O_DIV && ISVAR(in->b))
        for (p = j - 1; p >= 0; p--) {
          ins * q = &b->c.p[p];
          if (q->d == in->b) {
            if (q->op == O_BUILTIN && q->fn == B_GCD &&
                (q->a == in->a || q->b == in->a) &&
                untouched(b, p + 1, j, in->a))
              in->fn = 1;
            break;
          }
          if (q->e == in->b) break;
        }
      if ((in->op == O_DIV || in->op == O_MOD) && ISVAR(in->d) &&
          in->d != in->a && in->d != in->b)
        for (p = j + 1; p < b->c.n; p++) {
          ins * q = &b->c.p[p];
          if (q->op == (in->op == O_DIV ? O_MOD : O_DIV) && q->a == in->a &&
              q->b == in->b && ISVAR(q->d) &&
              q->d != in->d && untouched(b, j + 1, p, in->a) &&
                  untouched(b, j + 1, p, in->b) &&
              untouched(b, j + 1, p, q->d) && unread(b, j + 1, p, q->d) &&
                  untouched(b, j + 1, p, in->d)) {
            int quo = in->op == O_DIV ? in->d : q->d,
    rem = in->op == O_DIV ? q->d : in->d;
            in->op = O_DIVMOD;  in->d = quo;  in->e = rem;
            mknop(q);
            break;
          }
          if (!untouched(b, p, p + 1, in->a) ||
              !untouched(b, p, p + 1, in->b) ||
                  !untouched(b, p, p + 1, in->d)) break;
        }));
  free(defs);  free(uses);
  compact(f);
}

static int traps(const ins * i) {
  switch (i->op) {
  case O_DIVLIN: return !ISCST(i->c) || isval(i->c, 0);
  case O_DIV: case O_QDIV: case O_MOD: case O_DIVMOD: case O_POWM:
    return !ISCST(i->op == O_POWM ? i->c : i->b) ||
        isval(i->op == O_POWM ? i->c : i->b, 0) || i->op == O_POWM;
  case O_POW: case O_SHL: case O_SHR: return !ISCST(i->b) ||
      az_cmp_i64(cst_get(CST(i->b)), 0) < 0;
  case O_BUILTIN: return i->fn == B_ISQRT || i->fn == B_FAC || i->fn == B_FIB ||
      i->fn == B_BIN;
  }
  return 0;
}

static int licm(func * f) {
  int n = f->b.n, nv = f->nv, h, i, j, k, m, u[64], moved = 0, changed;
  u8 * in = (u8 *) cc_alloc((sz) n);
  int * st = (int *) cc_alloc((sz) n * sizeof (int)),
      * ldefs = (int *) cc_alloc((sz) (nv + 1) * sizeof (int));
  cc_live(f);
  for (h = n - 1; h >= 0; h--) {
    block * hb = &f->b.p[h];
    int pre = -1;
    if (!hb->header) continue;
    cc_loop(f, h, in, st);
    Fi(hb->npred,
      int p = hb->pred[i];
      if (in[p]) continue;
      if (pre >= 0) { pre = -2;  break; }
      pre = p);
    if (pre < 0 || f->b.p[pre].k != K_JMP) continue;
    do {
      changed = 0;
      memset(ldefs, 0, (sz) nv * sizeof (int));
      Fi(n,
        if (in[i])
          Fj(f->b.p[i].c.n, m = cc_defs(&f->b.p[i].c.p[j], u);  Fk(m, ldefs[u[k]]++)));
      Fi(n,
        block * b = &f->b.p[i];
        int all = 1;
        if (!in[i]) continue;
        Fk(n,
          block * e = &f->b.p[k];
          if (!in[k]) continue;
          if ((e->k == K_BR &&
               (!in[e->t] || !in[e->f] || e->t == h || e->f == h))
              || (e->k == K_JMP && (!in[e->t] || e->t == h)) || e->k == K_RET)
            if (!dominates(f, i, k)) all = 0);
        Fj(b->c.n,
          ins * q = &b->c.p[j];
          int ok = 1, x, d;
          if (!cc_pure(q) || q->op == O_NOP || q->op == O_SWAP ||
              q->op == O_ADDMUL || q->op == O_SUBMUL
              || q->op == O_DIVMOD) continue;
          if (q->op == O_MOV && ISVAR(q->a)) continue;
          d = q->d;
          if (!ISVAR(d) || ldefs[d] != 1 || LIVE(hb->lin, d)) continue;
          m = cc_uses(q, u);
          Fk(m, if (ldefs[u[k]]) ok = 0);
          if (!ok) continue;
          if (traps(q) && !all) continue;
          if (!all) {
            Fk(n,
              block * e = &f->b.p[k];
              if (!in[k]) continue;
              if (e->k != K_RET && !in[e->t] && LIVE(f->b.p[e->t].lin, d))
                ok = 0;
              if (e->k == K_BR && !in[e->f] && LIVE(f->b.p[e->f].lin, d))
                ok = 0);
            if (!ok) continue;
          }
          { ins c = *q;
            block * pb = &f->b.p[pre];
            q->op = O_NOP;  q->args = NULL;
            vpush(pb->c, c);
            b = &f->b.p[i];
            ldefs[d] = 0;
            moved++;  changed = 1;
            (void) x;
          }));
    } while (changed);
  }
  free(in);  free(st);  free(ldefs);
  compact(f);
  return moved;
}

static int addblock(func * f, int t) {
  block b;
  memset(&b, 0, sizeof b);
  b.k = K_JMP;  b.a = NONE;  b.b = NONE;  b.t = t;  b.f = -1;
  vpush(f->b, b);
  return f->b.n - 1;
}

static ins mkins(int op, int d, int a, int b) {
  ins i;
  memset(&i, 0, sizeof i);
  i.op = (u8) op;  i.d = d;  i.e = NONE;  i.a = a;  i.b = b;  i.c = NONE;
  i.fn = -1;
  return i;
}

static int site(const ins * q, int r, i64 * lim) {
  i64 x;
  if (q->op != O_MUL || q->d != r || (q->a == r) == (q->b == r)) return 0;
  x = q->a == r ? q->ub : q->ua;
  if (x < 2 || x > 3037000499LL) return 0;
  *lim = INT64_MAX / x;
  return 1;
}

static int gathers(func * f, const u8 * in, int r) {
  int i, j, k, m, u[64];
  i64 lim;
  Fi(f->b.n,
    block * b = &f->b.p[i];
    if (!in[i]) continue;
    if ((b->k != K_JMP && b->a == r) || (b->k == K_BR && b->b == r)) return 0;
    Fj(b->c.n,
      ins * q = &b->c.p[j];
      int hit = 0;
      m = cc_defs(q, u);  Fk(m, hit |= u[k] == r);
      m = cc_uses(q, u);  Fk(m, hit |= u[k] == r);
      if (hit && !site(q, r, &lim)) return 0));
  return 1;
}

static void split(func * f, int bi, int j, int r, int w, i64 lim) {
  int fb = addblock(f, -1), rb = addblock(f, -1), k;
  block * b = &f->b.p[bi], * F = &f->b.p[fb], * R = &f->b.p[rb];
  ins q = b->c.p[j];
  F->t = rb;
  vpush(F->c, mkins(O_MUL, r, r, w));
  vpush(F->c, mkins(O_MOV, w, ONE, NONE));
  R->k = b->k;  R->cmp = b->cmp;  R->a = b->a;  R->b = b->b;  R->t = b->t;
  R->f = b->f;
  vpush(R->c, mkins(O_MUL, w, w, q.a == r ? q.b : q.a));
  for (k = j + 1; k < b->c.n; k++) vpush(R->c, b->c.p[k]);
  b->c.n = j;
  b->k = K_BR;  b->cmp = O_GT;  b->a = w;  b->b = CST(cst_i64(lim));  b->t = fb;
  b->f = rb;
}

static int gather(func * f) {
  int h, i, j, s, done = 0;
  for (h = 1; h < f->b.n; h++) {
    int n = f->b.n, r = -1, w, outside = 0;
    u8 * in;
    int * st;
    i64 lim;
    if (!f->b.p[h].header) continue;
    in = (u8 *) cc_alloc((sz) n);
    st = (int *) cc_alloc((sz) n * sizeof (int));
    cc_loop(f, h, in, st);
    Fi(n, if (in[i]) Fj(f->b.p[i].c.n,
      ins * q = &f->b.p[i].c.p[j];
      if (r < 0 && ISVAR(q->d) && !f->proven[q->d] && site(q, q->d, &lim) &&
          gathers(f, in, q->d)) r = q->d));
    Fi(f->b.p[h].npred, outside |= !in[f->b.p[h].pred[i]]);
    if (r < 0 || !outside) { free(in);  free(st);  continue; }
    vpush(f->vsym, -1);
    w = f->nv++;
    Fi(f->b.p[h].npred,
      int p = f->b.p[h].pred[i];
      if (!in[p]) vpush(f->b.p[p].c, mkins(O_MOV, w, ONE, NONE)));
    Fi(n, if (in[i]) {
      int ns = f->b.p[i].k == K_BR ? 2 : f->b.p[i].k == K_JMP ? 1 : 0;
      for (s = 0; s < ns; s++) {
        int t = s ? f->b.p[i].f : f->b.p[i].t, e;
        if (in[t] || !LIVE(f->b.p[t].lin, r)) continue;
        e = addblock(f, t);
        vpush(f->b.p[e].c, mkins(O_MUL, r, r, w));
        if (s) f->b.p[i].f = e;  else f->b.p[i].t = e;
      }
    });
    Fi(n,
      if (in[i]) for (j = f->b.p[i].c.n - 1; j >= 0; j--)
        if (site(&f->b.p[i].c.p[j], r, &lim)) split(f, i, j, r, w, lim));
    free(in);  free(st);
    done++;
  }
  return done;
}

static void swaps(func * f) {
  int i, j, k, m, u[64];
  u64 * live = (u64 *) cc_alloc((sz) (f->lw + 1) * 8);
  Fi(f->b.n,
    block * b = &f->b.p[i];
    memcpy(live, b->lout, (sz) f->lw * 8);
    if (b->k != K_JMP && ISVAR(b->a)) live[b->a >> 6] |= (u64) 1 << (b->a & 63);
    if (b->k == K_BR && ISVAR(b->b)) live[b->b >> 6] |= (u64) 1 << (b->b & 63);
    for (j = b->c.n - 1; j >= 0; j--) {
      ins * in = &b->c.p[j];
      int dd[4], nd = cc_defs(in, dd);
      if (in->op == O_MOV && ISVAR(in->a) && ISVAR(in->d) && in->a != in->d &&
          !LIVE(live, in->a) &&
          (in->a >= f->np || f->owned[in->a])) in->op = O_SWAP;
      Fk(nd, live[dd[k] >> 6] &= ~((u64) 1 << (dd[k] & 63)));
      m = cc_uses(in, u);
      Fk(m, live[u[k] >> 6] |= (u64) 1 << (u[k] & 63));
    });
  free(live);
}

void cc_optimise(func * f, int level) {
  int r, i;
  int * defs = (int *) cc_alloc((sz) (f->nv + 1) * sizeof (int)),
      * uses = (int *) cc_alloc((sz) (f->nv + 1) * sizeof (int));
  cc_rats(f);
  if (level > 0) {
    for (r = 0; r < 3; r++) {
      constprop(f);  cc_cfg(f);
      simplify(f);
      cse(f);
      copyprop(f);
      coalesce(f);
      dce(f);
    }
    fuse(f);
    dce(f);
    if (licm(f)) { cc_cfg(f);  copyprop(f);  dce(f); }
    cc_cfg(f);
  }
  compact(f);
  counts(f, defs, uses);
  free(f->owned);
  f->owned = (u8 *) cc_alloc((sz) f->nv + 1);
  Fi(f->np, f->owned[i] = defs[i] > 0);
  cc_live(f);
  if (level > 0) { swaps(f);  cc_live(f); }
  cc_ranges(f);
  if (level > 0 && gather(f)) {
    cc_cfg(f);
    cc_live(f);  swaps(f);  cc_live(f);
    cc_ranges(f);
  }
  free(defs);  free(uses);
}

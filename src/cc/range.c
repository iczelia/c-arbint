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

typedef __int128 i128;
#define RINF ((i128) 1 << 64)
#define WMIN ((i128) INT64_MIN)
#define WMAX ((i128) INT64_MAX)

typedef struct { i128 lo, hi; } rng;

static i128 clo(i128 x) { return x < -RINF ? -RINF : x > RINF ? RINF : x; }
static rng mk(i128 lo, i128 hi) {
  rng r;  r.lo = clo(lo);  r.hi = clo(hi);  return r;
}

static rng top(void) { return mk(-RINF, RINF); }
static int empty(rng r) { return r.lo > r.hi; }
static int fits(rng r) { return !empty(r) && r.lo >= WMIN && r.hi <= WMAX; }
static i128 mn(i128 a, i128 b) { return a < b ? a : b; }
static i128 mx(i128 a, i128 b) { return a > b ? a : b; }

static rng join(rng a, rng b) {
  if (empty(a)) return b;
  if (empty(b)) return a;
  return mk(mn(a.lo, b.lo), mx(a.hi, b.hi));
}

static i128 addlo(i128 a, i128 b) {
  return a <= -RINF || b <= -RINF ? -RINF : clo(a + b);
}

static i128 addhi(i128 a, i128 b) {
  return a >= RINF || b >= RINF ? RINF : clo(a + b);
}

static i128 neg(i128 a) { return -a; }

static i128 smul(i128 a, i128 b) {
  i128 big = (i128) 1 << 63;
  if (!a || !b) return 0;
  if (a > big || a < -big || b > big || b < -big) return (a < 0) != (b < 0)
    ? -RINF : RINF;
  return clo(a * b);
}

static rng mul(rng a, rng b) {
  i128 c[4];
  int i;
  rng r;
  c[0] = smul(a.lo, b.lo);  c[1] = smul(a.lo, b.hi);  c[2] = smul(a.hi, b.lo);
  c[3] = smul(a.hi, b.hi);
  r.lo = r.hi = c[0];
  Fi(4, r.lo = mn(r.lo, c[i]);  r.hi = mx(r.hi, c[i]));
  return r;
}

static i128 fdiv(i128 a, i128 b) {
  i128 q = a / b;
  if ((a % b != 0) && ((a < 0) != (b < 0))) q--;
  return q;
}

static i128 mag(rng a) {
  return mx(a.lo < 0 ? -a.lo : a.lo, a.hi < 0 ? -a.hi : a.hi);
}

static int blen(i128 x) {
  int k = 0;
  if (x < 0) x = -x - 1;
  while (x) { x >>= 1;  k++; }
  return k;
}

static rng opr(const rng * st, int x) {
  if (x == NONE) return top();
  if (ISCST(x)) {
    az_srcptr z = cst_get(CST(x));
    if (az_cmpabs_u64(z, UINT64_MAX) <= 0) {
      u64 u = az_get_u64(z);
      i128 v = az_cmp_i64(z, 0) < 0 ? -(i128) (0 - u) : (i128) u;
      return mk(v, v);
    }
    return az_cmp_i64(z, 0) < 0 ? mk(-RINF, -RINF) : mk(RINF, RINF);
  }
  return st[x];
}

static rng eval(int op, int fn, rng a, rng b, rng c, int which) {
  rng r = top();
  switch (op) {
  case O_MOV: case O_SWAP: return a;
  case O_ADD: return mk(addlo(a.lo, b.lo), addhi(a.hi, b.hi));
  case O_SUB: return mk(addlo(a.lo, neg(b.hi)), addhi(a.hi, neg(b.lo)));
  case O_MUL: return mul(a, b);
  case O_NEG: return mk(neg(a.hi), neg(a.lo));
  case O_NOT: return mk(addlo(neg(a.hi), -1), addhi(neg(a.lo), -1));
  case O_LNOT: case O_EQ: case O_NE: case O_LT: case O_LE: case O_GT:
  case O_GE: return mk(0, 1);
  case O_DIVMOD:
    if (which) return eval(O_MOD, 0, a, b, c, 0);
    return eval(O_DIV, 0, a, b, c, 0);
  case O_DIV:
    if (b.lo == b.hi && b.lo > 0 && b.lo < RINF) {
      i128 lo = a.lo <= -RINF ? -RINF : fdiv(a.lo, b.lo),
     hi = a.hi >= RINF ? RINF : fdiv(a.hi, b.lo);
      return mk(lo, hi);
    }
    if (b.lo > 0) return mk(mn(a.lo, 0), mx(a.hi, 0));
    if (b.hi < 0) return mk(mn(neg(a.hi), 0), mx(neg(a.lo), 0));
    return mk(mn(mn(a.lo, neg(a.hi)), 0), mx(mx(a.hi, neg(a.lo)), 0));
  case O_MOD:
    if (b.lo > 0)
      return mk(0, a.lo >= 0 ? mn(a.hi, addhi(b.hi, -1)) : addhi(b.hi, -1));
    if (b.hi < 0) return mk(addlo(b.lo, 1), 0);
    return mk(mn(addlo(b.lo, 1), 0), mx(addhi(b.hi, -1), 0));
  case O_POWM: return eval(O_MOD, 0, top(), c, c, 0);
  case O_POW: {
    i128 m = mag(a), p = 1;
    int e, k;
    if (b.lo < 0 || b.hi > 64) return r;
    e = (int) b.hi;
    if (m <= 1) return mk(-1, 1);
    for (k = 0; k < e && p < RINF; k++) p = smul(p, m);
    return a.lo >= 0 ? mk(0, p) : mk(neg(p), p);
  }
  case O_SHL: {
    i128 m = mag(a);
    int k;
    if (b.lo < 0 || b.hi > 63) return a.lo == 0 && a.hi == 0 ? a : r;
    for (k = 0; k < (int) b.hi && m < RINF; k++) m = clo(m * 2);
    return a.lo >= 0 ? mk(0, m) : mk(neg(m), m);
  }
  case O_SHR: {
    int lo = b.lo < 0 ? 0 : b.lo > 64 ? 64 : (int) b.lo,
    hi = b.hi < 0 ? 0 : b.hi > 64 ? 64 : (int) b.hi;
    i128 l, h;
    if (a.lo <= -RINF) l = -RINF;
    else l = a.lo >= 0 ? a.lo >> hi : a.lo >> lo;
    if (a.hi >= RINF) h = RINF;
    else h = a.hi >= 0 ? a.hi >> lo : a.hi >> hi;
    return mk(l, h);
  }
  case O_AND:
    if (a.lo >= 0 && b.lo >= 0) return mk(0, mn(a.hi, b.hi));
    if (a.lo >= 0) return mk(0, a.hi);
    if (b.lo >= 0) return mk(0, b.hi);
    if (fits(a) && fits(b)) return mk(WMIN, WMAX);
    return r;
  case O_OR: case O_XOR:
    if (fits(a) && fits(b)) {
      int k = blen(mn(a.lo, b.lo)) > blen(mx(a.hi, b.hi)) ?
          blen(mn(a.lo, b.lo)) : blen(mx(a.hi, b.hi));
      i128 p = (i128) 1 << k;
      if (a.lo >= 0 && b.lo >= 0) return mk(0, p - 1);
      return mk(-p, p - 1);
    }
    return r;
  case O_ADDMUL: { rng p = mul(a, b);
                  return mk(addlo(c.lo, p.lo), addhi(c.hi, p.hi)); }
  case O_SUBMUL: { rng p = mul(a, b);
                  return mk(addlo(c.lo, neg(p.hi)), addhi(c.hi, neg(p.lo))); }
  case O_BUILTIN:
    switch (fn) {
    case B_GCD: return mk(0, mx(mag(a), mag(b)));
    case B_LCM: return mk(0, smul(mag(a), mag(b)));
    case B_ISQRT: {
      i128 h = a.hi, x;
      if (h >= RINF) return mk(0, RINF);
      if (h < 0) return mk(0, 0);
      x = (i128) __builtin_sqrt((double) h) + 2;
      while (x * x > h) x--;
      while ((x + 1) * (x + 1) <= h) x++;
      return mk(0, x);
    }
    case B_ABS: return mk(a.lo >= 0 ? a.lo : a.hi <= 0 ? neg(a.hi) : 0, mag(a));
    case B_MIN: return mk(mn(a.lo, b.lo), mn(a.hi, b.hi));
    case B_MAX: return mk(mx(a.lo, b.lo), mx(a.hi, b.hi));
    case B_BITS: case B_POPCOUNT: return mk(0, fits(a) ? 64 : WMAX);
    case B_SGN: return mk(-1, 1);
    case B_ISPRIME: return mk(0, 1);
    case B_FAC: return a.hi <= 20 ? mk(1, 2432902008176640000LL) : r;
    case B_FIB: return a.hi <= 92 ? mk(0, 7540113804746346429LL) : r;
    }
    return r;
  }
  return r;
}

static void refine(rng * st, const u8 * rat, int cmp, int a, int b,
                   int taken) {
  rng A = opr(st, a), B = opr(st, b);
  if (!taken) {
    switch (cmp) {
    case O_EQ: cmp = O_NE;  break;
    case O_NE: cmp = O_EQ;  break;
    case O_LT: cmp = O_GE;  break;
    case O_LE: cmp = O_GT;  break;
    case O_GT: cmp = O_LE;  break;
    case O_GE: cmp = O_LT;  break;
    }
  }
  switch (cmp) {
  case O_LT: A.hi = mn(A.hi, addhi(B.hi, -1));  B.lo = mx(B.lo, addlo(A.lo, 1));
  break;
  case O_LE: A.hi = mn(A.hi, B.hi);  B.lo = mx(B.lo, A.lo);  break;
  case O_GT: A.lo = mx(A.lo, addlo(B.lo, 1));  B.hi = mn(B.hi, addhi(A.hi, -1));
  break;
  case O_GE: A.lo = mx(A.lo, B.lo);  B.hi = mn(B.hi, A.hi);  break;
  case O_EQ: A.lo = mx(A.lo, B.lo);  A.hi = mn(A.hi, B.hi);  B = A;  break;
  case O_NE:
    if (B.lo == B.hi) {
      if (A.lo == B.lo) A.lo++;
      else if (A.hi == B.lo) A.hi--;
    }
    if (A.lo == A.hi) {
      if (B.lo == A.lo) B.lo++;
      else if (B.hi == A.lo) B.hi--;
    }
    break;
  }
  if (ISVAR(a) && !rat[a]) st[a] = A;
  if (ISVAR(b) && !rat[b]) st[b] = B;
}

static void step(func * f, rng * st, ins * in, u8 * fitv, int note) {
  rng a = opr(st, in->a), b = opr(st, in->b), c = opr(st, in->c), r, r2;
  int k;
  if (in->op == O_NOP || in->op == O_PRINT) return;
  if (in->op == O_ADDMUL || in->op == O_SUBMUL) c = st[in->d];
  if (in->op == O_CALL) r = top();
  else r = eval(in->op, in->fn, a, b, c, 0);
  r2 = in->op == O_DIVMOD ? eval(in->op, in->fn, a, b, c, 1) : r;
  if (empty(r)) r = top();
  if (empty(r2)) r2 = top();
  if (ISVAR(in->d) && f->rat[in->d]) r = top();
  if (in->op == O_DIVMOD && ISVAR(in->e) && f->rat[in->e]) r2 = top();
  if (note) {
    int ok = fits(r) && fits(r2);
    in->f = 0;
    if (ok && in->op != O_CALL) in->f |= F_NOOVF;
    if (in->op == O_DIV || in->op == O_MOD || in->op == O_DIVMOD ||
        in->op == O_POWM) {
      rng d = in->op == O_POWM ? c : b;
      if (d.lo > 0 || d.hi < 0) in->f |= F_NZ;
      if (a.lo > WMIN || d.lo > -1 || d.hi < -1) in->f |= F_NOMIN;
    }
    in->ua = a.lo >= 0 && a.hi <= WMAX ? (i64) a.hi : -1;
    in->ub = b.lo >= 0 && b.hi <= WMAX ? (i64) b.hi : -1;
    if (ISVAR(in->d) && !fits(r)) fitv[in->d] = 0;
    if (in->op == O_DIVMOD && ISVAR(in->e) && !fits(r2)) fitv[in->e] = 0;
  }
  if (in->op == O_SWAP) { st[in->a] = top(); }
  if (ISVAR(in->d)) st[in->d] = r;
  if (in->op == O_DIVMOD && ISVAR(in->e)) st[in->e] = r2;
  (void) k;
}

static void copies(func * f, block * b, rng * st, int x) {
  int j, k, nd = 0, dd[4], m, seen[32];
  for (j = b->c.n - 1; j >= 0; j--) {
    ins * q = &b->c.p[j];
    int y = -1, late = 0;
    if (q->op == O_MOV && ISVAR(q->a) && ISVAR(q->d))
      y = q->d == x ? q->a : q->a == x ? q->d : -1;
    if (y >= 0) {
      Fk(nd, late |= seen[k] == y);
      if (!late && !f->rat[x] && !f->rat[y]) {
        rng a = st[x], c = st[y];
        st[y] = mk(mx(a.lo, c.lo), mn(a.hi, c.hi));
        if (empty(st[y])) st[y] = c;
      }
    }
    if (q->d == x) return;
    m = cc_defs(q, dd);
    Fk(m, if (dd[k] == x || nd == 32) return;  seen[nd++] = dd[k]);
  }
}

static void out_edge(func * f, int bi, const rng * end, rng * dst, int which) {
  block * b = &f->b.p[bi];
  int nv = f->nv;
  memcpy(dst, end, (sz) nv * sizeof (rng));
  if (b->k == K_BR) {
    refine(dst, f->rat, b->cmp, b->a, b->b, which == 0);
    if (ISVAR(b->a)) copies(f, b, dst, b->a);
    if (ISVAR(b->b)) copies(f, b, dst, b->b);
  }
  { int i;
    Fi(nv,
      if (empty(dst[i])) { int j;  for (j = 0; j < nv; j++) dst[j] = mk(1, 0);
                          break; });
  }
}

void cc_ranges(func * f) {
  int n = f->b.n, nv = f->nv, i, j, k, changed, pass;
  rng * in = (rng *) cc_alloc((sz) (n * nv + 1) * sizeof (rng)),
      * st = (rng *) cc_alloc((sz) (nv + 1) * sizeof (rng));
  rng * e = (rng *) cc_alloc((sz) (nv + 1) * sizeof (rng));
  int * visits = (int *) cc_alloc((sz) n * sizeof (int));
  u8 * fitv = (u8 *) cc_alloc((sz) nv + 1),
     * inl = (u8 *) cc_alloc((sz) (n * n + 1));
  u8 * ldef = (u8 *) cc_alloc((sz) (n * nv + 1));
  int * lst = (int *) cc_alloc((sz) (n + 1) * sizeof (int));
  cc_rats(f);
  Fi(n, if (f->b.p[i].header) {
    int d[4], m;
    cc_loop(f, i, inl + i * n, lst);
    Fj(n, if (inl[i * n + j]) {
      block * b = &f->b.p[j];
      int q;
      for (q = 0; q < b->c.n; q++) {
        m = cc_defs(&b->c.p[q], d);  Fk(m, ldef[i * nv + d[k]] = 1);
      }
    });
  });
  free(lst);
  Fi(n * nv, in[i] = mk(1, 0));
  Fi(nv, in[i] = i < f->np ? top() : mk(0, 0));
  do {
    changed = 0;
    Fi(n,
      block * b = &f->b.p[i];
      int s[2], ns = b->k == K_RET ? 0 : b->k == K_JMP ? 1 : 2, reached = 0;
      Fj(nv, if (!empty(in[i * nv + j])) reached = 1);
      if (!reached && !(i == 0 && !nv)) continue;
      memcpy(st, in + i * nv, (sz) nv * sizeof (rng));
      Fj(b->c.n, step(f, st, &b->c.p[j], fitv, 0));
      s[0] = b->t;  s[1] = b->f;
      Fk(ns,
        rng * t = in + s[k] * nv;
        int back = f->b.p[s[k]].header && inl[s[k] * n + i];
        out_edge(f, i, st, e, b->k == K_BR ? k : 0);
        Fj(nv,
          rng o = t[j], x = join(o, e[j]);
          if (back && !ldef[s[k] * nv + j]) continue;
          if (f->b.p[s[k]].header && visits[s[k]] > 2 && !empty(o) &&
              ldef[s[k] * nv + j]) {
            if (x.lo < o.lo) x.lo = -RINF;
            if (x.hi > o.hi) x.hi = RINF;
          }
          if (x.lo != o.lo || x.hi != o.hi) { t[j] = x;  changed = 1; });
        visits[s[k]]++));
  } while (changed);
  for (pass = 0, changed = 1; changed && pass < 8; pass++) {
    rng * acc = (rng *) cc_alloc((sz) (n * nv + 1) * sizeof (rng));
    Fi(n * nv, acc[i] = mk(1, 0));
    Fi(nv, acc[i] = i < f->np ? top() : mk(0, 0));
    Fi(n,
      block * b = &f->b.p[i];
      int s[2], ns = b->k == K_RET ? 0 : b->k == K_JMP ? 1 : 2, reached = 0;
      Fj(nv, if (!empty(in[i * nv + j])) reached = 1);
      if (!reached) continue;
      memcpy(st, in + i * nv, (sz) nv * sizeof (rng));
      Fj(b->c.n, step(f, st, &b->c.p[j], fitv, 0));
      s[0] = b->t;  s[1] = b->f;
      Fk(ns,
        int back = f->b.p[s[k]].header && inl[s[k] * n + i];
        out_edge(f, i, st, e, b->k == K_BR ? k : 0);
        Fj(nv,
          if (!back || ldef[s[k] * nv + j])
            acc[s[k] * nv + j] = join(acc[s[k] * nv + j], e[j]))));
    changed = 0;
    Fi(n * nv,
      rng o = in[i];
      if (empty(in[i])) continue;
      in[i].lo = mx(in[i].lo, acc[i].lo);
      in[i].hi = mn(in[i].hi, acc[i].hi);
      if (empty(in[i])) in[i] = acc[i];
      if (in[i].lo != o.lo || in[i].hi != o.hi) changed = 1);
    free(acc);
  }
  if (getenv("ARBC_RDBG"))
    Fi(n,
      fprintf(stderr, "b%d:", i);
      Fj(nv,
        rng x = in[i * nv + j];
        fprintf(stderr, " v%d=[%lld%s,%lld%s]", j,
                (long long) x.lo, x.lo > WMAX || x.lo < WMIN ? "!" : "",
                (long long) x.hi, x.hi > WMAX || x.hi < WMIN ? "!" : ""));
      fputc('\n', stderr));
  Fi(nv, fitv[i] = i >= f->np);
  Fi(n,
    block * b = &f->b.p[i];
    memcpy(st, in + i * nv, (sz) nv * sizeof (rng));
    Fj(b->c.n, step(f, st, &b->c.p[j], fitv, 1)));
  free(f->proven);
  f->proven = fitv;
  free(in);  free(st);  free(e);  free(visits);  free(ldef);  free(inl);
}

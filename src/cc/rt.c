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

cc_opts cc_o = { 1, 2, 1000, 0, 0, 1, NULL };

NORETURN COLD static void fail(const char * what) {
  rt_flush();
  fprintf(stderr, "arbc: runtime error: %s\n", what);
  exit(1);
}

typedef struct { az_struct z;  az_limb l; } view;

static INLINE az_srcptr zv(const slot * s, view * t) {
  i64 v;
  if (s->tag) return &s->z;
  v = s->v;
  t->z.d = &t->l;  t->z.cap = 1;
  if (v > 0) { t->l = (u64) v;  t->z.n = 1; }
  else if (v < 0) { t->l = (u64) 0 - (u64) v;  t->z.n = -1; }
  else t->z.n = 0;
  return &t->z;
}

static INLINE void fix(slot * d) {
  az_struct * z = &d->z;
  if (!z->n) { d->v = 0;  d->tag = 0; }
  else if (z->n == 1 && z->d[0] <= (u64) INT64_MAX) {
    d->v = (i64) z->d[0];  d->tag = 0;
  } else if (z->n == -1 &&
             z->d[0] <= (u64) 1 <<
                 63) { d->v = (i64) ((u64) 0 - z->d[0]);  d->tag = 0; }
  else d->tag = 1;
}

static INLINE void word(slot * d, i64 v) { d->v = v;  d->tag = 0; }

#define RAT(s) UNLIKELY((s)->tag == TG_RAT)
#define RAT2(a, b) UNLIKELY(((a)->tag | (b)->tag) & TG_RAT)

typedef struct { aq_struct q;  view v;  az_limb one; } qview;
static aq_struct qt;
static az_struct zt;

static aq_srcptr qv(const slot * s, qview * t) {
  if (s->tag == TG_RAT) return (aq_srcptr) &s->z;
  t->q.num = *zv(s, &t->v);
  t->one = 1;  t->q.den.d = &t->one;  t->q.den.n = 1;  t->q.den.cap = 1;
  return &t->q;
}

static void qput(slot * d) {
  SWAP(az_struct, d->z, qt.num);  SWAP(az_struct, d->w, qt.den);
  if (d->w.n == 1 && d->w.d[0] == 1) fix(d);
  else d->tag = TG_RAT;
}

static int zero(const slot * s) { return !s->tag && !s->v; }

static void qfloor(az_ptr r, aq_srcptr a, aq_srcptr b) {
  aq_div(&qt, a, b);  aq_floor(r, &qt);
}

static void qbin(slot * d, const slot * a, const slot * b, int op) {
  qview x, y;
  aq_srcptr A = qv(a, &x), B = b ? qv(b, &y) : NULL;
  if ((op == O_QDIV || op == O_DIV || op == O_MOD) && zero(b))
    fail("division by zero");
  switch (op) {
  case O_ADD: aq_add(&qt, A, B);  break;
  case O_SUB: aq_sub(&qt, A, B);  break;
  case O_MUL: aq_mul(&qt, A, B);  break;
  case O_QDIV: aq_div(&qt, A, B);  break;
  case O_DIV: qfloor(&zt, A, B);  SWAP(az_struct, d->z, zt);  fix(d);  return;
  case O_MOD:
    qfloor(&zt, A, B);  aq_set_z(&qt, &zt);  aq_mul(&qt, &qt, B);
    aq_sub(&qt, A, &qt);
    break;
  case O_NEG: aq_neg(&qt, A);  break;
  }
  qput(d);
}

static void rt_mov(slot * d, const slot * s) {
  if (d == s) return;
  if (!s->tag) { word(d, s->v);  return; }
  if (d->z.d == s->z.d) d->z.n = s->z.n;
  else az_set(&d->z, &s->z);
  if (RAT(s)) {
    if (d->w.d == s->w.d) d->w.n = s->w.n;
    else az_set(&d->w, &s->w);
  }
  d->tag = s->tag;
}

static void rt_add(slot * d, const slot * a, const slot * b) {
  view x, y;
  i64 r;
  if (!a->tag && !b->tag && !__builtin_add_overflow(a->v, b->v, &r)) {
    word(d, r);  return;
  }
  if (RAT2(a, b)) { qbin(d, a, b, O_ADD);  return; }
  az_add(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_sub(slot * d, const slot * a, const slot * b) {
  view x, y;
  i64 r;
  if (!a->tag && !b->tag && !__builtin_sub_overflow(a->v, b->v, &r)) {
    word(d, r);  return;
  }
  if (RAT2(a, b)) { qbin(d, a, b, O_SUB);  return; }
  az_sub(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_mul(slot * d, const slot * a, const slot * b) {
  view x, y;
  i64 r;
  if (!a->tag && !b->tag && !__builtin_mul_overflow(a->v, b->v, &r)) {
    word(d, r);  return;
  }
  if (RAT2(a, b)) { qbin(d, a, b, O_MUL);  return; }
  if (!b->tag && b->v >= 0) az_mul_u64(&d->z, zv(a, &x), (u64) b->v);
  else if (!a->tag && a->v >= 0) az_mul_u64(&d->z, zv(b, &y), (u64) a->v);
  else az_mul(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_div(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (zero(b)) fail("division by zero");
  if (!a->tag && !b->tag && !(a->v == INT64_MIN && b->v == -1)) {
    i64 q = a->v / b->v, r = a->v % b->v;
    if (r && ((r ^ b->v) < 0)) q--;
    word(d, q);
    return;
  }
  if (RAT2(a, b)) { qbin(d, a, b, O_DIV);  return; }
  az_fdiv_q(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_qdiv(slot * d, const slot * a, const slot * b) {
  if (zero(b)) fail("division by zero");
  if (!a->tag && !b->tag &&
      (b->v == -1 ? a->v != INT64_MIN : !(a->v % b->v))) {
    word(d, a->v / b->v);  return;
  }
  qbin(d, a, b, O_QDIV);
}

static void rt_divx(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (zero(b)) fail("division by zero");
  if (!a->tag && !b->tag && !(a->v == INT64_MIN && b->v == -1)) {
    word(d, a->v / b->v);  return;
  }
  if (RAT2(a, b)) { qbin(d, a, b, O_DIV);  return; }
  az_divexact(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_divlin(slot * d, const slot * a, const slot * b, const slot * c,
                      i64 k) {
  view x, y, z;
  az_srcptr A, B, C;
  ptrdiff_t an, bn, cn;
  if (zero(c)) fail("division by zero");
  if (RAT2(a, b) || RAT(c)) {
    slot t, m;
    memset(&t, 0, sizeof t);  word(&m, k);
    rt_mul(&t, a, &m);  rt_add(&t, &t, b);  rt_div(d, &t, c);
    if (t.z.cap) az_clear(&t.z);
    if (t.w.cap) az_clear(&t.w);
    return;
  }
  if (!a->tag && !b->tag && !c->tag) {
    __int128 n = (__int128) a->v * k + b->v, q = n / c->v;
    if (n % c->v && ((n % c->v < 0) != (c->v < 0))) q--;
    if (q >= INT64_MIN && q <= INT64_MAX) { word(d, (i64) q);  return; }
  }
  A = zv(a, &x);  B = zv(b, &y);  C = zv(c, &z);
  an = A->n;  bn = B->n;  cn = C->n;
  if (an >= 0 && bn >= 0 && cn >= 5 && an <= cn && bn <= cn) {
    const az_limb * ap = A->d, * bp = B->d, * cp = C->d;
    limb w[5], cy = 0, hi, lo, s, d1, d0, qq, r1, r0;
    int j;
    for (j = 0; j < 5; j++) {
      ptrdiff_t p = cn - 4 + j;
      limb av = p < an ? ap[p] : 0, bv = p < bn ? bp[p] : 0;
      UMUL(hi, lo, av, (limb) k);
      lo += cy;  hi += lo < cy;
      s = lo + bv;  hi += s < bv;
      w[j] = s;  cy = hi;
    }
    if (w[0] <= LMAX - (limb) k && w[4] < cp[cn - 1]) {
      unsigned sh = (unsigned) arb_clz(cp[cn - 1]);
      limb w3 = w[4], w2 = w[3], w1 = w[2];
      d1 = cp[cn - 1];  d0 = cp[cn - 2];
      if (sh) {
        d1 = d1 << sh | d0 >> (LB - sh);
        d0 = d0 << sh | cp[cn - 3] >> (LB - sh);
        w3 = w3 << sh | w2 >> (LB - sh);  w2 = w2 << sh | w1 >> (LB - sh);
        w1 = w1 << sh | w[1] >> (LB - sh);
      }
      DIV32(qq, r1, r0, w3, w2, w1, d1, d0, arb_inv32(d1, d0));
      if (LIKELY((r1 || r0 >= qq) && qq <= (limb) INT64_MAX)) {
        word(d, (i64) qq);  return;
      }
    }
  }
  { az_t t;
    az_init(t);
    az_mul_u64(t, A, (u64) k);
    az_add(t, t, B);
    az_fdiv_q(&d->z, t, C);
    az_clear(t);
    fix(d);
  }
}

static void rt_mod(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (zero(b)) fail("division by zero");
  if (!a->tag && !b->tag) {
    i64 r = b->v == -1 ? 0 : a->v % b->v;
    if (r && ((r ^ b->v) < 0)) r += b->v;
    word(d, r);
    return;
  }
  if (RAT2(a, b)) { qbin(d, a, b, O_MOD);  return; }
  az_fdiv_r(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_divmod(slot * q, slot * r, const slot * a, const slot * b) {
  view x, y;
  slot t;
  if (zero(b)) fail("division by zero");
  if (!a->tag && !b->tag && !(a->v == INT64_MIN && b->v == -1)) {
    i64 qq = a->v / b->v, rr = a->v % b->v;
    if (rr && ((rr ^ b->v) < 0)) { qq--;  rr += b->v; }
    word(q, qq);  word(r, rr);
    return;
  }
  if (RAT2(a, b)) {
    qview u, v;
    aq_srcptr A = qv(a, &u), B = qv(b, &v);
    qfloor(&zt, A, B);  aq_set_z(&qt, &zt);  aq_mul(&qt, &qt, B);
    aq_sub(&qt, A, &qt);
    az_set(&q->z, &zt);  fix(q);  qput(r);
    return;
  }
  memset(&t, 0, sizeof t);
  az_fdiv_qr(&q->z, &t.z, zv(a, &x), zv(b, &y));
  SWAP(az_struct, r->z, t.z);
  az_clear(&t.z);
  fix(q);  fix(r);
}

static void rt_pow(slot * d, const slot * a, const slot * b) {
  view x;
  if (RAT(b)) fail("fractional exponent");
  if (RAT(a)) {
    qview u;
    if (b->tag) fail("exponent too large");
    aq_pow_i64(&qt, qv(a, &u), b->v);
    qput(d);
    return;
  }
  if (b->tag || b->v < 0) {
    if (!b->tag || b->z.n < 0) fail("negative exponent");
    if (!a->tag && a->v >= -1 && a->v <= 1) {
      word(d, a->v == -1 ? (az_tstbit(&b->z, 0) ? -1 : 1) : a->v);  return;
    }
    fail("exponent too large");
  }
  if (!a->tag && a->v >= -1 && a->v <= 1) {
    word(d, !b->v ? 1 : a->v == -1 ? (b->v & 1 ? -1 : 1) : a->v);
    return;
  }
  az_pow_u64(&d->z, zv(a, &x), (u64) b->v);
  fix(d);
}

static void rt_shl(slot * d, const slot * a, const slot * b) {
  view x;
  if (RAT(b)) fail("fractional shift count");
  if ((b->tag ? b->z.n < 0 : b->v < 0)) fail("negative shift count");
  if (zero(a)) { word(d, 0);  return; }
  if (b->tag) fail("shift count too large");
  if (RAT(a)) {
    qview u;
    aq_mul_2exp(&qt, qv(a, &u), (u64) b->v);
    qput(d);
    return;
  }
  az_mul_2exp(&d->z, zv(a, &x), (u64) b->v);
  fix(d);
}

static void rt_shr(slot * d, const slot * a, const slot * b) {
  view x;
  az_srcptr A;
  if (RAT(b)) fail("fractional shift count");
  if ((b->tag ? b->z.n < 0 : b->v < 0)) fail("negative shift count");
  if (RAT(a)) {
    qview u;
    if (b->tag) { word(d, a->z.n < 0 ? -1 : 0);  return; }
    aq_div_2exp(&qt, qv(a, &u), (u64) b->v);
    aq_floor(&zt, &qt);  SWAP(az_struct, d->z, zt);  fix(d);
    return;
  }
  if (!a->tag) {
    word(d, b->tag || b->v > 63 ? (a->v < 0 ? -1 : 0) : a->v >> b->v);  return;
  }
  A = zv(a, &x);
  if (b->tag || (u64) b->v >= az_nbits(A)) {
    word(d, A->n < 0 ? -1 : 0);  return;
  }
  az_fdiv_q_2exp(&d->z, A, (u64) b->v);
  fix(d);
}

static void rt_and(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (!a->tag && !b->tag) { word(d, a->v & b->v);  return; }
  if (RAT2(a, b)) fail("bitwise operation on a fraction");
  az_and(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_or(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (!a->tag && !b->tag) { word(d, a->v | b->v);  return; }
  if (RAT2(a, b)) fail("bitwise operation on a fraction");
  az_ior(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_xor(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (!a->tag && !b->tag) { word(d, a->v ^ b->v);  return; }
  if (RAT2(a, b)) fail("bitwise operation on a fraction");
  az_xor(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static int rt_cmp(const slot * a, const slot * b) {
  view x, y;
  if (!a->tag && !b->tag) return (a->v > b->v) - (a->v < b->v);
  if (RAT2(a, b)) {
    qview u, v;
    return aq_cmp(qv(a, &u), qv(b, &v));
  }
  return az_cmp(zv(a, &x), zv(b, &y));
}

static void rt_neg(slot * d, const slot * a) {
  view x;
  if (!a->tag && a->v != INT64_MIN) { word(d, -a->v);  return; }
  if (RAT(a)) { qbin(d, a, NULL, O_NEG);  return; }
  az_neg(&d->z, zv(a, &x));
  fix(d);
}

static void rt_not(slot * d, const slot * a) {
  view x;
  if (!a->tag) { word(d, ~a->v);  return; }
  if (RAT(a)) fail("bitwise operation on a fraction");
  az_com(&d->z, zv(a, &x));
  fix(d);
}

static void addmul(slot * d, const slot * a, const slot * b, int sub) {
  view x, y;
  if (!a->tag && !b->tag && !d->tag) {
    i64 p, r;
    if (!__builtin_mul_overflow(a->v, b->v, &p)
        && !(sub ? __builtin_sub_overflow(d->v, p, &r) :
             __builtin_add_overflow(d->v, p, &r))) {
      word(d, r);
      return;
    }
  }
  if (RAT2(a, b) || RAT(d)) {
    qview u, v, w;
    aq_mul(&qt, qv(a, &u), qv(b, &v));
    if (sub) aq_sub(&qt, qv(d, &w), &qt);
    else aq_add(&qt, qv(d, &w), &qt);
    qput(d);
    return;
  }
  if (!d->tag) az_set_i64(&d->z, d->v);
  if (sub) az_submul(&d->z, zv(a, &x), zv(b, &y));
  else az_addmul(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_addmul(slot * d, const slot * a, const slot * b) {
  addmul(d, a, b, 0);
}

static void rt_submul(slot * d, const slot * a, const slot * b) {
  addmul(d, a, b, 1);
}

static void rt_powm(slot * d, const slot * a, const slot * b, const slot * m,
                    int strict) {
  view x, y, z;
  az_struct M;
  az_srcptr B;
  int neg;
  if (zero(m)) fail("division by zero");
  if (RAT2(a, b) || RAT(m)) {
    slot t;
    if (!strict) fail("powm of a fraction");
    memset(&t, 0, sizeof t);
    rt_pow(&t, a, b);  rt_mod(d, &t, m);
    if (t.z.cap) az_clear(&t.z);
    if (t.w.cap) az_clear(&t.w);
    return;
  }
  M = *zv(m, &z);
  if (!m->tag) { z.z = M;  M.d = &z.l; }
  neg = M.n < 0;
  if (neg) M.n = -M.n;
  B = zv(b, &y);
  if (B->n < 0) {
    az_t inv, e;
    if (strict) fail("negative exponent");
    az_init(inv);  az_init(e);
    if (!az_invert(inv, zv(a, &x), &M))
      fail("base is not invertible for the modulus");
    az_neg(e, B);
    az_powm(&d->z, inv, e, &M);
    az_clear(inv);  az_clear(e);
  } else az_powm(&d->z, zv(a, &x), B, &M);
  if (neg && d->z.n) {
    az_struct mm = M;  mm.n = -mm.n;  az_add(&d->z, &d->z, &mm);
  }
  fix(d);
}

static void rt_rat1(slot * d, const slot * a, int fn) {
  qview u;
  switch (fn) {
  case B_ABS: aq_abs(&qt, qv(a, &u));  qput(d);  return;
  case B_SGN: word(d, a->z.n < 0 ? -1 : 1);  return;
  case B_NUM: az_set(&zt, &a->z);  break;
  case B_DEN: az_set(&zt, &a->w);  break;
  case B_FLOOR: aq_floor(&zt, qv(a, &u));  break;
  case B_CEIL: aq_ceil(&zt, qv(a, &u));  break;
  default: fail("integer function of a fraction");
  }
  SWAP(az_struct, d->z, zt);
  fix(d);
}

static void rt_builtin(slot * d, const slot * a, const slot * b, int fn) {
  view x, y;
  az_srcptr A = zv(a, &x);
  if (RAT(a) && fn != B_MIN && fn != B_MAX) { rt_rat1(d, a, fn);  return; }
  if (b && RAT(b) && fn != B_MIN && fn != B_MAX)
    fail("integer function of a fraction");
  switch (fn) {
  case B_GCD:
    if (!a->tag && !b->tag && a->v != INT64_MIN && b->v != INT64_MIN) {
      u64 u = (u64) (a->v < 0 ? -a->v : a->v),
    v = (u64) (b->v < 0 ? -b->v : b->v);
      int k;
      if (!u || !v) { word(d, (i64) (u | v));  return; }
      k = arb_ctz(u | v);
      u >>= arb_ctz(u);
      do {
        u64 t;
        v >>= arb_ctz(v);
        t = v - u;
        if (u > v) { u = v;  t = -t; }
        v = t;
      } while (v);
      word(d, (i64) (u << k));
      return;
    }
    az_gcd(&d->z, A, zv(b, &y));
    break;
  case B_LCM: az_lcm(&d->z, A, zv(b, &y));  break;
  case B_ISQRT:
    if (A->n < 0) fail("square root of a negative number");
    az_sqrt(&d->z, A);
    break;
  case B_ABS: az_abs(&d->z, A);  break;
  case B_MIN: rt_mov(d, rt_cmp(a, b) <= 0 ? a : b);  return;
  case B_MAX: rt_mov(d, rt_cmp(a, b) >= 0 ? a : b);  return;
  case B_FAC:
    if (A->n < 0) fail("factorial of a negative number");
    if (a->tag) fail("factorial too large");
    az_fac_u64(&d->z, (u64) a->v);
    break;
  case B_BIN: {
    az_struct n;
    if (b->tag ? b->z.n < 0 : b->v < 0) { word(d, 0);  return; }
    if (b->tag) fail("binomial too large");
    n = *A;
    if (!a->tag) { x.z = n;  n.d = &x.l; }
    az_bin_u64(&d->z, &n, (u64) b->v);
    break;
  }
  case B_FIB:
    if (A->n < 0) fail("Fibonacci number of a negative index");
    if (a->tag) fail("Fibonacci index too large");
    az_fib_u64(&d->z, (u64) a->v);
    break;
  case B_ISPRIME: word(d, az_probab_prime_p(A, 30) > 0);  return;
  case B_NEXTPRIME: az_nextprime(&d->z, A);  break;
  case B_BITS: word(d, (i64) az_nbits(A));  return;
  case B_POPCOUNT: {
    az_struct t = *A;
    if (t.n < 0) t.n = -t.n;
    word(d, (i64) az_popcount(&t));
    return;
  }
  case B_SGN: word(d, A->n > 0 ? 1 : A->n < 0 ? -1 : 0);  return;
  case B_NUM: case B_FLOOR: case B_CEIL: rt_mov(d, a);  return;
  case B_DEN: word(d, 1);  return;
  }
  fix(d);
}

static char obuf[1 << 16];
static sz on;

void rt_flush(void) {
  if (on) fwrite(obuf, 1, on, stdout);
  on = 0;
  fflush(stdout);
}

static void out(const char * s, sz n) {
  if (on + n > sizeof obuf) {
    if (on) fwrite(obuf, 1, on, stdout);
    on = 0;
    if (n > sizeof obuf) { fwrite(s, 1, n, stdout);  return; }
  }
  memcpy(obuf + on, s, n);
  on += n;
}

static void rt_print(const slot * s, int last) {
  char buf[24], * p = buf + sizeof buf;
  if (!s->tag) {
    u64 m = s->v < 0 ? (u64) 0 - (u64) s->v : (u64) s->v;
    do { *--p = (char) ('0' + m % 10);  m /= 10; } while (m);
    if (s->v < 0) *--p = '-';
    out(p, (sz) (buf + sizeof buf - p));
  } else {
    sz n = az_sizeinbase(&s->z, 10) + 2 +
           (RAT(s) ? az_sizeinbase(&s->w, 10) + 1 : 0);
    char * t = (char *) malloc(n);
    if (!t) fail("out of memory");
    az_get_str(t, 10, &s->z);
    if (RAT(s)) {
      sz k = strlen(t);
      t[k] = '/';
      az_get_str(t + k + 1, 10, &s->w);
    }
    out(t, strlen(t));
    free(t);
  }
  out(last ? "\n" : " ", 1);
}

static void rt_free(slot * s, int n) {
  int i;
  Fi(n,
    if (s[i].z.cap) az_clear(&s[i].z);
    if (s[i].w.cap) az_clear(&s[i].w));
}

static void compile2(fnrt * r) {
  cc_gen_t2(r);
  r->tierups++;
  if (r->tierups > 1) r->recompiles++;
}

static void * rt_osr(fnrt * r, slot * fr, int b) {
  func * f = r->f;
  int v;
  if (cc_o.stats > 1)
    fprintf(stderr, "osr %s b%d%s\n", sym_name(f->sym), b,
            r->t2 ? "" : " (compiling)");
  if (cc_o.tiers < 2) { r->ctr[b] = INT32_MAX;  return NULL; }
  if (!r->t2) compile2(r);
  for (v = 0; v < f->nv; v++) {
    if (r->cls[v] != C_INT) continue;
    if (LIVE(f->b.p[b].lin, v)) {
      if (fr[v].tag) {
        r->prof[v] = 1;
        r->t2 = NULL;
        *r->entry = r->t1;
        r->ctr[b] = cc_o.hot;
        return NULL;
      }
    } else fr[v].tag = 0;
  }
  *r->entry = r->t2;
  *r->calls = INT32_MAX;
  r->ctr[b] = INT32_MAX;
  return r->osr2[b];
}

static void rt_tierup(fnrt * r) {
  if (cc_o.stats > 1) fprintf(stderr, "tierup %s\n", sym_name(r->f->sym));
  if (cc_o.tiers < 2) { *r->calls = INT32_MAX;  return; }
  if (!r->t2) compile2(r);
  *r->entry = r->t2;
  *r->calls = INT32_MAX;
}

static void rt_deopt(fnrt * r, int var) {
  int b;
  if (cc_o.stats > 1)
    fprintf(stderr, "deopt %s var %d\n", sym_name(r->f->sym), var);
  if (var >= 0) r->prof[var] = 1;
  r->deopts++;
  r->t2 = NULL;
  *r->entry = r->t1;
  *r->calls = cc_o.hot / 4 + 1;
  for (b = 0; b < r->f->b.n; b++) r->ctr[b] = cc_o.hot;
}

void * const rt_fns[R_COUNT] = {
  (void *) rt_mov, (void *) rt_add, (void *) rt_sub, (void *) rt_mul,
  (void *) rt_div, (void *) rt_mod,
  (void *) rt_pow, (void *) rt_shl, (void *) rt_shr, (void *) rt_and,
  (void *) rt_or, (void *) rt_xor,
  (void *) rt_cmp, (void *) rt_neg, (void *) rt_not, (void *) rt_addmul,
  (void *) rt_submul, (void *) rt_powm,
  (void *) rt_divmod, (void *) rt_builtin, (void *) rt_print, (void *) rt_free,
  (void *) rt_osr,
  (void *) rt_tierup, (void *) rt_deopt, (void *) rt_divx, (void *) rt_divlin,
  (void *) rt_qdiv
};

static void on_error(const char * what) { fail(what); }

void rt_init(void) { az_set_error_handler(on_error); }

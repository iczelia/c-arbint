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

static void rt_mov(slot * d, const slot * s) {
  if (d == s) return;
  if (!s->tag) { word(d, s->v);  return; }
  if (d->z.d == s->z.d) d->z.n = s->z.n;
  else az_set(&d->z, &s->z);
  d->tag = 1;
}

static void rt_add(slot * d, const slot * a, const slot * b) {
  view x, y;
  i64 r;
  if (!a->tag && !b->tag && !__builtin_add_overflow(a->v, b->v, &r)) {
    word(d, r);  return;
  }
  az_add(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_sub(slot * d, const slot * a, const slot * b) {
  view x, y;
  i64 r;
  if (!a->tag && !b->tag && !__builtin_sub_overflow(a->v, b->v, &r)) {
    word(d, r);  return;
  }
  az_sub(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_mul(slot * d, const slot * a, const slot * b) {
  view x, y;
  i64 r;
  if (!a->tag && !b->tag && !__builtin_mul_overflow(a->v, b->v, &r)) {
    word(d, r);  return;
  }
  if (!b->tag && b->v >= 0) az_mul_u64(&d->z, zv(a, &x), (u64) b->v);
  else if (!a->tag && a->v >= 0) az_mul_u64(&d->z, zv(b, &y), (u64) a->v);
  else az_mul(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static int zero(const slot * s) { return !s->tag && !s->v; }

static void rt_div(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (zero(b)) fail("division by zero");
  if (!a->tag && !b->tag && !(a->v == INT64_MIN && b->v == -1)) {
    i64 q = a->v / b->v, r = a->v % b->v;
    if (r && ((r ^ b->v) < 0)) q--;
    word(d, q);
    return;
  }
  az_fdiv_q(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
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
  memset(&t, 0, sizeof t);
  az_fdiv_qr(&q->z, &t.z, zv(a, &x), zv(b, &y));
  SWAP(az_struct, r->z, t.z);
  az_clear(&t.z);
  fix(q);  fix(r);
}

static void rt_pow(slot * d, const slot * a, const slot * b) {
  view x;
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
  if ((b->tag ? b->z.n < 0 : b->v < 0)) fail("negative shift count");
  if (zero(a)) { word(d, 0);  return; }
  if (b->tag) fail("shift count too large");
  az_mul_2exp(&d->z, zv(a, &x), (u64) b->v);
  fix(d);
}

static void rt_shr(slot * d, const slot * a, const slot * b) {
  view x;
  az_srcptr A;
  if ((b->tag ? b->z.n < 0 : b->v < 0)) fail("negative shift count");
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
  az_and(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_or(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (!a->tag && !b->tag) { word(d, a->v | b->v);  return; }
  az_ior(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static void rt_xor(slot * d, const slot * a, const slot * b) {
  view x, y;
  if (!a->tag && !b->tag) { word(d, a->v ^ b->v);  return; }
  az_xor(&d->z, zv(a, &x), zv(b, &y));
  fix(d);
}

static int rt_cmp(const slot * a, const slot * b) {
  view x, y;
  if (!a->tag && !b->tag) return (a->v > b->v) - (a->v < b->v);
  return az_cmp(zv(a, &x), zv(b, &y));
}

static void rt_neg(slot * d, const slot * a) {
  view x;
  if (!a->tag && a->v != INT64_MIN) { word(d, -a->v);  return; }
  az_neg(&d->z, zv(a, &x));
  fix(d);
}

static void rt_not(slot * d, const slot * a) {
  view x;
  if (!a->tag) { word(d, ~a->v);  return; }
  az_com(&d->z, zv(a, &x));
  fix(d);
}

static char obuf[1 << 16];
static sz on;

void rt_flush(void) {
  if (on) fwrite(obuf, 1, on, stdout);
  on = 0;
  fflush(stdout);
}

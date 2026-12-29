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

#include "n/n.h"

limb an_gcd_11(limb u, limb v) {
#if ARB_X64 && ARB_GNU
  limb t, d;
  __asm__(
    "mov %[u], %[d]\n\t"
    "sub %[v], %[d]\n\t"
    "jz 2f\n"
    "1:\n\t"
    "tzcnt %[d], %%rcx\n\t"
    "mov %[v], %[t]\n\t"
    "sub %[u], %[t]\n\t"
    "cmovc %[d], %[t]\n\t"
    "cmovc %[v], %[u]\n\t"
    "shr %%cl, %[t]\n\t"
    "mov %[t], %[v]\n\t"
    "mov %[u], %[d]\n\t"
    "sub %[v], %[d]\n\t"
    "jnz 1b\n"
    "2:\n"
    : [u] "+r" (u), [v] "+r" (v), [t] "=&r" (t), [d] "=&r" (d)
    :
    : "rcx", "cc");
  return u;
#else
  for (;;) {
    limb d = u - v, m = -(limb) (u < v);
    if (!d) return u;
    v = (v & ~m) | (u & m);
    u = ((d ^ m) - m) >> arb_ctz(d);
  }
#endif
}

void an_gcd_11x2(lp g, limb a, limb b, limb c, limb d) {
#if ARB_X64 && ARB_GNU
  limb e, f, t, s;
  __asm__(
    "1:\n\t"
    "mov %[a], %[e]\n\t"
    "sub %[b], %[e]\n\t"
    "jz 2f\n\t"
    "mov %[c], %[f]\n\t"
    "sub %[d], %[f]\n\t"
    "jz 2f\n\t"
    "tzcnt %[e], %%rcx\n\t"
    "mov %[b], %[t]\n\t"
    "sub %[a], %[t]\n\t"
    "cmovc %[e], %[t]\n\t"
    "cmovc %[b], %[a]\n\t"
    "shr %%cl, %[t]\n\t"
    "mov %[t], %[b]\n\t"
    "tzcnt %[f], %%rcx\n\t"
    "mov %[d], %[s]\n\t"
    "sub %[c], %[s]\n\t"
    "cmovc %[f], %[s]\n\t"
    "cmovc %[d], %[c]\n\t"
    "shr %%cl, %[s]\n\t"
    "mov %[s], %[d]\n\t"
    "jmp 1b\n"
    "2:\n"
    : [a] "+r" (a), [b] "+r" (b), [c] "+r" (c), [d] "+r" (d),
      [e] "=&r" (e), [f] "=&r" (f), [t] "=&r" (t), [s] "=&r" (s)
    :
    : "rcx", "cc");
#endif
  g[0] = an_gcd_11(a, b);  g[1] = an_gcd_11(c, d);
}

#if ARB_X64 && ARB_GNU
#define G22STEP(u0, u1, v0, v1) \
  "mov %[" v0 "], %[t0]\n\t" \
  "sub %[" u0 "], %[t0]\n\t" \
  "jz 3f\n\t" \
  "mov %[" v1 "], %[t1]\n\t" \
  "sbb %[" u1 "], %[t1]\n\t" \
  "tzcnt %[t0], %%rcx\n\t" \
  "mov %[" u0 "], %[s0]\n\t" \
  "mov %[" u1 "], %[s1]\n\t" \
  "sub %[" v0 "], %[" u0 "]\n\t" \
  "sbb %[" v1 "], %[" u1 "]\n\t" \
  "cmovc %[t0], %[" u0 "]\n\t" \
  "cmovc %[t1], %[" u1 "]\n\t" \
  "cmovc %[s0], %[" v0 "]\n\t" \
  "cmovc %[s1], %[" v1 "]\n\t" \
  "shrd %%cl, %[" u1 "], %[" u0 "]\n\t" \
  "shr %%cl, %[" u1 "]\n\t"
#endif

void an_gcd_22x2(lp g, const limb * x) {
  limb a0 = x[0], a1 = x[1], b0 = x[2], b1 = x[3];
  limb c0 = x[4], c1 = x[5], d0 = x[6], d1 = x[7];
#if ARB_X64 && ARB_GNU
  limb t0, t1, s0, s1;
  __asm__(
    "1:\n\t"
    G22STEP("a0", "a1", "b0", "b1")
    G22STEP("c0", "c1", "d0", "d1")
    "mov %[b1], %[t1]\n\t"
    "or %[a1], %[t1]\n\t"
    "jz 3f\n\t"
    "mov %[d1], %[t1]\n\t"
    "or %[c1], %[t1]\n\t"
    "jnz 1b\n"
    "3:\n"
    : [a0] "+r" (a0), [a1] "+r" (a1), [b0] "+r" (b0), [b1] "+r" (b1),
      [c0] "+r" (c0), [c1] "+r" (c1), [d0] "+r" (d0), [d1] "+r" (d1),
      [t0] "=&r" (t0), [t1] "=&r" (t1), [s0] "=&r" (s0), [s1] "=&r" (s1)
    :
    : "rcx", "cc");
#endif
  an_gcd_22(g, a1, a0, b1, b0);  an_gcd_22(g + 2, c1, c0, d1, d0);
}

void an_gcd_22(lp g, limb u1, limb u0, limb v1, limb v0) {
  limb t0, t1;
#if ARB_X64 && ARB_GNU
  limb s0, s1;
  for (;;) {
    __asm__(
      "1:\n\t"
      "mov %[v0], %[t0]\n\t"
      "sub %[u0], %[t0]\n\t"
      "jz 3f\n\t"
      "mov %[v1], %[t1]\n\t"
      "sbb %[u1], %[t1]\n\t"
      "tzcnt %[t0], %%rcx\n\t"
      "mov %[u0], %[s0]\n\t"
      "mov %[u1], %[s1]\n\t"
      "sub %[v0], %[u0]\n\t"
      "sbb %[v1], %[u1]\n\t"
      "cmovc %[t0], %[u0]\n\t"
      "cmovc %[t1], %[u1]\n\t"
      "cmovc %[s0], %[v0]\n\t"
      "cmovc %[s1], %[v1]\n\t"
      "shrd %%cl, %[u1], %[u0]\n\t"
      "shr %%cl, %[u1]\n\t"
      "mov %[v1], %[t1]\n\t"
      "or %[u1], %[t1]\n\t"
      "jnz 1b\n"
      "3:\n"
      : [u0] "+r" (u0), [u1] "+r" (u1), [v0] "+r" (v0), [v1] "+r" (v1),
        [t0] "=&r" (t0), [t1] "=&r" (t1), [s0] "=&r" (s0), [s1] "=&r" (s1)
      :
      : "rcx", "cc");
    if (!(u1 | v1)) break;
    if (u1 == v1) { g[0] = u0;  g[1] = u1;  return; }
    if (u1 < v1) { t1 = v1 - u1;  v1 = u1;  v0 = u0; } else t1 = u1 - v1;
    u0 = t1 >> arb_ctz(t1);  u1 = 0;
  }
#else
  while (u1 | v1) {
    int c;
    if (u1 == v1 && u0 == v0) { g[0] = u0;  g[1] = u1;  return; }
    if (u1 < v1 || (u1 == v1 && u0 < v0)) {
      SWAP(limb, u1, v1);  SWAP(limb, u0, v0);
    }
    SUB2(t1, t0, u1, u0, v1, v0);
    c = t0 ? arb_ctz(t0) : LB + arb_ctz(t1);
    if (c >= LB) { u0 = t1 >> (c - LB);  u1 = 0; }
    else { u0 = (t0 >> c) | (c ? t1 << (LB - c) : 0);  u1 = t1 >> c; }
  }
#endif
  g[0] = an_gcd_11(u0, v0);  g[1] = 0;
}

#define GCD1_HENSEL_MAX 5

limb an_gcd_1(clp a, sz n, limb b) {
  int tb = arb_ctz(b), s;
  limb r;
  n = an_norm(a, n);
  if (!n) return b;
  s = a[0] ? MIN(arb_ctz(a[0]), tb) : tb;
  b >>= tb;
  if (n > 1 && n <= GCD1_HENSEL_MAX) {
    r = an_bmod_1(a, n, b, arb_binv(b));
    r = r == b ? 0 : r;
  } else r = (n > 1 || a[0] >= b) ? an_mod_1(a, n, b) : a[0];
  if (!r) return b << s;
  r >>= arb_ctz(r);
  return an_gcd_11(r, b) << s;
}

typedef struct { limb u00, u01, u10, u11; } mat1;

#define JST(e, a, b, d) \
  ((unsigned) (e) | ((unsigned) (a) & 3) << 1 | ((unsigned) (b) & 3) << 3 | \
   (unsigned) (d) << 5)

#define JT_A(i) (((i) >> 4) & 3)
#define JT_B(i) (((i) >> 6) & 3)
#define JT_C(i) (((i) >> 2) & 1)
#define JT_D(i) ((i) >> 8)
#define JT_K(i) ((i) & 3)
#define JT_Y(i) (JT_C(i) ? JT_A(i) : JT_B(i))
#define JT_N(i) (JT_C(i) ? JT_B(i) : JT_A(i))
#define JT_R(i) (JT_C(i) ^ JT_D(i))
#define JT_S(i) ((JT_N(i) & 1) ? (JT_N(i) & JT_Y(i)) >> 1 : JT_N(i) == 2 ? \
  (JT_K(i) * (JT_Y(i) >> 1) + JT_K(i) * (JT_K(i) + 3) / 2) & 1 : 0)
#define JT_Y2(i) ((JT_Y(i) + 12 - JT_K(i) * JT_N(i)) & 3)
#define JT(i) ((((i) >> 3 & 1) ^ (JT_R(i) & JT_S(i))) \
  | (JT_C(i) ? JT_Y2(i) : JT_A(i)) << 1 | (JT_C(i) ? JT_B(i) : JT_Y2(i)) << 3 \
  | (JT_D(i) ^ (JT_R(i) & JT_N(i) & 1)) << 5)
#define JT4(i) JT(i), JT((i) + 1), JT((i) + 2), JT((i) + 3)
#define JT16(i) JT4(i), JT4((i) + 4), JT4((i) + 8), JT4((i) + 12)
#define JT64(i) JT16(i), JT16((i) + 16), JT16((i) + 32), JT16((i) + 48)
static const unsigned char jac_tab[512] = {
  JT64(0), JT64(64), JT64(128), JT64(192), JT64(256), JT64(320), JT64(384),
  JT64(448)
};

static INLINE unsigned jac_upd(unsigned st, int col, limb q) {
  return jac_tab[(st << 3) + ((unsigned) col << 2) + ((unsigned) q & 3)];
}

static limb div2(limb * r1, limb * r0, limb n1, limb n0, limb d1, limb d0) {
  limb q = 0;
  int c = arb_clz(d1) - arb_clz(n1), i;
  if (c > 0) { d1 = (d1 << c) | (d0 >> (LB - c));  d0 <<= c; }
  for (i = c; i >= 0; i--) {
    q <<= 1;
    if (n1 > d1 || (n1 == d1 && n0 >= d0)) {
      SUB2(n1, n0, n1, n0, d1, d0);  q |= 1;
    }
    d0 = (d0 >> 1) | (d1 << (LB - 1));  d1 >>= 1;
  }
  *r1 = n1;  *r0 = n0;
  return q;
}

#define HALF ((limb) 1 << (LB / 2))
#define HALF1 ((limb) 1 << (LB / 2 + 1))

#if ARB_DLIMB
static INLINE int quot2(limb * qp, limb * n1, limb * n0, limb d1, limb d0) {
  limb q = *n1 / d1, t, p0, p1, p2, r0, r1, r2, b, m, s0, s1;
  dlimb pp;
  UMUL(t, p0, q, d0);
  pp = (dlimb) q * d1 + t;  p1 = (limb) pp;  p2 = (limb) (pp >> LB);
  r0 = *n0 - p0;  b = *n0 < p0;
  r1 = *n1 - p1 - b;  b = (*n1 < p1) | ((*n1 == p1) & b);
  r2 = 0 - p2 - b;
  m = r2;
  s0 = r0 + (d0 & m);  b = s0 < r0;
  r1 = r1 + (d1 & m) + b;  r0 = s0;  q += m;
  s0 = r0 - d0;  b = r0 < d0;
  s1 = r1 - d1 - b;  b = (r1 < d1) | ((r1 == d1) & b);
  m = b - 1;
  r0 = (s0 & m) | (r0 & ~m);  r1 = (s1 & m) | (r1 & ~m);  q -= m;
  if (r1 < 2) { *qp = q - 1;  return 0; }
  *qp = q;  *n1 = r1;  *n0 = r0;
  return 1;
}
#endif

typedef struct { lp p[2];  sz n[2]; } qsum;

static void qs_add(qsum * s, int col, clp q, sz qn) {
  lp p = s->p[col];
  sz n = s->n[col];
  limb c;
  if (qn > n) { an_zero(p + n, qn - n);  n = qn; }
  c = an_add(p, p, n, q, qn);
  if (c) p[n++] = c;
  s->n[col] = n;
}

static INLINE int hgcd2_any(limb ah, limb al, limb bh, limb bl, mat1 * M,
                            unsigned * js, qsum * qs) {
  limb u00, u01, u10, u11, q, r1, r0, qa[2] = { 0, 0 };
  unsigned j = js ? *js : 0;
#define JU(col, q) \
  do { if (js) j = jac_upd(j, (col), (q));  if (qs) qa[col] += (q); } while (0)
  if (ah < 2 || bh < 2) return 0;
  if (ah > bh || (ah == bh && al > bl)) {
    SUB2(ah, al, ah, al, bh, bl);
    if (ah < 2) return 0;
    u00 = u01 = u11 = 1;  u10 = 0;  JU(1, 1);
  } else {
    SUB2(bh, bl, bh, bl, ah, al);
    if (bh < 2) return 0;
    u00 = u10 = u11 = 1;  u01 = 0;  JU(0, 1);
  }
#if ARB_DLIMB && LB == 64
  if (ah >= HALF1 && bh >= HALF1) {
    limb x = ah, y = bh, v00 = 1, v01 = 0, v10 = 0, v11 = 1, w;
    int side;
    if (x < y) goto p1b;
    for (;;) {
      q = x / y;  w = x - q * y;
      if (w < HALF1) { side = 0;  break; }
      x = w;  v01 += q * v00;  v11 += q * v10;  JU(1, q);
    p1b:
      q = y / x;  w = y - q * x;
      if (w < HALF1) { side = 1;  break; }
      y = w;  v00 += q * v01;  v10 += q * v11;  JU(0, q);
    }
    if (v01 | v10) {
      __int128 pa = (__int128) ((dlimb) v11 * al) -
          (__int128) ((dlimb) v01 * bl);
      __int128 pb = (__int128) ((dlimb) v00 * bl) -
          (__int128) ((dlimb) v10 * al);
      limb t00 = u00 * v00 + u01 * v10, t01 = u00 * v01 + u01 * v11;
      limb t10 = u10 * v00 + u11 * v10, t11 = u10 * v01 + u11 * v11;
      al = (limb) pa;  ah = x + (limb) (pa >> 64);
      bl = (limb) pb;  bh = y + (limb) (pb >> 64);
      u00 = t00;  u01 = t01;  u10 = t10;  u11 = t11;
    }
    (void) side;
  }
#endif
  if (ah < bh) goto sub_b;
  for (;;) {
    if (ah == bh) goto done;
    if (ah < HALF) {
      ah = (ah << (LB / 2)) + (al >> (LB / 2));
      bh = (bh << (LB / 2)) + (bl >> (LB / 2));
      break;
    }
#if ARB_DLIMB
    if (LIKELY(bh >= HALF)) {
      if (!quot2(&q, &ah, &al, bh, bl)) {
        u01 += q * u00;  u11 += q * u10;  JU(1, q);  goto done;
      }
      u01 += q * u00;  u11 += q * u10;  JU(1, q);
      goto sub_b;
    }
#endif
    SUB2(ah, al, ah, al, bh, bl);
    if (ah < 2) goto done;
    if (ah <= bh) { u01 += u00;  u11 += u10;  JU(1, 1); }
    else {
      q = div2(&r1, &r0, ah, al, bh, bl);
      ah = r1;  al = r0;
      if (ah < 2) { u01 += q * u00;  u11 += q * u10;  JU(1, q);  goto done; }
      q++;
      u01 += q * u00;  u11 += q * u10;  JU(1, q);
    }
  sub_b:
    if (ah == bh) goto done;
    if (bh < HALF) {
      ah = (ah << (LB / 2)) + (al >> (LB / 2));
      bh = (bh << (LB / 2)) + (bl >> (LB / 2));
      goto sub_b1;
    }
#if ARB_DLIMB
    if (LIKELY(ah >= HALF)) {
      if (!quot2(&q, &bh, &bl, ah, al)) {
        u00 += q * u01;  u10 += q * u11;  JU(0, q);  goto done;
      }
      u00 += q * u01;  u10 += q * u11;  JU(0, q);
      continue;
    }
#endif
    SUB2(bh, bl, bh, bl, ah, al);
    if (bh < 2) goto done;
    if (bh <= ah) { u00 += u01;  u10 += u11;  JU(0, 1); }
    else {
      q = div2(&r1, &r0, bh, bl, ah, al);
      bh = r1;  bl = r0;
      if (bh < 2) { u00 += q * u01;  u10 += q * u11;  JU(0, q);  goto done; }
      q++;
      u00 += q * u01;  u10 += q * u11;  JU(0, q);
    }
  }
  for (;;) {
    q = ah / bh;  r0 = ah % bh;
    if (r0 < HALF1) {
      q--;  u01 += q * u00;  u11 += q * u10;  JU(1, q);  break;
    }
    u01 += q * u00;  u11 += q * u10;  JU(1, q);  ah = r0;
  sub_b1:
    q = bh / ah;  r0 = bh % ah;
    if (r0 < HALF1) {
      q--;  u00 += q * u01;  u10 += q * u11;  JU(0, q);  break;
    }
    u00 += q * u01;  u10 += q * u11;  JU(0, q);  bh = r0;
  }
done:
  M->u00 = u00;  M->u01 = u01;  M->u10 = u10;  M->u11 = u11;
  if (js) *js = j;
  if (qs && qa[0]) qs_add(qs, 0, qa, 1);
  if (qs && qa[1]) qs_add(qs, 1, qa + 1, 1);
  return 1;
#undef JU
}

static int hgcd2(limb ah, limb al, limb bh, limb bl, mat1 * M) {
  return hgcd2_any(ah, al, bh, bl, M, NULL, NULL);
}

static int hgcd2_jac(limb ah, limb al, limb bh, limb bl, mat1 * M,
                     unsigned * js) {
  return hgcd2_any(ah, al, bh, bl, M, js, NULL);
}

static int hgcd2_sum(limb ah, limb al, limb bh, limb bl, mat1 * M,
                     qsum * qs) {
  return hgcd2_any(ah, al, bh, bl, M, NULL, qs);
}

static void tops(clp a, clp b, sz n, limb * ah, limb * al, limb * bh,
                 limb * bl) {
  limb m = a[n - 1] | b[n - 1];
  int s = arb_clz(m);
  if (!s) {
    *ah = a[n - 1];  *al = a[n - 2];  *bh = b[n - 1];  *bl = b[n - 2];
  } else {
    limb a3 = n >= 3 ? a[n - 3] : 0, b3 = n >= 3 ? b[n - 3] : 0;
    *ah = (a[n - 1] << s) | (a[n - 2] >> (LB - s));
    *al = (a[n - 2] << s) | (a3 >> (LB - s));
    *bh = (b[n - 1] << s) | (b[n - 2] >> (LB - s));
    *bl = (b[n - 2] << s) | (b3 >> (LB - s));
  }
}

void an_mat22_c(lp r, clp a, lp b, sz n, const limb * u) {
#if ARB_DLIMB && LB == 64
  limb u00 = u[0], u01 = u[1], u10 = u[2], u11 = u[3];
  i64 c1 = 0, c2 = 0;
  sz i;
  Fi(n,
    limb ai = a[i], bi = b[i];
    __int128 s1 = (__int128) ((dlimb) u11 * ai) -
        (__int128) ((dlimb) u01 * bi) + c1;
    __int128 s2 = (__int128) ((dlimb) u00 * bi) -
        (__int128) ((dlimb) u10 * ai) + c2;
    r[i] = (limb) s1;  b[i] = (limb) s2;
    c1 = (i64) (s1 >> 64);  c2 = (i64) (s2 >> 64));
#else
  limb p1 = 0, m1 = 0, p2 = 0, m2 = 0, h, l, x;
  sz i;
  Fi(n,
    limb ai = a[i], bi = b[i];
    UMUL(h, l, u[3], ai);  l += p1;  p1 = h + (l < p1);  x = l;
    UMUL(h, l, u[1], bi);  l += m1;  m1 = h + (l < m1);  m1 += x < l;
    r[i] = x - l;
    UMUL(h, l, u[0], bi);  l += p2;  p2 = h + (l < p2);  x = l;
    UMUL(h, l, u[2], ai);  l += m2;  m2 = h + (l < m2);  m2 += x < l;
    b[i] = x - l);
#endif
}

void an_mat22a_c(lp r, clp a, lp b, sz n, const limb * u) {
#if ARB_DLIMB
  limb c1 = 0, c2 = 0;
  sz i;
  Fi(n,
    limb ai = a[i], bi = b[i];
    dlimb s1 = (dlimb) u[3] * ai + (dlimb) u[1] * bi + c1;
    dlimb s2 = (dlimb) u[2] * ai + (dlimb) u[0] * bi + c2;
    r[i] = (limb) s1;  b[i] = (limb) s2;
    c1 = (limb) (s1 >> LB);  c2 = (limb) (s2 >> LB));
  r[n] = c1;  b[n] = c2;
#else
  limb c1 = 0, c2 = 0, h, l, h2, l2;
  sz i;
  Fi(n,
    limb ai = a[i], bi = b[i];
    UMUL(h, l, u[3], ai);  l += c1;  h += l < c1;
    UMUL(h2, l2, u[1], bi);  l += l2;  c1 = h + h2 + (l < l2);  r[i] = l;
    UMUL(h, l, u[2], ai);  l += c2;  h += l < c2;
    UMUL(h2, l2, u[0], bi);  l += l2;  c2 = h + h2 + (l < l2);  b[i] = l);
  r[n] = c1;  b[n] = c2;
#endif
}

static sz mat_inv_apply(const mat1 * M, lp r, clp a, lp b, sz n) {
  limb u[4];
  u[0] = M->u00;  u[1] = M->u01;  u[2] = M->u10;  u[3] = M->u11;
  an_k.mat22(r, a, b, n, u);
  return n - ((r[n - 1] | b[n - 1]) == 0);
}

static u64 strip2(lp a, sz * n) {
  sz z = 0;
  int s;
  while (!a[z]) z++;
  s = arb_ctz(a[z]);
  if (z) an_copy(a, a + z, *n - z);
  *n -= z;
  if (s) an_rshift(a, a, *n, (unsigned) s);
  *n = an_norm(a, *n);
  return (u64) z * LB + (u64) s;
}

typedef struct { lp p[2][2];  sz n, alloc; } hmat;

static void hmat_init(hmat * M, sz n) {
  sz s = (n + 1) / 2 + 1;
  lp p = TMP_LIMBS(4 * s);
  an_zero(p, 4 * s);
  M->alloc = s;  M->n = 1;
  M->p[0][0] = p;  M->p[0][1] = p + s;  M->p[1][0] = p + 2 * s;
  M->p[1][1] = p + 3 * s;
  M->p[0][0][0] = M->p[1][1][0] = 1;
}

static void hmat_update_q(hmat * M, clp q, sz qn, int col) {
  if (qn == 1) {
    limb c0 = an_addmul_1(M->p[0][col], M->p[0][1 - col], M->n, q[0]);
    limb c1 = an_addmul_1(M->p[1][col], M->p[1][1 - col], M->n, q[0]);
    M->p[0][col][M->n] = c0;  M->p[1][col][M->n] = c1;
    M->n += (c0 | c1) != 0;
  } else {
    limb c[2];
    sz n, row;
    lp t;
    TMP_DECL;
    for (n = M->n; n + qn > M->n; n--)
      if (M->p[0][1 - col][n - 1] || M->p[1][1 - col][n - 1]) break;
    TMP_MARK;
    t = TMP_LIMBS(n + qn);
    for (row = 0; row < 2; row++) {
      if (qn <= n) an_mul(t, M->p[row][1 - col], n, q, qn);
      else an_mul(t, q, qn, M->p[row][1 - col], n);
      c[row] = an_add(M->p[row][col], t, n + qn, M->p[row][col], M->n);
    }
    n += qn;
    if (c[0] | c[1]) { M->p[0][col][n] = c[0];  M->p[1][col][n] = c[1];  n++; }
    else n -= (M->p[0][col][n - 1] | M->p[1][col][n - 1]) == 0;
    M->n = n;
    TMP_FREE;
  }
}

static void hmat_mul_1(hmat * M, const mat1 * M1) {
  limb u[4];
  sz n = M->n;
  u[0] = M1->u11;  u[1] = M1->u10;  u[2] = M1->u01;  u[3] = M1->u00;
  an_k.mat22a(M->p[0][0], M->p[0][0], M->p[0][1], n, u);
  an_k.mat22a(M->p[1][0], M->p[1][0], M->p[1][1], n, u);
  M->n = n +
      ((M->p[0][0][n] | M->p[0][1][n] | M->p[1][0][n] | M->p[1][1][n]) != 0);
}

static void hmat_mul(hmat * M, const hmat * M1) {
  sz n = M->n, m = M1->n, rn = n + m + 1, i, j;
  lp t, u, r[2][2];
  TMP_DECL;
  TMP_MARK;
  t = TMP_LIMBS(n + m);  u = TMP_LIMBS(n + m);
  for (i = 0; i < 2; i++)
    for (j = 0; j < 2; j++) {
      limb c;
      r[i][j] = TMP_LIMBS(rn);
      if (n >= m) {
        an_mul(t, M->p[i][0], n, M1->p[0][j], m);
        an_mul(u, M->p[i][1], n, M1->p[1][j], m);
      } else { an_mul(t, M1->p[0][j], m, M->p[i][0], n);
              an_mul(u, M1->p[1][j], m, M->p[i][1], n); }
      c = an_add_n(r[i][j], t, u, n + m);
      r[i][j][n + m] = c;
    }
  for (i = 0; i < 2; i++)
    for (j = 0; j < 2; j++) an_copy(M->p[i][j], r[i][j], rn);
  rn--;
  while (rn > 0 &&
         !(M->p[0][0][rn] | M->p[0][1][rn] | M->p[1][0][rn] |
           M->p[1][1][rn])) rn--;
  M->n = rn + 1;
  TMP_FREE;
}

static sz hmat_adjust(const hmat * M, sz n, lp a, lp b, sz p) {
  sz mn = M->n;
  lp t0, t1;
  limb ah, bh, cy;
  TMP_DECL;
  TMP_MARK;
  t0 = TMP_LIMBS(p + mn);  t1 = TMP_LIMBS(p + mn);
#define MULP(r, m, x) \
  (mn >= p ? an_mul((r), (m), mn, (x), p) : an_mul((r), (x), p, (m), mn))
  MULP(t0, M->p[1][1], a);
  MULP(t1, M->p[1][0], a);
  an_copy(a, t0, p);
  ah = an_add(a + p, a + p, n - p, t0 + p, mn);
  MULP(t0, M->p[0][1], b);
  cy = an_sub(a, a, n, t0, p + mn);
  ah -= cy;
  MULP(t0, M->p[0][0], b);
  an_copy(b, t0, p);
  bh = an_add(b + p, b + p, n - p, t0 + p, mn);
  cy = an_sub(b, b, n, t1, p + mn);
  bh -= cy;
#undef MULP
  if (ah | bh) { a[n] = ah;  b[n] = bh;  n++; }
  else if (!(a[n - 1] | b[n - 1])) n--;
  TMP_FREE;
  return n;
}

typedef struct {
  hmat * M;  lp g;  sz gn;  unsigned * js;  qsum * qs;
} subdiv_ctx;

static void subdiv_report(subdiv_ctx * c, clp g, sz gn, clp q, sz qn, int d) {
  if (g) { an_copy(c->g, g, gn);  c->gn = gn;  return; }
  if (c->js) *c->js = jac_upd(*c->js, d, q[0]);
  qn = an_norm(q, qn);
  if (!qn) return;
  if (c->M) hmat_update_q(c->M, q, qn, d);
  if (c->qs) qs_add(c->qs, d, q, qn);
}

static sz subdiv_step(lp a, lp b, sz n, sz s, subdiv_ctx * c) {
  static const limb one = 1;
  sz an = an_norm(a, n), bn = an_norm(b, n), qn;
  int sw = 0;
  lp q;
  TMP_DECL;
  if (an == bn) {
    int k = an_cmp(a, b, an);
    if (!k) { if (!s) subdiv_report(c, a, an, NULL, 0, -1);  return 0; }
    if (k > 0) { SWAP(lp, a, b);  sw ^= 1; }
  } else if (an > bn) { SWAP(lp, a, b);  SWAP(sz, an, bn);  sw ^= 1; }
  if (an <= s) { if (!s) subdiv_report(c, b, bn, NULL, 0, sw ^ 1);  return 0; }
  an_sub(b, b, bn, a, an);
  bn = an_norm(b, bn);
  if (bn <= s) {
    limb cy = an_add(b, a, an, b, bn);
    if (cy) b[an] = cy;
    return 0;
  }
  if (an == bn) {
    int k = an_cmp(a, b, an);
    if (!k) {
      if (s) subdiv_report(c, NULL, 0, &one, 1, sw);
      else subdiv_report(c, b, bn, NULL, 0, sw);
      return 0;
    }
    subdiv_report(c, NULL, 0, &one, 1, sw);
    if (k > 0) { SWAP(lp, a, b);  sw ^= 1; }
  } else {
    subdiv_report(c, NULL, 0, &one, 1, sw);
    if (an > bn) { SWAP(lp, a, b);  SWAP(sz, an, bn);  sw ^= 1; }
  }
  TMP_MARK;
  qn = bn - an + 1;
  q = TMP_LIMBS(qn);
  an_tdiv_qr(q, b, b, bn, a, an);
  bn = an_norm(b, an);
  if (UNLIKELY(bn <= s)) {
    if (!s) { subdiv_report(c, a, an, q, qn, sw);  TMP_FREE;  return 0; }
    if (bn) { limb cy = an_add(b, a, an, b, bn);  if (cy) b[an++] = cy; }
    else an_copy(b, a, an);
    an_decr(q, 1);
  }
  subdiv_report(c, NULL, 0, q, qn, sw);
  TMP_FREE;
  return an;
}

static sz hgcd_step(sz n, lp a, lp b, sz s, hmat * M, unsigned * js,
                    qsum * qs) {
  limb ah, al, bh, bl, mask = a[n - 1] | b[n - 1];
  mat1 M1;
  subdiv_ctx c;
  if (n == s + 1) {
    if (mask < 4) goto subtract;
    ah = a[n - 1];  al = a[n - 2];  bh = b[n - 1];  bl = b[n - 2];
  } else tops(a, b, n, &ah, &al, &bh, &bl);
  if (js ? hgcd2_jac(ah, al, bh, bl, &M1, js)
      : qs ? hgcd2_sum(ah, al, bh, bl, &M1, qs) : hgcd2(ah, al, bh, bl, &M1)) {
    hmat_mul_1(M, &M1);
    return mat_inv_apply(&M1, a, a, b, n);
  }
subtract:
  c.M = M;  c.g = NULL;  c.gn = 0;  c.js = js;  c.qs = qs;
  return subdiv_step(a, b, n, s, &c);
}

#define HGCD_THRESHOLD 60

static sz hgcd(lp a, lp b, sz n, hmat * M, unsigned * js, qsum * qs) {
  sz s = n / 2 + 1, nn;
  int ok = 0;
  if (n <= s) return 0;
  if (n >= HGCD_THRESHOLD) {
    sz n2 = (3 * n) / 4 + 1, p = n / 2;
    nn = hgcd(a + p, b + p, n - p, M, js, qs);
    if (nn) { n = hmat_adjust(M, p + nn, a, b, p);  ok = 1; }
    while (n > n2) {
      nn = hgcd_step(n, a, b, s, M, js, qs);
      if (!nn) return ok ? n : 0;
      n = nn;  ok = 1;
    }
    if (n > s + 2) {
      hmat M1;
      TMP_DECL;
      p = 2 * s - n + 1;
      TMP_MARK;
      hmat_init(&M1, n - p);
      nn = hgcd(a + p, b + p, n - p, &M1, js, qs);
      if (nn) {
        n = hmat_adjust(&M1, p + nn, a, b, p);
        hmat_mul(M, &M1);
        ok = 1;
      }
      TMP_FREE;
    }
  }
  for (;;) {
    nn = hgcd_step(n, a, b, s, M, js, qs);
    if (!nn) return ok ? n : 0;
    n = nn;  ok = 1;
  }
}

static sz gcd_dc_step(lp g, sz * gn, lp a, lp b, sz n, unsigned * js) {
  sz p = 2 * n / 3, nn;
  hmat M;
  TMP_DECL;
  TMP_MARK;
  hmat_init(&M, n - p);
  nn = hgcd(a + p, b + p, n - p, &M, js, NULL);
  if (nn) n = hmat_adjust(&M, p + nn, a, b, p);
  else {
    subdiv_ctx c;
    c.M = NULL;  c.g = g;  c.gn = 0;  c.js = js;  c.qs = NULL;
    n = subdiv_step(a, b, n, 0, &c);
    if (!n) *gn = c.gn;
  }
  TMP_FREE;
  return n;
}

sz an_gcd(lp g, lp a, sz an, lp b, sz bn) {
  u64 za, zb, s;
  sz n, gn = 0;
  lp t, q;
  mat1 M;
  TMP_DECL;
  an = an_norm(a, an);  bn = an_norm(b, bn);
  if (!bn) { an_copy(g, a, an);  return an; }
  if (!an) { an_copy(g, b, bn);  return bn; }
  TMP_MARK;
  { sz m = MAX(an, bn) + 1;
    lp wa = TMP_LIMBS(m), wb = TMP_LIMBS(m);
    an_copy(wa, a, an);  an_copy(wb, b, bn);
    a = wa;  b = wb;
    t = TMP_LIMBS(m);  q = TMP_LIMBS(m);
  }
  if (an < bn) { SWAP(lp, a, b);  SWAP(sz, an, bn); }
  if (an > bn) {
    sz z = 0;
    while (!a[z]) z++;
    za = (u64) z * LB + (u64) arb_ctz(a[z]);
    zb = strip2(b, &bn);
    an_tdiv_qr(q, a, a, an, b, bn);
    an = an_norm(a, bn);
    if (an) strip2(a, &an);
  } else {
    za = strip2(a, &an);
    zb = strip2(b, &bn);
  }
  s = MIN(za, zb);
  if (!an || an < bn || (an == bn && an_cmp(a, b, an) < 0)) {
    SWAP(lp, a, b);  SWAP(sz, an, bn);
  }
  for (;;) {
    limb ah, al, bh, bl;
    if (!bn) { an_copy(g, a, an);  gn = an;  break; }
    if (bn == 1) { limb x = an_gcd_1(a, an, b[0]);  g[0] = x;  gn = 1;  break; }
    n = MAX(an, bn);
    if (n >= (sz) an_k.gcd_dc && an + 1 >= bn && bn + 1 >= an) {
      if (an < n) an_zero(a + an, n - an);
      if (bn < n) an_zero(b + bn, n - bn);
      n = gcd_dc_step(g, &gn, a, b, n, NULL);
      if (!n) break;
      an = an_norm(a, n);  bn = an_norm(b, n);
      if (!bn) { an_copy(g, a, an);  gn = an;  break; }
      if (!an) { an_copy(g, b, bn);  gn = bn;  break; }
      continue;
    }
    if (an == 1) { limb x = an_gcd_1(b, bn, a[0]);  g[0] = x;  gn = 1;  break; }
    if (an == 2 && bn == 2) {
      limb a1 = a[1], a0 = a[0], b1 = b[1], b0 = b[0];
      int c;
      if (!a0) { a0 = a1;  a1 = 0; }
      c = arb_ctz(a0);
      if (c) { a0 = (a0 >> c) | (a1 << (LB - c));  a1 >>= c; }
      if (!b0) { b0 = b1;  b1 = 0; }
      c = arb_ctz(b0);
      if (c) { b0 = (b0 >> c) | (b1 << (LB - c));  b1 >>= c; }
      an_gcd_22(g, a1, a0, b1, b0);
      gn = g[1] ? 2 : 1;
      break;
    }
    n = MAX(an, bn);
    if (an < n) an_zero(a + an, n - an);
    if (bn < n) an_zero(b + bn, n - bn);
    tops(a, b, n, &ah, &al, &bh, &bl);
    if (hgcd2(ah, al, bh, bl, &M)) {
      n = mat_inv_apply(&M, t, a, b, n);
      SWAP(lp, a, t);
      an = an_norm(a, n);  bn = an_norm(b, n);
    } else {
      if (an < bn || (an == bn && an_cmp(a, b, an) < 0)) {
        SWAP(lp, a, b);  SWAP(sz, an, bn);
      }
      an_tdiv_qr(q, t, a, an, b, bn);
      an_copy(a, t, bn);
      an = an_norm(a, bn);
      SWAP(lp, a, b);  SWAP(sz, an, bn);
    }
    if (!bn) { an_copy(g, a, an);  gn = an;  break; }
    if (!an) { an_copy(g, b, bn);  gn = bn;  break; }
  }
  TMP_FREE;
  if (s) {
    sz z = (sz) (s / LB);
    int sh = (int) (s % LB);
    an_copy(g + z, g, gn);
    an_zero(g, z);
    gn += z;
    if (sh) {
      limb c = an_lshift(g + z, g + z, gn - z, (unsigned) sh);
      if (c) g[gn++] = c;
    }
  }
  return gn;
}

static int jac_11(limb n, limb d, unsigned e) {
  int v;
  if (!n) return d == 1 ? 1 - 2 * (int) (e & 1) : 0;
  v = arb_ctz(n);  n >>= v;
  e ^= (unsigned) v & (unsigned) ((d >> 1) ^ (d >> 2));
  while (n != d) {
    limb t = n - d, u = d - n, lt = n < d;
    v = arb_ctz(t);
    e ^= (unsigned) (lt & ((n & d) >> 1));
    d = lt ? n : d;
    n = (lt ? u : t) >> v;
    e ^= (unsigned) v & (unsigned) ((d >> 1) ^ (d >> 2));
  }
  return n == 1 ? 1 - 2 * (int) (e & 1) : 0;
}

static int jac_22(limb n1, limb n0, limb d1, limb d0, unsigned e) {
  int v;
  if (!(n1 | n0)) return 0;
  if (!n0) { n0 = n1;  n1 = 0; }
  v = arb_ctz(n0);
  if (v) { n0 = (n0 >> v) | (n1 << (LB - v));  n1 >>= v; }
  e ^= (unsigned) v & (unsigned) ((d0 >> 1) ^ (d0 >> 2));
  while (n1 | d1) {
    limb t1, t0, u1, u0, lt = n1 < d1 || (n1 == d1 && n0 < d0);
    SUB2(t1, t0, n1, n0, d1, d0);
    SUB2(u1, u0, d1, d0, n1, n0);
    if (!(t1 | t0)) return 0;
    e ^= (unsigned) (lt & ((n0 & d0) >> 1));
    d1 = lt ? n1 : d1;  d0 = lt ? n0 : d0;
    n1 = lt ? u1 : t1;  n0 = lt ? u0 : t0;
    if (UNLIKELY(!t0)) { n0 = n1;  n1 = 0;  v = arb_ctz(n0);  n0 >>= v; }
    else { v = arb_ctz(t0);  n0 = (n0 >> v) | (n1 << (LB - v));  n1 >>= v; }
    e ^= (unsigned) v & (unsigned) ((d0 >> 1) ^ (d0 >> 2));
  }
  return jac_11(n0, d0, e);
}

static int jac_small(clp n, sz nn, clp d, sz dn, unsigned e) {
  limb x;
  int v;
  if (dn == 1)
    return jac_11(nn == 1 ? n[0] % d[0] : an_mod_1(n, nn, d[0]), d[0], e);
  x = n[0];
  v = arb_ctz(x);  x >>= v;
  e ^= (unsigned) v & (unsigned) ((d[0] >> 1) ^ (d[0] >> 2));
  if (x == 1) return 1 - 2 * (int) (e & 1);
  e ^= (unsigned) ((x & d[0]) >> 1);
  return jac_11(an_mod_1(d, dn, x), x, e);
}

int an_jacobi(clp a0, sz an, clp b0, sz bn) {
  lp a, b, t, g;
  sz n, m;
  unsigned js;
  int r;
  mat1 M;
  TMP_DECL;
  an = an_norm(a0, an);  bn = an_norm(b0, bn);
  if (bn == 1)
    return jac_11(an == 1 ? a0[0] : an ? an_mod_1(a0, an, b0[0]) : 0, b0[0], 0);
  if (bn == 2 && an <= 2)
    return jac_22(an == 2 ? a0[1] : 0, an ? a0[0] : 0, b0[1], b0[0], 0);
  TMP_MARK;
  m = bn + 1;
  a = TMP_LIMBS(m);  b = TMP_LIMBS(m);
  t = TMP_LIMBS(an >= bn ? MAX(m, an - bn + 1) : m);  g = TMP_LIMBS(m);
  an_copy(b, b0, bn);
  if (an >= bn) { an_tdiv_qr(t, a, a0, an, b0, bn);  an = an_norm(a, bn); }
  else an_copy(a, a0, an);
  js = JST(0, 0, 0, 1);
  for (;;) {
    limb ah, al, bh, bl;
    if (!an || !bn) {
      r = (an ? an == 1 && a[0] == 1 : bn == 1 && b[0] == 1) ?
          1 - 2 * (int) (js & 1) : 0;
      break;
    }
    js = JST(js & 1, a[0], b[0], js >> 5);
    if (an == 1 || bn == 1) {
      r = js >> 5 ? jac_small(a, an, b, bn, js) : jac_small(b, bn, a, an, js);
      break;
    }
    n = MAX(an, bn);
    if (n == 2) {
      r = js >> 5 ? jac_22(a[1], a[0], b[1], b[0], js) :
          jac_22(b[1], b[0], a[1], a[0], js);
      break;
    }
    if (an < n) an_zero(a + an, n - an);
    if (bn < n) an_zero(b + bn, n - bn);
    if (n >= (sz) an_k.gcd_dc && an + 1 >= bn && bn + 1 >= an) {
      sz gn = 0;
      n = gcd_dc_step(g, &gn, a, b, n, &js);
      if (!n) { r = gn == 1 && g[0] == 1 ? 1 - 2 * (int) (js & 1) : 0;  break; }
      an = an_norm(a, n);  bn = an_norm(b, n);
      continue;
    }
    tops(a, b, n, &ah, &al, &bh, &bl);
    if (hgcd2_jac(ah, al, bh, bl, &M, &js)) {
      n = mat_inv_apply(&M, t, a, b, n);
      SWAP(lp, a, t);
      an = an_norm(a, n);  bn = an_norm(b, n);
    } else if (an > bn || (an == bn && an_cmp(a, b, an) >= 0)) {
      an_tdiv_qr(t, a, a, an, b, bn);
      js = jac_upd(js, 1, t[0]);
      an = an_norm(a, bn);
    } else {
      an_tdiv_qr(t, b, b, bn, a, an);
      js = jac_upd(js, 0, t[0]);
      bn = an_norm(b, an);
    }
  }
  TMP_FREE;
  return r;
}

static sz cof_update(lp sa, lp sb, sz cn, const hmat * M) {
  sz mn = M->n, rn = cn + mn, n0, n1;
  lp t, u, r0, r1;
  limb c;
  TMP_DECL;
  TMP_MARK;
  t = TMP_LIMBS(rn);  u = TMP_LIMBS(rn);  r0 = TMP_LIMBS(rn + 1);
  r1 = TMP_LIMBS(rn + 1);
#define MULC(r, m, x) \
  (mn >= cn ? an_mul((r), (m), mn, (x), cn) : an_mul((r), (x), cn, (m), mn))
  MULC(t, M->p[1][1], sa);  MULC(u, M->p[0][1], sb);
  c = an_add_n(r0, t, u, rn);  r0[rn] = c;
  MULC(t, M->p[1][0], sa);  MULC(u, M->p[0][0], sb);
  c = an_add_n(r1, t, u, rn);  r1[rn] = c;
#undef MULC
  n0 = an_norm(r0, rn + 1);  n1 = an_norm(r1, rn + 1);
  rn = MAX(n0, n1);
  an_copy(sa, r0, rn);  an_copy(sb, r1, rn);
  TMP_FREE;
  return rn ? rn : 1;
}

static int hgcd_cof(lp a, sz * an, lp b, sz * bn, lp sa, lp sb, sz * cn,
                    sz p) {
  sz n = *an, nn;
  hmat M;
  int ok = 0;
  TMP_DECL;
  if (*bn < n) an_zero(b + *bn, n - *bn);
  TMP_MARK;
  hmat_init(&M, n - p);
  nn = hgcd(a + p, b + p, n - p, &M, NULL, NULL);
  if (nn) {
    n = hmat_adjust(&M, p + nn, a, b, p);
    *cn = cof_update(sa, sb, *cn, &M);
    *an = an_norm(a, n);  *bn = an_norm(b, n);
    ok = 1;
  }
  TMP_FREE;
  return ok;
}

static int gcdext_dc_step(lp a, sz * an, lp b, sz * bn, lp sa, lp sb, sz * cn) {
  return hgcd_cof(a, an, b, bn, sa, sb, cn, *an / 3);
}

sz an_lehmer_cof(lp a, lp b, sz n, lp sa, lp sb, sz * cn) {
  limb ah, al, bh, bl, u[4];
  mat1 M;
  tops(a, b, n, &ah, &al, &bh, &bl);
  if (!hgcd2(ah, al, bh, bl, &M)) return 0;
  n = mat_inv_apply(&M, a, a, b, n);
  u[0] = M.u00;  u[1] = M.u01;  u[2] = M.u10;  u[3] = M.u11;
  an_k.mat22a(sa, sa, sb, *cn, u);
  *cn += (sa[*cn] | sb[*cn]) != 0;
  return n;
}

sz an_hgcd_cof(lp a, lp b, sz n, sz p, lp sa, lp sb, sz * cn) {
  sz bn = an_norm(b, n);
  return hgcd_cof(a, &n, b, &bn, sa, sb, cn, p) ? n : 0;
}

static void mulx(lp r, clp m, sz mn, clp x, sz n) {
  if (mn >= n) an_mul(r, m, mn, x, n);
  else an_mul(r, x, n, m, mn);
}

static sz cone_apply(clp m00, clp m01, clp m10, clp m11, sz mn, lp c, lp d,
                     sz n) {
  sz rn = n + mn;
  lp t0, t1, t2, t3;
  int ok = 0;
  TMP_DECL;
  TMP_MARK;
  t0 = TMP_LIMBS(4 * rn);  t1 = t0 + rn;  t2 = t1 + rn;  t3 = t2 + rn;
  mulx(t0, m11, mn, c, n);  mulx(t1, m01, mn, d, n);
  if (an_cmp(t0, t1, rn) > 0) {
    mulx(t2, m00, mn, d, n);  mulx(t3, m10, mn, c, n);
    if (an_cmp(t2, t3, rn) > 0) {
      an_sub_n(c, t0, t1, n);  an_sub_n(d, t2, t3, n);
      ok = 1;
    }
  }
  TMP_FREE;
  if (!ok) return 0;
  while (!(c[n - 1] | d[n - 1])) n--;
  return n;
}

static sz cone_hmat(const hmat * M, lp c, lp d, sz n) {
  return cone_apply(M->p[0][0], M->p[0][1], M->p[1][0], M->p[1][1], M->n,
                    c, d, n);
}

static int cf_quot(lp q, sz * qn, lp r, clp a, sz an, clp b, sz bn) {
  an_tdiv_qr(q, r, a, an, b, bn);
  *qn = an_norm(q, an - bn + 1);
  return an_norm(r, bn) != 0;
}

static int common_step(lp a, lp b, sz * xn, lp c, lp d, sz * yn, hmat * P) {
  sz an = an_norm(a, *xn), bn = an_norm(b, *xn), cn = an_norm(c, *yn),
     dn = an_norm(d, *yn), q1n, q2n, n;
  int kx = an == bn ? an_cmp(a, b, an) : an > bn ? 1 : -1,
      ky = cn == dn ? an_cmp(c, d, cn) : cn > dn ? 1 : -1, ok = 0;
  lp q1, q2, r1, r2;
  TMP_DECL;
  if (kx != ky || !kx) return 0;
  if (kx < 0) {
    SWAP(lp, a, b);  SWAP(sz, an, bn);  SWAP(lp, c, d);  SWAP(sz, cn, dn);
  }
  if (an - bn != cn - dn && an - bn + 1 != cn - dn && an - bn != cn - dn + 1)
    return 0;
  TMP_MARK;
  q1 = TMP_LIMBS(2 * (an + cn + 2));  q2 = q1 + an + 1;  r1 = q2 + cn + 1;
  r2 = r1 + an + 1;
  if (cf_quot(q1, &q1n, r1, a, an, b, bn) &&
      cf_quot(q2, &q2n, r2, c, cn, d, dn) && q1n == q2n &&
      !an_cmp(q1, q2, q1n)) {
    an_zero(a, an);  an_copy(a, r1, bn);
    an_zero(c, cn);  an_copy(c, r2, dn);
    hmat_update_q(P, q1, q1n, kx > 0);
    ok = 1;
  }
  TMP_FREE;
  if (!ok) return 0;
  if (kx < 0) { SWAP(lp, a, b);  SWAP(lp, c, d); }
  n = *xn;  while (n > 1 && !(a[n - 1] | b[n - 1])) n--;
  *xn = n;
  n = *yn;  while (n > 1 && !(c[n - 1] | d[n - 1])) n--;
  *yn = n;
  return 1;
}

static int cf_hgcd(lp a, lp b, sz * xn, lp c, lp d, sz * yn, sz mm,
                   hmat * P) {
  sz p = *xn - mm, nn;
  hmat M1;
  lp sv;
  int ok = 0;
  TMP_DECL;
  TMP_MARK;
  sv = TMP_LIMBS(2 * (mm + 1));
  an_copy(sv, a + p, mm + 1);  an_copy(sv + mm + 1, b + p, mm + 1);
  hmat_init(&M1, mm);
  nn = hgcd(a + p, b + p, mm, &M1, NULL, NULL);
  if (nn) {
    sz y2 = cone_hmat(&M1, c, d, *yn);
    if (y2) {
      *yn = y2;
      *xn = p ? hmat_adjust(&M1, p + nn, a, b, p) : nn;
      hmat_mul(P, &M1);
      ok = 1;
    } else {
      an_copy(a + p, sv, mm + 1);  an_copy(b + p, sv + mm + 1, mm + 1);
    }
  }
  TMP_FREE;
  return ok;
}

#define CF_HGCD 12
#define CF_MARGIN 160

static sz nbits2(clp a, clp b, sz n) {
  return n * LB - arb_clz(a[n - 1] | b[n - 1]);
}

void an_cf_common(lp a, lp b, sz * xnp, lp c, lp d, sz * ynp, lp * m,
                  sz * mn) {
  sz xn = *xnp, yn = *ynp, dbits, k, i;
  hmat P;
  lp t;
  TMP_DECL;
  TMP_MARK;
  P.p[0][0] = m[0];  P.p[0][1] = m[1];  P.p[1][0] = m[2];  P.p[1][1] = m[3];
  P.n = 1;  P.alloc = 0;
  k = xn + yn;
  Fi(4, an_zero(m[i], k + 2));
  m[0][0] = m[3][0] = 1;
  t = TMP_LIMBS(2 * k + 2);
  mulx(t, a, xn, d, yn);  mulx(t + k, b, xn, c, yn);
  if (an_cmp(t, t + k, k) >= 0) an_sub_n(t, t, t + k, k);
  else an_sub_n(t, t + k, t, k);
  k = an_norm(t, k);
  if (!k) { TMP_FREE;  *mn = 1;  return; }
  dbits = k * LB - arb_clz(t[k - 1]);
  for (;;) {
    sd e = (sd) nbits2(a, b, xn) + (sd) nbits2(c, d, yn) - (sd) dbits;
    sz mm = e > CF_MARGIN ? (sz) (e - CF_MARGIN) / LB : 0;
    int done = 0;
    if (mm > xn) mm = xn;
    while (mm >= CF_HGCD && !(done = cf_hgcd(a, b, &xn, c, d, &yn, mm, &P)))
      mm /= 2;
    if (done) continue;
    if (xn >= 2 && yn >= 2) {
      limb ah, al, bh, bl;
      mat1 M1;
      tops(a, b, xn, &ah, &al, &bh, &bl);
      if (hgcd2(ah, al, bh, bl, &M1)) {
        sz y2 = cone_apply(&M1.u00, &M1.u01, &M1.u10, &M1.u11, 1, c, d, yn);
        if (y2) {
          yn = y2;
          xn = mat_inv_apply(&M1, a, a, b, xn);
          hmat_mul_1(&P, &M1);
          continue;
        }
      }
    }
    if (!common_step(a, b, &xn, c, d, &yn, &P)) break;
  }
  *xnp = xn;  *ynp = yn;  *mn = P.n;
  TMP_FREE;
}

sz an_hgcd_mat(lp a, lp b, sz n, sz p, lp * m, sz * mn) {
  sz nn, i, j;
  hmat M;
  TMP_DECL;
  TMP_MARK;
  hmat_init(&M, n - p);
  nn = hgcd(a + p, b + p, n - p, &M, NULL, NULL);
  if (nn) {
    n = p ? hmat_adjust(&M, p + nn, a, b, p) : nn;
    *mn = M.n;
    Fi(2, Fj(2, an_copy(m[2 * i + j], M.p[i][j], M.n)));
  } else n = 0;
  TMP_FREE;
  return n;
}

sz an_hgcd_sum(lp a, lp b, sz n, lp sp, sz * spn, lp sm, sz * smn) {
  sz p = 2 * n / 3, nn;
  qsum qs;
  hmat M;
  TMP_DECL;
  TMP_MARK;
  qs.p[0] = sm;  qs.p[1] = sp;  qs.n[0] = *smn;  qs.n[1] = *spn;
  hmat_init(&M, n - p);
  nn = hgcd(a + p, b + p, n - p, &M, NULL, &qs);
  n = nn ? hmat_adjust(&M, p + nn, a, b, p) : 0;
  *smn = qs.n[0];  *spn = qs.n[1];
  TMP_FREE;
  return n;
}

#define GCDEXT_TAIL 16

static void gcdext_tail(lp g, sz * gn, lp s, sd * sn, clp a, sz an, clp b,
                        sz bn, clp sa, clp sb, sz cn, int k) {
  sz m = an + 2, un, vn, wn, rn;
  sd usn;
  lp u, w, r;
  limb c;
  int neg;
  TMP_DECL;
  TMP_MARK;
  u = TMP_LIMBS(m);  w = TMP_LIMBS(2 * m + 1);  r = TMP_LIMBS(2 * (cn + m) + 2);
  an_gcdext(g, gn, u, &usn, a, an, b, bn);
  neg = usn <= 0;  un = (sz) (neg ? -usn : usn);
  if (un) { an_mul(w, a, an, u, un);  wn = an + un; }
  else { an_zero(w, an);  wn = an; }
  w[wn] = 0;
  if (neg) an_add(w, w, wn + 1, g, *gn); else an_sub(w, w, wn, g, *gn);
  wn = an_norm(w, wn + 1);
  cn = MAX(an_norm(sa, cn), an_norm(sb, cn));
  an_zero(r, cn + m + 1);
  if (wn) {
    vn = wn - bn + 1;
    an_divexact(w, w, wn, b, bn);
    vn = an_norm(w, vn);
    if (vn) {
      if (vn >= cn) an_mul(r, w, vn, sb, cn); else an_mul(r, sb, cn, w, vn);
    }
  }
  if (un) {
    lp p = r + cn + m + 1;
    if (un >= cn) an_mul(p, u, un, sa, cn); else an_mul(p, sa, cn, u, un);
    c = an_add(r, r, cn + m, p, cn + un);
    r[cn + m] = c;
  }
  rn = an_norm(r, cn + m + 1);
  an_copy(s, r, rn);
  *sn = (k & 1) ^ neg ? -(sd) rn : (sd) rn;
  TMP_FREE;
}

void an_gcdext(lp g, sz * gn, lp s, sd * sn, clp a0, sz an, clp b0, sz bn) {
  lp sa, sb, st, t, q, a, b;
  sz n, cn, m;
  int k = 0;
  mat1 M;
  TMP_DECL;
  an = an_norm(a0, an);  bn = an_norm(b0, bn);
  m = MAX(an, bn) + 4;
  TMP_MARK;
  sa = TMP_LIMBS(7 * m);  sb = sa + m;  st = sb + m;  t = st + m;  q = t + m;
  a = q + m;  b = a + m;
  an_copy(a, a0, an);  an_copy(b, b0, bn);
  an_zero(sa, m);  an_zero(sb, m);  an_zero(st, m);
  sa[0] = 1;  cn = 1;
  if (an < bn || (an == bn && an_cmp(a, b, an) < 0)) {
    SWAP(lp, a, b);  SWAP(sz, an, bn);  SWAP(lp, sa, sb);  k ^= 1;
  }
  while (bn) {
    limb ah, al, bh, bl;
    if (cn > an && an >= GCDEXT_TAIL) {
      gcdext_tail(g, gn, s, sn, a, an, b, bn, sa, sb, cn, k);
      TMP_FREE;
      return;
    }
    if (an == 1) {
      limb u = a[0], v = b[0], x0 = 1, y0 = 0, x1 = 0, y1 = 1, c1;
      while (v) {
        limb qq = u / v, r = u % v;
        x0 += qq * x1;  y0 += qq * y1;  u = r;
        SWAP(limb, u, v);  SWAP(limb, x0, x1);  SWAP(limb, y0, y1);  k ^= 1;
      }
      c1 = an_mul_1(st, sa, cn, x0);
      c1 += an_addmul_1(st, sb, cn, y0);
      st[cn] = c1;
      cn += c1 != 0;
      SWAP(lp, sa, st);
      a[0] = u;  an = 1;  bn = 0;
      break;
    }
    if (an >= (sz) an_k.gcdext_dc && an <= bn + 1 &&
        gcdext_dc_step(a, &an, b, &bn, sa, sb, &cn)) {
      if (an < bn || (an == bn && an_cmp(a, b, an) < 0)) {
        SWAP(lp, a, b);  SWAP(sz, an, bn);  SWAP(lp, sa, sb);  k ^= 1;
      }
      continue;
    }
    n = an;
    if (bn < n) an_zero(b + bn, n - bn);
    if (n >= 2) tops(a, b, n, &ah, &al, &bh, &bl);
    if (n >= 2 && hgcd2(ah, al, bh, bl, &M)) {
      limb u[4];
      n = mat_inv_apply(&M, t, a, b, n);
      SWAP(lp, a, t);
      an = an_norm(a, n);  bn = an_norm(b, n);
      u[0] = M.u00;  u[1] = M.u01;  u[2] = M.u10;  u[3] = M.u11;
      an_k.mat22a(st, sa, sb, cn, u);
      cn += (st[cn] | sb[cn]) != 0;
      SWAP(lp, sa, st);
      if (an < bn || (an == bn && an_cmp(a, b, an) < 0)) {
        SWAP(lp, a, b);  SWAP(sz, an, bn);  SWAP(lp, sa, sb);  k ^= 1;
      }
    } else {
      sz qn = an - bn + 1, i;
      an_tdiv_qr(q, t, a, an, b, bn);
      an_copy(a, t, bn);
      an = an_norm(a, bn);
      qn = an_norm(q, qn);
      for (i = 0; i < qn; i++) {
        limb c = an_addmul_1(sa + i, sb, cn, q[i]);
        if (i + cn < m) an_add_1(sa + i + cn, sa + i + cn, m - i - cn, c);
      }
      cn = MAX(an_norm(sa, m), an_norm(sb, m));
      if (!cn) cn = 1;
      SWAP(lp, a, b);  SWAP(sz, an, bn);  SWAP(lp, sa, sb);  k ^= 1;
    }
  }
  an_copy(g, a, an);
  *gn = an;
  cn = an_norm(sa, m);
  an_copy(s, sa, cn);
  *sn = k ? -(sd) cn : (sd) cn;
  TMP_FREE;
}

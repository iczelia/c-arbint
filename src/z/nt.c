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

#include "z/z.h"

void az_gcd(az_ptr g, az_srcptr a, az_srcptr b) {
  sz an = ZN(a), bn = ZN(b), gn;
  lp t;
  TMP_DECL;
  if (!an) { az_abs(g, b);  return; }
  if (!bn) { az_abs(g, a);  return; }
  if (an == 1 && bn == 1) {
    limb x = a->d[0], y = b->d[0];
    int s = arb_ctz(x | y);
    x >>= arb_ctz(x);  y >>= arb_ctz(y);
    z_room(g, 1)[0] = an_gcd_11(x, y) << s;
    g->n = 1;
    return;
  }
  if (an == 2 && bn == 2) {
    limb a0 = a->d[0], a1 = a->d[1], b0 = b->d[0], b1 = b->d[1], r[2];
    int c, sa, sb;
    lp gp;
    sa = a0 ? arb_ctz(a0) : LB + arb_ctz(a1);
    sb = b0 ? arb_ctz(b0) : LB + arb_ctz(b1);
    c = MIN(sa, sb);
    if (sa >= LB) { a0 = a1 >> (sa - LB);  a1 = 0; }
    else if (sa) { a0 = (a0 >> sa) | (a1 << (LB - sa));  a1 >>= sa; }
    if (sb >= LB) { b0 = b1 >> (sb - LB);  b1 = 0; }
    else if (sb) { b0 = (b0 >> sb) | (b1 << (LB - sb));  b1 >>= sb; }
    if (a1 | b1) an_gcd_22(r, a1, a0, b1, b0);
    else { r[0] = an_gcd_11(a0, b0);  r[1] = 0; }
    if (c >= LB) { r[1] = r[0] << (c - LB);  r[0] = 0; }
    else if (c) { r[1] = (r[1] << c) | (r[0] >> (LB - c));  r[0] <<= c; }
    gp = z_room(g, 2);
    gp[0] = r[0];  gp[1] = r[1];
    g->n = r[1] ? 2 : 1;
    return;
  }
  if (an == 1 || bn == 1) {
    limb x = bn == 1 ? an_gcd_1(a->d, an, b->d[0]) :
                       an_gcd_1(b->d, bn, a->d[0]);
    z_room(g, 1)[0] = x;
    g->n = 1;
    return;
  }
  TMP_MARK;
  t = TMP_LIMBS(MAX(an, bn) + 1);
  gn = an_gcd(t, a->d, an, b->d, bn);
  z_setmag(g, t, gn, 0);
  TMP_FREE;
}

u64 az_gcd_u64(az_ptr g, az_srcptr a, u64 b) {
  sz an = ZN(a);
  u64 r;
  if (!b) {
    if (g) az_abs(g, a);
    return az_fits_u64(a) ||
        ZNEG(a) ? (an <= 64 / LB ? z_low64(a->d, an) : 0) : 0;
  }
#if LB == 64
  r = an ? an_gcd_1(a->d, an, b) : b;
#else
  { Z_U64(t, b);
    az_t gg;
    az_init(gg);
    az_gcd(gg, a, t);
    r = z_low64(gg->d, ZN(gg));
    az_clear(gg);
  }
#endif
  if (g) az_set_u64(g, r);
  return r;
}

#if LB == 64 && ARB_DLIMB
typedef __int128 sdlimb;

static INLINE limb euclid_11(limb x, limb y, limb * sp, limb * tp, int * kp) {
  limb s0 = 1, s1 = 0, t0 = 0, t1 = 1;
  int k = 0;
  while (y) {
    limb q = x / y, r = x - q * y;
    s0 += q * s1;  t0 += q * t1;
    SWAP(limb, s0, s1);  SWAP(limb, t0, t1);
    x = y;  y = r;  k ^= 1;
  }
  *sp = s0;  *tp = t0;  *kp = k;
  return x;
}

static void gcdext_11(az_ptr g, az_ptr s, az_ptr t, az_srcptr a, az_srcptr b) {
  int na = ZNEG(a), nb = ZNEG(b), k;
  limb sv, tv, gv = euclid_11(a->d[0], b->d[0], &sv, &tv, &k);
  az_set_u64(g, gv);
  if (s) { az_set_u64(s, sv);  if (k ^ na) s->n = -s->n; }
  if (t) { az_set_u64(t, tv);  if (!k ^ nb) t->n = -t->n; }
}
#endif

static int cmp2x(clp s, sz sn, clp b, sz bn) {
  sz tn, i;
  if (!sn) return bn ? -1 : 0;
  tn = sn + (s[sn - 1] >> (LB - 1));
  if (tn != bn) return tn < bn ? -1 : 1;
  for (i = tn; i-- > 0;) {
    limb v = (i < sn ? s[i] << 1 : 0) | (i ? s[i - 1] >> (LB - 1) : 0);
    if (v != b[i]) return v < b[i] ? -1 : 1;
  }
  return 0;
}

void az_gcdext(az_ptr g, az_ptr s, az_ptr t, az_srcptr a, az_srcptr b) {
  sz an = ZN(a), bn = ZN(b), gn, m, sm;
  sd sn;
  lp gp, sp;
  int c, sneg;
  az_struct Gv, Sv;
  TMP_DECL;
#if LB == 64 && ARB_DLIMB
  if (an == 1 && bn == 1) { gcdext_11(g, s, t, a, b);  return; }
#endif
  if (!an || !bn) {
    az_t G, S, T;
    az_inits(G, S, T, NULL);
    if (!bn) { az_abs(G, a);  az_set_i64(S, az_sgn(a)); }
    else { az_abs(G, b);  az_set_i64(T, az_sgn(b)); }
    if (s) az_swap(s, S);
    if (t) az_swap(t, T);
    az_swap(g, G);
    az_clears(G, S, T, NULL);
    return;
  }
  TMP_MARK;
  m = MAX(an, bn) + 2;
  gp = TMP_LIMBS(2 * m);  sp = gp + m;
  an_gcdext(gp, &gn, sp, &sn, a->d, an, b->d, bn);
  sneg = sn < 0;  sm = (sz) (sneg ? -sn : sn);
  if (gn == 1 && gp[0] == 1) c = cmp2x(sp, sm, b->d, bn);
  else if (!sm) c = -1;
  else {
    lp p = TMP_LIMBS(sm + gn);
    if (sm >= gn) an_mul(p, sp, sm, gp, gn); else an_mul(p, gp, gn, sp, sm);
    c = cmp2x(p, an_norm(p, sm + gn), b->d, bn);
  }
  if (c > 0 || (c == 0 && sneg)) {
    az_t S, bg, T;
    az_struct ab = *b;
    az_inits(S, bg, T, NULL);
    if (ab.n < 0) ab.n = -ab.n;
    Gv.d = gp;  Gv.n = (ptrdiff_t) gn;  Gv.cap = m;
    z_setmag(S, sp, sm, sneg);
    az_divexact(bg, &ab, &Gv);
    az_mod(S, S, bg);
    az_mul_2exp(T, S, 1);
    if (az_cmp(T, bg) > 0) az_sub(S, S, bg);
    sneg = S->n < 0;  sm = ZN(S);
    an_copy(sp, S->d, sm);
    az_clears(S, bg, T, NULL);
  }
  if (ZNEG(a) && sm) sneg ^= 1;
  Gv.d = gp;  Gv.n = (ptrdiff_t) gn;  Gv.cap = m;
  Sv.d = sp;  Sv.n = sneg ? -(ptrdiff_t) sm : (ptrdiff_t) sm;  Sv.cap = m;
  if (t) {
    az_t T;
    az_init(T);
    az_mul(T, a, &Sv);
    az_sub(T, &Gv, T);
    az_divexact(T, T, b);
    az_swap(t, T);
    az_clear(T);
  }
  if (s) az_set(s, &Sv);
  az_set(g, &Gv);
  TMP_FREE;
}

void az_lcm(az_ptr r, az_srcptr a, az_srcptr b) {
  sz an = ZN(a), bn = ZN(b);
  if (!an || !bn) { r->n = 0;  return; }
  if (an < bn) { az_srcptr t = a;  a = b;  b = t;  SWAP(sz, an, bn); }
  if (bn == 1) {
    limb y = b->d[0], q;
    lp rp;
    if (an == 1) {
      limb x = a->d[0], h, l;
      int s = arb_ctz(x | y);
      q = y / (an_gcd_11(x >> arb_ctz(x), y >> arb_ctz(y)) << s);
      UMUL(h, l, x, q);
      rp = z_room(r, 2);
      rp[0] = l;  rp[1] = h;
      r->n = h ? 2 : 1;
      return;
    }
    q = y / an_gcd_1(a->d, an, y);
    rp = z_need(r, an + 1);
    rp[an] = an_mul_1(rp, a->d, an, q);
    r->n = (ptrdiff_t) (an + (rp[an] != 0));
    return;
  }
  { sz gn, qn;
    lp gp, qp, pp;
    TMP_DECL;
    TMP_MARK;
    gp = TMP_LIMBS(an + 1);
    gn = an_gcd(gp, a->d, an, b->d, bn);
    if (gn == 1 && gp[0] == 1) { qp = a->d;  qn = an; }
    else {
      qp = TMP_LIMBS(an - gn + 1);
      an_divexact(qp, a->d, an, gp, gn);
      qn = an_norm(qp, an - gn + 1);
    }
    pp = TMP_LIMBS(qn + bn);
    if (qn >= bn) an_mul(pp, qp, qn, b->d, bn);
    else an_mul(pp, b->d, bn, qp, qn);
    z_setmag(r, pp, qn + bn, 0);
    TMP_FREE;
  }
}

void az_lcm_u64(az_ptr r, az_srcptr a, u64 b) {
  Z_U64(t, b);
  az_lcm(r, a, t);
}

int az_invert(az_ptr r, az_srcptr a, az_srcptr m) {
  az_struct mm = *m;
  int ok;
  if (!m->n) ARB_DIV0();
  if (mm.n < 0) mm.n = -mm.n;
  if (mm.n == 1 && mm.d[0] == 1) { r->n = 0;  return 1; }
#if LB == 64 && ARB_DLIMB
  if (mm.n == 1) {
    limb mv = mm.d[0],
     av = a->n ? (ZN(a) == 1 ? a->d[0] % mv : an_mod_1(a->d, ZN(a), mv)) : 0,
   sv, tv;
    int k;
    if (ZNEG(a) && av) av = mv - av;
    if (!av || euclid_11(mv, av, &tv, &sv, &k) != 1) return 0;
    if (!k) sv = mv - sv;
    az_set_u64(r, sv);
    return 1;
  }
#endif
  { sz mn = (sz) mm.n, an = ZN(a), gn, sm;
    sd sn;
    clp ap = a->d;
    lp gp, sp;
    TMP_DECL;
    TMP_MARK;
    gp = TMP_LIMBS(3 * mn + 4);  sp = gp + mn + 2;
    if (ZNEG(a) || an_cmp2(ap, an, mm.d, mn) >= 0) {
      lp t = sp + mn + 2;
      if (an >= mn) {
        lp q = TMP_LIMBS(an - mn + 1);
        an_tdiv_qr(q, t, ap, an, mm.d, mn);
        an = an_norm(t, mn);
      } else an_copy(t, ap, an);
      if (ZNEG(a) && an) {
        an_sub(t, mm.d, mn, t, an);
        an = an_norm(t, mn);
      }
      ap = t;
    }
    if (!an) { TMP_FREE;  return 0; }
    an_gcdext(gp, &gn, sp, &sn, ap, an, mm.d, mn);
    ok = gn == 1 && gp[0] == 1;
    if (ok) {
      sm = (sz) (sn < 0 ? -sn : sn);
      if (sn < 0) {
        an_sub(gp, mm.d, mn, sp, sm);
        z_setmag(r, gp, mn, 0);
      } else z_setmag(r, sp, sm, 0);
    }
    TMP_FREE;
  }
  return ok;
}

static int kr2(limb b) { return ((b & 7) == 3 || (b & 7) == 5) ? -1 : 1; }

int az_kronecker(az_srcptr a, az_srcptr b) {
  sz an = ZN(a), bn = ZN(b), z;
  clp bd = b->d;
  limb b0;
  int k = 1, v, r;
  lp t;
  TMP_DECL;
  if (!bn) return an == 1 && a->d[0] == 1;
  if (!an) return bn == 1 && bd[0] == 1;
  if (!((a->d[0] | bd[0]) & 1)) return 0;
  if (b->n < 0 && a->n < 0) k = -k;
  for (z = 0; !bd[z]; z++) {}
  v = arb_ctz(bd[z]);
  if ((z * LB + (sz) v) & 1) k *= kr2(a->d[0]);
  if (!z && !v) {
    if (a->n < 0 && (bd[0] & 2)) k = -k;
    return k * an_jacobi(a->d, an, bd, bn);
  }
  TMP_MARK;
  bn -= z;
  t = TMP_LIMBS(bn);
  if (v) an_rshift(t, bd + z, bn, (unsigned) v);
  else an_copy(t, bd + z, bn);
  bn = an_norm(t, bn);
  b0 = t[0];
  if (a->n < 0 && (b0 & 2)) k = -k;
  r = k * an_jacobi(a->d, an, t, bn);
  TMP_FREE;
  return r;
}

int az_jacobi(az_srcptr a, az_srcptr b) { return az_kronecker(a, b); }
int az_legendre(az_srcptr a, az_srcptr p) { return az_kronecker(a, p); }

#define BDIV_TRY_DC 40

static sd bdiv_try(lp q, lp t, sz tn, clp d, sz dn, limb di) {
  sz qn = tn - dn + 1, i;
  if (dn == 1) {
    limb c = 0, x, l, h, d0 = d[0];
    Fi(tn,
      x = t[i];  l = x - c;  c = x < c;  l *= di;  q[i] = l;
      UMUL(h, x, l, d0);  (void) x;  c += h);
    return c ? -1 : (sd) an_norm(q, tn);
  }
  if (dn >= BDIV_TRY_DC) {
    lp r;
    int z;
    TMP_DECL;
    TMP_MARK;
    r = TMP_LIMBS(dn);
    an_tdiv_qr(q, r, t, tn, d, dn);
    z = an_zero_p(r, dn);
    TMP_FREE;
    return z ? (sd) an_norm(q, qn) : -1;
  }
  for (i = 0; i < qn; i++) {
    limb l = t[i] * di, b = an_submul_1(t + i, d, dn, l);
    q[i] = l;
    if (i + dn < tn) {
      if (an_sub_1(t + i + dn, t + i + dn, tn - i - dn, b)) return -1;
    } else if (b) return -1;
  }
  return an_zero_p(t + qn, dn - 1) ? (sd) an_norm(q, qn) : -1;
}

static u64 remove_odd(lp * xp, sz * xnp, clp f, sz fn, u64 cap) {
  lp pw[64], x = *xp, q, t;
  sz pn[64], xn = *xnp;
  sd qn;
  limb di[64];
  int k = 0, j;
  u64 c = 0;
#define TRY(i) \
  (pn[i] > 1 ? (an_copy(t, x, xn), bdiv_try(q, t, xn, pw[i], pn[i], di[i])) \
                          : bdiv_try(q, x, xn, pw[i], 1, di[i]))
  q = TMP_LIMBS(xn + 1);  t = TMP_LIMBS(xn);
  pw[0] = (lp) f;  pn[0] = fn;  di[0] = arb_binv(f[0]);
  for (;;) {
    if (pn[k] > xn || ((u64) 1 << k) > cap - c) break;
    qn = TRY(k);
    if (qn < 0) break;
    SWAP(lp, x, q);  xn = (sz) qn;
    c += (u64) 1 << k;
    if (k == 62 || 2 * pn[k] - 1 > xn) { k++;  break; }
    pw[k + 1] = TMP_LIMBS(2 * pn[k]);
    an_sqr(pw[k + 1], pw[k], pn[k]);
    pn[k + 1] = an_norm(pw[k + 1], 2 * pn[k]);
    di[k + 1] = arb_binv(pw[k + 1][0]);
    k++;
  }
  for (j = k - 1; j >= 0; j--) {
    if (pn[j] > xn || ((u64) 1 << j) > cap - c) continue;
    qn = TRY(j);
    if (qn < 0) continue;
    SWAP(lp, x, q);  xn = (sz) qn;
    c += (u64) 1 << j;
  }
#undef TRY
  *xp = x;  *xnp = xn;
  return c;
}

u64 az_remove(az_ptr r, az_srcptr a, az_srcptr f) {
  sz an = ZN(a), fn = ZN(f), gn = fn, z, xn = an;
  u64 c, v, s, cap = ~(u64) 0;
  int neg = a->n < 0;
  clp fd = f->d;
  lp x, g;
  TMP_DECL;
  if (!fn) ARB_DIV0();
  if ((fn == 1 && fd[0] == 1) || !an) { az_set(r, a);  return 0; }
  for (z = 0; !fd[z]; z++) {}
  s = (u64) z * LB + (u64) arb_ctz(fd[z]);
  TMP_MARK;
  x = TMP_LIMBS(an + 1);
  an_copy(x, a->d, an);
  if (s) {
    for (z = 0; !x[z]; z++) {}
    v = (u64) z * LB + (u64) arb_ctz(x[z]);
    cap = v / s;
  }
  if (fn == (sz) (s / LB) + 1 && fd[fn - 1] == (limb) 1 << (s % LB)) c = cap;
  else if (!cap) c = 0;
  else {
    if (s) {
      g = TMP_LIMBS(fn);
      z = (sz) (s / LB);
      gn = fn - z;
      if (s % LB) an_rshift(g, fd + z, gn, (unsigned) (s % LB));
      else an_copy(g, fd + z, gn);
      gn = an_norm(g, gn);
      fd = g;
    }
    c = remove_odd(&x, &xn, fd, gn, cap);
  }
  if (s && c) {
    u64 b = s * c;
    z = (sz) (b / LB);
    xn -= z;
    if (b % LB) an_rshift(x, x + z, xn, (unsigned) (b % LB));
    else an_copy(x, x + z, xn);
  }
  z_setmag(r, x, xn, neg ^ (f->n < 0 && (c & 1)));
  TMP_FREE;
  return c;
}

#if !(ARB_DLIMB && LB == 64)
static u64 mulmod64(u64 a, u64 b, u64 m) {
#if ARB_DLIMB && LB == 64
  return (u64) (((dlimb) a * b) % m);
#else
  u64 r = 0;
  a %= m;
  while (b) {
    if (b & 1) { r += a;  if (r < a || r >= m) r -= m; }
    b >>= 1;
    { u64 t = a + a;  if (t < a || t >= m) t -= m;  a = t; }
  }
  return r;
#endif
}
#endif

#if ARB_DLIMB && LB == 64
typedef struct { u64 n, ni, one, r2; } mont64;

static INLINE u64 mont_mul64(u64 a, u64 b, const mont64 * m) {
  dlimb t = (dlimb) a * b, p;
  u64 tl = (u64) t, th = (u64) (t >> 64), q = tl * m->ni, s, o;
  p = (dlimb) q * m->n;
  s = th + (u64) (p >> 64);  o = s < th;
  s += tl != 0;  o |= s < (u64) (tl != 0);
  if (o || s >= m->n) s -= m->n;
  return s;
}

static void mont64_init(mont64 * m, u64 n) {
  m->n = n;
  m->ni = -arb_binv(n);
  m->one = (0 - n) % n;
  m->r2 = (u64) (((dlimb) m->one * m->one) % n);
}

static int mr64(const mont64 * m, u64 a) {
  u64 n = m->n, d = n - 1, x, b, mone = n - m->one;
  int s = 0, i;
  a %= n;
  if (!a) return 1;
  while (!(d & 1)) { d >>= 1;  s++; }
  b = mont_mul64(a, m->r2, m);
  x = b;
  for (i = 62 - arb_clz(d); i >= 0; i--) {
    x = mont_mul64(x, x, m);
    if ((d >> i) & 1) x = mont_mul64(x, b, m);
  }
  if (x == m->one || x == mone) return 1;
  for (i = 1; i < s; i++) {
    x = mont_mul64(x, x, m);
    if (x == mone) return 1;
  }
  return 0;
}

static int jacobi64(u64 a, u64 n) {
  int t = 1;
  a %= n;
  while (a) {
    int z = arb_ctz(a);
    a >>= z;
    if ((z & 1) && ((n & 7) == 3 || (n & 7) == 5)) t = -t;
    if ((a & 3) == 3 && (n & 3) == 3) t = -t;
    { u64 x = n % a;  n = a;  a = x; }
  }
  return n == 1 ? t : 0;
}

static INLINE u64 msub64(u64 a, u64 b, u64 n) {
  return a >= b ? a - b : a - b + n;
}

static int lucas64(const mont64 * m) {
  u64 n = m->n, d = n + 1, vk, vk1, qk, qm, t;
  i64 Dv = 5, Q;
  int s, i;
  for (;;) {
    u64 a = Dv > 0 ? (u64) Dv : n - (u64) -Dv % n;
    int j = jacobi64(a, n);
    if (j == -1) break;
    if (j == 0) return 0;
    Dv = Dv > 0 ? -Dv - 2 : -Dv + 2;
    if (Dv == -21) {
      Z_U64(w, n);
      if (az_perfect_square_p(w)) return 0;
    }
  }
  Q = (1 - Dv) / 4;
  qm = Q >= 0 ? (u64) Q % n : msub64(0, (u64) -Q % n, n);
  qm = mont_mul64(qm, m->r2, m);
  s = arb_ctz(d);
  d >>= s;
  vk = m->one;  qk = qm;
  vk1 = msub64(msub64(vk, qm, n), qm, n);
  for (i = 62 - arb_clz(d); i >= 0; i--) {
    t = mont_mul64(vk, vk1, m);
    if ((d >> i) & 1) {
      u64 q1 = mont_mul64(qk, qm, m);
      vk = msub64(t, qk, n);
      t = mont_mul64(vk1, vk1, m);
      vk1 = msub64(msub64(t, q1, n), q1, n);
      qk = mont_mul64(qk, q1, m);
    } else {
      vk1 = msub64(t, qk, n);
      t = mont_mul64(vk, vk, m);
      vk = msub64(msub64(t, qk, n), qk, n);
      qk = mont_mul64(qk, qk, m);
    }
  }
  t = vk1 + vk1;
  if (t < vk1 || t >= n) t -= n;
  if (t == vk || !vk) return 1;
  for (i = 1; i < s; i++) {
    t = mont_mul64(vk, vk, m);
    vk = msub64(msub64(t, qk, n), qk, n);
    if (!vk) return 1;
    qk = mont_mul64(qk, qk, m);
  }
  return 0;
}

static int prime64_odd(u64 n) {
  mont64 m;
  mont64_init(&m, n);
  return mr64(&m, 2) && lucas64(&m);
}
#else
static u64 powmod64(u64 b, u64 e, u64 m) {
  u64 r = 1 % m;
  b %= m;
  while (e) {
    if (e & 1) r = mulmod64(r, b, m);
    b = mulmod64(b, b, m);
    e >>= 1;
  }
  return r;
}

static int mr64(u64 n, u64 a) {
  u64 d = n - 1, x;
  int s = 0, i;
  while (!(d & 1)) { d >>= 1;  s++; }
  x = powmod64(a, d, n);
  if (x == 1 || x == n - 1 || a % n == 0) return 1;
  for (i = 1; i < s; i++) {
    x = mulmod64(x, x, n);
    if (x == n - 1) return 1;
  }
  return 0;
}

static int prime64_odd(u64 n) {
  static const u64 bases[] =
      { 2, 325, 9375, 28178, 450775, 9780504, 1795265022 };
  sz i;
  Fi(ARRAY_LEN(bases), if (!mr64(n, bases[i])) return 0);
  return 1;
}
#endif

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

static const u16 small_primes[] = {
  3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73,
  79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157,
  163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229, 233, 239,
  241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313, 317, 331,
  337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409, 419, 421,
  431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499, 503, 509,
  521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601, 607, 613,
  617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691, 701, 709,
  719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809, 811, 821,
  823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907, 911, 919,
  929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997
};

#if LB == 64
static const u8 SP_END[24] = {
  15, 25, 34, 42, 50, 57, 64, 71, 78, 85, 92, 99, 105, 111, 117, 123, 129, 135,
  141, 147, 153, 159, 165, 167
};
static const limb SP_PROD[24] = {
  UINT64_C(0xe221f97c30e94e1d), UINT64_C(0x6329899ea9f2714b),
  UINT64_C(0x58edcb4c9ed39c8b), UINT64_C(0x9966ff94fd516fb),
  UINT64_C(0x3bd7632c1f36eb51), UINT64_C(0xfd14b3c90d88a9),
  UINT64_C(0x2ad3dbe0cca85ff), UINT64_C(0x787f9a02c3388a7),
  UINT64_C(0x1113c5cc6d101657), UINT64_C(0x2456c94f936bdb15),
  UINT64_C(0x4236a30b85ffe139), UINT64_C(0x805437b38eada69d),
  UINT64_C(0x723e97bddcd2af), UINT64_C(0xa5a792ee239667),
  UINT64_C(0xe451352ebca269), UINT64_C(0x13a7955f14b7805),
  UINT64_C(0x1d37cbd653b06ff), UINT64_C(0x288fe4eca4d7cdf),
  UINT64_C(0x39fddb60d3af63d), UINT64_C(0x4cd73f19080fb03),
  UINT64_C(0x639c390b9313f05), UINT64_C(0x8a1c420d25d388f),
  UINT64_C(0xb4b5322977db499), UINT64_C(0xf137b)
};
#else
static const u8 SP_END[50] = {
  9, 14, 19, 24, 28, 32, 36, 40, 44, 48, 52, 55, 58, 61, 64, 67, 70, 73, 76, 79,
  82, 85, 88, 91, 94, 97, 100, 103, 106, 109, 112, 115, 118, 121, 124, 127, 130,
  133, 136, 139, 142, 145, 148, 151, 154, 157, 160, 163, 166, 167
};
static const limb SP_PROD[50] = {
  0xc0cfd797u, 0x5aa381fu, 0x361592b7u, 0xf64d985du, 0x73b5a0du, 0xf5a0395u,
  0x1d43ffddu, 0x323e7003u, 0x4e5884b7u, 0x7eb0f0b1u, 0xb72efc93u, 0x102deddu,
  0x1341effu, 0x163888fu, 0x1c7ff8du, 0x21b8e8fu, 0x28c4dafu, 0x2ede03du,
  0x35d9a99u, 0x3e18615u, 0x4881841u, 0x504eb9du, 0x5a363b5u, 0x62c59c3u,
  0x71cab57u, 0x7f35ef3u, 0x939999du, 0xaa2acffu, 0xb870189u, 0xcb96fefu,
  0xdaf1d73u, 0xeec4e3du, 0x10313a91u, 0x11793cefu, 0x130b5e75u, 0x154cb85fu,
  0x17790271u, 0x192d52bdu, 0x1af690ddu, 0x1e3edd3fu, 0x20a97ea1u, 0x2248eb29u,
  0x256db61fu, 0x27be57c3u, 0x2a578f87u, 0x2e5bc8f9u, 0x31c4e00fu, 0x3555f625u,
  0x38ba8399u, 0x3e5u
};
#endif
static const u64 SP_INV[167] = {
  UINT64_C(0xaaaaaaaaaaaaaaab), UINT64_C(0xcccccccccccccccd),
  UINT64_C(0x6db6db6db6db6db7), UINT64_C(0x2e8ba2e8ba2e8ba3),
  UINT64_C(0x4ec4ec4ec4ec4ec5), UINT64_C(0xf0f0f0f0f0f0f0f1),
  UINT64_C(0x86bca1af286bca1b), UINT64_C(0xd37a6f4de9bd37a7),
  UINT64_C(0x34f72c234f72c235), UINT64_C(0xef7bdef7bdef7bdf),
  UINT64_C(0x14c1bacf914c1bad), UINT64_C(0x8f9c18f9c18f9c19),
  UINT64_C(0x82fa0be82fa0be83), UINT64_C(0x51b3bea3677d46cf),
  UINT64_C(0x21cfb2b78c13521d), UINT64_C(0xcbeea4e1a08ad8f3),
  UINT64_C(0x4fbcda3ac10c9715), UINT64_C(0xf0b7672a07a44c6b),
  UINT64_C(0x193d4bb7e327a977), UINT64_C(0x7e3f1f8fc7e3f1f9),
  UINT64_C(0x9b8b577e613716af), UINT64_C(0xa3784a062b2e43db),
  UINT64_C(0xf47e8fd1fa3f47e9), UINT64_C(0xa3a0fd5c5f02a3a1),
  UINT64_C(0x3a4c0a237c32b16d), UINT64_C(0xdab7ec1dd3431b57),
  UINT64_C(0x77a04c8f8d28ac43), UINT64_C(0xa6c0964fda6c0965),
  UINT64_C(0x90fdbc090fdbc091), UINT64_C(0x7efdfbf7efdfbf7f),
  UINT64_C(0x3e88cb3c9484e2b), UINT64_C(0xe21a291c077975b9),
  UINT64_C(0x3aef6ca970586723), UINT64_C(0xdf5b0f768ce2cabd),
  UINT64_C(0x6fe4dfc9bf937f27), UINT64_C(0x5b4fe5e92c0685b5),
  UINT64_C(0x1f693a1c451ab30b), UINT64_C(0x8d07aa27db35a717),
  UINT64_C(0x882383b30d516325), UINT64_C(0xed6866f8d962ae7b),
  UINT64_C(0x3454dca410f8ed9d), UINT64_C(0x1d7ca632ee936f3f),
  UINT64_C(0x70bf015390948f41), UINT64_C(0xc96bdb9d3d137e0d),
  UINT64_C(0x2697cc8aef46c0f7), UINT64_C(0xc0e8f2a76e68575b),
  UINT64_C(0x687763dfdb43bb1f), UINT64_C(0x1b10ea929ba144cb),
  UINT64_C(0x1d10c4c0478bbced), UINT64_C(0x63fb9aeb1fdcd759),
  UINT64_C(0x64afaa4f437b2e0f), UINT64_C(0xf010fef010fef011),
  UINT64_C(0x28cbfbeb9a020a33), UINT64_C(0xff00ff00ff00ff01),
  UINT64_C(0xd624fd1470e99cb7), UINT64_C(0x8fb3ddbd6205b5c5),
  UINT64_C(0xd57da36ca27acdef), UINT64_C(0xee70c03b25e4463d),
  UINT64_C(0xc5b1a6b80749cb29), UINT64_C(0x47768073c9b97113),
  UINT64_C(0x2591e94884ce32ad), UINT64_C(0xf02806abc74be1fb),
  UINT64_C(0x7ec3e8f3a7198487), UINT64_C(0x58550f8a39409d09),
  UINT64_C(0xec9e48ae6f71de15), UINT64_C(0x2ff3a018bfce8063),
  UINT64_C(0x7f9ec3fcf61fe7b1), UINT64_C(0x89f5abe570e046d3),
  UINT64_C(0xda971b23f1545af5), UINT64_C(0x79d5f00b9a7862a1),
  UINT64_C(0x4dba1df32a128a57), UINT64_C(0x87530217b7747d8f),
  UINT64_C(0x30baae53bb5e06dd), UINT64_C(0xee70206c12e9b5b3),
  UINT64_C(0xcdde9462ec9dbe7f), UINT64_C(0xafb64b05ec41cf4d),
  UINT64_C(0x2944ff5aec02945), UINT64_C(0x2cb033128382df71),
  UINT64_C(0x1ccacc0c84b1c2a9), UINT64_C(0x19a93db575eb3a0b),
  UINT64_C(0xcebeef94fa86fe2d), UINT64_C(0x6faa77fb3f8df54f),
  UINT64_C(0x68a58af00975a751), UINT64_C(0xd56e36d0c3efac07),
  UINT64_C(0xd8b44c47a8299b73), UINT64_C(0x2d9ccaf9ba70e41),
  UINT64_C(0x985e1c023d9e879), UINT64_C(0x2a343316c494d305),
  UINT64_C(0x70cb7916ab67652f), UINT64_C(0xd398f132fb10fe5b),
  UINT64_C(0x6f2a38a6bf54fa1f), UINT64_C(0x211df689b98f81d7),
  UINT64_C(0xe994983e90f1ec3), UINT64_C(0xad671e44bed87f3b),
  UINT64_C(0xf9623a0516e70fc7), UINT64_C(0x4b7129be9dece355),
  UINT64_C(0x190f3b7473f62c39), UINT64_C(0x63dacc9aad46f9a3),
  UINT64_C(0xc1108fda24e8d035), UINT64_C(0xb77578472319bd8b),
  UINT64_C(0x473d20a1c7ed9da5), UINT64_C(0xfbe85af0fea2c8fb),
  UINT64_C(0x58a1f7e6ce0f4c09), UINT64_C(0x1a00e58c544986f3),
  UINT64_C(0x7194a17f55a10dc1), UINT64_C(0x7084944785e33763),
  UINT64_C(0xba10679bd84886b1), UINT64_C(0xebe9c6bb31260967),
  UINT64_C(0x97a3fe4bd1ff25e9), UINT64_C(0x6c6388395b84d99f),
  UINT64_C(0x8c51da6a1335df6d), UINT64_C(0x46f3234475d5add9),
  UINT64_C(0x905605ca3c619a43), UINT64_C(0xcee8dff304767747),
  UINT64_C(0xff99c27f00663d81), UINT64_C(0xacca407f671ddc2b),
  UINT64_C(0xe71298bac1e12337), UINT64_C(0xfa1e94309cd09045),
  UINT64_C(0xbebccb8e91496b9b), UINT64_C(0x312fa30cc7d7b8bd),
  UINT64_C(0x6160ff9e9f006161), UINT64_C(0x6b03673b5e28152d),
  UINT64_C(0xfe802ffa00bfe803), UINT64_C(0xe66fe25c9e907c7b),
  UINT64_C(0x3f8b236c76528895), UINT64_C(0xf6f923bf01ce2c0d),
  UINT64_C(0x6c3d3d98bed7c42f), UINT64_C(0x30981efcd4b010e7),
  UINT64_C(0x6f691fc81ebbe575), UINT64_C(0xb10480ddb47b52cb),
  UINT64_C(0x74cd59ed64f3f0d7), UINT64_C(0x105cb81316d6c0f),
  UINT64_C(0x9be64c6d91c1195d), UINT64_C(0x71b3f945a27b1f49),
  UINT64_C(0x77d80d50e508fd01), UINT64_C(0xa5eb778e133551cd),
  UINT64_C(0x18657d3c2d8a3f1b), UINT64_C(0x2e40e220c34ad735),
  UINT64_C(0xa76593c70a714919), UINT64_C(0x1eef452124eea383),
  UINT64_C(0x38206dc242ba771d), UINT64_C(0x4cd4c35807772287),
  UINT64_C(0x83de917d5e69ddf3), UINT64_C(0x882ef0403b4a6c15),
  UINT64_C(0xf8fb6c51c606b677), UINT64_C(0xb4abaac446d3e1fd),
  UINT64_C(0xa9f83bbe484a14e9), UINT64_C(0xbebbc0d1ce874d3),
  UINT64_C(0xbd418eaf0473189f), UINT64_C(0x44e3af6f372b7e65),
  UINT64_C(0xc87fdace4f9e5d91), UINT64_C(0xec93479c446bd9bb),
  UINT64_C(0xdac4d592e777c647), UINT64_C(0xa63ea8c8f61f0c23),
  UINT64_C(0xe476062ea5cbbb6f), UINT64_C(0xdf68761c69daac27),
  UINT64_C(0xb813d737637aa061), UINT64_C(0xa3a77aac1fb15099),
  UINT64_C(0x17f0c3e0712c5825), UINT64_C(0xfd912a70ff30637b),
  UINT64_C(0xfbb3b5dc01131289), UINT64_C(0x856d560a0f5acdf7),
  UINT64_C(0x96472f314d3f89e3), UINT64_C(0xa76f5c7ed2253531),
  UINT64_C(0x816eae7c7bf69fe7), UINT64_C(0xb6a2bea4cfb1781f),
  UINT64_C(0xa3900c53318e81ed)
};
static const u64 SP_LIM[167] = {
  UINT64_C(0x5555555555555555), UINT64_C(0x3333333333333333),
  UINT64_C(0x2492492492492492), UINT64_C(0x1745d1745d1745d1),
  UINT64_C(0x13b13b13b13b13b1), UINT64_C(0xf0f0f0f0f0f0f0f),
  UINT64_C(0xd79435e50d79435), UINT64_C(0xb21642c8590b216),
  UINT64_C(0x8d3dcb08d3dcb08), UINT64_C(0x842108421084210),
  UINT64_C(0x6eb3e45306eb3e4), UINT64_C(0x63e7063e7063e70),
  UINT64_C(0x5f417d05f417d05), UINT64_C(0x572620ae4c415c9),
  UINT64_C(0x4d4873ecade304d), UINT64_C(0x456c797dd49c341),
  UINT64_C(0x4325c53ef368eb0), UINT64_C(0x3d226357e16ece5),
  UINT64_C(0x39b0ad12073615a), UINT64_C(0x381c0e070381c0e),
  UINT64_C(0x33d91d2a2067b23), UINT64_C(0x3159721ed7e7534),
  UINT64_C(0x2e05c0b81702e05), UINT64_C(0x2a3a0fd5c5f02a3),
  UINT64_C(0x288df0cac5b3f5d), UINT64_C(0x27c45979c95204f),
  UINT64_C(0x2647c69456217ec), UINT64_C(0x2593f69b02593f6),
  UINT64_C(0x243f6f0243f6f02), UINT64_C(0x204081020408102),
  UINT64_C(0x1f44659e4a42715), UINT64_C(0x1de5d6e3f8868a4),
  UINT64_C(0x1d77b654b82c339), UINT64_C(0x1b7d6c3dda338b2),
  UINT64_C(0x1b2036406c80d90), UINT64_C(0x1a16d3f97a4b01a),
  UINT64_C(0x1920fb49d0e228d), UINT64_C(0x1886e5f0abb0499),
  UINT64_C(0x17ad2208e0ecc35), UINT64_C(0x16e1f76b4337c6c),
  UINT64_C(0x16a13cd15372904), UINT64_C(0x1571ed3c506b39a),
  UINT64_C(0x15390948f40feac), UINT64_C(0x14cab88725af6e7),
  UINT64_C(0x149539e3b2d066e), UINT64_C(0x13698df3de07479),
  UINT64_C(0x125e22708092f11), UINT64_C(0x120b470c67c0d88),
  UINT64_C(0x11e2ef3b3fb8744), UINT64_C(0x119453808ca29c0),
  UINT64_C(0x112358e75d30336), UINT64_C(0x10fef010fef010f),
  UINT64_C(0x105197f7d734041), UINT64_C(0xff00ff00ff00ff),
  UINT64_C(0xf92fb2211855a8), UINT64_C(0xf3a0d52cba8723),
  UINT64_C(0xf1d48bcee0d399), UINT64_C(0xec979118f3fc4d),
  UINT64_C(0xe939651fe2d8d3), UINT64_C(0xe79372e225fe30),
  UINT64_C(0xdfac1f74346c57), UINT64_C(0xd578e97c3f5fe5),
  UINT64_C(0xd2ba083b445250), UINT64_C(0xd161543e28e502),
  UINT64_C(0xcebcf8bb5b4169), UINT64_C(0xc5fe740317f9d0),
  UINT64_C(0xc2780613c0309e), UINT64_C(0xbcdd535db1cc5b),
  UINT64_C(0xbbc8408cd63069), UINT64_C(0xb9a7862a0ff465),
  UINT64_C(0xb68d31340e4307), UINT64_C(0xb2927c29da5519),
  UINT64_C(0xafb321a1496fdf), UINT64_C(0xaceb0f891e6551),
  UINT64_C(0xab1cbdd3e2970f), UINT64_C(0xa87917088e262b),
  UINT64_C(0xa513fd6bb00a51), UINT64_C(0xa36e71a2cb0331),
  UINT64_C(0xa03c1688732b30), UINT64_C(0x9c69169b30446d),
  UINT64_C(0x9baade8e4a2f6e), UINT64_C(0x980e4156201301),
  UINT64_C(0x975a750ff68a58), UINT64_C(0x9548e4979e0829),
  UINT64_C(0x93efd1c50e726b), UINT64_C(0x91f5bcb8bb02d9),
  UINT64_C(0x8f67a1e3fdc261), UINT64_C(0x8e2917e0e702c6),
  UINT64_C(0x8d8be33f95d715), UINT64_C(0x8c55841c815ed5),
  UINT64_C(0x88d180cd3a4133), UINT64_C(0x869222b1acf1ce),
  UINT64_C(0x85797b917765ab), UINT64_C(0x8355ace3c897db),
  UINT64_C(0x824a4e60b3262b), UINT64_C(0x80c121b28bd1ba),
  UINT64_C(0x7dc9f3397d4c29), UINT64_C(0x7d4ece8fe88139),
  UINT64_C(0x79237d65bcce50), UINT64_C(0x77cf53c5f7936c),
  UINT64_C(0x75a8accfbdd11e), UINT64_C(0x7467ac557c228e),
  UINT64_C(0x732d70ed8db8e9), UINT64_C(0x72c62a24c3797f),
  UINT64_C(0x7194a17f55a10d), UINT64_C(0x6fa549b41da7e7),
  UINT64_C(0x6e8419e6f61221), UINT64_C(0x6d68b5356c207b),
  UINT64_C(0x6d0b803685c01b), UINT64_C(0x6bf790a8b2d207),
  UINT64_C(0x6ae907ef4b96c2), UINT64_C(0x6a37991a23aead),
  UINT64_C(0x69dfbdd4295b66), UINT64_C(0x67dc4c45c8033e),
  UINT64_C(0x663d80ff99c27f), UINT64_C(0x65ec17e3559948),
  UINT64_C(0x654ac835cfba5c), UINT64_C(0x645c854ae10772),
  UINT64_C(0x6372990e5f901f), UINT64_C(0x6325913c07beef),
  UINT64_C(0x6160ff9e9f0061), UINT64_C(0x60cdb520e5e88e),
  UINT64_C(0x5ff4017fd005ff), UINT64_C(0x5ed79e31a4dccd),
  UINT64_C(0x5d7d42d48ac5ef), UINT64_C(0x5c6f35ccba5028),
  UINT64_C(0x5b2618ec6ad0a5), UINT64_C(0x5a2553748e42e7),
  UINT64_C(0x59686cf744cd5b), UINT64_C(0x58ae97bab79976),
  UINT64_C(0x58345f1876865f), UINT64_C(0x5743d5bb24795a),
  UINT64_C(0x5692c4d1ab74ab), UINT64_C(0x561e46a4d5f337),
  UINT64_C(0x5538ed06533997), UINT64_C(0x54c807f2c0bec2),
  UINT64_C(0x5345efbc572d36), UINT64_C(0x523a758f941345),
  UINT64_C(0x5102370f816c89), UINT64_C(0x50cf129fb94acf),
  UINT64_C(0x4fd31941cafdd1), UINT64_C(0x4fa1704aa75945),
  UINT64_C(0x4f3ed6d45a63ad), UINT64_C(0x4f0de57154ebed),
  UINT64_C(0x4e1cae8815f811), UINT64_C(0x4cd47ba5f6ff19),
  UINT64_C(0x4c78ae734df709), UINT64_C(0x4c4b19ed85cfb8),
  UINT64_C(0x4bf093221d1218), UINT64_C(0x4aba3c21dc633f),
  UINT64_C(0x4a6360c344de00), UINT64_C(0x4a383e9f74d68a),
  UINT64_C(0x49e28fbabb9940), UINT64_C(0x48417b57c78cd7),
  UINT64_C(0x47f043713f3a2b), UINT64_C(0x474ff2a10281cf),
  UINT64_C(0x468b6f9a978f91), UINT64_C(0x45f13f1caff2e2),
  UINT64_C(0x45a5228cec23e9), UINT64_C(0x45342c556c66b9),
  UINT64_C(0x44c4a23feeced7), UINT64_C(0x43c5c20d3c9fe6),
  UINT64_C(0x437e494b239798), UINT64_C(0x43142d118e47cb),
  UINT64_C(0x42ab5c73a13458), UINT64_C(0x4221950db0f3db),
  UINT64_C(0x41bbb2f80a4553)
};

static INLINE int sp_div(u64 x, sz i) { return x * SP_INV[i] <= SP_LIM[i]; }

static int small_factor(clp n, sz nn) {
  sz g, i = 0;
  for (g = 0; g < (sz) ARRAY_LEN(SP_END); g++) {
    limb r = an_mod_1(n, nn, SP_PROD[g]);
    for (; i < SP_END[g]; i++) if (sp_div(r, i)) return 1;
  }
  return 0;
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

static int mr(az_srcptr n, az_srcptr a) {
  az_t d, x, nm1;
  u64 s, i;
  int res = 0;
  az_inits(d, x, nm1, NULL);
  az_sub_u64(nm1, n, 1);
  s = az_scan1(nm1, 0);
  az_tdiv_q_2exp(d, nm1, s);
  az_powm(x, a, d, n);
  if (az_cmp_u64(x, 1) == 0 || az_cmp(x, nm1) == 0) res = 1;
  for (i = 1; i < s && !res; i++) {
    az_sqr(x, x);
    az_mod(x, x, n);
    if (az_cmp(x, nm1) == 0) res = 1;
    else if (az_cmp_u64(x, 1) == 0) break;
  }
  az_clears(d, x, nm1, NULL);
  return res;
}

typedef struct { clp n;  sz mn;  limb minv;  lp t, mi; } mctx;

static void mmul(const mctx * c, lp r, clp a, clp b) {
  if (!c->mi) { an_mmul(r, a, b, c->n, c->mn, c->minv, c->t);  return; }
  if (a == b) an_sqr(c->t, a, c->mn);
  else an_mul_n(c->t, a, b, c->mn);
  an_redc_n(r, c->t, c->n, c->mn, c->mi);
}

static void madd(const mctx * c, lp r, clp a, clp b) {
  limb cy = an_add_n(r, a, b, c->mn);
  if (cy || an_cmp(r, c->n, c->mn) >= 0) an_sub_n(r, r, c->n, c->mn);
}

static void msub(const mctx * c, lp r, clp a, clp b) {
  if (an_sub_n(r, a, b, c->mn)) an_add_n(r, r, c->n, c->mn);
}

static void mmul_small(const mctx * c, lp r, clp a, i64 k) {
  sz mn = c->mn;
  lp t = c->t;
  t[mn] = an_mul_1(t, a, mn, (limb) (k < 0 ? -k : k));
  while (t[mn] || an_cmp(t, c->n, mn) >= 0) t[mn] -= an_sub_n(t, t, c->n, mn);
  if (k < 0 && !an_zero_p(t, mn)) an_sub_n(r, c->n, t, mn);
  else an_copy(r, t, mn);
}

static int lucas(az_srcptr n) {
  az_t D, d;
  i64 Dv = 5, Q;
  u64 s, i;
  int res = 0;
  size_t bits;
  sz mn = ZN(n);
  mctx c;
  lp r2, vk, vk1, qk, t1, t2, w;
  TMP_DECL;
  az_inits(D, d, NULL);
  for (;;) {
    az_set_i64(D, Dv);
    { int j = az_jacobi(D, n);
      if (j == -1) break;
      if (j == 0 && az_cmpabs_u64(n, (u64) (Dv < 0 ? -Dv : Dv)) != 0) {
        az_clears(D, d, NULL);  return 0;
      }
    }
    Dv = Dv > 0 ? -Dv - 2 : -Dv + 2;
    if ((Dv == 21 || Dv == -21) && az_perfect_square_p(n)) {
      az_clears(D, d, NULL);  return 0;
    }
  }
  Q = (1 - Dv) / 4;
  az_add_u64(d, n, 1);
  s = az_scan1(d, 0);
  az_tdiv_q_2exp(d, d, s);
  bits = az_nbits(d);
  TMP_MARK;
  c.n = n->d;  c.mn = mn;  c.minv = -arb_binv(n->d[0]);
  c.t = TMP_LIMBS(2 * mn + 1);
  c.mi = NULL;
  if (mn >= an_k.redc_n) { c.mi = TMP_LIMBS(mn);  an_binv(c.mi, n->d, mn); }
  r2 = TMP_LIMBS(mn);  vk = TMP_LIMBS(mn);  vk1 = TMP_LIMBS(mn);
  qk = TMP_LIMBS(mn);
  t1 = TMP_LIMBS(mn);  t2 = TMP_LIMBS(mn);
  w = TMP_LIMBS(2 * mn + 1);
  an_zero(w, 2 * mn);  w[2 * mn] = 1;
  an_tdiv_qr(TMP_LIMBS(mn + 2), r2, w, 2 * mn + 1, n->d, mn);
  an_zero(t1, mn);  t1[0] = 1;
  mmul(&c, vk, t1, r2);
  mmul_small(&c, qk, vk, Q);
  mmul_small(&c, vk1, vk, 1 - 2 * Q);
  for (i = bits - 1; i-- > 0;) {
    if (az_tstbit(d, i)) {
      mmul(&c, t1, vk, vk1);  msub(&c, vk, t1, qk);
      mmul_small(&c, t2, qk, Q);
      mmul(&c, t1, vk1, vk1);  msub(&c, t1, t1, t2);  msub(&c, vk1, t1, t2);
      mmul(&c, qk, qk, t2);
    } else {
      mmul(&c, t1, vk, vk1);  msub(&c, vk1, t1, qk);
      mmul(&c, t1, vk, vk);  msub(&c, t1, t1, qk);  msub(&c, vk, t1, qk);
      mmul(&c, qk, qk, qk);
    }
  }
  madd(&c, t1, vk1, vk1);
  if (!an_cmp(t1, vk, mn) || an_zero_p(vk, mn)) res = 1;
  for (i = 1; i < s && !res; i++) {
    mmul(&c, t1, vk, vk);  msub(&c, t1, t1, qk);  msub(&c, vk, t1, qk);
    if (an_zero_p(vk, mn)) res = 1;
    else if (i + 1 < s) mmul(&c, qk, qk, qk);
  }
  TMP_FREE;
  az_clears(D, d, NULL);
  return res;
}

static void residues(u32 * res, clp n, sz nn, const u32 * p, sz k) {
  sz i = 0;
  while (i < k) {
    limb g = p[i], r;
    sz j = i + 1, t;
    while (j < k && g <= LMAX / p[j]) g *= p[j++];
    r = an_mod_1(n, nn, g);
    for (t = i; t < j; t++) res[t] = (u32) (r % p[t]);
    i = j;
  }
}

static int more_factor(clp n, sz nn) {
  sz np, i, j, k;
  const u32 * p = z_odd_primes(&np);
  u64 bound = MIN((u64) 65535, (u64) nn * LB * 8);
  for (i = 0; i < np && p[i] < 1000; i++) {}
  while (i < np && p[i] <= bound) {
    limb g = p[i], r;
    for (j = i + 1; j < np && p[j] <= bound && g <= LMAX / p[j]; j++) g *= p[j];
    r = an_mod_1(n, nn, g);
    for (k = i; k < j; k++) if (r % p[k] == 0) return 1;
    i = j;
  }
  return 0;
}

static int bpsw(az_srcptr n, int reps) {
  int res = 1;
  { Z_U64(two, 2);
    if (!mr(n, two)) return 0;
  }
  if (!lucas(n)) return 0;
  if (reps > 24) {
    az_rand_t g;
    az_t a, nm3;
    int k;
    az_inits(a, nm3, NULL);
    az_rand_init(&g, az_hash(n));
    az_sub_u64(nm3, n, 3);
    for (k = 0; k < reps - 24 && res; k++) {
      az_urandomm(a, &g, nm3);
      az_add_u64(a, a, 2);
      if (!mr(n, a)) res = 0;
    }
    az_clears(a, nm3, NULL);
  }
  return res;
}

int az_probab_prime_p(az_srcptr n0, int reps) {
  az_struct n = *n0;
  sz i;
  if (n.n < 0) n.n = -n.n;
  if (az_cmp_u64(&n, 2) < 0) return 0;
  if (ZN(&n) * LB <= 64) {
    u64 v = z_low64(n.d, ZN(&n));
    if (v < 4) return 2;
    if (!(v & 1)) return 0;
    Fi(24, if (v == small_primes[i]) return 2;
           if (sp_div(v, i)) return 0);
    if (v < 101 * 101) return 2;
    return prime64_odd(v) ? 2 : 0;
  }
  if (az_even_p(&n) || small_factor(n.d, ZN(&n)) ||
      more_factor(n.d, ZN(&n)))
    return 0;
  return bpsw(&n, reps);
}

static u64 nextprime64(u64 c) {
  u16 res[24];
  sz i;
  Fi(24, res[i] = (u16) (c % small_primes[i]));
  for (;;) {
    int ok = 1;
    Fi(24, if (!res[i] && c != small_primes[i]) { ok = 0;  break; });
    if (ok && (c < 101 * 101 || prime64_odd(c))) return c;
    if (c > UINT64_MAX - 2) return 0;
    c += 2;
    Fi(24,
      unsigned t = res[i] + 2u;
      res[i] = (u16) (t >= small_primes[i] ? t - small_primes[i] : t));
  }
}

static void nextprime_big(az_ptr c) {
  sz np, k, nbits = az_nbits(c), len = MAX(nbits, (sz) 64), j, i;
  const u32 * p = z_odd_primes(&np);
  u32 bound = (u32) MIN((sz) 65535, MAX((sz) 1024, nbits * 64)), * res;
  u8 * comp;
  TMP_DECL;
  for (k = 0; k < np && p[k] <= bound; k++) {}
  TMP_MARK;
  res = (u32 *) TMP_BYTES(k * sizeof (u32));
  comp = TMP_BYTES(len);
  for (;;) {
    residues(res, c->d, ZN(c), p, k);
    memset(comp, 0, len);
    Fi(k,
      u32 q = p[i], r = res[i];
      sz o = r ? (sz) ((r & 1) ? (q - r) / 2 : q - r / 2) : 0;
      for (j = o; j < len; j += q) comp[j] = 1);
    for (j = 0; j < len; j++) {
      if (comp[j]) continue;
      if (j) az_add_u64(c, c, 2 * (u64) j);
      if (bpsw(c, 25)) { TMP_FREE;  return; }
      az_sub_u64(c, c, 2 * (u64) j);
    }
    az_add_u64(c, c, 2 * (u64) len);
  }
}

void az_nextprime(az_ptr r, az_srcptr n) {
  if (az_cmp_u64(n, 2) < 0) { az_set_u64(r, 2);  return; }
  az_add_u64(r, n, 1);
  if (az_cmp_u64(r, 2) == 0) return;
  if (az_even_p(r)) az_add_u64(r, r, 1);
  if (ZN(r) * LB <= 64) {
    u64 v = nextprime64(z_low64(r->d, ZN(r)));
    if (v) { az_set_u64(r, v);  return; }
    az_set_u64(r, UINT64_MAX);
    az_add_u64(r, r, 2);
  }
  nextprime_big(r);
}

static u64 prevprime64(u64 c) {
  u16 res[24];
  sz i;
  Fi(24, res[i] = (u16) (c % small_primes[i]));
  for (;;) {
    int ok = 1;
    Fi(24, if (!res[i] && c != small_primes[i]) { ok = 0;  break; });
    if (ok && (c < 101 * 101 || prime64_odd(c))) return c;
    c -= 2;
    Fi(24,
      unsigned t = res[i] + small_primes[i] - 2u;
      res[i] = (u16) (t >= small_primes[i] ? t - small_primes[i] : t));
  }
}

static int prevprime_big(az_ptr c) {
  sz np, k, nbits = az_nbits(c), len = MAX(nbits, (sz) 64), j, i;
  const u32 * p = z_odd_primes(&np);
  u32 bound = (u32) MIN((sz) 65535, MAX((sz) 1024, nbits * 64)), * res;
  u8 * comp;
  TMP_DECL;
  for (k = 0; k < np && p[k] <= bound; k++) {}
  TMP_MARK;
  res = (u32 *) TMP_BYTES(k * sizeof (u32));
  comp = TMP_BYTES(len);
  for (;;) {
    residues(res, c->d, ZN(c), p, k);
    memset(comp, 0, len);
    Fi(k,
      u32 q = p[i], r = res[i];
      for (j = (sz) ((r & 1) ? (r + q) / 2 : r / 2); j < len; j += q)
        comp[j] = 1);
    for (j = 0; j < len; j++) {
      if (comp[j]) continue;
      if (j) az_sub_u64(c, c, 2 * (u64) j);
      if (ZN(c) * LB <= 64) {
        az_set_u64(c, prevprime64(z_low64(c->d, ZN(c))));  TMP_FREE;  return 2;
      }
      if (bpsw(c, 25)) { TMP_FREE;  return 1; }
      az_add_u64(c, c, 2 * (u64) j);
    }
    az_sub_u64(c, c, 2 * (u64) len);
  }
}

int az_prevprime(az_ptr r, az_srcptr n) {
  if (az_cmp_u64(n, 2) <= 0) return 0;
  if (az_cmp_u64(n, 3) == 0) { az_set_u64(r, 2);  return 2; }
  az_sub_u64(r, n, 1);
  if (az_even_p(r)) az_sub_u64(r, r, 1);
  if (ZN(r) * LB <= 64) {
    az_set_u64(r, prevprime64(z_low64(r->d, ZN(r))));  return 2;
  }
  return prevprime_big(r);
}

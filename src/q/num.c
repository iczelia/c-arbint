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

#include "q/q.h"
#include <math.h>

static const u64 HARM[47][2] = {
  { UINT64_C(0), UINT64_C(1) }, { UINT64_C(1), UINT64_C(1) },
  { UINT64_C(3), UINT64_C(2) }, { UINT64_C(11), UINT64_C(6) },
  { UINT64_C(25), UINT64_C(12) }, { UINT64_C(137), UINT64_C(60) },
  { UINT64_C(49), UINT64_C(20) }, { UINT64_C(363), UINT64_C(140) },
  { UINT64_C(761), UINT64_C(280) }, { UINT64_C(7129), UINT64_C(2520) },
  { UINT64_C(7381), UINT64_C(2520) }, { UINT64_C(83711), UINT64_C(27720) },
  { UINT64_C(86021), UINT64_C(27720) },
  { UINT64_C(1145993), UINT64_C(360360) },
  { UINT64_C(1171733), UINT64_C(360360) },
  { UINT64_C(1195757), UINT64_C(360360) },
  { UINT64_C(2436559), UINT64_C(720720) },
  { UINT64_C(42142223), UINT64_C(12252240) },
  { UINT64_C(14274301), UINT64_C(4084080) },
  { UINT64_C(275295799), UINT64_C(77597520) },
  { UINT64_C(55835135), UINT64_C(15519504) },
  { UINT64_C(18858053), UINT64_C(5173168) },
  { UINT64_C(19093197), UINT64_C(5173168) },
  { UINT64_C(444316699), UINT64_C(118982864) },
  { UINT64_C(1347822955), UINT64_C(356948592) },
  { UINT64_C(34052522467), UINT64_C(8923714800) },
  { UINT64_C(34395742267), UINT64_C(8923714800) },
  { UINT64_C(312536252003), UINT64_C(80313433200) },
  { UINT64_C(315404588903), UINT64_C(80313433200) },
  { UINT64_C(9227046511387), UINT64_C(2329089562800) },
  { UINT64_C(9304682830147), UINT64_C(2329089562800) },
  { UINT64_C(290774257297357), UINT64_C(72201776446800) },
  { UINT64_C(586061125622639), UINT64_C(144403552893600) },
  { UINT64_C(53676090078349), UINT64_C(13127595717600) },
  { UINT64_C(54062195834749), UINT64_C(13127595717600) },
  { UINT64_C(54437269998109), UINT64_C(13127595717600) },
  { UINT64_C(54801925434709), UINT64_C(13127595717600) },
  { UINT64_C(2040798836801833), UINT64_C(485721041551200) },
  { UINT64_C(2053580969474233), UINT64_C(485721041551200) },
  { UINT64_C(2066035355155033), UINT64_C(485721041551200) },
  { UINT64_C(2078178381193813), UINT64_C(485721041551200) },
  { UINT64_C(85691034670497533), UINT64_C(19914562703599200) },
  { UINT64_C(12309312989335019), UINT64_C(2844937529085600) },
  { UINT64_C(532145396070491417), UINT64_C(122332313750680800) },
  { UINT64_C(5884182435213075787), UINT64_C(1345655451257488800) },
  { UINT64_C(5914085889685464427), UINT64_C(1345655451257488800) },
  { UINT64_C(5943339269060627227), UINT64_C(1345655451257488800) }
};

#define HARM_BC 64

static void harm_leaf(az_ptr p, az_ptr q, u64 a, u64 b) {
  limb s = 0, t = 1;
  sz n = 1, m = (sz) ((b - a) * (u64) (arb_ilog2(b) + 1) / LB + 3);
  lp x = z_room(p, m), y = z_room(q, m);
  x[0] = 0;  y[0] = 1;
  for (; a < b; a++) {
    limb h, l;
    UMUL(h, l, t, (limb) a);
    if (h || l >> (LB - 3)) {
      limb c = an_mul_1(x, x, n, t), d;
      c += an_addmul_1(x, y, n, s);
      d = an_mul_1(y, y, n, t);
      x[n] = c;  y[n] = d;  n += (c | d) != 0;
      s = 1;  t = (limb) a;
    } else { s = s * (limb) a + t;  t = l; }
  }
  { limb c = an_mul_1(x, x, n, t), d;
    c += an_addmul_1(x, y, n, s);
    d = an_mul_1(y, y, n, t);
    x[n] = c;  y[n] = d;  n += (c | d) != 0; }
  p->n = (ptrdiff_t) an_norm(x, n);  q->n = (ptrdiff_t) an_norm(y, n);
}

#define HARM_GUARD 128

static void harm_split(az_ptr p, az_ptr q, u64 a, u64 b, size_t w) {
  az_t p2, q2;
  u64 m = a + (b - a) / 2;
  size_t k;
  if (b - a <= HARM_BC) { harm_leaf(p, q, a, b);  return; }
  az_inits(p2, q2, NULL);
  harm_split(p, q, a, m, w);
  harm_split(p2, q2, m, b, w);
  az_mul(p, p, q2);  az_addmul(p, p2, q);  az_mul(q, q, q2);
  az_clears(p2, q2, NULL);
  if ((k = az_nbits(q)) > w) {
    az_tdiv_q_2exp(p, p, k - w);  az_tdiv_q_2exp(q, q, k - w);
  }
}

void aq_harmonic_u64(aq_ptr r, uint64_t n) {
  az_t p, q;
  if (n < 47) { aq_set_u64(r, HARM[n][0], HARM[n][1]);  return; }
  az_inits(p, q, NULL);
  z_lcm_upto(QD(r), n);
  harm_split(p, q, 1, n + 1, az_nbits(QD(r)) + HARM_GUARD);
  az_mul(p, p, QD(r));
  az_mul_2exp(p, p, 1);  az_add(p, p, q);  az_mul_2exp(q, q, 1);
  az_tdiv_q(QN(r), p, q);
  q_reduce(QN(r), QD(r));
  az_clears(p, q, NULL);
}

static const struct { i64 n;  u64 d; } BERN[18] = {
  { INT64_C(1), UINT64_C(1) }, { INT64_C(1), UINT64_C(6) },
  { INT64_C(-1), UINT64_C(30) }, { INT64_C(1), UINT64_C(42) },
  { INT64_C(-1), UINT64_C(30) }, { INT64_C(5), UINT64_C(66) },
  { INT64_C(-691), UINT64_C(2730) }, { INT64_C(7), UINT64_C(6) },
  { INT64_C(-3617), UINT64_C(510) }, { INT64_C(43867), UINT64_C(798) },
  { INT64_C(-174611), UINT64_C(330) }, { INT64_C(854513), UINT64_C(138) },
  { INT64_C(-236364091), UINT64_C(2730) }, { INT64_C(8553103), UINT64_C(6) },
  { INT64_C(-23749461029), UINT64_C(870) },
  { INT64_C(8615841276005), UINT64_C(14322) },
  { INT64_C(-7709321041217), UINT64_C(510) },
  { INT64_C(2577687858367), UINT64_C(6) }
};

static int small_prime(u64 p) {
  u64 d;
  if (p < 2) return 0;
  for (d = 2; d * d <= p; d++) if (!(p % d)) return 0;
  return 1;
}

static void bern_den(az_ptr r, u64 n) {
  u64 d;
  az_set_u64(r, 1);
  for (d = 1; d * d <= n; d++)
    if (!(n % d)) {
      if (small_prime(d + 1)) az_mul_u64(r, r, d + 1);
      if (d * d != n && small_prime(n / d + 1)) az_mul_u64(r, r, n / d + 1);
    }
}

#define BERN_GUARD 48

static void lstep(az_ptr y, u64 p, u64 n, size_t w, az_ptr t, az_ptr u,
                  int add) {
  size_t k = w - (size_t) ((double) n * log2((double) p)) + BERN_GUARD, e = 0,
         c, d;
  int i;
  az_set_u64(t, p);
  for (i = 62; i >= 0 && !((n >> i) & 1); i--) ;
  for (i--; i >= 0; i--) {
    az_sqr(u, t);  e *= 2;
    if ((n >> i) & 1) az_mul_u64(u, u, p);
    if ((c = az_nbits(u)) > k) { az_tdiv_q_2exp(t, u, c - k);  e += c - k; }
    else az_swap(t, u);
  }
  c = az_nbits(t) + k;  d = az_nbits(y) > c ? az_nbits(y) - c : 0;
  az_tdiv_q_2exp(u, y, d);
  az_tdiv_q(u, u, t);
  if (d >= e) az_mul_2exp(u, u, d - e);  else az_tdiv_q_2exp(u, u, e - d);
  if (add) az_add(y, y, u);  else az_sub(y, y, u);
}

/*  pi^n = t 2^-e, t of about w bits.  */
static void pi_pow(az_ptr t, sd * e, az_ptr m, u64 n, size_t w) {
  az_t u;
  size_t b;
  int i;
  az_init(u);
  az_const_pi(m, w);
  az_set(t, m);  *e = (sd) w;
  for (i = 63; !((n >> i) & 1); i--) ;
  for (i--; i >= 0; i--) {
    az_sqr(u, t);  *e *= 2;
    if ((n >> i) & 1) {
      if ((b = az_nbits(u)) > w) {
        az_tdiv_q_2exp(u, u, b - w);  *e -= (sd) (b - w);
      }
      az_mul(t, u, m);  *e += (sd) w;
    } else az_swap(t, u);
    if ((b = az_nbits(t)) > w) {
      az_tdiv_q_2exp(t, t, b - w);  *e -= (sd) (b - w);
    }
  }
  az_clear(u);
}

/*  r = round(a 2^x L(n) / pi^n), L = zeta or the Dirichlet beta, within
    2^drop when drop is not 0.  */
static void lquot(az_ptr r, az_ptr a, u64 n, sd x, int beta, size_t drop) {
  az_t y, t, u;
  size_t w, c;
  sd e, sh;
  double lb = (double) az_nbits(a) + (double) x - (double) drop -
              (double) n * log2(3.14159265358979323846);
  sz np, i;
  const u32 * ps;
  u64 p;
  az_inits(y, t, u, NULL);
  w = (size_t) (lb > 0 ? lb : 0) + BERN_GUARD + 64;
  az_set_u64(y, 1);  az_mul_2exp(y, y, w);
  for (p = beta ? 3 : 2, ps = z_odd_primes(&np), i = beta;; ) {
    if ((double) n * log2((double) p) > (double) w) break;
    lstep(y, p, n, w, t, u, beta && (p & 3) == 3);
    if (i < np) p = ps[i++];
    else { az_set_u64(t, p);  az_nextprime(t, t);  p = az_get_u64(t); }
  }
  pi_pow(t, &e, u, n, w + 64);
  az_mul(t, t, y);
  sh = (sd) w + x + e - (sd) drop;
  if ((c = az_nbits(t)) > w + 64) {
    az_tdiv_q_2exp(t, t, c - w - 64);  sh -= (sd) (c - w - 64);
  }
  if (sh >= 0) az_mul_2exp(a, a, (size_t) sh);
  else az_tdiv_q_2exp(a, a, (size_t) -sh);
  az_mul_2exp(a, a, 1);  az_add(a, a, t);  az_mul_2exp(t, t, 1);
  az_tdiv_q(r, a, t);
  az_mul_2exp(r, r, drop);
  az_clears(y, t, u, NULL);
}

#define MM_LOW 0x1p-40
#define MM_PMAX ((u64) 1 << 25)
#define BERN_MM 6000
#define BERN_ALPHA 0.25
#define BERN_SLOPE 0.135
#define EULER_MM 3500
#define EULER_ALPHA 0.3
#define EULER_SLOPE 0.25

typedef struct { u64 p;  double pi; } md;

static INLINE u64 mulm(u64 a, u64 b, const md * m) {
  u64 q = (u64) (int64_t) ((double) (int64_t) a * (double) (int64_t) b * m->pi),
      r = a * b - q * m->p;
  return r - (m->p & (0 - (u64) (r >= m->p)));
}

static u64 pw(u64 b, u64 e, const md * m) {
  u64 r = 1;
  for (; e; e >>= 1, b = mulm(b, b, m)) if (e & 1) r = mulm(r, b, m);
  return r;
}

static u64 inv(u64 a, const md * m) { return pw(a, m->p - 2, m); }

static u64 ord2(const md * m, const u32 * spf, u64 * g) {
  u64 f[16], p = m->p, k = (p - 1) / 2, l = p - 1;
  int nf = 0, i, j;
  f[nf++] = 2;
  while (!(k & 1)) k >>= 1;
  while (k > 1) {
    u64 q = spf[k / 2];
    f[nf++] = q;
    while (k % q == 0) k /= q;
  }
  Fi(nf, while (l % f[i] == 0 && pw(2, l / f[i], m) == 1) l /= f[i]);
  if (l < p - 1)
    for (*g = 3;; ++*g) {
      for (j = 0; j < nf; j++)
        if ((p - 1) / l % f[j] == 0 && pw(*g, (p - 1) / f[j], m) == 1) break;
      if (j == nf) break;
    }
  return l;
}

typedef struct { u64 p, v;  double pi; } dg;

static INLINE u64 dig32(u64 * x, const dg * g) {
  u64 v = *x << 32, d, c, e;
#if ARB_DLIMB && LB == 64
  e = (u64) ((dlimb) v * g->v >> 64);
#else
  e = (u64) (int64_t) ((double) (int64_t) *x * g->pi);
#endif
  d = v - e * g->p;  c = d >= g->p;
  *x = d - (g->p & (0 - c));
  return e + c;
}

static INLINE u64 dig(u64 * x, const dg * g) {
  u64 w = dig32(x, g) << 32;
  return w | dig32(x, g);
}

static INLINE u64 dxor(u64 w, u64 * l) {
  u64 u = w ^ ((w >> 1) | (*l << 63));
  *l = w & 1;
  return u;
}

static INLINE u64 fold(u64 a, u64 w, const u32 (* t)[256], u64 q, u64 qp,
                       u64 p) {
  return a * q - (a * qp >> 32) * p + t[0][w >> 56] + t[1][(w >> 48) & 255] +
         t[2][(w >> 40) & 255] + t[3][(w >> 32) & 255] +
         t[4][(w >> 24) & 255] + t[5][(w >> 16) & 255] +
         t[6][(w >> 8) & 255] + t[7][w & 255];
}

typedef struct {
  u32 t[8][256];  u64 q, qp, rr, qi, r8, m, sw, n3, st, ru, r0, r3;  dg g;
  const md * mo;
} dctx;

static void dinit(dctx * c, const md * mo, u64 r) {
  u64 rp[8], p = mo->p, q;
  int i, j, k;
  c->mo = mo;  c->g.p = p;  c->g.v = ~(u64) 0 / p;
  c->g.pi = 4294967296.0 / (double) p * (1.0 - MM_LOW);
  rp[0] = 1;
  for (j = 1; j < 8; j++) rp[j] = mulm(rp[j - 1], r, mo);
  c->rr = mulm(rp[7], r, mo);  c->qi = q = inv(c->rr, mo);
  for (k = 7; k >= 0; k--) {
    u32 h[16], l[16];
    h[0] = l[0] = 0;
    for (i = 0; i < 4; i++)
      for (j = 1 << i; j < 2 << i; j++) {
        h[j] = h[j - (1 << i)] + (u32) rp[3 - i];
        l[j] = l[j - (1 << i)] + (u32) rp[7 - i];
      }
    for (i = 0; i < 16; i++)
      for (j = 0; j < 16; j++) c->t[k][16 * i + j] = h[i] + l[j];
    for (i = 0; i < 8; i++) rp[i] = mulm(rp[i], q, mo);
  }
  c->q = pw(q, 8, mo);  c->qp = (c->q << 32) / p;  c->r8 = pw(c->rr, 8, mo);
}

static void dprep(dctx * c, u64 m) {
  const md * mo = c->mo;
  u64 nf = m / 64, i;
  c->m = m;  c->sw = nf / 4;  c->n3 = c->sw + nf - 4 * c->sw + (m % 64 != 0);
  c->st = pw(2, 64 * c->sw % (mo->p - 1), mo);
  c->ru = pw(c->r8, c->sw, mo);
  c->r3 = c->r0 = mulm(c->ru, c->qi, mo);
  for (i = c->sw; i < c->n3; i++) c->r3 = mulm(c->r3, c->r8, mo);
}

static u64 dpoly(const dctx * c, u64 y, int x) {
  const md * mo = c->mo;
  const u32 (* t)[256] = c->t;
  u64 m = c->m, nf = m / 64, sw = c->sw, p = mo->p, q = c->q, qp = c->qp,
      st = c->st, wd, x0, x1, x2, x3, a0 = 0, a1 = 0, a2 = 0, a3 = 0, l0, l1,
      l2, l3, w0, w1, w2, w3, tot;
  x0 = y;  x1 = mulm(x0, st, mo);  x2 = mulm(x1, st, mo);
  x3 = mulm(x2, st, mo);
  l0 = x0 & 1;  l1 = x1 & 1;  l2 = x2 & 1;  l3 = x3 & 1;
  for (wd = 0; wd < sw; wd++) {
    w0 = dig(&x0, &c->g);  w1 = dig(&x1, &c->g);
    w2 = dig(&x2, &c->g);  w3 = dig(&x3, &c->g);
    if (x) {
      w0 = dxor(w0, &l0);  w1 = dxor(w1, &l1);
      w2 = dxor(w2, &l2);  w3 = dxor(w3, &l3);
    }
    a0 = fold(a0, w0, t, q, qp, p);  a1 = fold(a1, w1, t, q, qp, p);
    a2 = fold(a2, w2, t, q, qp, p);  a3 = fold(a3, w3, t, q, qp, p);
  }
  for (wd = 4 * sw; wd < nf + (m % 64 != 0); wd++) {
    w3 = dig(&x3, &c->g);
    if (x) w3 = dxor(w3, &l3);
    if (wd == nf) w3 &= ~(u64) 0 << (64 - m % 64);
    a3 = fold(a3, w3, t, q, qp, p);
  }
  tot = mulm(a3 % p, c->r3, mo);
  if (sw) {
    tot = mulm(tot, c->ru, mo) + mulm(a2 % p, c->r0, mo);
    tot = mulm(tot, c->ru, mo) + mulm(a1 % p, c->r0, mo);
    tot = mulm(tot, c->ru, mo) + mulm(a0 % p, c->r0, mo);
  }
  return tot % p;
}

static int bern_mod(u64 n, const md * m, const u32 * spf, dctx * dc,
                    u64 * v) {
  u64 p = m->p, e = (n - 1) % (p - 1), r = pw(2, e, m), l, g = 1, c, j, y,
      ye, ge, s = 0, t, iv;
  if (n % (p - 1) == 0 || 2 * r % p == 1) return 0;
  l = ord2(m, spf, &g);  c = (p - 1) / l;  ge = pw(g, e, m);
  dinit(dc, m, r);
  y = inv(mulm(r == 1 ? 1 : r - 1, (2 * r + p - 1) % p, m), m);
  ye = mulm(y, (2 * r + p - 1) % p, m);
  iv = r == 1 ? y : mulm(y, r - 1, m);
  if (!(l & 1)) {
    t = 2 * ye % p;
    dprep(dc, l / 2);
    for (j = 0, y = ye = 1; j < c; j++, y = mulm(y, g, m), ye = mulm(ye, ge, m))
      s += mulm(ye, (2 * dpoly(dc, y, 0) + t) % p, m);
  } else {
    t = r == 1 ? l % p : 0;
    dprep(dc, l);
    for (j = 0, y = ye = 1; j < c / 2; j++, y = mulm(y, g, m),
         ye = mulm(ye, ge, m))
      s += mulm(ye, (2 * dpoly(dc, y, 0) + p - t) % p, m);
  }
  s %= p;
  *v = mulm(mulm(mulm(n % p, r, m), s, m), iv, m);
  return 1;
}

static u64 euler_mod(u64 n, const md * m, const u32 * spf, dctx * dc) {
  u64 p = m->p, e = n % (p - 1), r = pw(2, e, m), l, g = 1, c, j, y, ye, ge,
      s = 0, gg, t;
  l = ord2(m, spf, &g);  c = (p - 1) / l;  gg = r == 1 ? l % p : 0;
  ge = pw(g, e, m);
  dinit(dc, m, r);
  dprep(dc, l & 1 ? l : l / 2);
  for (j = 0, y = ye = 1; j < (l & 1 ? c / 2 : c);
       j++, y = mulm(y, g, m), ye = mulm(ye, ge, m)) {
    if (l & 1) t = 2 * ((gg + 2 * (p - mulm(r, dpoly(dc, y, 1), m))) % p);
    else t = gg + 4 * (p - mulm(r, dpoly(dc, y, 1), m));
    s += mulm(ye, t % p, m);
  }
  s %= p;
  return (p & 3) == 1 ? s : (p - s) % p;
}

static void crt_tree(az_t * tr, sz v, const u64 * p, sz lo, sz hi) {
  sz mid = (lo + hi) / 2;
  if (hi - lo == 1) { az_set_u64(tr[v], p[lo]);  return; }
  crt_tree(tr, 2 * v + 1, p, lo, mid);
  crt_tree(tr, 2 * v + 2, p, mid, hi);
  az_mul(tr[v], tr[2 * v + 1], tr[2 * v + 2]);
}

static void crt_down(az_ptr s, az_t * tr, sz v, az_srcptr mm, const u64 * p,
                     const u64 * r, sz lo, sz hi) {
  sz mid = (lo + hi) / 2;
  az_t a, b, c;
  az_inits(a, b, c, NULL);
  if (hi - lo == 1) {
    az_tdiv_q_u64(c, mm, p[lo]);
    az_set_u64(s, q_mulm(r[lo], q_invm(az_get_u64(c), p[lo]), p[lo],
                         1.0 / (double) p[lo]));
    az_clears(a, b, c, NULL);
    return;
  }
  az_sqr(c, tr[2 * v + 1]);  az_tdiv_r(c, mm, c);
  crt_down(a, tr, 2 * v + 1, c, p, r, lo, mid);
  az_sqr(c, tr[2 * v + 2]);  az_tdiv_r(c, mm, c);
  crt_down(b, tr, 2 * v + 2, c, p, r, mid, hi);
  az_mul(a, a, tr[2 * v + 2]);  az_mul(b, b, tr[2 * v + 1]);
  az_add(s, a, b);
  az_clears(a, b, c, NULL);
}

u64 q_invm(u64 a, u64 p) {
  u64 r0 = p, r1 = a, q, t;
  int64_t x0 = 0, x1 = 1, y;
  while (r1) {
    q = r0 / r1;  t = r0 - q * r1;  r0 = r1;  r1 = t;
    y = x0 - (int64_t) q * x1;  x0 = x1;  x1 = y;
  }
  return x0 < 0 ? (u64) (x0 + (int64_t) p) : (u64) x0;
}

void q_crt(az_ptr x, az_ptr m, const u64 * p, const u64 * r, sz k) {
  az_t * tr = (az_t *) arb_alloc(4 * k * sizeof (az_t));
  sz i;
  Fi(4 * k, az_init(tr[i]));
  crt_tree(tr, 0, p, 0, k);
  az_set(m, tr[0]);
  crt_down(x, tr, 0, m, p, r, 0, k);
  az_fdiv_r(x, x, m);
  Fi(4 * k, az_clear(tr[i]));
  arb_free(tr, 4 * k * sizeof (az_t));
}

/*  r is v within m / 4; make it the value that is x mod m.  */
static void crt_fix(az_ptr r, az_srcptr x, az_srcptr m) {
  az_t d;
  az_init(d);
  az_sub(d, x, r);  az_fdiv_r(d, d, m);
  az_mul_2exp(d, d, 1);
  if (az_cmp(d, m) > 0) { az_tdiv_q_2exp(d, d, 1);  az_sub(d, d, m); }
  else az_tdiv_q_2exp(d, d, 1);
  az_add(r, r, d);
  az_clear(d);
}

/*  Residues of B_n D (bernoulli) or E_n mod primes from 5 on, about bits
    bits in all.  Returns the count.  */
static sz mm_res(u64 ** pp, u64 ** rp, sz * cap, u64 n, size_t bits,
                 az_srcptr d) {
  u64 lim = (u64) ((double) bits * 0.75) + 4096, h = lim / 2 + 1, i, j;
  sz np, pc, k = 0, z;
  const u32 * ps = z_primes(lim, &np, &pc);
  u32 * spf = (u32 *) arb_alloc((sz) h * sizeof (u32));
  dctx * dc = (dctx *) arb_alloc(sizeof (dctx));
  double got = 0;
  md m;
  Fi(h, spf[i] = 0);
  for (i = 1; 2 * i + 1 < h; i++)
    if (!spf[i])
      for (j = 2 * i + 1; j < h; j += 2 * (2 * i + 1))
        if (!spf[j / 2]) spf[j / 2] = (u32) (2 * i + 1);
  *cap = np;
  *pp = (u64 *) arb_alloc(np * sizeof (u64));
  *rp = (u64 *) arb_alloc(np * sizeof (u64));
  for (z = 1; z < np && got <= (double) bits; z++) {
    u64 v;
    m.p = ps[z];  m.pi = (1.0 - MM_LOW) / (double) m.p;
    if (m.p >= MM_PMAX) break;
    if (d) {
      if (!bern_mod(n, &m, spf, dc, &v)) continue;
      v = mulm(v, az_tdiv_u64(d, m.p), &m);
    } else v = euler_mod(n, &m, spf, dc);
    (*pp)[k] = m.p;  (*rp)[k++] = v;  got += log2((double) m.p);
  }
  if (pc) arb_free((void *) ps, pc * sizeof (u32));
  arb_free(spf, (sz) h * sizeof (u32));
  arb_free(dc, sizeof (dctx));
  return k;
}

static void lmm(az_ptr r, az_ptr a, u64 n, sd x, int beta, az_srcptr d,
                int neg) {
  az_t y, m;
  u64 * ps, * rs;
  sz k, cap;
  double lb = (double) az_nbits(a) + (double) x -
              (double) n * log2(3.14159265358979323846);
  double al = beta ? EULER_SLOPE * log2((double) n / EULER_MM)
                    : BERN_SLOPE * log2((double) n / BERN_MM);
  if (al <= 0) {
    lquot(r, a, n, x, beta, 0);
    if (neg) az_neg(r, r);
    return;
  }
  al = MIN(al, beta ? EULER_ALPHA : BERN_ALPHA);
  az_inits(y, m, NULL);
  k = mm_res(&ps, &rs, &cap, beta ? n - 1 : n, (size_t) (lb * al), d);
  q_crt(y, m, ps, rs, k);
  lquot(r, a, n, x, beta, az_nbits(m) - 3);
  if (neg) az_neg(r, r);
  crt_fix(r, y, m);
  arb_free(ps, cap * sizeof (u64));  arb_free(rs, cap * sizeof (u64));
  az_clears(y, m, NULL);
}

void aq_bernoulli_u64(aq_ptr r, uint64_t n) {
  az_t a;
  if (n == 1) { aq_set_i64(r, -1, 2);  return; }
  if (n & 1) { aq_set_u64(r, 0, 1);  return; }
  if (n < 36) { aq_set_i64(r, BERN[n / 2].n, BERN[n / 2].d);  return; }
  az_init(a);
  bern_den(QD(r), n);
  az_fac_u64(a, n);  az_mul(a, a, QD(r));  az_mul_2exp(a, a, 1);
  lmm(QN(r), a, n, -(sd) n, 0, QD(r), !(n & 3));
  az_clear(a);
}

static const i64 EULER[12] = {
  1, -1, 5, -61, 1385, -50521, 2702765, -199360981, INT64_C(19391512145),
  INT64_C(-2404879675441), INT64_C(370371188237525),
  INT64_C(-69348874393137901)
};

void az_euler_u64(az_ptr r, uint64_t n) {
  az_t a;
  if (n & 1) { r->n = 0;  return; }
  if (n < 24) { az_set_i64(r, EULER[n / 2]);  return; }
  az_init(a);
  az_fac_u64(a, n);
  lmm(r, a, n + 1, (sd) n + 2, 1, NULL, (n & 2) != 0);
  az_clear(a);
}

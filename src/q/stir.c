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

#define P50 ((u64) 1 << 50)
#define PCACHE 16384
#define BELL_TAB 26
#define LN2 0.69314718055994530942
#define SLACK 1e-9
#define PBITS 49.998
#define EUL_D 24
#define EUL_S2 5
#define EUL_N 100
#define EUL_S1 5
#define SUM_K 120
#define TINY_K 60
#define TINY_W 8
#define BELL_TINY 42
#define KR_LEAF 16
#define BS_J 6
#define BS_LEAF 64
#define S1_DP 200
#define S1_SMALL 80
#define S1_TINY 34
#define S1_U64 20
#define S2_U64 25
#define S2_DP 43
#define S1_W 22

static const u64 BELL[BELL_TAB] = {
  1, 1, 2, 5, 15, 52, 203, 877, 4140, 21147, 115975, 678570, 4213597,
  27644437, 190899322, 1382958545, 10480142147, 82864869804, 682076806159,
  5832742205057, 51724158235372, 474869816156751, 4506715738447323,
  44152005855084346, 445958869294805289, 4638590332229999353
};

static const u64 BELL2[BELL_TINY - BELL_TAB + 1][2] = {
  { UINT64_C(2), UINT64_C(12737758376199653042) },
  { UINT64_C(29), UINT64_C(10761469798482992525) },
  { UINT64_C(333), UINT64_C(17773628054653964327) },
  { UINT64_C(3867), UINT64_C(6242605825439092100) },
  { UINT64_C(45902), UINT64_C(6568040393494172515) },
  { UINT64_C(558004), UINT64_C(1966120151845161189) },
  { UINT64_C(6942399), UINT64_C(12439331596389558860) },
  { UINT64_C(88340570), UINT64_C(6730383802562867027) },
  { UINT64_C(1148985387), UINT64_C(10219234773282421407) },
  { UINT64_C(15265577594), UINT64_C(5687450950344334666) },
  { UINT64_C(207067150421), UINT64_C(6312304040790050981) },
  { UINT64_C(2865999874953), UINT64_C(8879155647876550893) },
  { UINT64_C(40456456115702), UINT64_C(8915974324103564714) },
  { UINT64_C(582152779258197), UINT64_C(2541070932023828857) },
  { UINT64_C(8535413499643266), UINT64_C(10147561831888713211) },
  { UINT64_C(127456232836855970), UINT64_C(11669864849371041468) },
  { UINT64_C(1937607474579385886), UINT64_C(16041672802927750791) }
};

static u64 pc[PCACHE], gc[PCACHE];
static sz pc_n;

static u64 powm(u64 b, u64 e, u64 p, double pi) {
  u64 r = 1;
  for (; e; e >>= 1, b = q_mulm(b, b, p, pi))
    if (e & 1) r = q_mulm(r, b, p, pi);
  return r;
}

static int prime50(u64 n) {
  static const u8 B[9] = { 2, 3, 5, 7, 11, 13, 17, 19, 23 };
  u64 d = n - 1, x;
  double pi = 1.0 / (double) n;
  int s = 0, i, j;
  for (i = 0; i < 9; i++) if (n % B[i] == 0) return 0;
  while (!(d & 1)) { d >>= 1;  s++; }
  for (i = 0; i < 9; i++) {
    x = powm(B[i], d, n, pi);
    if (x == 1) continue;
    for (j = 1; j < s && x != n - 1; j++) x = q_mulm(x, x, n, pi);
    if (x != n - 1) return 0;
  }
  return 1;
}

static void pfill(u64 * p, u64 * g, sz i, sz k) {
  u64 q = i ? p[i - 1] : P50 + 1, f;
  sz j;
  for (; i < k; i++) {
    do q -= 2; while (!prime50(q));
    p[i] = q;  f = 1;
    for (j = i - i % AN_MSUM; j < i; j++)
      f = q_mulm(f, p[j] - q, q, 1.0 / (double) q);
    g[i] = q_invm(f, q);
  }
}

static const u64 * primes(sz k, u64 ** own, const u64 ** g) {
  sz n = __atomic_load_n(&pc_n, __ATOMIC_ACQUIRE), c = MIN(k, PCACHE);
  *own = NULL;  *g = gc;
  if (n < c) {
    pfill(pc, gc, n, c);
    while (n < c && !__atomic_compare_exchange_n(&pc_n, &n, c, 0,
                                                 __ATOMIC_RELEASE,
                                                 __ATOMIC_ACQUIRE));
  }
  if (k <= PCACHE) return pc;
  *own = (u64 *) arb_alloc(2 * k * sizeof (u64));
  memcpy(*own, pc, PCACHE * sizeof (u64));
  memcpy(*own + k, gc, PCACHE * sizeof (u64));
  pfill(*own, *own + k, PCACHE, k);
  *g = *own + k;
  return *own;
}

typedef struct { const u64 * p, * g;  u64 * r, * c;  sz k;  az_t * t; } crt;

static void garner(az_ptr x, const crt * s, sz lo) {
  const u64 * p = s->p + lo, * g = s->g + lo, * r = s->r + lo;
  sz k = MIN(AN_MSUM, s->k - lo), i;
  u64 u;
  az_t m;
  az_init(m);
  az_set_u64(x, r[0]);  az_set_u64(m, p[0]);
  for (i = 1; i < k; i++) {
    u = az_tdiv_u64(x, p[i]);
    u = q_mulm(r[i] >= u ? r[i] - u : r[i] + p[i] - u, g[i], p[i],
               1.0 / (double) p[i]);
    az_addmul_u64(x, m, u);
    if (i + 1 < k) az_mul_u64(m, m, p[i]);
  }
  az_clear(m);
}

static void ctree(crt * s, sz v, sz lo, sz hi) {
  sz mid = (lo + hi) / 2, i;
  if (hi - lo == 1) {
    az_set_u64(s->t[v], 1);
    for (i = lo * AN_MSUM; i < MIN(hi * AN_MSUM, s->k); i++)
      az_mul_u64(s->t[v], s->t[v], s->p[i]);
    return;
  }
  ctree(s, 2 * v + 1, lo, mid);  ctree(s, 2 * v + 2, mid, hi);
  az_mul(s->t[v], s->t[2 * v + 1], s->t[2 * v + 2]);
}

static void cdown(crt * s, sz v, az_srcptr q, sz lo, sz hi) {
  sz mid = (lo + hi) / 2, i;
  az_t u;
  if (hi - lo == 1) {
    for (i = lo * AN_MSUM; i < MIN(hi * AN_MSUM, s->k); i++)
      s->c[i] = az_tdiv_u64(q, s->p[i]);
    return;
  }
  az_init(u);
  az_mul(u, q, s->t[2 * v + 2]);  az_tdiv_r(u, u, s->t[2 * v + 1]);
  cdown(s, 2 * v + 1, u, lo, mid);
  az_mul(u, q, s->t[2 * v + 1]);  az_tdiv_r(u, u, s->t[2 * v + 2]);
  cdown(s, 2 * v + 2, u, mid, hi);
  az_clear(u);
}

static void cup(crt * s, az_ptr x, sz v, sz lo, sz hi) {
  sz mid = (lo + hi) / 2;
  az_t y;
  if (hi - lo == 1) { garner(x, s, lo * AN_MSUM);  return; }
  az_init(y);
  cup(s, x, 2 * v + 1, lo, mid);  cup(s, y, 2 * v + 2, mid, hi);
  az_mul(x, x, s->t[2 * v + 2]);  az_addmul(x, y, s->t[2 * v + 1]);
  az_clear(y);
}

static double lg2f(double n) { return lgamma(n + 1) / LN2; }

static double bell_bits(u64 n) {
  u64 lo = 1, hi = n, j;
  double l;
  while (lo < hi) {
    j = lo + (hi - lo) / 2;
    if ((double) n * log1p(1.0 / (double) j) <= log((double) j + 1)) hi = j;
    else lo = j + 1;
  }
  l = (double) n * log2((double) lo) - lg2f((double) lo);
  return l * (1 + SLACK) + log2(3.0 * (double) lo + 3) + 2;
}

static double s2_bits(u64 n, u64 k) {
  double a = (double) n * log2((double) k) - lg2f((double) k),
         b = lg2f((double) n) - lg2f((double) k) - lg2f((double) (n - k)) +
             (double) (n - k) * log2((double) k);
  return MIN(a, b) * (1 + SLACK) + 2;
}

static u32 * factors(sz m) {
  u32 * f = (u32 *) arb_alloc(2 * (m + 1) * sizeof (u32));
  sz i, j;
  memset(f, 0, 2 * (m + 1) * sizeof (u32));
  for (i = 2; i * i <= m; i++)
    if (!f[2 * i])
      for (j = i * i; j <= m; j += i)
        if (!f[2 * j]) { f[2 * j] = (u32) i;  f[2 * j + 1] = (u32) (j / i); }
  return f;
}

static void msum(az_ptr r, u64 n, sz m, int bell, double bits) {
  u64 * own, * t;
  u32 * fa = factors(m);
  sz nb, i;
  crt s;
  TMP_DECL;
  s.k = (sz) ((bits + 1) / PBITS) + 1;
  s.p = primes(s.k, &own, &s.g);
  nb = (s.k + AN_MSUM - 1) / AN_MSUM;
  TMP_MARK;
  s.r = (u64 *) TMP_LIMBS(2 * s.k * sizeof (u64) / sizeof (limb));
  s.c = s.r + s.k;
  t = (u64 *) TMP_LIMBS(2 * AN_MSUM * (m + 1) * sizeof (u64) / sizeof (limb));
  s.t = (az_t *) arb_alloc(4 * nb * sizeof (az_t));
  Fi(4 * nb, az_init(s.t[i]));
  if (nb > 1) {
    ctree(&s, 0, 0, nb);
    az_set_u64(r, 1);
    cdown(&s, 0, r, 0, nb);
  }
  for (i = 0; i < s.k; i += AN_MSUM)
    an_k.msum(s.r + i, s.p + i, nb > 1 ? s.c + i : NULL,
              MIN(AN_MSUM, s.k - i), n, m, bell, fa, t);
  cup(&s, r, 0, 0, nb);
  if (nb > 1) az_tdiv_r(r, r, s.t[0]);
  Fi(4 * nb, az_clear(s.t[i]));
  arb_free(s.t, 4 * nb * sizeof (az_t));
  TMP_FREE;
  arb_free(fa, 2 * (m + 1) * sizeof (u32));
  if (own) arb_free(own, 2 * s.k * sizeof (u64));
}

static void eul(az_ptr r, u64 n, u64 d, int first) {
  az_t * e = (az_t *) arb_alloc((d + 1) * sizeof (az_t)), c;
  sz i, j;
  u64 u;
  Fi(d + 1, az_init(e[i]));
  az_init(c);
  az_set_u64(e[0], 1);
  for (i = 1; i < d; i++)
    for (j = i; j > 0; j--) {
      az_mul_u64(e[j], e[j], j + 1);
      az_addmul_u64(e[j], e[j - 1], 2 * i + 1 - j);
    }
  r->n = 0;
  Fj(d,
    u = first ? n + j : n + d - 1 - j;
    if (!j || !c->n) az_bin_uu(c, u, 2 * d);
    else if (first) { az_mul_u64(c, c, u);  az_divexact_u64(c, c, u - 2 * d); }
    else { az_mul_u64(c, c, u + 1 - 2 * d);  az_divexact_u64(c, c, u + 1); }
    az_addmul(r, e[j], c));
  Fi(d + 1, az_clear(e[i]));
  az_clear(c);
  arb_free(e, (d + 1) * sizeof (az_t));
}

static void s2_sum(az_ptr r, u64 n, u64 k) {
  int lv = arb_ilog2(k) + 1, t;
  sz w = (sz) ((double) n * log2((double) k) / LB) + 2,
     bw = (sz) ((k + 16) / LB) + 1, a = w + bw + 1,
     tw = a + (sz) ((u64) lv * n / LB) + 2, xn, cn, off;
  lp c, acc, y, x, u, v;
  limb cy;
  u64 j, o;
  unsigned sh;
  az_t z;
  TMP_DECL;
  TMP_MARK;
  c = TMP_LIMBS((k + 1) * bw);  acc = TMP_LIMBS(2 * lv * a + 2 * tw);
  y = TMP_LIMBS(a + 1);  v = acc + 2 * lv * a;
  an_zero(c, bw);  c[0] = 1;
  for (j = 1; j <= k; j++) {
    an_mul_1(c + j * bw, c + (j - 1) * bw, bw, k - j + 1);
    an_divrem_1(c + j * bw, c + j * bw, bw, j);
  }
  an_zero(acc, 2 * lv * a + 2 * tw);
  az_init2(z, (w + 1) * LB);
  for (o = 1; o <= k; o += 2) {
    az_u64_pow_u64(z, o, n);  x = z->d;  xn = ZN(z);
    for (j = o, t = 0; j <= k; j *= 2, t++) {
      u = acc + (2 * t + ((k - j) & 1)) * a;
      cn = an_norm(c + j * bw, bw);
      if (cn == 1) {
        cy = an_addmul_1(u, x, xn, c[j * bw]);
        an_add_1(u + xn, u + xn, a - xn, cy);
      } else {
        q_mul(y, x, xn, c + j * bw, cn);
        an_add(u, u, a, y, xn + cn);
      }
    }
  }
  for (t = 0; t < 2 * lv; t++) {
    off = (sz) ((u64) (t / 2) * n / LB);
    sh = (unsigned) ((u64) (t / 2) * n % LB);
    if (sh) y[a] = an_lshift(y, acc + t * a, a, sh);
    else { an_copy(y, acc + t * a, a);  y[a] = 0; }
    an_add(v + (t & 1) * tw + off, v + (t & 1) * tw + off, tw - off, y, a + 1);
  }
  an_sub_n(v, v, v + tw, tw);
  z_setmag(r, v, tw, 0);
  az_fac_u64(z, k);
  az_divexact(r, r, z);
  az_clear(z);
  TMP_FREE;
}

static void set2(az_ptr r, u64 h, u64 l) {
  lp d = z_room(r, 128 / LB);
  sz i;
  Fi(64 / LB, d[i] = (limb) (l >> i * LB);  d[i + 64 / LB] = (limb) (h >> i * LB));
  z_fix(r, 128 / LB, 0);
}

#define TRI(n, k) ((n) * ((n) + 1) / 2 + (k))

static u64 st1[TRI(S1_U64, S1_U64) + 1], st2[TRI(S2_U64, S2_U64) + 1];
static int st_ready;

static void st_make(void) {
  u64 n, k;
  st1[0] = st2[0] = 1;
  for (n = 1; n <= S2_U64; n++)
    for (k = 1; k <= n; k++) {
      st2[TRI(n, k)] = (k < n ? k * st2[TRI(n - 1, k)] : 0) +
                       st2[TRI(n - 1, k - 1)];
      if (n <= S1_U64)
        st1[TRI(n, k)] = (k < n ? (n - 1) * st1[TRI(n - 1, k)] : 0) +
                         st1[TRI(n - 1, k - 1)];
    }
  __atomic_store_n(&st_ready, 1, __ATOMIC_RELEASE);
}

static void st_need(void) {
  if (!__atomic_load_n(&st_ready, __ATOMIC_ACQUIRE)) st_make();
}

static void st_get(az_ptr r, const u64 * t, u64 n, u64 k) {
  st_need();
  az_set_u64(r, t[TRI(n, k)]);
}

#if ARB_Q1
static u64 s1_row(u64 t, int hi) {
  return t > S1_U64 ? 0 : st1[TRI(S1_U64, hi ? S1_U64 - t : t)];
}

#define MD(t, x, m, y)                                                    \
  do {                                                                    \
    UMUL(ph, pl, l[x], m);                                                \
    ph += h[x] * (m);  pl += l[y];  ph += h[y] + (pl < l[y]);             \
    h[t] = ph;  l[t] = pl;                                                \
  } while (0)

static void s1_tiny(az_ptr r, u64 n, u64 k) {
  u64 J = MIN(k, n - k), i, t, a;
  limb h[S1_TINY / 2 + 1], l[S1_TINY / 2 + 1], ph, pl;
  int hi = n - k < k;
  st_need();
  Fi(J + 1, h[i] = 0;  l[i] = s1_row(i, hi));
  for (i = S1_U64; i < n; i++) {
    a = J + i + 1 > n ? J + i + 1 - n : 1;
    if (hi) for (t = MIN(J, i + 1); t >= a; t--) MD(t, t - 1, i, t);
    else for (t = MIN(J, i + 1); t >= a; t--) MD(t, t, i, t - 1);
  }
  set2(r, h[J], l[J]);
}

static void s2_dp(az_ptr r, u64 n, u64 k) {
  u64 i, j, a;
  limb h[S2_DP + 1], l[S2_DP + 1], ph, pl;
  st_need();
  Fj(k + 1, h[j] = 0;  l[j] = j <= S2_U64 ? st2[TRI(S2_U64, j)] : 0);
  for (i = S2_U64 + 1; i <= n; i++) {
    a = k + i > n ? k + i - n : 1;
    for (j = MIN(i, k); j >= a; j--) MD(j, j, j, j - 1);
  }
  set2(r, h[k], l[k]);
}

static dlimb pw2(u64 b, u64 e) {
  dlimb r = 1, x = b;
  for (; e; e >>= 1, x *= x) if (e & 1) r *= x;
  return r;
}

static const u64 INVO[32] = {
  UINT64_C(0x0000000000000001), UINT64_C(0xaaaaaaaaaaaaaaab),
  UINT64_C(0xcccccccccccccccd), UINT64_C(0x6db6db6db6db6db7),
  UINT64_C(0x8e38e38e38e38e39), UINT64_C(0x2e8ba2e8ba2e8ba3),
  UINT64_C(0x4ec4ec4ec4ec4ec5), UINT64_C(0xeeeeeeeeeeeeeeef),
  UINT64_C(0xf0f0f0f0f0f0f0f1), UINT64_C(0x86bca1af286bca1b),
  UINT64_C(0xcf3cf3cf3cf3cf3d), UINT64_C(0xd37a6f4de9bd37a7),
  UINT64_C(0x8f5c28f5c28f5c29), UINT64_C(0x84bda12f684bda13),
  UINT64_C(0x34f72c234f72c235), UINT64_C(0xef7bdef7bdef7bdf),
  UINT64_C(0x0f83e0f83e0f83e1), UINT64_C(0xaf8af8af8af8af8b),
  UINT64_C(0x14c1bacf914c1bad), UINT64_C(0x6f96f96f96f96f97),
  UINT64_C(0x8f9c18f9c18f9c19), UINT64_C(0x82fa0be82fa0be83),
  UINT64_C(0x4fa4fa4fa4fa4fa5), UINT64_C(0x51b3bea3677d46cf),
  UINT64_C(0x7d6343eb1a1f58d1), UINT64_C(0xfafafafafafafafb),
  UINT64_C(0x21cfb2b78c13521d), UINT64_C(0x6fb586fb586fb587),
  UINT64_C(0x823ee08fb823ee09), UINT64_C(0xcbeea4e1a08ad8f3),
  UINT64_C(0x4fbcda3ac10c9715), UINT64_C(0xefbefbefbefbefbf)
};

static u64 spf(u64 j) {
  return j % 2 ? j % 3 ? j % 5 ? j % 7 ? j : 7 : 5 : 3 : 2;
}

static void s2_tiny(az_ptr r, u64 n, u64 k) {
  dlimb s = 0, x, o = 1, w[TINY_K + 1];
  u64 c = 1, j, v = 0, p, e, y = 1, m;
  w[1] = 1;
  for (j = 1; j <= k; j++) {
    if (j > 1) w[j] = (p = spf(j)) == j ? pw2(j, n) : w[p] * w[j / p];
    e = (u64) arb_ctz(j);  m = INVO[j >> e >> 1];
    c = (c * (k - j + 1) >> e) * m;  o *= j >> e;  y *= m;  v += e;
    x = w[j] * c;
    s = (k - j) & 1 ? s - x : s + x;
  }
  s = (s >> v) * (y * (2 - o * y));
  q_setd(r, s & (((dlimb) 1 << (2 * LB - v)) - 1), 0);
}
#endif

void az_bell_u64(az_ptr r, uint64_t n) {
  if (n < BELL_TAB) az_set_u64(r, BELL[n]);
  else if (n <= BELL_TINY)
    set2(r, BELL2[n - BELL_TAB][0], BELL2[n - BELL_TAB][1]);
  else msum(r, n, n, 1, bell_bits(n));
}

static void pair(az_ptr r, u64 n) {
  if (n >> LB / 2 == 0) { az_set_u64(r, n * (n - 1) / 2);  return; }
  az_set_u64(r, n);  az_mul_u64(r, r, n - 1);  az_tdiv_q_2exp(r, r, 1);
}

#if ARB_Q1
static int tiny_ok(u64 n, u64 k) {
  if (k > TINY_K || n >= 2 * LB) return 0;
  if ((double) (n - k) * log2((double) k) + (2 + 1 / LN2) * (double) k <
      2 * LB - 2)
    return n > S2_DP || TINY_W * k < (n - S2_U64) * MIN(k, n - k);
  return n > S2_DP && 2 * k > n && s2_bits(n, k) + (double) k < 2 * LB;
}
#endif

void az_stirling2_u64(az_ptr r, uint64_t n, uint64_t k) {
  if (k >= n || k <= 1) { az_set_u64(r, k == n || k == 1);  return; }
  if (n <= S2_U64) { st_get(r, st2, n, k);  return; }
  if (k + 1 == n) { pair(r, n);  return; }
  if (k == 2) {
    if (n <= LB) { az_set_u64(r, ((u64) 1 << (n - 1)) - 1);  return; }
    az_set_u64(r, 1);  az_mul_2exp(r, r, n - 1);  az_sub_u64(r, r, 1);
    return;
  }
#if ARB_Q1
  if (tiny_ok(n, k)) { s2_tiny(r, n, k);  return; }
  if (n <= S2_DP) { s2_dp(r, n, k);  return; }
#endif
  if ((n - k) * (n - k) <= (n < EUL_N ? EUL_S2 * n / 2 : EUL_S2 * n))
    eul(r, n, n - k, 0);
  else if (k <= SUM_K) s2_sum(r, n, k);
  else msum(r, n, k, 0, s2_bits(n, k));
}

static void bput(lp r, u64 ro, clp a, sz an, u64 ao, u64 len) {
  limb w, lo, hi;
  sz i;
  unsigned s, t, k;
  while (len) {
    i = ao / LB;  s = ao % LB;  t = ro % LB;  k = (unsigned) MIN(len, LB);
    lo = i < an ? a[i] : 0;  hi = i + 1 < an ? a[i + 1] : 0;
    w = s ? lo >> s | hi << (LB - s) : lo;
    if (k < LB) w &= ((limb) 1 << k) - 1;
    r[ro / LB] |= w << t;
    if (t && t + k > LB) r[ro / LB + 1] |= w >> (LB - t);
    ao += k;  ro += k;  len -= k;
  }
}

typedef struct { u64 b;  sz d; } kpk;

static void spread(az_ptr x, kpk * o, u64 b) {
  sz n = ZN(x), rn = (sz) ((o->d * b + LB - 1) / LB) + 1, i;
  lp t;
  TMP_DECL;
  if (o->b == b) return;
  TMP_MARK;
  t = TMP_LIMBS(rn);
  an_zero(t, rn);
  Fi(o->d, bput(t, i * b, x->d, n, i * o->b, o->b));
  z_setmag(x, t, rn, 0);
  o->b = b;
  TMP_FREE;
}

static u64 kr_bits(u64 a, u64 c, u64 J, int hi) {
  double l = (lgamma((double) c + 1) - lgamma((double) a + 1)) / LN2,
         m = (double) (c - a), u = ((double) a + (double) c - 1) / 2, j, t, e;
  if (hi) {
    t = (double) MIN(J, c - a);  j = MIN(t, floor(m * u / (u + 1)));
    e = lg2f(m) - lg2f(j) - lg2f(m - j) + j * log2(u);
    j = MIN(t, j + 1);
    l = MIN(l, MAX(e, lg2f(m) - lg2f(j) - lg2f(m - j) + j * log2(u)));
  }
  return (u64) (l * (1 + SLACK)) + 2;
}

static sz shl(lp r, clp a, sz n, u64 s) {
  sz w = (sz) (s / LB);
  an_zero(r, w);
  if (s % LB) r[w + n] = an_lshift(r + w, a, n, (unsigned) (s % LB));
  else { an_copy(r + w, a, n);  r[w + n] = 0; }
  return w + n + 1;
}

static void kr_leaf(az_ptr x, kpk * o, u64 a, u64 c, u64 J, int hi) {
  u64 b = o->b, i, t;
  sz w = (sz) ((MIN(J + 1, c - a + 1) + 2) * b / LB) + 8, n, m, tl;
  limb one = 1, av = (limb) a;
  lp u, v, y;
  TMP_DECL;
  TMP_MARK;
  u = TMP_LIMBS(w);  v = TMP_LIMBS(w);  y = TMP_LIMBS(w);
  n = shl(u, hi ? &av : &one, 1, b);
  u[0] |= hi ? 1 : av;
  n = an_norm(u, n);
  o->d = 2;
  for (i = a + 1; i < c; i++) {
    y[n] = an_mul_1(y, u, n, i);
    m = hi ? shl(v, y, n + 1, b) : shl(v, u, n, b);
    v[m] = an_add(v, v, m, hi ? u : y, hi ? n : n + 1);
    m++;
    o->d = MIN(o->d + 1, J + 1);
    t = o->d * b;  tl = (sz) (t / LB);
    if (m > tl) {
      if (t % LB) v[tl] &= ((limb) 1 << (t % LB)) - 1;
      m = tl + (t % LB != 0);
    }
    n = an_norm(v, m);
    SWAP(lp, u, v);
  }
  z_setmag(x, u, n, 0);
  TMP_FREE;
}

static void kr(az_ptr x, kpk * o, u64 a, u64 c, u64 J, int hi) {
  u64 i, mid;
  kpk q;
  az_t y;
  o->b = kr_bits(a, c, J, hi);
  if (c - a <= KR_LEAF) { kr_leaf(x, o, a, c, J, hi);  return; }
  mid = a + (c - a) / 2;
  az_init(y);
  kr(x, o, a, mid, J, hi);
  kr(y, &q, mid, c, J, hi);
  i = kr_bits(a, c, J, hi);
  spread(x, o, i);  spread(y, &q, i);
  az_mul(x, x, y);
  o->d = MIN(o->d + q.d - 1, J + 1);
  az_tdiv_r_2exp(x, x, o->d * i);
  az_clear(y);
}

static void kr_dot(az_ptr r, u64 a, u64 c, u64 J, int hi) {
  u64 mid = a + (c - a) / 2, i;
  kpk p, q;
  az_t x, y;
  sz un, vn, sn, xn, yn;
  lp u, v, w, t;
  TMP_DECL;
  az_inits(x, y, NULL);
  kr(x, &p, a, mid, J, hi);  kr(y, &q, mid, c, J, hi);
  un = (sz) (p.b / LB) + 2;  vn = (sz) (q.b / LB) + 2;  sn = un + vn + 1;
  TMP_MARK;
  u = TMP_LIMBS(un);  v = TMP_LIMBS(vn);  w = TMP_LIMBS(sn);
  t = TMP_LIMBS(sn);
  an_zero(t, sn);
  for (i = 0; i <= J; i++) {
    if (i >= p.d || J - i >= q.d) continue;
    an_zero(u, un);  an_zero(v, vn);
    bput(u, 0, x->d, ZN(x), i * p.b, p.b);
    bput(v, 0, y->d, ZN(y), (J - i) * q.b, q.b);
    xn = an_norm(u, un);  yn = an_norm(v, vn);
    if (!xn || !yn) continue;
    q_mul(w, u, xn, v, yn);
    an_add(t, t, sn, w, xn + yn);
  }
  z_setmag(r, t, sn, 0);
  TMP_FREE;
  az_clears(x, y, NULL);
}

static void bs_flush(lp x, sz m, sz * n, const limb * s, sz J) {
  sz t, u, k = *n;
  limb c;
  for (t = J + 1; t-- > 0;) {
    c = an_mul_1(x + t * m, x + t * m, k, s[0]);
    for (u = 0; u < t; u++) c += an_addmul_1(x + t * m, x + u * m, k, s[t - u]);
    x[t * m + k] = c;
  }
  for (u = 0; u <= J && !x[u * m + k]; u++);
  *n = k + (u <= J);
}

static void bs_leaf(az_t * r, u64 a, u64 b, sz J) {
  sz m = (sz) ((b - a) * (u64) (arb_ilog2(b) + 1) / LB) + 3, n = 1, t;
  limb s[BS_J + 1], q[BS_J + 1], h, l;
  lp x;
  u64 i;
  int ok;
  TMP_DECL;
  TMP_MARK;
  x = TMP_LIMBS(m * (J + 1));
  an_zero(x, m * (J + 1));
  x[0] = 1;
  for (t = 0; t <= J; t++) s[t] = !t;
  for (i = a; i < b; i++) {
    for (ok = 1, t = J + 1; t-- > 0 && ok;) {
      UMUL(h, l, s[t], (limb) i);
      q[t] = l + (t ? s[t - 1] : 0);
      ok = !h && q[t] >= l && !(q[t] >> (LB - 4));
    }
    if (ok) { memcpy(s, q, (J + 1) * sizeof (limb));  continue; }
    bs_flush(x, m, &n, s, J);
    for (t = 0; t <= J; t++) s[t] = 0;
    s[0] = (limb) i;  s[1] = 1;
  }
  bs_flush(x, m, &n, s, J);
  for (t = 0; t <= J; t++) z_setmag(r[t], x + t * m, n, 0);
  TMP_FREE;
}

static void bs(az_t * c, u64 a, u64 b, sz J) {
  u64 mid = a + (b - a) / 2;
  sz t, u;
  az_t d[BS_J + 1];
  if (b - a <= BS_LEAF) { bs_leaf(c, a, b, J);  return; }
  for (t = 0; t <= J; t++) az_init(d[t]);
  bs(c, a, mid, J);  bs(d, mid, b, J);
  for (t = J + 1; t-- > 0;) {
    az_mul(c[t], c[t], d[0]);
    for (u = 0; u < t; u++) az_addmul(c[t], c[u], d[t - u]);
  }
  for (t = 0; t <= J; t++) az_clear(d[t]);
}

static void bs_dot(az_ptr r, u64 a, u64 b, sz J) {
  u64 mid = a + (b - a) / 2;
  sz t;
  az_t c[BS_J + 1], d[BS_J + 1];
  for (t = 0; t <= J; t++) { az_init(c[t]);  az_init(d[t]); }
  bs(c, a, mid, J);  bs(d, mid, b, J);
  r->n = 0;
  for (t = 0; t <= J; t++) az_addmul(r, c[t], d[J - t]);
  for (t = 0; t <= J; t++) { az_clear(c[t]);  az_clear(d[t]); }
}

#if ARB_Q1
static INLINE limb fmaw(lp r, clp x, limb m, clp y, sz w) {
  dlimb p = 0;
  sz i;
  Fi(w, p = (dlimb) x[i] * m + y[i] + (p >> LB);  r[i] = (limb) p);
  return (limb) (p >> LB);
}

static INLINE limb row(limb (* c)[S1_W], u64 l, u64 t, u64 i, int hi,
                       sz w) {
  limb g = 0;
  for (; t >= l; t--)
    g |= c[t][w] = hi ? fmaw(c[t], c[t - 1], i, c[t], w)
                      : fmaw(c[t], c[t], i, c[t - 1], w);
  return g;
}

static void s1_dp(az_ptr r, u64 n, u64 k) {
  limb (* c)[S1_W], g = 0;
  u64 J = MIN(k, n - k), i, t, l;
  sz m = 1;
  int hi = n - k < k;
  TMP_DECL;
  TMP_MARK;
  c = (limb (*)[S1_W]) TMP_LIMBS((J + 1) * S1_W);
  an_zero(c[0], (J + 1) * S1_W);
  st_need();
  Fi(J + 1, c[i][0] = s1_row(i, hi));
  for (i = S1_U64; i < n; i++) {
    t = MIN(J, i + 1);  l = J + i + 1 > n ? J + i + 1 - n : 1;
    switch (m) {
    case 1: g = row(c, l, t, i, hi, 1);  break;
    case 2: g = row(c, l, t, i, hi, 2);  break;
    case 3: g = row(c, l, t, i, hi, 3);  break;
    default: g = row(c, l, t, i, hi, m);
    }
    m += g != 0;
  }
  z_setmag(r, c[J], an_norm(c[J], m), 0);
  TMP_FREE;
}
#endif

void az_stirling1_u64(az_ptr r, uint64_t n, uint64_t k) {
  u64 N = n - 1, K = k - 1, J;
  int hi;
  if (k > n || !k) { az_set_u64(r, k == n);  return; }
  if (k == n) { az_set_u64(r, 1);  return; }
  if (n <= S1_U64) st_get(r, st1, n, k);
  else if (k == 1) az_fac_u64(r, n - 1);
  else if (k + 1 == n) pair(r, n);
#if ARB_Q1
  else if (n <= S1_TINY) s1_tiny(r, n, k);
  else if (n <= S1_SMALL) s1_dp(r, n, k);
#endif
  else if (n - k <= EUL_D || EUL_S1 * (n - k) <= 2 * n) eul(r, n, n - k, 1);
  else {
    hi = N - K <= K;  J = hi ? N - K : K;
    if (!hi && J <= BS_J) bs_dot(r, 1, N + 1, (sz) J);
#if ARB_Q1
    else if (n <= S1_DP) s1_dp(r, n, k);
#endif
    else kr_dot(r, 1, N + 1, J, hi);
  }
  if ((n - k) & 1) az_neg(r, r);
}

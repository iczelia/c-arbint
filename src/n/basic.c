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
#include "sys/cpu.h"

limb an_add_n_c(lp r, clp a, clp b, sz n) {
  limb c = 0;
  sz i;
  Fi(n,
    limb x = a[i], s = x + b[i], t = s + c;
    c = (s < x) | (t < s);  r[i] = t);
  return c;
}

limb an_sub_n_c(lp r, clp a, clp b, sz n) {
  limb c = 0;
  sz i;
  Fi(n,
    limb x = a[i], y = b[i], d = x - y, t = d - c;
    c = (x < y) | (d < c);  r[i] = t);
  return c;
}

limb an_sumdiff_n_c(lp s, lp d, clp a, clp b, sz n) {
  limb c, w;
  if (d == a) { c = an_add_n(s, a, b, n);  w = an_sub_n(d, a, b, n); }
  else { w = an_sub_n(d, a, b, n);  c = an_add_n(s, a, b, n); }
  return 2 * c + w;
}

limb an_mul_1_c(lp r, clp a, sz n, limb b) {
  limb c = 0, h, l;
  sz i;
  Fi(n, UMUL(h, l, a[i], b);  l += c;  c = h + (l < c);  r[i] = l);
  return c;
}

limb an_addmul_1_c(lp r, clp a, sz n, limb b) {
  limb c = 0, h, l, x;
  sz i;
  Fi(n,
    UMUL(h, l, a[i], b);  l += c;  h += l < c;
    x = r[i];  l += x;  c = h + (l < x);  r[i] = l);
  return c;
}

limb an_submul_1_c(lp r, clp a, sz n, limb b) {
  limb c = 0, h, l, x;
  sz i;
  Fi(n,
    UMUL(h, l, a[i], b);  l += c;  h += l < c;
    x = r[i];  c = h + (x < l);  r[i] = x - l);
  return c;
}

limb an_lshift_c(lp r, clp a, sz n, unsigned s) {
  limb hi = a[n - 1], out = hi >> (LB - s);
  sz i;
  for (i = n - 1; i > 0; i--) {
    limb lo = a[i - 1];
    r[i] = (hi << s) | (lo >> (LB - s));
    hi = lo;
  }
  r[0] = hi << s;
  return out;
}

limb an_rshift_c(lp r, clp a, sz n, unsigned s) {
  limb lo = a[0], out = lo << (LB - s);
  sz i;
  for (i = 0; i + 1 < n; i++) {
    limb hi = a[i + 1];
    r[i] = (lo >> s) | (hi << (LB - s));
    lo = hi;
  }
  r[n - 1] = lo >> s;
  return out;
}

void an_mul_bc_c(lp r, clp a, sz an, clp b, sz bn) {
  sz j;
  r[an] = an_mul_1(r, a, an, b[0]);
  for (j = 1; j < bn; j++) r[an + j] = an_addmul_1(r + j, a, an, b[j]);
}

void an_sqr_bc_c(lp r, clp a, sz n) {
  limb h, l, c;
  sz i;
  if (n == 1) { UMUL(r[1], r[0], a[0], a[0]);  return; }
  r[n] = an_mul_1(r + 1, a + 1, n - 1, a[0]);
  r[0] = 0;
  for (i = 1; i + 1 < n; i++)
    r[n + i] = an_addmul_1(r + 2 * i + 1, a + i + 1, n - i - 1, a[i]);
  r[2 * n - 1] = an_lshift(r + 1, r + 1, 2 * n - 2, 1);
  c = 0;
  Fi(n,
    limb x0 = r[2 * i], x1 = r[2 * i + 1];
    UMUL(h, l, a[i], a[i]);
    l += c;  h += l < c;
    x0 += l;  h += x0 < l;
    x1 += h;  c = x1 < h;
    r[2 * i] = x0;  r[2 * i + 1] = x1);
}

static limb divrem_1_chain(lp q, clp a, sz n, limb d) {
  int s = arb_clz(d);
  limb di, r = 0, x;
  sz i;
  if (!n) return 0;
  d <<= s;  di = arb_inv(d);
  i = n;
  if (!s) {
    x = a[n - 1];
    if (x >= d) { r = x - d;  if (q) q[n - 1] = 1; }
    else { r = x;  if (q) q[n - 1] = 0; }
    i = n - 1;
    while (i--) {
      limb qq;
      DIV21(qq, r, r, a[i], d, di);
      if (q) q[i] = qq;
    }
    return r;
  }
  r = a[n - 1] >> (LB - s);
  while (i--) {
    limb qq;
    x = (a[i] << s) | (i ? a[i - 1] >> (LB - s) : 0);
    DIV21(qq, r, r, x, d, di);
    if (q) q[i] = qq;
  }
  return r >> s;
}

static INLINE limb mulmod_n(limb x, limb b, limb dn, limb di) {
  limb h, l, q, r;
  UMUL(h, l, x, b);
  DIV21(q, r, h, l, dn, di);
  (void) q;
  return r;
}

void an_mod1_init(an_mod1 * m, limb d, int k) {
  limb dn, di, x[10];
  int s = arb_clz(d), i;
  m->d = d;  m->s = s;  m->k = k;
  m->dn = dn = d << s;
  m->di = di = arb_inv(dn);
  m->b[0] = 1;
  if (k < 1) return;
  x[1] = -dn;
  if (s) x[1] *= (di >> (LB - s)) | ((limb) 1 << s);
  if (x[1] >= dn) x[1] -= dn;
  m->b[1] = x[1] >> s;
  if (k >= 2) { x[2] = mulmod_n(x[1], m->b[1], dn, di);  m->b[2] = x[2] >> s; }
  if (k >= 3) { x[3] = mulmod_n(x[2], m->b[1], dn, di);  m->b[3] = x[3] >> s; }
  if (k >= 4) { x[4] = mulmod_n(x[2], m->b[2], dn, di);  m->b[4] = x[4] >> s; }
  for (i = 5; i <= k && i <= 8; i++) {
    x[i] = mulmod_n(x[4], m->b[i - 4], dn, di);  m->b[i] = x[i] >> s;
  }
  if (k >= 9) m->b[9] = mulmod_n(x[5], m->b[4], dn, di) >> s;
}

ARB_TLS an_mod1 an_mod1_last;

const an_mod1 * an_mod1_get(limb d, int k) {
  an_mod1 * m = &an_mod1_last;
  if (m->d != d || m->k < k) an_mod1_init(m, d, k);
  return m;
}

static ARB_TLS limb mod1_seen;

const an_mod1 * an_mod1_seen(limb d) {
  if (mod1_seen == d) return an_mod1_get(d, 0);
  mod1_seen = d;
  return NULL;
}

void an_mod1_fold(const an_mod1 * m, clp a, sz k, limb * rh, limb * rl) {
  limb h, l, ph, pl, ch, cl;
  sz i;
  if (!k) return;
  UMUL(ph, pl, *rl, m->b[k]);
  UMUL(ch, cl, *rh, m->b[k + 1]);
  ADD2(ph, pl, ph, pl, ch, cl);
  l = a[0];
  pl += l;  ph += pl < l;
  for (i = 1; i < k; i++) {
    UMUL(h, l, a[i], m->b[i]);
    ADD2(ph, pl, ph, pl, h, l);
  }
  *rh = ph;  *rl = pl;
}

static void fold4(const an_mod1 * m, clp a, sz n, limb * rh, limb * rl) {
  limb h = *rh, l = *rl, ph, pl, ch, cl;
  limb b1 = m->b[1], b2 = m->b[2], b3 = m->b[3], b4 = m->b[4], b5 = m->b[5];
  sz i;
  for (i = n; i >= 4;) {
    i -= 4;
    UMUL(ph, pl, a[i + 1], b1);
    pl += a[i];  ph += pl < a[i];
    UMUL(ch, cl, a[i + 2], b2);
    ADD2(ph, pl, ph, pl, ch, cl);
    UMUL(ch, cl, a[i + 3], b3);
    ADD2(ph, pl, ph, pl, ch, cl);
    UMUL(ch, cl, l, b4);
    ADD2(ph, pl, ph, pl, ch, cl);
    UMUL(h, l, h, b5);
    ADD2(h, l, h, l, ph, pl);
  }
  *rh = h;  *rl = l;
}

static INLINE limb mulmod1(const an_mod1 * m, limb x, limb y, limb c) {
  limb h, l, q, r;
  int s = m->s;
  UMUL(h, l, x, y);
  l += c;  h += l < c;
  if (s) { h = (h << s) | (l >> (LB - s));  l <<= s; }
  DIV21(q, r, h, l, m->dn, m->di);
  (void) q;
  return r >> s;
}

limb an_mod1_join(const an_mod1 * m, sz len, const limb * r) {
  limb p = m->b[1], x;
  sz i, e;
  for (e = len, i = 0; e >> 1; e >>= 1) i++;
  while (i--) {
    p = mulmod1(m, p, p, 0);
    if (len >> i & 1) p = mulmod1(m, p, m->b[1], 0);
  }
  x = mulmod1(m, 0, 0, r[3]);
  x = mulmod1(m, x, p, r[2]);
  x = mulmod1(m, x, p, r[1]);
  return mulmod1(m, x, p, r[0]);
}

limb an_mod_1_par(clp a, sz n, const an_mod1 * m) {
  limb dn = m->dn, di = m->di, r[4] = { 0, 0, 0, 0 }, q;
  sz len = n / 4, i;
  clp a3 = a + 3 * len;
  for (i = n - 3 * len; i > len; i--) DIV21(q, r[3], r[3], a3[i - 1], dn, di);
  for (i = len; i--; ) {
    DIV21(q, r[0], r[0], a[i], dn, di);
    DIV21(q, r[1], r[1], a[len + i], dn, di);
    DIV21(q, r[2], r[2], a[2 * len + i], dn, di);
    DIV21(q, r[3], r[3], a3[i], dn, di);
  }
  (void) q;
  return an_mod1_join(m, len, r);
}

limb an_mod_1_c(clp a, sz n, limb d) {
  an_mod1 m;
  limb rh = 0, rl = 0;
  sz k;
  if (d > LMAX / 8 && n >= AN_MOD1_PAR) {
    an_mod1_init(&m, d, 1);
    return an_mod_1_par(a, n, &m);
  }
  if (n < 8 || d > LMAX / 8) return divrem_1_chain(NULL, a, n, d);
  an_mod1_init(&m, d, 5);
  k = n & 3;
  an_mod1_fold(&m, a + n - k, k, &rh, &rl);
  fold4(&m, a, n - k, &rh, &rl);
  return an_mod1_reduce(&m, rh, rl);
}

#define XL(j) (s ? (a[j] << s) | ((j) ? a[(j) - 1] >> (LB - s) : 0) : a[j])

static NOINLINE void carry_into(lp q, sz k) { while (!++q[k]) k++; }

static limb divrem_1n(lp q, clp a, sz n, limb u1, limb d, limb di, int s) {
  limb b2 = -d * di, u0, u2, q0, q1, q2, qh, p0, p1, t, cy;
  sz j;
  if (n == 1) { limb x = XL(0);  DIV21(q[0], u1, u1, x, d, di);  return u1; }
  UMUL(q1, q0, di, u1);
  UMUL(p1, p0, b2, u1);
  qh = q1 + u1;
  u0 = XL(n - 1);
  t = XL(n - 2);
  ADD_MSS(u2, u1, u0, u0, t, p1, p0);
  for (j = n - 2; j-- > 0;) {
    limb x = XL(j);
    UMUL(p1, t, u1, di);
    u0 += u2 & b2;  cy = u0 < (u2 & b2);
    u0 -= (-cy) & d;
    q1 = (u2 & di) + u1;  q2 = -u2 + (q1 < u1);
    q1 += q0;  q2 += q1 < q0;
    q0 = t;
    p1 += cy;  q1 += p1;  q2 += q1 < p1;
    UMUL(p1, p0, u1, b2);
    qh += q2;
    if (UNLIKELY(qh < q2)) carry_into(q, j + 3);
    q[j + 2] = qh;  qh = q1;
    ADD_MSS(u2, u1, u0, u0, x, p1, p0);
  }
  q1 = u2 != 0;
  u1 -= (-q1) & d;
  t = u1 >= d;  q1 += t;  u1 -= (-t) & d;
  DIV21(t, u0, u1, u0, d, di);
  q0 += t;  q1 += q0 < t;
  qh += q1;
  if (UNLIKELY(qh < q1)) carry_into(q, 2);
  q[1] = qh;  q[0] = q0;
  return u0;
}

limb an_divrem_1_c(lp q, clp a, sz n, limb d) {
  int s;
  limb dn, r;
  if (!q) return an_mod_1_c(a, n, d);
  if (n < 4) return divrem_1_chain(q, a, n, d);
  s = arb_clz(d);  dn = d << s;
  if (!s) {
    r = a[n - 1];  q[n - 1] = r >= dn;  r -= (-q[n - 1]) & dn;
    return divrem_1n(q, a, n - 1, r, dn, arb_inv(dn), 0);
  }
  r = divrem_1n(q, a, n, a[n - 1] >> (LB - s), dn, arb_inv(dn), s);
  return r >> s;
}

static limb st_add_n(lp r, clp a, clp b, sz n) {
  an_init();  return an_k.add_n(r, a, b, n);
}

static limb st_sub_n(lp r, clp a, clp b, sz n) {
  an_init();  return an_k.sub_n(r, a, b, n);
}

static limb st_mul_1(lp r, clp a, sz n, limb b) {
  an_init();  return an_k.mul_1(r, a, n, b);
}

static limb st_addmul_1(lp r, clp a, sz n, limb b) {
  an_init();  return an_k.addmul_1(r, a, n, b);
}

static limb st_submul_1(lp r, clp a, sz n, limb b) {
  an_init();  return an_k.submul_1(r, a, n, b);
}

static limb st_lshift(lp r, clp a, sz n, unsigned s) {
  an_init();  return an_k.lshift(r, a, n, s);
}

static limb st_rshift(lp r, clp a, sz n, unsigned s) {
  an_init();  return an_k.rshift(r, a, n, s);
}

static void st_mul_bc(lp r, clp a, sz an, clp b, sz bn) {
  an_init();  an_k.mul_bc(r, a, an, b, bn);
}

static void st_sqr_bc(lp r, clp a, sz n) { an_init();  an_k.sqr_bc(r, a, n); }
static limb st_divrem_1(lp q, clp a, sz n, limb d) {
  an_init();  return an_k.divrem_1(q, a, n, d);
}

static limb st_mod_1(clp a, sz n, limb d) {
  an_init();  return an_k.mod_1(a, n, d);
}

static void st_mul_big(lp r, clp a, sz an, clp b, sz bn) {
  an_init();  an_k.mul_big(r, a, an, b, bn);
}

static void st_sqr_big(lp r, clp a, sz n) { an_init();  an_k.sqr_big(r, a, n); }
static void st_mul_wrap(lp r, sz m, clp a, sz an, clp b, sz bn) {
  an_init();  an_k.mul_wrap(r, m, a, an, b, bn);
}

static sz st_wrap_size(sz n) { an_init();  return an_k.wrap_size(n); }
static void st_bdiv_rows(lp q, lp t, sz qn, clp d, sz dn, limb dm) {
  an_init();  an_k.bdiv_rows(q, t, qn, d, dn, dm);
}

static void st_redc(lp r, lp t, clp m, sz n, limb minv) {
  an_init();  an_k.redc(r, t, m, n, minv);
}

static void st_redcl(lp r, lp t, clp m, sz n, limb minv) {
  an_init();  an_k.redcl(r, t, m, n, minv);
}

static void st_powm_odd(lp r, clp b, sz bn, clp e, sz en, clp m, sz mn) {
  an_init();  an_k.powm_odd(r, b, bn, e, en, m, mn);
}

static void st_mmul(lp r, clp a, clp b, clp m, sz n, limb minv, lp t) {
  an_init();  an_k.mmul(r, a, b, m, n, minv, t);
}

static void st_mat22(lp r, clp a, lp b, sz n, const limb * u) {
  an_init();  an_k.mat22(r, a, b, n, u);
}

static void st_mat22a(lp r, clp a, lp b, sz n, const limb * u) {
  an_init();  an_k.mat22a(r, a, b, n, u);
}

static sz st_popcount(clp a, sz n) { an_init();  return an_k.popcount(a, n); }
static sz st_hamdist(clp a, clp b, sz n) {
  an_init();  return an_k.hamdist(a, b, n);
}

static void st_logic(lp r, clp a, clp b, sz n, int op) {
  an_init();  an_k.logic(r, a, b, n, op);
}

static void st_copy(lp r, clp a, sz n) { an_init();  an_k.copy(r, a, n); }
static int st_cmp(clp a, clp b, sz n) { an_init();  return an_k.cmp(a, b, n); }
static limb st_sumdiff_n(lp s, lp d, clp a, clp b, sz n) {
  an_init();  return an_k.sumdiff_n(s, d, a, b, n);
}

static void st_msum(u64 * r, const u64 * p, const u64 * c, sz np, u64 e,
                    sz m, int bell, const u32 * fa, u64 * t) {
  an_init();  an_k.msum(r, p, c, np, e, m, bell, fa, t);
}
static void st_mul_tab(lp r, clp a, sz an, clp b, sz bn) {
  an_init();  an_mul(r, a, an, b, bn);
}

static void st_sqr_tab(lp r, clp a, sz n) { an_init();  an_sqr(r, a, n); }

#define ST4(f) f, f, f, f
an_kern an_k = {
  st_add_n, st_sub_n, st_mul_1, st_addmul_1, st_submul_1, st_lshift, st_rshift,
  st_mul_bc, st_sqr_bc, st_divrem_1, st_mod_1, st_mul_big, st_sqr_big,
  st_mul_wrap, st_wrap_size, st_bdiv_rows, st_redc, st_redcl, st_powm_odd,
  st_mmul, st_mat22, st_mat22a, st_popcount, st_hamdist, st_logic, st_copy,
  st_cmp, st_sumdiff_n, st_msum, 24, 80, 200, 1800, 32, 100, 300, 1400, 14,
  3000, 6000, 50, 150, 100, 90, 200, 5, 8, 3, 32, 100, 48, 24, 120, 4, 600,
  1000, -1,
  { ST4(ST4(st_mul_tab)), st_mul_tab },
  { ST4(ST4(st_sqr_tab)), ST4(st_sqr_tab), ST4(st_sqr_tab), ST4(st_sqr_tab),
    st_sqr_tab, st_sqr_tab, st_sqr_tab }
};
#undef ST4
typedef char an_st_tab_size[AN_MUL_TAB == 16 && AN_SQR_TAB == 30 ? 1 : -1];

void an_kern_generic(an_kern * k) {
  k->add_n = an_add_n_c;  k->sub_n = an_sub_n_c;
  k->mul_1 = an_mul_1_c;  k->addmul_1 = an_addmul_1_c;
  k->submul_1 = an_submul_1_c;
  k->lshift = an_lshift_c;  k->rshift = an_rshift_c;
  k->mul_bc = an_mul_bc_c;  k->sqr_bc = an_sqr_bc_c;
  k->divrem_1 = an_divrem_1_c;  k->mod_1 = an_mod_1_c;
  k->mul_big = an_mul_ssa;  k->sqr_big = an_sqr_ssa;
  k->mul_wrap = an_mul_wrap_ssa;  k->wrap_size = an_wrap_size_ssa;
  k->bdiv_rows = an_bdiv_rows_c;  k->redc = an_redc_c;  k->redcl = an_redcl_c;
  k->powm_odd = an_powm_odd_c;  k->mmul = an_mmul_c;
  k->mat22 = an_mat22_c;  k->mat22a = an_mat22a_c;
  k->popcount = an_popcount_c;  k->hamdist = an_hamdist_c;
  k->logic = an_logic_c;
  k->copy = an_copy_c;  k->cmp = an_cmp_c;  k->sumdiff_n = an_sumdiff_n_c;
  k->msum = an_msum_c;
  k->mul2 = 24;  k->mul3 = 80;  k->mul4 = 200;  k->mulfft = 1800;
  k->sqr2 = 32;  k->sqr3 = 100;  k->sqr4 = 300;  k->sqrfft = 1400;
  k->div_dc = 14;  k->div_mu = 3000;  k->div_muh = 6000;  k->divq_sb = 50;
  k->inv_newton = 150;
  k->gcd_dc = 100;  k->gcdext_dc = 90;  k->sqrt_dc = 200;  k->sqrt_root = 5;
  k->sqrt_appr = 8;
  k->divq_appr = 3;  k->str_dc = 32;
  k->redc_n = 100;  k->redc_wrap = 48;  k->aors_mid = 0;  k->bdiv_dc = 120;
  k->sb_comp = 4;
  k->mul8 = 600;  k->sqr8 = 1000;
  k->tier = CPU_GENERIC;
}

static int inited;

void an_init(void) {
  an_kern k;
  int t;
  sz i;
  if (inited) return;
  t = arb_cpu_tier();
  memset(&k, 0, sizeof k);
  an_kern_generic(&k);
#if ARB_X64
  if (t >= CPU_X64) an_kern_x64(&k);
#endif
#if defined(ARB_HAVE_AVX2)
  if (t >= CPU_AVX2) an_kern_avx2(&k);
#endif
#if defined(ARB_HAVE_AVX512)
  if (t >= CPU_AVX512) an_kern_avx512(&k);
#endif
  for (i = 1; i <= AN_MUL_TAB; i++)
    if (i >= k.mul2) k.mul_tab[i] = an_mul_any;
    else if (!k.mul_tab[i]) k.mul_tab[i] = k.mul_bc;
  for (i = 1; i <= AN_SQR_TAB; i++)
    if (i >= k.sqr2) k.sqr_tab[i] = an_sqr_any;
    else if (!k.sqr_tab[i]) k.sqr_tab[i] = k.sqr_bc;
  k.mul_tab[0] = k.mul_tab[1];  k.sqr_tab[0] = k.sqr_tab[1];
  k.tier = t;
  an_k = k;
  inited = 1;
}

#if ARB_GNU
__attribute__((__constructor__)) static void an_ctor(void) { an_init(); }
#endif

const char * an_kern_name(void) {
  an_init();
  return arb_cpu_tier_name(an_k.tier);
}

const char * az_kernels(void) { return an_kern_name(); }

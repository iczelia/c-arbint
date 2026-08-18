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

limb an_mod_1_c(clp a, sz n, limb d) {
  return divrem_1_chain(NULL, a, n, d);
}

limb an_divrem_1_c(lp q, clp a, sz n, limb d) {
  return divrem_1_chain(q, a, n, d);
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

static void st_mul_tab(lp r, clp a, sz an, clp b, sz bn) {
  an_init();  an_mul(r, a, an, b, bn);
}

static void st_sqr_tab(lp r, clp a, sz n) { an_init();  an_sqr(r, a, n); }

#define ST4(f) f, f, f, f
an_kern an_k = {
  st_add_n, st_sub_n, st_mul_1, st_addmul_1, st_submul_1, st_lshift,
  st_rshift, st_mul_bc, st_sqr_bc, st_divrem_1, st_mod_1, st_mul_big,
  st_sqr_big, st_mul_wrap, st_wrap_size, st_bdiv_rows, st_redc, st_redcl,
  st_powm_odd, st_mmul, st_mat22, st_mat22a, st_popcount, st_hamdist,
  st_logic, st_copy, st_cmp, st_sumdiff_n, 24, 80, 200, 1800, 32, 100, 300,
  1400, 14, 3000, 6000, 50, 150, 100, 90, 200, 5, 8, 3, 32, 100, 48, 120, 4,
  -1,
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
  k->mul2 = 24;  k->mul3 = 80;  k->mul4 = 200;  k->mulfft = 1800;
  k->sqr2 = 32;  k->sqr3 = 100;  k->sqr4 = 300;  k->sqrfft = 1400;
  k->div_dc = 14;  k->div_mu = 3000;  k->div_muh = 6000;  k->divq_sb = 50;
  k->inv_newton = 150;
  k->gcd_dc = 100;  k->gcdext_dc = 90;  k->sqrt_dc = 200;  k->sqrt_root = 5;
  k->sqrt_appr = 8;
  k->divq_appr = 3;  k->str_dc = 32;
  k->redc_n = 100;  k->redc_wrap = 48;  k->bdiv_dc = 120;
  k->sb_comp = 4;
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

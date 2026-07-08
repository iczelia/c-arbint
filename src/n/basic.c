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

static void st_copy(lp r, clp a, sz n) { an_init();  an_k.copy(r, a, n); }
static int st_cmp(clp a, clp b, sz n) { an_init();  return an_k.cmp(a, b, n); }

an_kern an_k = {
  st_add_n, st_sub_n, st_mul_1, st_addmul_1, st_submul_1, st_lshift,
  st_rshift, st_copy, st_cmp,
  -1
};

void an_kern_generic(an_kern * k) {
  k->add_n = an_add_n_c;  k->sub_n = an_sub_n_c;
  k->mul_1 = an_mul_1_c;  k->addmul_1 = an_addmul_1_c;
  k->submul_1 = an_submul_1_c;
  k->lshift = an_lshift_c;  k->rshift = an_rshift_c;
  k->copy = an_copy_c;  k->cmp = an_cmp_c;
  k->tier = CPU_GENERIC;
}

static int inited;

void an_init(void) {
  an_kern k;
  int t;
  if (inited) return;
  t = arb_cpu_tier();
  memset(&k, 0, sizeof k);
  an_kern_generic(&k);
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

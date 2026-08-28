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

#include "t_harness.h"
#include "n/n.h"

static az_rand_t g;

static void fill(lp p, sz n) {
  sz i;
  uint64_t m = az_rand_u64(&g) % 4;
  Fi(n,
    p[i] = (limb) az_rand_u64(&g);
    if (m == 1) p[i] = LMAX;
    else if (m == 2 && (az_rand_u64(&g) & 3)) p[i] = 0;
    else if (m == 3) p[i] = az_rand_u64(&g) & 1 ? LMAX : 0);
}

int main(void) {
  uint64_t iters = t_env("ARB_ITERS", 400), it;
  sz maxn = (sz) t_env("ARB_BIG", 6000);
  az_rand_init(&g, t_env("ARB_SEED", 7));
  an_init();
  for (it = 0; it < iters; it++) {
    sz n = 1 + (sz) (az_rand_u64(&g) % (it % 10 == 0 ? (uint64_t) maxn : 70));
    sz m = 1 + (sz) (az_rand_u64(&g) % (uint64_t) n);
    lp a = malloc((size_t) ((n + 1) * 11 + 32) * sizeof (limb)), b = a + n + 1;
    lp r1 = b + n + 1, r2 = r1 + 2 * n + 2, r3 = r2 + 2 * n + 2;
    limb l = (limb) az_rand_u64(&g), c1, c2;
    unsigned s = 1 + (unsigned) (az_rand_u64(&g) % (LB - 1));
    fill(a, n);  fill(b, n);
    if (!a[n - 1]) a[n - 1] = 1;
    if (!b[m - 1]) b[m - 1] = 1;

    c1 = an_add_n(r1, a, b, n);  c2 = an_add_n_c(r2, a, b, n);
    CHECK(c1 == c2 && !memcmp(r1, r2, n * sizeof (limb)));
    c1 = an_sub_n(r1, a, b, n);  c2 = an_sub_n_c(r2, a, b, n);
    CHECK(c1 == c2 && !memcmp(r1, r2, n * sizeof (limb)));
    c1 = an_mul_1(r1, a, n, l);  c2 = an_mul_1_c(r2, a, n, l);
    CHECK(c1 == c2 && !memcmp(r1, r2, n * sizeof (limb)));
    memcpy(r1, b, n * sizeof (limb));  memcpy(r2, b, n * sizeof (limb));
    c1 = an_addmul_1(r1, a, n, l);  c2 = an_addmul_1_c(r2, a, n, l);
    CHECK(c1 == c2 && !memcmp(r1, r2, n * sizeof (limb)));
    memcpy(r1, b, n * sizeof (limb));  memcpy(r2, b, n * sizeof (limb));
    c1 = an_submul_1(r1, a, n, l);  c2 = an_submul_1_c(r2, a, n, l);
    CHECK(c1 == c2 && !memcmp(r1, r2, n * sizeof (limb)));
    c1 = an_lshift(r1, a, n, s);  c2 = an_lshift_c(r2, a, n, s);
    CHECK(c1 == c2 && !memcmp(r1, r2, n * sizeof (limb)));
    c1 = an_rshift(r1, a, n, s);  c2 = an_rshift_c(r2, a, n, s);
    CHECK(c1 == c2 && !memcmp(r1, r2, n * sizeof (limb)));
    if (l) {
      c1 = an_divrem_1(r1, a, n, l);  c2 = an_divrem_1_c(r2, a, n, l);
      CHECK(c1 == c2 && !memcmp(r1, r2, n * sizeof (limb)));
      CHECK(an_mod_1(a, n, l) == c2);
    }
    { limb dl = l >> (az_rand_u64(&g) % LB);
      sz j;
      if (!dl) dl = 1 + (l & 7);
      for (j = 1; j <= n && j <= 40; j++) {
        c2 = an_divrem_1_c(r2, a, j, dl);
        CHECK_MSG(an_mod_1(a, j, dl) == c2, "mod_1 kept %zu", (size_t) j);
        c1 = an_divrem_1(r1, a, j, dl);
        CHECK_MSG(c1 == c2 && !memcmp(r1, r2, j * sizeof (limb)), "divrem_1 kept %zu", (size_t) j);
      }
    }
    if (n >= 2) {
      sz j;
      for (j = 1; j <= n / 2 && j <= 40; j++) {
        lp mm = b, t1 = r1, t2 = r2, t3 = r3;
        limb mi, cy;
        mm[0] |= 1;
        if (!mm[j - 1]) mm[j - 1] = 1;
        mi = -arb_binv(mm[0]);
        memcpy(t1, a, 2 * j * sizeof (limb));
        if (an_cmp(t1 + j, mm, j) >= 0) t1[2 * j - 1] = 0;
        if (an_cmp(t1 + j, mm, j) >= 0) an_zero(t1 + j, j);
        memcpy(t2, t1, 2 * j * sizeof (limb));
        an_redc(t3, t1, mm, j, mi);
        an_redc_c(t3 + j, t2, mm, j, mi);
        CHECK_MSG(!memcmp(t3, t3 + j, j * sizeof (limb)) && an_cmp(t3, mm, j) < 0, "redc %zu", (size_t) j);
        memcpy(t1, a, 2 * j * sizeof (limb));
        memcpy(t2, a, 2 * j * sizeof (limb));
        an_redcl(t3, t1, mm, j, mi);
        an_redc_c(t3 + j, t2, mm, j, mi);
        cy = 0;
        if (an_cmp(t3, t3 + j, j)) cy = an_sub_n(t3, t3, mm, j);
        CHECK_MSG(!cy && !memcmp(t3, t3 + j, j * sizeof (limb)), "redcl %zu", (size_t) j);
        { lp x = r3 + 2 * n + 2, y = x + j, w = y + j;
          memcpy(x, a, j * sizeof (limb));  memcpy(y, a + n - j, j * sizeof (limb));
          if (an_cmp(x, mm, j) >= 0) an_sub_n(x, x, mm, j);
          if (an_cmp(y, mm, j) >= 0) an_sub_n(y, y, mm, j);
          an_mul_bc_c(t2, x, j, y, j);  an_redc_c(t3 + j, t2, mm, j, mi);
          an_mmul(t3, x, y, mm, j, mi, w);
          CHECK_MSG(!memcmp(t3, t3 + j, j * sizeof (limb)), "mmul %zu", (size_t) j);
          an_mmul(x, x, y, mm, j, mi, w);
          CHECK_MSG(!memcmp(x, t3 + j, j * sizeof (limb)), "mmul r = a %zu", (size_t) j);
          an_mul_bc_c(t2, y, j, y, j);  an_redc_c(t3 + j, t2, mm, j, mi);
          an_mmul(y, y, y, mm, j, mi, w);
          CHECK_MSG(!memcmp(y, t3 + j, j * sizeof (limb)), "mmul square %zu", (size_t) j);
        }
      }
    }
    if (n <= 800) {
      an_k.mul_bc(r1, a, n, b, m);
      an_mul_bc_c(r2, a, n, b, m);
      CHECK_MSG(!memcmp(r1, r2, (n + m) * sizeof (limb)), "mul_bc %zu x %zu", (size_t) n, (size_t) m);
      an_k.sqr_bc(r1, a, n);
      an_mul_bc_c(r2, a, n, a, n);
      CHECK_MSG(!memcmp(r1, r2, 2 * n * sizeof (limb)), "sqr_bc %zu", (size_t) n);
    }
    an_mul(r1, a, n, b, m);
    an_mul_bc_c(r2, a, n, b, m);
    CHECK_MSG(!memcmp(r1, r2, (n + m) * sizeof (limb)), "mul %zu x %zu", (size_t) n, (size_t) m);
    an_sqr(r1, a, n);
    an_mul_bc_c(r2, a, n, a, n);
    CHECK_MSG(!memcmp(r1, r2, 2 * n * sizeof (limb)), "sqr %zu", (size_t) n);
    { sz w = an_wrap_size(n), wc = an_wrap_size_c(n), wi, an2 = n, j, k;
      lp f = r3 + 2 * n + 2, a2 = f + 2 * n + 16;
      an_copy(a2, a, n);
      if (it & 1) Fj(n, a2[j] = LMAX);
      if (it & 2) an2 = n - (sz) (az_rand_u64(&g) % (uint64_t) (n / 4 + 1));
      Fk(2,
        wi = k ? wc : w;
        if (wi && an2 > 0 && wi < 2 * n) {
          an_mul_bc_c(r2, a2, an2, b, m);
          an_zero(f, wi);
          an_copy(f, r2, MIN(an2 + m, wi));
          if (an2 + m > wi) {
            c1 = an_add_n(f, f, r2 + wi, an2 + m - wi);
            if (an_add_1(f + an2 + m - wi, f + an2 + m - wi, 2 * wi - an2 - m, c1)) an_add_1(f, f, wi, 1);
          }
          for (j = 0; j < wi && f[j] == LMAX; j++) ;
          if (j == wi) an_zero(f, wi);
          if (k) an_mul_wrap_c(r1, wi, a2, an2, b, m);  else an_mul_wrap(r1, wi, a2, an2, b, m);
          CHECK_MSG(!memcmp(r1, f, wi * sizeof (limb)), "mul_wrap%s %zu %zu x %zu", k ? "_c" : "", (size_t) wi, (size_t) an2, (size_t) m);
          if (k) an_mul_wrap_c(r1, wi, a2, an2, a2, an2);  else an_mul_wrap(r1, wi, a2, an2, a2, an2);
          an_mul_bc_c(r2, a2, an2, a2, an2);
          an_zero(f, wi);
          an_copy(f, r2, MIN(2 * an2, wi));
          if (2 * an2 > wi) {
            c1 = an_add_n(f, f, r2 + wi, 2 * an2 - wi);
            if (an_add_1(f + 2 * an2 - wi, f + 2 * an2 - wi, 2 * wi - 2 * an2, c1)) an_add_1(f, f, wi, 1);
          }
          for (j = 0; j < wi && f[j] == LMAX; j++) ;
          if (j == wi) an_zero(f, wi);
          CHECK_MSG(!memcmp(r1, f, wi * sizeof (limb)), "sqr_wrap%s %zu %zu", k ? "_c" : "", (size_t) wi, (size_t) an2);
        });
    }
    an_mul_bc_c(r2, a, n, b, n);
    an_mullo(r1, a, b, n);
    CHECK_MSG(!memcmp(r1, r2, n * sizeof (limb)), "mullo %zu", (size_t) n);
    an_copy(r1, a, n);  an_mullo(r1, r1, b, n);
    CHECK_MSG(!memcmp(r1, r2, n * sizeof (limb)), "mullo r = a %zu", (size_t) n);
    an_copy(r1, b, n);  an_mullo(r1, a, r1, n);
    CHECK_MSG(!memcmp(r1, r2, n * sizeof (limb)), "mullo r = b %zu", (size_t) n);
    if (n >= 2) {
      an_mul_fft(r1, a, n, b, m);
      an_mul_bc_c(r2, a, n, b, m);
      CHECK_MSG(!memcmp(r1, r2, (n + m) * sizeof (limb)), "fft %zu x %zu", (size_t) n, (size_t) m);
    }
    if (n >= 2) {
      an_k.mul_big(r1, a, n, b, m);
      an_mul_bc_c(r2, a, n, b, m);
      CHECK_MSG(!memcmp(r1, r2, (n + m) * sizeof (limb)), "mul_big %zu x %zu", (size_t) n, (size_t) m);
      an_k.sqr_big(r1, a, n);
      an_mul_bc_c(r2, a, n, a, n);
      CHECK_MSG(!memcmp(r1, r2, 2 * n * sizeof (limb)), "sqr_big %zu", (size_t) n);
      an_mul_ssa(r1, a, n, b, m);
      an_mul_bc_c(r2, a, n, b, m);
      CHECK_MSG(!memcmp(r1, r2, (n + m) * sizeof (limb)), "mul_ssa %zu x %zu", (size_t) n, (size_t) m);
      an_sqr_ssa(r1, a, n);
      an_mul_bc_c(r2, a, n, a, n);
      CHECK_MSG(!memcmp(r1, r2, 2 * n * sizeof (limb)), "sqr_ssa %zu", (size_t) n);
    }
    { sz h = n & ~(sz) 15, sq;
      for (sq = 0; h >= 32 && sq < 2; sq++) {
        clp y = sq ? a : a + n - h;
        if (!an_mul_fermat(r1, h, a, y)) break;
        an_mul_bc_c(r2, a, h, y, h);
        r3[h] = 0;
        if (an_sub_n(r3, r2, r2 + h, h)) r3[h] = an_add_1(r3, r3, h, 1);
        CHECK_MSG(!memcmp(r1, r3, (h + 1) * sizeof (limb)), "mul_fermat %zu%s", (size_t) h, sq ? " square" : "");
      }
    }
    if (n >= m) {
      sz qn = n - m + 1;
      an_tdiv_qr(r1, r3, a, n, b, m);
      if (qn >= m) an_mul(r2, r1, qn, b, m);
      else an_mul(r2, b, m, r1, qn);
      an_add(r2, r2, n + 1, r3, m);
      CHECK_MSG(!memcmp(r2, a, n * sizeof (limb)) && an_cmp(r3, b, m) < 0, "tdiv %zu / %zu", (size_t) n, (size_t) m);
    }
    if (n >= m && m >= 2) {
      sz qn = n - m + 1, i;
      lp w = malloc((size_t) (4 * n + 4) * sizeof (limb)), bn = w, qe = bn + m, t = qe + qn + 1, qa = t + n;
      limb bo;
      memcpy(bn, b, m * sizeof (limb));
      bn[m - 1] |= (limb) 1 << (LB - 1);
      an_tdiv_qr(qe, r3, a, n, bn, m);
      memcpy(t, a, n * sizeof (limb));
      qa[qn - 1] = an_div_appr(qa, t, n, bn, m);
      bo = an_sub_n(qa, qa, qe, qn);
      for (i = 1; i < qn && !qa[i]; i++);
      CHECK_MSG(!bo && i == qn && qa[0] <= AN_APPR_ERR, "div_appr %zu / %zu", (size_t) n, (size_t) m);
      free(w);
    }
    free(a);
  }
  { sz m0, j;
    lp a = malloc((size_t) 8 * 1500 * sizeof (limb)), b = a + 1500, r1 = b + 1500, r2 = r1 + 3000;
    for (m0 = 500; m0 <= 1400; m0 += 3) {
      sz w = an_wrap_size(m0);
      limb c1;
      if (!w) continue;
      fill(a, m0);  fill(b, m0);
      an_mul(r2, a, m0, b, m0);
      c1 = 0;
      if (2 * m0 > w) c1 = an_add(r2, r2, w, r2 + w, 2 * m0 - w);
      if (c1) an_add_1(r2, r2, w, 1);
      for (j = 0; j < w && r2[j] == LMAX; j++) ;
      if (j == w) an_zero(r2, w);
      an_mul_wrap(r1, w, a, m0, b, m0);
      CHECK_MSG(!memcmp(r1, r2, w * sizeof (limb)), "mul_wrap size %zu for %zu", (size_t) w, (size_t) m0);
    }
    free(a);
  }
  return t_finish("t_n");
}

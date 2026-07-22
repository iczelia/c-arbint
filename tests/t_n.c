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
    an_mul_bc_c(r2, a, n, b, n);
    an_mullo(r1, a, b, n);
    CHECK_MSG(!memcmp(r1, r2, n * sizeof (limb)), "mullo %zu", (size_t) n);
    an_copy(r1, a, n);  an_mullo(r1, r1, b, n);
    CHECK_MSG(!memcmp(r1, r2, n * sizeof (limb)), "mullo r = a %zu", (size_t) n);
    an_copy(r1, b, n);  an_mullo(r1, a, r1, n);
    CHECK_MSG(!memcmp(r1, r2, n * sizeof (limb)), "mullo r = b %zu", (size_t) n);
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
    if (n >= m) {
      sz qn = n - m + 1;
      an_tdiv_qr(r1, r3, a, n, b, m);
      if (qn >= m) an_mul(r2, r1, qn, b, m);
      else an_mul(r2, b, m, r1, qn);
      an_add(r2, r2, n + 1, r3, m);
      CHECK_MSG(!memcmp(r2, a, n * sizeof (limb)) && an_cmp(r3, b, m) < 0, "tdiv %zu / %zu", (size_t) n, (size_t) m);
    }
    free(a);
  }
  return t_finish("t_n");
}

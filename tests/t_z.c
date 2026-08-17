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

static int is(az_srcptr a, const char * s) {
  char * t = az_get_str(NULL, 10, a);
  int ok = !strcmp(t, s);
  if (!ok) fprintf(stderr, "  got %s want %s\n", t, s);
  free(t);
  return ok;
}

int main(void) {
  az_t a, b, c;
  az_inits(a, b, c, NULL);
  CHECK(az_set_str(a, "123456789012345678901234567890", 10) == 0);
  CHECK(is(a, "123456789012345678901234567890"));
  CHECK(az_set_str(b, "-0x1f", 0) == 0);
  CHECK(is(b, "-31"));
  CHECK(az_set_str(b, "12a", 10) == -1);
  az_mul(c, a, a);
  CHECK(is(c, "15241578753238836750495351562536198787501905199875019052100"));
  az_fac_u64(c, 30);
  CHECK(is(c, "265252859812191058636308480000000"));
  az_fib_u64(c, 100);
  CHECK(is(c, "354224848179261915075"));
  az_set_u64(a, 2);  az_pow_u64(c, a, 100);
  CHECK(is(c, "1267650600228229401496703205376"));
  az_sub_u64(c, c, 1);  az_set_u64(b, 3);
  CHECK(az_tdiv_u64(c, 3) == 0);
  az_set_str(a, "170141183460469231731687303715884105727", 10);
  CHECK(az_probab_prime_p(a, 25) == 1);
  az_sqrt(c, a);
  CHECK(is(c, "13043817825332782212"));
  az_clears(a, b, c, NULL);
  return t_finish("t_z");
}

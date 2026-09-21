#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t x, s, best, arg, n;
  mpz_inits(x, s, best, arg, n, NULL);
  for (mpz_set_ui(n, 1); mpz_cmp_ui(n, 1000000) < 0; mpz_add_ui(n, n, 1)) {
    mpz_set(x, n);  mpz_set_ui(s, 0);
    while (mpz_cmp_ui(x, 1) != 0) {
      if (mpz_even_p(x)) mpz_fdiv_q_2exp(x, x, 1);
      else { mpz_mul_ui(x, x, 3);  mpz_add_ui(x, x, 1); }
      mpz_add_ui(s, s, 1);
    }
    if (mpz_cmp(s, best) > 0) { mpz_set(best, s);  mpz_set(arg, n); }
  }
  gmp_printf("%Zd %Zd\n", arg, best);
  return 0;
}

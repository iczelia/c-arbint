#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t m, s, q;
  long p, i, c = 0;
  mpz_inits(m, s, q, NULL);
  for (p = 3; p < 4000; p++) {
    mpz_set_ui(q, (unsigned long) p);
    if (!mpz_probab_prime_p(q, 25)) continue;
    mpz_set_ui(m, 0);
    mpz_setbit(m, (unsigned long) p);
    mpz_sub_ui(m, m, 1);
    mpz_set_ui(s, 4);
    for (i = 0; i < p - 2; i++) {
      mpz_mul(s, s, s);
      mpz_sub_ui(s, s, 2);
      mpz_mod(s, s, m);
    }
    if (mpz_sgn(s) == 0) c++;
  }
  printf("%ld\n", c);
  return 0;
}

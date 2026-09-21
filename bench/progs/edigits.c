#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t t, s;
  unsigned long k = 0;
  mpz_init(t);  mpz_init_set_ui(s, 0);
  mpz_ui_pow_ui(t, 10, 40000);
  while (mpz_sgn(t) > 0) { mpz_add(s, s, t);  k++;  mpz_fdiv_q_ui(t, t, k); }
  printf("%lu %lu\n", mpz_fdiv_ui(s, 1000000007), k);
  return 0;
}

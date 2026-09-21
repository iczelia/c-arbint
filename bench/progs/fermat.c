#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t base, n, e, r, two;
  long i, c = 0;
  mpz_inits(base, n, e, r, NULL);
  mpz_init_set_ui(two, 2);
  mpz_ui_pow_ui(base, 10, 30);
  for (i = 0; i < 200000; i++) {
    mpz_add_ui(n, base, i);
    mpz_sub_ui(e, n, 1);
    mpz_powm(r, two, e, n);
    if (mpz_cmp_ui(r, 1) == 0) c++;
  }
  printf("%ld\n", c);
  return 0;
}

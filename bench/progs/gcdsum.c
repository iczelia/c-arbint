#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t s, g, a, b;
  long i, j;
  mpz_inits(s, g, a, b, NULL);
  for (i = 1; i < 2000; i++)
    for (j = 1; j < 2000; j++) { mpz_set_ui(a, i);  mpz_set_ui(b, j);  mpz_gcd(g, a, b);  mpz_add(s, s, g); }
  gmp_printf("%Zd\n", s);
  return 0;
}

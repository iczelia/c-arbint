#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t p, q, g;
  unsigned long k;
  mpz_init_set_ui(p, 0);  mpz_init_set_ui(q, 1);  mpz_init(g);
  for (k = 1; k < 5001; k++) {
    mpz_mul_ui(p, p, k);  mpz_add(p, p, q);
    mpz_mul_ui(q, q, k);
    mpz_gcd(g, p, q);
    mpz_divexact(p, p, g);  mpz_divexact(q, q, g);
  }
  printf("%zu %zu %lu\n", mpz_sizeinbase(p, 2), mpz_sizeinbase(q, 2), mpz_fdiv_ui(p, 1000000007));
  return 0;
}

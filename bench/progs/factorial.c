#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t r;
  unsigned long i;
  mpz_init_set_ui(r, 1);
  for (i = 1; i < 60001; i++) mpz_mul_ui(r, r, i);
  printf("%zu %lu\n", mpz_sizeinbase(r, 2), mpz_fdiv_ui(r, 1000000007));
  return 0;
}

#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t a, b, t;
  long i;
  mpz_init_set_ui(a, 0);  mpz_init_set_ui(b, 1);  mpz_init(t);
  for (i = 0; i < 300000; i++) { mpz_add(t, a, b);  mpz_swap(a, b);  mpz_swap(b, t); }
  printf("%zu %lu\n", mpz_sizeinbase(a, 2), mpz_fdiv_ui(a, 1000000007));
  return 0;
}

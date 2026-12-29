#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpq_t s, t, x;
  unsigned long k;
  int i;
  mpq_init(s);  mpq_init(t);  mpq_init(x);
  for (k = 1; k < 40001; k++) {
    mpq_set_ui(t, 1, k * k);
    mpq_add(s, s, t);
  }
  printf("%zu %zu %lu %lu\n", mpz_sizeinbase(mpq_numref(s), 2),
         mpz_sizeinbase(mpq_denref(s), 2), mpz_fdiv_ui(mpq_numref(s), 1000000007),
         mpz_fdiv_ui(mpq_denref(s), 1000000007));
  mpq_set_ui(x, 1, 1);
  for (i = 0; i < 21; i++) {
    mpq_set_ui(t, 2, 1);
    mpq_div(t, t, x);
    mpq_add(x, x, t);
    mpq_div_2exp(x, x, 1);
  }
  printf("%zu %zu %lu\n", mpz_sizeinbase(mpq_numref(x), 2),
         mpz_sizeinbase(mpq_denref(x), 2), mpz_fdiv_ui(mpq_numref(x), 1000000007));
  return 0;
}

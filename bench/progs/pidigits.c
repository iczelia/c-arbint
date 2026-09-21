#include <gmp.h>
#include <stdio.h>
int main(void) {
  mpz_t acc, den, num, t1, t2, line;
  unsigned long n = 10000, k = 0, i = 0, d, d4;
  mpz_init_set_ui(acc, 0);  mpz_init_set_ui(den, 1);  mpz_init_set_ui(num, 1);
  mpz_init(t1);  mpz_init(t2);  mpz_init_set_ui(line, 0);
  while (i < n) {
    unsigned long k2;
    k++;
    k2 = k * 2 + 1;
    mpz_addmul_ui(acc, num, 2);
    mpz_mul_ui(acc, acc, k2);
    mpz_mul_ui(den, den, k2);
    mpz_mul_ui(num, num, k);
    if (mpz_cmp(num, acc) > 0) continue;
    mpz_mul_ui(t1, num, 3);  mpz_add(t1, t1, acc);  mpz_tdiv_q(t2, t1, den);  d = mpz_get_ui(t2);
    mpz_add(t1, t1, num);  mpz_tdiv_q(t2, t1, den);  d4 = mpz_get_ui(t2);
    if (d != d4) continue;
    mpz_mul_ui(line, line, 10);  mpz_add_ui(line, line, d);
    i++;
    if (i % 10 == 0) { gmp_printf("%Zd %lu\n", line, i);  mpz_set_ui(line, 0); }
    mpz_submul_ui(acc, den, d);
    mpz_mul_ui(acc, acc, 10);
    mpz_mul_ui(num, num, 10);
  }
  return 0;
}

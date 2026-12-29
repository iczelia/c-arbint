/*  Copyright (C) 2026 Kamila Szewczyk

    This program is free software: you can redistribute it and/or modify
    it under the terms of the GNU Affero General Public License as published
    by the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    This program is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU Affero General Public License for more details.

    You should have received a copy of the GNU Affero General Public License
    along with this program.  If not, see <https://www.gnu.org/licenses/>.  */

#ifndef ARBINT_H
#define ARBINT_H

#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

#define AZ_VERSION_MAJOR 0
#define AZ_VERSION_MINOR 1

#if defined(ARBINT_SHARED) && defined(_WIN32)
#define AZ_API __declspec(dllexport)
#elif defined(ARBINT_SHARED) && defined(__GNUC__)
#define AZ_API __attribute__((visibility("default")))
#else
#define AZ_API
#endif

#if UINTPTR_MAX > 0xFFFFFFFFu
typedef uint64_t az_limb;
#define AZ_LIMB_BITS 64
#else
typedef uint32_t az_limb;
#define AZ_LIMB_BITS 32
#endif

/*  n is the number of limbs, negative for negative values, at most 2^31 - 1.
    An output may be the same object as an input.
    Do not use an object on one thread while another writes it.  */
typedef struct {
  az_limb * d;
  int32_t n;
  uint32_t cap;
} az_struct;

typedef az_struct az_t[1];
typedef az_struct * az_ptr;
typedef const az_struct * az_srcptr;

/*  As malloc, realloc and free.  NULL restores the default.  */
typedef void * (* az_alloc_fn)(size_t n);
typedef void * (* az_realloc_fn)(void * p, size_t old_n, size_t new_n);
typedef void (* az_free_fn)(void * p, size_t n);
AZ_API void az_set_memory_functions(az_alloc_fn a, az_realloc_fn r,
                                    az_free_fn f);
/*  Frees the temporary memory of the calling thread.  */
AZ_API void az_scratch_release(void);

/*  Called on division by zero and when out of memory.
    Must not return, but may longjmp.  */
typedef void (* az_error_fn)(const char * what);
AZ_API void az_set_error_handler(az_error_fn f);

AZ_API const char * az_kernels(void);
AZ_API const char * az_version(void);

AZ_API void az_init(az_ptr x);
AZ_API void az_inits(az_ptr x, ...);
AZ_API void az_init2(az_ptr x, size_t bits);
AZ_API void az_clear(az_ptr x);
AZ_API void az_clears(az_ptr x, ...);
AZ_API void az_reserve(az_ptr x, size_t limbs);
AZ_API void az_shrink(az_ptr x);
AZ_API void az_swap(az_ptr a, az_ptr b);

AZ_API void az_set(az_ptr r, az_srcptr a);
AZ_API void az_set_u64(az_ptr r, uint64_t v);
AZ_API void az_set_i64(az_ptr r, int64_t v);
AZ_API void az_set_d(az_ptr r, double v);
/*  base is 2 to 62, or 0 to read a C prefix.
    Returns 0, or -1 on bad input.  */
AZ_API int az_set_str(az_ptr r, const char * s, int base);
AZ_API void az_init_set(az_ptr r, az_srcptr a);
AZ_API void az_init_set_u64(az_ptr r, uint64_t v);
AZ_API void az_init_set_i64(az_ptr r, int64_t v);
AZ_API void az_set_limbs(az_ptr r, const az_limb * p, size_t n, int neg);

/*  The low 64 bits in two's complement.  */
AZ_API uint64_t az_get_u64(az_srcptr a);
AZ_API int64_t az_get_i64(az_srcptr a);
AZ_API double az_get_d(az_srcptr a);
/*  base is 2 to 62, or -2 to -36 for upper case.
    s has az_sizeinbase + 2 bytes, or is NULL to allocate the result.  */
AZ_API char * az_get_str(char * s, int base, az_srcptr a);
AZ_API size_t az_sizeinbase(az_srcptr a, int base);
AZ_API int az_fits_u64(az_srcptr a);
AZ_API int az_fits_i64(az_srcptr a);
AZ_API size_t az_out_str(FILE * f, int base, az_srcptr a);

AZ_API int az_cmp(az_srcptr a, az_srcptr b);
AZ_API int az_cmpabs(az_srcptr a, az_srcptr b);
AZ_API int az_cmp_u64(az_srcptr a, uint64_t b);
AZ_API int az_cmp_i64(az_srcptr a, int64_t b);
AZ_API int az_cmpabs_u64(az_srcptr a, uint64_t b);
AZ_API int az_cmp_d(az_srcptr a, double b);
#define az_sgn(a) ((a)->n > 0 ? 1 : (a)->n < 0 ? -1 : 0)
#define az_size(a) ((size_t) ((a)->n < 0 ? -(a)->n : (a)->n))
#define az_odd_p(a) ((a)->n != 0 && ((a)->d[0] & 1))
#define az_even_p(a) (!az_odd_p(a))
#define az_limbs(a) ((const az_limb *) (a)->d)

AZ_API void az_add(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_sub(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_mul(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_sqr(az_ptr r, az_srcptr a);
AZ_API void az_add_u64(az_ptr r, az_srcptr a, uint64_t b);
AZ_API void az_sub_u64(az_ptr r, az_srcptr a, uint64_t b);
AZ_API void az_u64_sub(az_ptr r, uint64_t a, az_srcptr b);
AZ_API void az_add_i64(az_ptr r, az_srcptr a, int64_t b);
AZ_API void az_mul_u64(az_ptr r, az_srcptr a, uint64_t b);
AZ_API void az_mul_i64(az_ptr r, az_srcptr a, int64_t b);
AZ_API void az_addmul(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_submul(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_addmul_u64(az_ptr r, az_srcptr a, uint64_t b);
AZ_API void az_submul_u64(az_ptr r, az_srcptr a, uint64_t b);
AZ_API void az_neg(az_ptr r, az_srcptr a);
AZ_API void az_abs(az_ptr r, az_srcptr a);
AZ_API void az_mul_2exp(az_ptr r, az_srcptr a, uint64_t k);

/*  tdiv truncates, fdiv rounds down, cdiv rounds up.  */
AZ_API void az_tdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d);
AZ_API void az_tdiv_q(az_ptr q, az_srcptr n, az_srcptr d);
AZ_API void az_tdiv_r(az_ptr r, az_srcptr n, az_srcptr d);
AZ_API void az_fdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d);
AZ_API void az_fdiv_q(az_ptr q, az_srcptr n, az_srcptr d);
AZ_API void az_fdiv_r(az_ptr r, az_srcptr n, az_srcptr d);
AZ_API void az_cdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d);
AZ_API void az_cdiv_q(az_ptr q, az_srcptr n, az_srcptr d);
AZ_API void az_cdiv_r(az_ptr r, az_srcptr n, az_srcptr d);
AZ_API void az_mod(az_ptr r, az_srcptr n, az_srcptr d);
/*  n must be a multiple of d.  */
AZ_API void az_divexact(az_ptr q, az_srcptr n, az_srcptr d);
AZ_API void az_divexact_u64(az_ptr q, az_srcptr n, uint64_t d);
/*  The _u64 forms return the absolute value of the remainder.  */
AZ_API uint64_t az_tdiv_qr_u64(az_ptr q, az_ptr r, az_srcptr n, uint64_t d);
AZ_API uint64_t az_tdiv_q_u64(az_ptr q, az_srcptr n, uint64_t d);
AZ_API uint64_t az_tdiv_r_u64(az_ptr r, az_srcptr n, uint64_t d);
AZ_API uint64_t az_tdiv_u64(az_srcptr n, uint64_t d);
AZ_API uint64_t az_fdiv_qr_u64(az_ptr q, az_ptr r, az_srcptr n, uint64_t d);
AZ_API uint64_t az_fdiv_q_u64(az_ptr q, az_srcptr n, uint64_t d);
AZ_API uint64_t az_fdiv_r_u64(az_ptr r, az_srcptr n, uint64_t d);
AZ_API uint64_t az_fdiv_u64(az_srcptr n, uint64_t d);
AZ_API uint64_t az_cdiv_q_u64(az_ptr q, az_srcptr n, uint64_t d);
AZ_API void az_tdiv_q_2exp(az_ptr q, az_srcptr n, uint64_t k);
AZ_API void az_tdiv_r_2exp(az_ptr r, az_srcptr n, uint64_t k);
AZ_API void az_fdiv_q_2exp(az_ptr q, az_srcptr n, uint64_t k);
AZ_API void az_fdiv_r_2exp(az_ptr r, az_srcptr n, uint64_t k);
AZ_API void az_cdiv_q_2exp(az_ptr q, az_srcptr n, uint64_t k);
AZ_API int az_divisible_p(az_srcptr n, az_srcptr d);
AZ_API int az_divisible_u64_p(az_srcptr n, uint64_t d);
AZ_API int az_divisible_2exp_p(az_srcptr n, uint64_t k);
AZ_API int az_congruent_p(az_srcptr a, az_srcptr b, az_srcptr m);

AZ_API void az_pow_u64(az_ptr r, az_srcptr b, uint64_t e);
AZ_API void az_u64_pow_u64(az_ptr r, uint64_t b, uint64_t e);
/*  m is not 0.  If e is negative, b must be invertible.  0 <= r < |m|.  */
AZ_API void az_powm(az_ptr r, az_srcptr b, az_srcptr e, az_srcptr m);
AZ_API void az_powm_u64(az_ptr r, az_srcptr b, uint64_t e, az_srcptr m);
AZ_API void az_sqrt(az_ptr r, az_srcptr a);
AZ_API void az_sqrtrem(az_ptr r, az_ptr rem, az_srcptr a);
/*  k >= 1.  a must not be negative if k is even.  Returns 1 if exact.  */
AZ_API int az_root(az_ptr r, az_srcptr a, uint64_t k);
AZ_API void az_rootrem(az_ptr r, az_ptr rem, az_srcptr a, uint64_t k);
AZ_API int az_perfect_square_p(az_srcptr a);
AZ_API int az_perfect_power_p(az_srcptr a);

AZ_API void az_gcd(az_ptr g, az_srcptr a, az_srcptr b);
AZ_API uint64_t az_gcd_u64(az_ptr g, az_srcptr a, uint64_t b);
AZ_API void az_gcdext(az_ptr g, az_ptr s, az_ptr t, az_srcptr a, az_srcptr b);
AZ_API void az_lcm(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_lcm_u64(az_ptr r, az_srcptr a, uint64_t b);
/*  Returns 0 if there is no inverse.  */
AZ_API int az_invert(az_ptr r, az_srcptr a, az_srcptr m);
AZ_API int az_jacobi(az_srcptr a, az_srcptr b);
AZ_API int az_legendre(az_srcptr a, az_srcptr p);
AZ_API int az_kronecker(az_srcptr a, az_srcptr b);
AZ_API uint64_t az_remove(az_ptr r, az_srcptr a, az_srcptr f);
AZ_API int az_probab_prime_p(az_srcptr n, int reps);
AZ_API void az_nextprime(az_ptr r, az_srcptr n);
AZ_API int az_prevprime(az_ptr r, az_srcptr n);
AZ_API void az_fac_u64(az_ptr r, uint64_t n);
AZ_API void az_2fac_u64(az_ptr r, uint64_t n);
AZ_API void az_mfac_u64(az_ptr r, uint64_t n, uint64_t m);
AZ_API void az_primorial_u64(az_ptr r, uint64_t n);
AZ_API void az_bin_u64(az_ptr r, az_srcptr n, uint64_t k);
AZ_API void az_bin_uu(az_ptr r, uint64_t n, uint64_t k);
AZ_API void az_fib_u64(az_ptr r, uint64_t n);
AZ_API void az_fib2_u64(az_ptr r, az_ptr r1, uint64_t n);
AZ_API void az_lucnum_u64(az_ptr r, uint64_t n);
AZ_API void az_lucnum2_u64(az_ptr r, az_ptr r1, uint64_t n);

/*  Bit operations use the two's complement value.  */
AZ_API void az_and(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_ior(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_xor(az_ptr r, az_srcptr a, az_srcptr b);
AZ_API void az_com(az_ptr r, az_srcptr a);
AZ_API size_t az_popcount(az_srcptr a);
AZ_API size_t az_hamdist(az_srcptr a, az_srcptr b);
/*  Return SIZE_MAX if there is no such bit.  */
AZ_API size_t az_scan0(az_srcptr a, size_t from);
AZ_API size_t az_scan1(az_srcptr a, size_t from);
AZ_API void az_setbit(az_ptr r, size_t bit);
AZ_API void az_clrbit(az_ptr r, size_t bit);
AZ_API void az_combit(az_ptr r, size_t bit);
AZ_API int az_tstbit(az_srcptr a, size_t bit);
AZ_API size_t az_nbits(az_srcptr a);

/*  order is 1 for the most significant word first, -1 for the least.
    endian is 1 for big, -1 for little, 0 for native.  */
AZ_API void az_import(az_ptr r, size_t count, int order, size_t size,
                      int endian, size_t nails, const void * p);
AZ_API void * az_export(void * p, size_t * count, int order, size_t size,
                        int endian, size_t nails, az_srcptr a);
AZ_API uint64_t az_hash(az_srcptr a);

typedef struct { uint64_t s[4]; } az_rand_t;
AZ_API void az_rand_init(az_rand_t * g, uint64_t seed);
AZ_API uint64_t az_rand_u64(az_rand_t * g);
AZ_API void az_urandomb(az_ptr r, az_rand_t * g, size_t bits);
AZ_API void az_urandomm(az_ptr r, az_rand_t * g, az_srcptr n);
AZ_API void az_rrandomb(az_ptr r, az_rand_t * g, size_t bits);

static inline uint64_t az_low64_i(az_srcptr a) {
  ptrdiff_t n = a->n;
  uint64_t v;
  if (!n) return 0;
  v = a->d[0];
#if AZ_LIMB_BITS == 32
  if (n > 1 || n < -1) v |= (uint64_t) a->d[1] << 32;
#endif
  return v;
}

static inline uint64_t az_get_u64_i(az_srcptr a) {
  uint64_t v = az_low64_i(a);
  return a->n < 0 ? -v : v;
}

static inline int az_fits_u64_i(az_srcptr a) {
  return a->n >= 0 && a->n <= 64 / AZ_LIMB_BITS;
}

static inline int az_fits_i64_i(az_srcptr a) {
  ptrdiff_t n = a->n;
  uint64_t v = az_low64_i(a), top = (uint64_t) 1 << 63;
  if (n > 64 / AZ_LIMB_BITS || n < -64 / AZ_LIMB_BITS) return 0;
  return n < 0 ? v <= top : v < top;
}

static inline int az_cmp_u64_i(az_srcptr a, uint64_t b) {
#if AZ_LIMB_BITS == 64
  ptrdiff_t n = a->n;
  if (n != 1) return n > 1 ? 1 : n < 0 ? -1 : b ? -1 : 0;
  return a->d[0] > b ? 1 : a->d[0] < b ? -1 : 0;
#else
  return (az_cmp_u64)(a, b);
#endif
}

static inline int az_tstbit_i(az_srcptr a, size_t bit) {
  size_t w = bit / AZ_LIMB_BITS;
  if (a->n >= 0) return w < (size_t) a->n ? (int)
    (a->d[w] >> (bit % AZ_LIMB_BITS) & 1) : 0;
  return (az_tstbit)(a, bit);
}

#define az_get_u64(a) az_get_u64_i(a)
#define az_get_i64(a) ((int64_t) az_get_u64_i(a))
#define az_fits_u64(a) az_fits_u64_i(a)
#define az_fits_i64(a) az_fits_i64_i(a)
#define az_cmp_u64(a, b) az_cmp_u64_i(a, b)
#define az_tstbit(a, bit) az_tstbit_i(a, bit)

#ifdef __cplusplus
}
#endif

#endif

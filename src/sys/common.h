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

#ifndef ARB_COMMON_H
#define ARB_COMMON_H

#ifdef HAVE_CONFIG_H
#include "config.h"
#endif

#include <stddef.h>
#include <stdint.h>
#include <limits.h>
#include <string.h>
#include "arbint.h"

typedef uint8_t  u8;   typedef int8_t  i8;
typedef uint16_t u16;  typedef int16_t i16;
typedef uint32_t u32;  typedef int32_t i32;
typedef uint64_t u64;  typedef int64_t i64;
typedef size_t   sz;
typedef ptrdiff_t sd;

#if CHAR_BIT != 8
#error "arbint requires 8-bit bytes"
#endif

#if defined(__GNUC__) && !defined(ARB_NO_ATTRS)
#define INLINE      __inline__ __attribute__((__always_inline__))
#define NOINLINE    __attribute__((__noinline__))
#define HOT         __attribute__((__hot__))
#define COLD        __attribute__((__cold__))
#define FLATTEN     __attribute__((__flatten__))
#define NORETURN    __attribute__((__noreturn__))
#define LIKELY(x)   __builtin_expect(!!(x), 1)
#define UNLIKELY(x) __builtin_expect(!!(x), 0)
#define PREFETCH(p) __builtin_prefetch(p)
#define ALIGNED(n)  __attribute__((__aligned__(n)))
#define ARB_PRINTF(f, a) __attribute__((__format__(__printf__, f, a)))
#define ARB_GNU 1
#else
#define INLINE
#define NOINLINE
#define HOT
#define COLD
#define FLATTEN
#define NORETURN
#define LIKELY(x)   (x)
#define UNLIKELY(x) (x)
#define PREFETCH(p) ((void) 0)
#define ALIGNED(n)
#define ARB_PRINTF(f, a)
#define ARB_GNU 0
#endif

#if ARB_GNU && (defined(__x86_64__) || defined(_M_X64)) && !defined(ARB_NO_ASM)
#define ARB_X64 1
#else
#define ARB_X64 0
#endif

#define Fi(n, ...) for (i = 0; i < (n); i++) {  __VA_ARGS__; }
#define Fj(n, ...) for (j = 0; j < (n); j++) {  __VA_ARGS__; }
#define Fk(n, ...) for (k = 0; k < (n); k++) {  __VA_ARGS__; }

#define MIN(a, b) ((a) < (b) ? (a) : (b))
#define MAX(a, b) ((a) > (b) ? (a) : (b))
#define ABS(x) ((x) < 0 ? -(x) : (x))
#define ARRAY_LEN(a) (sizeof (a) / sizeof *(a))
#define SWAP(t, a, b) do { t swap_ = (a);  (a) = (b);  (b) = swap_; } while (0)

typedef az_limb limb;
typedef az_limb * lp;
typedef const az_limb * clp;
#define LB AZ_LIMB_BITS
#define LMAX (~(limb) 0)
#define LHIGH ((limb) 1 << (LB - 1))

#if LB == 64 && defined(__SIZEOF_INT128__)
typedef unsigned __int128 dlimb;
#define ARB_DLIMB 1
#elif LB == 32
typedef uint64_t dlimb;
#define ARB_DLIMB 1
#else
#define ARB_DLIMB 0
#endif

#if ARB_DLIMB
#define UMUL(hi, lo, a, b) do { dlimb umul_ = (dlimb) (a) * (b); \
  (lo) = (limb) umul_;  (hi) = (limb) (umul_ >> LB); } while (0)
#else
#define UMUL(hi, lo, a, b) do { limb ua_ = (a), ub_ = (b); \
  limb a0_ = ua_ & 0xFFFFFFFFu, a1_ = ua_ >> 32, b0_ = ub_ & 0xFFFFFFFFu, \
       b1_ = ub_ >> 32, p00_ = a0_ * b0_, p01_ = a0_ * b1_, p10_ = a1_ * b0_, \
       p11_ = a1_ * b1_, m_ = (p00_ >> 32) + (p01_ & 0xFFFFFFFFu) + \
                              (p10_ & 0xFFFFFFFFu); \
  (lo) = (m_ << 32) | (p00_ & 0xFFFFFFFFu); \
  (hi) = p11_ + (p01_ >> 32) + (p10_ >> 32) + (m_ >> 32); } while (0)
#endif

#if ARB_X64 && ARB_GNU && LB == 64
#define ADD2(sh, sl, ah, al, bh, bl) \
  __asm__("addq %[b0_], %[s0_]\n\tadcq %[b1_], %[s1_]" \
          : [s1_] "=r" (sh), [s0_] "=&r" (sl) \
          : "0" ((limb) (ah)), [b1_] "rme" ((limb) (bh)), "%1" ((limb) (al)), \
          [b0_] "rme" ((limb) (bl)) : "cc")
#define SUB2(sh, sl, ah, al, bh, bl) \
  __asm__("subq %[b0_], %[s0_]\n\tsbbq %[b1_], %[s1_]" \
          : [s1_] "=r" (sh), [s0_] "=&r" (sl) \
          : "0" ((limb) (ah)), [b1_] "rme" ((limb) (bh)), "1" ((limb) (al)), \
          [b0_] "rme" ((limb) (bl)) : "cc")
#else
#define ADD2(sh, sl, ah, al, bh, bl) do { limb add2l_ = (al) + (bl); \
  (sh) = (ah) + (bh) + (add2l_ < (al));  (sl) = add2l_; } while (0)
#define SUB2(sh, sl, ah, al, bh, bl) do { limb sub2l_ = (al) - (bl); \
  (sh) = (ah) - (bh) - ((al) < (bl));  (sl) = sub2l_; } while (0)
#endif

#if ARB_X64 && ARB_GNU && LB == 64
#define ADD_MSS(m, s1, s0, a1, a0, b1, b0) \
  __asm__("addq %[b0_], %[s0_]\n\tadcq %[b1_], %[s1_]\n\tsbbq %[m_], %[m_]" \
          : [s1_] "=r" (s1), [s0_] "=&r" (s0), [m_] "=r" (m) \
          : "0" (a1), "1" (a0), [b1_] "rme" (b1), [b0_] "rme" (b0) : "cc")
#else
#define ADD_MSS(m, s1, s0, a1, a0, b1, b0) \
  do { limb mssl_ = (a0) + (b0), mssa_ = (a1); \
  limb mssc_ = mssl_ < (a0), mssh_ = mssa_ + (b1); \
  limb mssc2_ = mssh_ < mssa_;  mssh_ += mssc_;  mssc2_ |= mssh_ < mssc_; \
  (s0) = mssl_;  (s1) = mssh_;  (m) = -mssc2_; } while (0)
#endif

static INLINE int arb_clz(limb x) {
#if ARB_GNU && LB == 64
  return __builtin_clzll(x);
#elif ARB_GNU
  return __builtin_clz(x);
#else
  int n = 0;
  while (!(x & LHIGH)) { x <<= 1;  n++; }
  return n;
#endif
}

static INLINE int arb_ctz(limb x) {
#if ARB_GNU && LB == 64
  return __builtin_ctzll(x);
#elif ARB_GNU
  return __builtin_ctz(x);
#else
  int n = 0;
  while (!(x & 1)) { x >>= 1;  n++; }
  return n;
#endif
}

static INLINE int arb_popc(limb x) {
#if ARB_GNU && defined(__POPCNT__) && LB == 64
  return __builtin_popcountll(x);
#elif ARB_GNU && defined(__POPCNT__)
  return __builtin_popcount(x);
#elif LB == 64
  x -= (x >> 1) & UINT64_C(0x5555555555555555);
  x = (x & UINT64_C(0x3333333333333333)) +
      ((x >> 2) & UINT64_C(0x3333333333333333));
  x = (x + (x >> 4)) & UINT64_C(0x0F0F0F0F0F0F0F0F);
  return (int) ((x * UINT64_C(0x0101010101010101)) >> 56);
#else
  x -= (x >> 1) & 0x55555555u;
  x = (x & 0x33333333u) + ((x >> 2) & 0x33333333u);
  x = (x + (x >> 4)) & 0x0F0F0F0Fu;
  return (int) ((x * 0x01010101u) >> 24);
#endif
}

static INLINE int arb_ilog2(u64 x) {
#if ARB_GNU
  return 63 - __builtin_clzll(x);
#else
  int n = -1;
  while (x) { x >>= 1;  n++; }
  return n;
#endif
}

static INLINE limb arb_inv(limb d) {
#if ARB_X64
  limb q, r;
  __asm__("divq %4" : "=a" (q), "=d" (r) : "0" (LMAX), "1" (~d), "r" (d));
  return q;
#elif ARB_DLIMB
  return (limb) ((((dlimb) ~d << LB) | LMAX) / d);
#else
  limb q = 0, r = ~d, n = LMAX, b;
  int i;
  for (i = LB - 1; i >= 0; i--) {
    b = r >> (LB - 1);
    r = (r << 1) | ((n >> i) & 1);
    if (b || r >= d) { r -= d;  q |= (limb) 1 << i; }
  }
  return q;
#endif
}

#define DIV21(q, r, nh, nl, d, di) do { limb d21h_, d21l_, d21r_, d21m_; \
  UMUL(d21h_, d21l_, (nh), (di)); \
  ADD2(d21h_, d21l_, d21h_, d21l_, (nh) + 1, (nl)); \
  d21r_ = (nl) - d21h_ * (d); \
  d21m_ = -(limb) (d21r_ > d21l_); \
  d21h_ += d21m_;  d21r_ += d21m_ & (d); \
  if (UNLIKELY(d21r_ >= (d))) { d21r_ -= (d);  d21h_++; } \
  (r) = d21r_;  (q) = d21h_; } while (0)

static INLINE limb arb_inv32(limb d1, limb d0) {
  limb v = arb_inv(d1), p = d1 * v, t1, t0;
  p += d0;
  if (p < d0) {
    v--;
    if (p >= d1) { v--;  p -= d1; }
    p -= d1;
  }
  UMUL(t1, t0, d0, v);
  p += t1;
  if (p < t1) {
    v--;
    if (p >= d1 && (p > d1 || t0 >= d0)) v--;
  }
  return v;
}

#define DIV32(q, r1, r0, n2, n1, n0, d1, d0, dinv) do { \
  limb d32q0_, d32t1_, d32t0_, d32m_; \
  UMUL((q), d32q0_, (n2), (dinv)); \
  ADD2((q), d32q0_, (q), d32q0_, (n2), (n1)); \
  (r1) = (n1) - (d1) * (q); \
  SUB2((r1), (r0), (r1), (n0), (d1), (d0)); \
  UMUL(d32t1_, d32t0_, (d0), (q)); \
  SUB2((r1), (r0), (r1), (r0), d32t1_, d32t0_); \
  (q)++; \
  d32m_ = -(limb) ((r1) >= d32q0_); \
  (q) += d32m_; \
  ADD2((r1), (r0), (r1), (r0), d32m_ & (d1), d32m_ & (d0)); \
  if (UNLIKELY((r1) >= (d1))) { \
    if ((r1) > (d1) || (r0) >= (d0)) { \
      (q)++;  SUB2((r1), (r0), (r1), (r0), (d1), (d0)); \
    } \
  } } while (0)

#if (defined(__BYTE_ORDER__) && __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) || \
    defined(_M_X64) || defined(_M_IX86) || defined(_M_ARM64)
#define ARB_LE 1
#else
#define ARB_LE 0
#endif

static INLINE u64 arb_ld64le(const void * p) {
  u64 x;
#if ARB_LE
  memcpy(&x, p, 8);
#else
  const unsigned char * b = (const unsigned char *) p;
  x = (u64) b[0] | (u64) b[1] << 8 | (u64) b[2] << 16 | (u64) b[3] << 24 |
      (u64) b[4] << 32 | (u64) b[5] << 40 | (u64) b[6] << 48 | (u64) b[7] << 56;
#endif
  return x;
}

static INLINE void arb_st64le(void * p, u64 x) {
#if ARB_LE
  memcpy(p, &x, 8);
#else
  unsigned char * b = (unsigned char *) p;
  int i;
  for (i = 0; i < 8; i++) b[i] = (unsigned char) (x >> 8 * i);
#endif
}

static INLINE limb arb_binv(limb a) {
  limb x = (3 * a) ^ 2, e = 1 - a * x;
  x *= 1 + e;  e *= e;
  x *= 1 + e;  e *= e;
  x *= 1 + e;
#if LB == 64
  e *= e;  x *= 1 + e;
#endif
  return x;
}

/*  Calls the error handler.  */
NORETURN void arb_fatal(const char * what);
#define ARB_DIV0() arb_fatal("division by zero")

#endif

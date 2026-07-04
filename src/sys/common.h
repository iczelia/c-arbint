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

/*  Calls the error handler.  */
NORETURN void arb_fatal(const char * what);
#define ARB_DIV0() arb_fatal("division by zero")

#endif

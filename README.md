# c-arbint

c-arbint is an arbitrary-precision integer library for C. It includes arbc, a
compiler for small numerical programs that generates x86-64 machine code.

c-arbint is licensed under GNU AGPL version 3 or later. See [COPYING](COPYING).
Report issues to Kamila Szewczyk <k@iczelia.net>. The project is hosted at
<https://github.com/iczelia/c-arbint>.

[![Build](https://github.com/iczelia/c-arbint/actions/workflows/build.yml/badge.svg?branch=trunk)](https://github.com/iczelia/c-arbint/actions/workflows/build.yml)

![AGPLv3](contrib/agplv3.png)

## Library

The API is in `src/arbint.h`. Integers have type `az_t`, which is used like
`mpz_t` in GNU MP.

```c
#include <arbint.h>

az_t a, b;
az_init(a);  az_init(b);
az_set_str(a, "123456789012345678901234567890", 10);
az_pow_u64(b, a, 20);
az_out_str(stdout, 10, b);
az_clears(a, b, NULL);
```

- An output may be the same object as an input.
- Division by zero and running out of memory call the error handler, which
  prints a message and aborts. Use `az_set_error_handler` to replace it.
- `az_set_memory_functions` replaces `malloc`, `realloc` and `free`.
- Threads may share objects that no thread writes.

Link with `pkg-config`:

```sh
cc file.c $(pkg-config --cflags --libs c-arbint)
```

## Compiler

arbc compiles a program and runs it. Values are integers of any size and
exact fractions.

```sh
arbc bench/progs/pidigits.arb
arbc -e 'print fac(30), 2 ** 100 % 1000000007;'
arbc --help
```

| | |
| --- | --- |
| Statements | assignment, `op=`, `if`, `else`, `while`, `for x in a..b`, `break`, `continue`, `fn`, `return`, `print` |
| Operators | `+ - * / // % ** << >> & \| ^ ~ == != < <= > >= && \|\| !` |
| Functions | `gcd lcm isqrt abs min max fac bin fib isprime nextprime bits popcount sgn powm num den floor ceil` |

`/` divides exactly and gives a fraction when the quotient is not an integer.
`//` and `%` round the quotient down, also for fractions. `x << k` is
`x * 2 ** k` and `x >> k` is `x // 2 ** k`. `& | ^ ~` and the integer functions
refuse fractions. `#` starts a comment.

## Installation

```sh
./configure
make
make check
sudo make install
```

The library uses C99. arbc is built on x86-64 systems with `mmap`. Each change
is built and tested on Linux with glibc (x86, x86-64, ARM, AArch64, RISC-V) and
musl (x86-64, AArch64), macOS, Windows, WebAssembly (WASI) and MS-DOS (DJGPP).
Releases include prebuilt static libraries for these platforms.

| Configure option | Effect |
| --- | --- |
| `--with-gmp=PREFIX` | Test and benchmark against the GNU MP at PREFIX |
| `--disable-asm` | Build the portable kernels only |
| `--enable-sanitizers` | Enable ASan and UBSan |

Run `./bootstrap` first when building from a Git checkout. It requires autoconf
and automake.

## Performance and portability

The library selects its kernels at startup. Set `ARB_KERNELS` to use a lower
tier. `make check-kernels` runs the tests under each of them.

| `ARB_KERNELS` | Requires |
| --- | --- |
| `generic` | C99 |
| `x64` | x86-64 |
| `avx2-noadx` | AVX2, BMI2 |
| `avx2` | AVX2, BMI2, ADX |
| `avx512` | AVX-512 IFMA, VBMI2 |

`make bench` builds `bench/b_ops`, which compares each operation with GNU MP.
The table shows the speed relative to GNU MP 6.3.0 on a Zen 4 processor, over
1611 cases from 1 to 30000 limbs. Values above 1 are faster than GNU MP.

| Tier | GNU MP built for | Geometric mean | Cases below 1 | Cases below 0.95 |
| --- | --- | --- | --- | --- |
| `avx512` | Zen 4 | 1.48 | 24 | 2 |
| `avx2` | Zen 4 | 1.36 | 33 | 5 |
| `avx2-noadx` | Haswell | 1.36 | 90 | 27 |
| `x64` | generic x86-64 | 1.38 | 111 | 62 |

The lower tiers were measured on the same processor, not on older ones. The
measurements predate the last changes to products by two limbs, powers and
bitwise operations.

These cases are slower than GNU MP when measured alone. Many others are within
5% of it either way.

- AVX2 with and without ADX: popcounts of 12 to 48 limbs (0.75 to 0.97).
- AVX2 without ADX: perfect square tests of 12 and 1000 limbs, divisibility
  tests of 12 limbs and remainders by powers of two of 3000 limbs (0.95).
- x86-64: popcounts of 1 limb (0.89), products of 12 to 16 limbs by 2 limbs
  (0.9), right shifts of 3 to 4 limbs (0.93), modular powers of 3 limbs with a
  one-word exponent (0.92), divisibility tests of 64 and 3000 limbs (0.91 to
  0.95) and sums of 2 limbs and 1 limb (0.96).

`bench/run.sh arbc PREFIX` compares the programs in `bench/progs` with the same
programs in C with GNU MP.

Limbs have 32 bits on 32-bit targets.

# c-arbint

c-arbint is an arbitrary-precision integer library for C. It includes arbc, a
compiler for small numerical programs that generates x86-64 machine code.

c-arbint is licensed under GNU AGPL version 3 or later. See [COPYING](COPYING).
Report issues to Kamila Szewczyk <k@iczelia.net>. The project is hosted at
<https://github.com/iczelia/c-arbint>.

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

arbc compiles a program and runs it. All values are integers of any size.

```sh
arbc bench/progs/pidigits.arb
arbc -e 'print fac(30), 2 ** 100 % 1000000007;'
arbc --help
```

| | |
| --- | --- |
| Statements | assignment, `op=`, `if`, `else`, `while`, `for x in a..b`, `break`, `continue`, `fn`, `return`, `print` |
| Operators | `+ - * / % ** << >> & \| ^ ~ == != < <= > >= && \|\| !` |
| Functions | `gcd lcm isqrt abs min max fac bin fib isprime nextprime bits popcount sgn powm` |

Division rounds down. `#` starts a comment.

## Installation

```sh
./configure
make
make check
sudo make install
```

The library uses C99. arbc is built on x86-64 systems with `mmap`.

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

Limbs have 32 bits on 32-bit targets.

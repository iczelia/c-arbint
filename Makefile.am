##  Copyright (C) 2026 Kamila Szewczyk
##
##  This program is free software: you can redistribute it and/or modify
##  it under the terms of the GNU Affero General Public License as published
##  by the Free Software Foundation, either version 3 of the License, or
##  (at your option) any later version.
##
##  This program is distributed in the hope that it will be useful,
##  but WITHOUT ANY WARRANTY; without even the implied warranty of
##  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
##  GNU Affero General Public License for more details.
##
##  You should have received a copy of the GNU Affero General Public License
##  along with this program.  If not, see <https://www.gnu.org/licenses/>.

ACLOCAL_AMFLAGS = -I m4

AM_CFLAGS = -std=c99 $(ARB_WARN_CFLAGS) $(ARB_OPT_CFLAGS) $(ARB_SAN_CFLAGS)
AM_LDFLAGS = $(ARB_SAN_LDFLAGS)
AM_CPPFLAGS = -I$(top_builddir) -I$(top_srcdir)/src

pkgconfigdir = $(libdir)/pkgconfig
pkgconfig_DATA = c-arbint.pc
include_HEADERS = src/arbint.h
CLEANFILES =

##  Sources by directory.
ARB_SYS = src/sys/mem.c src/sys/cpu.c
ARB_N = src/n/basic.c src/n/x64.c src/n/mul.c src/n/fft.c src/n/ssa.c src/n/div.c src/n/gcd.c \
  src/n/sqrt.c src/n/str.c src/n/pow.c src/n/msum.c
ARB_Z = src/z/life.c src/z/set.c src/z/arith.c src/z/div.c src/z/bits.c src/z/pow.c \
  src/z/nt.c src/z/comb.c src/z/const.c src/z/rand.c src/z/io.c
ARB_Q = src/q/set.c src/q/arith.c src/q/cmp.c src/q/cf.c src/q/num.c src/q/stir.c
ARB_SOURCES = $(ARB_SYS) $(ARB_N) $(ARB_Z) $(ARB_Q)

noinst_HEADERS = src/sys/common.h src/sys/mem.h src/sys/cpu.h src/n/n.h src/z/z.h src/q/q.h \
  src/n/fftc.h src/cc/cc.h src/cc/x86.h src/n/x64-mul.inc src/n/x64-sqr.inc src/n/x64-redc.inc src/n/x64-bdiv.inc

##  Kernels for instruction sets beyond the baseline, in libraries so that each has its own flags.
noinst_LIBRARIES =
ARB_ISA_OBJS =
if ARB_AVX512
noinst_LIBRARIES += libisa_avx512.a
libisa_avx512_a_SOURCES = src/n/avx512.c src/n/ifma.c src/n/fft512.c
libisa_avx512_a_CFLAGS = $(AM_CFLAGS) $(ARB_AVX512_CFLAGS)
ARB_ISA_OBJS += src/n/libisa_avx512_a-avx512.$(OBJEXT) src/n/libisa_avx512_a-ifma.$(OBJEXT) \
  src/n/libisa_avx512_a-fft512.$(OBJEXT)
endif

if ARB_AVX2
noinst_LIBRARIES += libisa_avx2.a
libisa_avx2_a_SOURCES = src/n/avx2.c src/n/fft256.c src/n/msum256.c
libisa_avx2_a_CFLAGS = $(AM_CFLAGS) $(ARB_AVX2_CFLAGS)
ARB_ISA_OBJS += src/n/libisa_avx2_a-avx2.$(OBJEXT) src/n/libisa_avx2_a-fft256.$(OBJEXT) \
  src/n/libisa_avx2_a-msum256.$(OBJEXT)
endif

lib_LIBRARIES = libarbint.a
libarbint_a_SOURCES = $(ARB_SOURCES)
libarbint_a_LIBADD = $(ARB_ISA_OBJS)
libarbint_a_DEPENDENCIES = $(ARB_ISA_OBJS)

##  The compiler generates x86-64 code.
if ARB_CC
bin_PROGRAMS = arbc
arbc_SOURCES = src/cc/main.c src/cc/parse.c src/cc/ir.c src/cc/opt.c src/cc/range.c \
  src/cc/gen.c src/cc/rt.c
arbc_LDADD = libarbint.a -lpthread
endif

##  t_gmp needs GNU MP.
check_PROGRAMS = tests/t_n tests/t_z
TESTS = tests/t_n tests/t_z
tests_t_n_SOURCES = tests/t_n.c tests/t_harness.h
tests_t_n_LDADD = libarbint.a
tests_t_z_SOURCES = tests/t_z.c tests/t_harness.h
tests_t_z_LDADD = libarbint.a
if ARB_CC
TESTS += tests/t_progs.sh
endif
if ARB_GMP
check_PROGRAMS += tests/t_gmp
TESTS += tests/t_gmp
tests_t_gmp_SOURCES = tests/t_gmp.c tests/t_harness.h
tests_t_gmp_CPPFLAGS = $(AM_CPPFLAGS) $(GMP_CPPFLAGS)
tests_t_gmp_LDADD = libarbint.a $(GMP_LIBS)
endif
AM_TESTS_ENVIRONMENT = ARB_SRCDIR='$(abs_top_srcdir)'; export ARB_SRCDIR; \
  ARBC='$(abs_top_builddir)/arbc$(EXEEXT)'; export ARBC;

##  Run the tests under each kernel tier.
check-kernels:
	@for t in generic x64 avx2-noadx avx2 avx512; do \
	  echo "== kernels $$t"; \
	  ARB_KERNELS=$$t $(MAKE) check || exit 1; \
	done

##  Benchmarks against GNU MP.
EXTRA_PROGRAMS = bench/b_ops bench/b_tune
bench_b_ops_SOURCES = bench/b_ops.c
bench_b_ops_CPPFLAGS = $(AM_CPPFLAGS) $(GMP_CPPFLAGS)
bench_b_ops_LDADD = libarbint.a $(GMP_LIBS)
bench_b_tune_SOURCES = bench/b_tune.c
bench_b_tune_LDADD = libarbint.a
bench: bench/b_ops$(EXEEXT) bench/b_tune$(EXEEXT)
CLEANFILES += $(EXTRA_PROGRAMS)

EXTRA_DIST = bootstrap README.md build-aux/version.sh build-aux/genwrap.py \
  build-aux/gen-x64-mul.py build-aux/gen-x64-sqr.py build-aux/gen-x64-redc.py build-aux/gen-x64-bdiv.py \
  bench/run.sh bench/progs tests/progs tests/t_progs.sh tests/fuzz_cc.py contrib/dos

.PHONY: check-kernels bench

dist-hook:
	@echo '$(VERSION)' > "$(distdir)/.tarball-version"
	@echo '$(ARB_DATE)' > "$(distdir)/.tarball-date"

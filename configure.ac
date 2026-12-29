dnl  Copyright (C) 2026 Kamila Szewczyk
dnl
dnl  This program is free software: you can redistribute it and/or modify
dnl  it under the terms of the GNU Affero General Public License as published
dnl  by the Free Software Foundation, either version 3 of the License, or
dnl  (at your option) any later version.
dnl
dnl  This program is distributed in the hope that it will be useful,
dnl  but WITHOUT ANY WARRANTY; without even the implied warranty of
dnl  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
dnl  GNU Affero General Public License for more details.
dnl
dnl  You should have received a copy of the GNU Affero General Public License
dnl  along with this program.  If not, see <https://www.gnu.org/licenses/>.

AC_PREREQ([2.70])
AC_INIT([c-arbint], m4_esyscmd_s([build-aux/version.sh]), [k@iczelia.net], [c-arbint],
        [https://github.com/iczelia/c-arbint])
AC_CONFIG_HEADERS([config.h])
AC_COPYRIGHT([Copyright (C) 2026 Kamila Szewczyk])
AC_LANG([C])
AC_CONFIG_MACRO_DIR([m4])
AC_CONFIG_AUX_DIR([build-aux])

AC_CANONICAL_HOST
AM_INIT_AUTOMAKE([-Wall foreign color-tests subdir-objects dist-xz])
AM_SILENT_RULES([yes])

AC_PROG_CC
AC_USE_SYSTEM_EXTENSIONS
AM_PROG_AR
AC_PROG_RANLIB

ARB_DATE=`$srcdir/build-aux/version.sh --date $srcdir`
AC_SUBST([ARB_DATE])
AC_DEFINE_UNQUOTED([ARB_VERSION], ["$PACKAGE_VERSION"], [The version string])

AC_CHECK_HEADERS([sys/mman.h unistd.h])
AC_CHECK_FUNCS([mmap mprotect munmap clock_gettime])
AC_SEARCH_LIBS([clock_gettime], [rt])
AC_SEARCH_LIBS([sqrt], [m])
AC_CHECK_FUNCS([lgamma ldexpl floorl])

dnl  Scratch memory is per thread.
AC_CACHE_CHECK([for __thread], [arb_cv_tls],
  [AC_LINK_IFELSE([AC_LANG_PROGRAM([[static __thread int arb_x;]],
                                   [[arb_x = 1; return arb_x - 1;]])],
                  [arb_cv_tls=yes], [arb_cv_tls=no])])
AS_IF([test "x$arb_cv_tls" = xyes],
  [AC_DEFINE([ARB_HAVE_TLS], [1], [Define when __thread works])])

case "$host_cpu" in
  x86_64*|amd64*) arb_is_x64=yes ;;
  *)              arb_is_x64=no  ;;
esac

AC_ARG_ENABLE([asm],
  [AS_HELP_STRING([--disable-asm], [build the portable C kernels only])],
  [], [enable_asm=yes])
AS_IF([test "x$enable_asm" = xno],
  [AC_DEFINE([ARB_NO_ASM], [1], [Define to build the portable kernels only])
   arb_is_x64=no])

ARB_AVX512_CFLAGS=""
if test "x$arb_is_x64" = xyes; then
  ARB_CHECK_ISA([AVX-512 IFMA and VBMI2 intrinsics],
    [-mavx512f -mavx512bw -mavx512vl -mavx512dq -mavx512ifma -mavx512vbmi2 -mbmi2 -madx], [[
      #include <immintrin.h>
    ]], [[
      __m512i a = _mm512_set1_epi64(3);
      __mmask8 m = _mm512_cmplt_epu64_mask(a, a);
      a = _mm512_madd52lo_epu64(a, a, a);
      a = _mm512_shrdv_epi64(a, a, a);
      return (int) _mm512_reduce_add_epi64(_mm512_maskz_mov_epi64(m, a));
    ]], [ARB_HAVE_AVX512], [Define if the AVX-512 kernels are built], [ARB_AVX512_CFLAGS])
fi
AC_SUBST([ARB_AVX512_CFLAGS])
AM_CONDITIONAL([ARB_AVX512], [test "x$ARB_AVX512_CFLAGS" != "x"])

ARB_AVX2_CFLAGS=""
if test "x$arb_is_x64" = xyes; then
  ARB_CHECK_ISA([AVX2 and FMA intrinsics], [-mavx2 -mfma -mbmi2 -madx], [[
      #include <immintrin.h>
    ]], [[
      __m256d a = _mm256_set1_pd(3.0);
      a = _mm256_blendv_pd(_mm256_fmadd_pd(a, a, a), a, a);
      return (int) _mm256_cvtsd_f64(a);
    ]], [ARB_HAVE_AVX2], [Define if the AVX2 kernels are built], [ARB_AVX2_CFLAGS])
fi
AC_SUBST([ARB_AVX2_CFLAGS])
AM_CONDITIONAL([ARB_AVX2], [test "x$ARB_AVX2_CFLAGS" != "x"])

dnl  arbc generates x86-64 code and needs mmap.
arb_cc=no
if test "x$host_cpu" != x && test "x$ac_cv_func_mmap" = xyes && \
   test "x$ac_cv_func_mprotect" = xyes; then
  case "$host_cpu" in
    x86_64*|amd64*) arb_cc=yes ;;
  esac
fi
AM_CONDITIONAL([ARB_CC], [test "x$arb_cc" = xyes])

dnl  GNU MP is used by the tests and benchmarks only.
AC_ARG_WITH([gmp],
  [AS_HELP_STRING([--with-gmp=PREFIX],
    [test and benchmark against the GNU MP at PREFIX (default: the system's, if any)])],
  [], [with_gmp=check])
GMP_CPPFLAGS=""
GMP_LIBS=""
arb_gmp=no
if test "x$with_gmp" != xno; then
  arb_save_CPPFLAGS=$CPPFLAGS
  arb_save_LIBS=$LIBS
  if test "x$with_gmp" != xcheck && test "x$with_gmp" != xyes; then
    GMP_CPPFLAGS="-I$with_gmp/include"
    if test -f "$with_gmp/lib/libgmp.a"; then
      GMP_LIBS="$with_gmp/lib/libgmp.a"
    else
      GMP_LIBS="-L$with_gmp/lib -lgmp"
    fi
  else
    GMP_LIBS="-lgmp"
  fi
  CPPFLAGS="$CPPFLAGS $GMP_CPPFLAGS"
  LIBS="$GMP_LIBS $LIBS"
  AC_MSG_CHECKING([for GNU MP])
  AC_LINK_IFELSE([AC_LANG_PROGRAM([[#include <gmp.h>]],
                                  [[mpz_t a; mpz_init(a); mpz_clear(a);]])],
    [arb_gmp=yes], [arb_gmp=no])
  AC_MSG_RESULT([$arb_gmp])
  CPPFLAGS=$arb_save_CPPFLAGS
  LIBS=$arb_save_LIBS
  if test "x$arb_gmp" = xno && test "x$with_gmp" != xcheck; then
    AC_MSG_ERROR([GNU MP not found at $with_gmp])
  fi
fi
AS_IF([test "x$arb_gmp" = xno], [GMP_CPPFLAGS=""; GMP_LIBS=""])
AC_SUBST([GMP_CPPFLAGS])
AC_SUBST([GMP_LIBS])
AM_CONDITIONAL([ARB_GMP], [test "x$arb_gmp" = xyes])

AX_APPEND_COMPILE_FLAGS([-Wall -Wextra -Wshadow -Wpointer-arith -Wwrite-strings \
  -Wmissing-prototypes -Wstrict-prototypes -Wredundant-decls \
  -Wno-unused-parameter -Wvla -Wformat=2 -Wundef], [ARB_WARN_CFLAGS])
AC_SUBST([ARB_WARN_CFLAGS])

dnl  Alignment keeps the timings of short functions stable.
AX_APPEND_COMPILE_FLAGS([-falign-functions=64], [ARB_OPT_CFLAGS])
AC_SUBST([ARB_OPT_CFLAGS])

AC_ARG_ENABLE([sanitizers],
  [AS_HELP_STRING([--enable-sanitizers], [build with address and undefined sanitizers])],
  [], [enable_sanitizers=no])
ARB_SAN_CFLAGS=""
ARB_SAN_LDFLAGS=""
if test "x$enable_sanitizers" != xno; then
  AX_APPEND_COMPILE_FLAGS([-fsanitize=address -fsanitize=undefined -fno-omit-frame-pointer],
                          [ARB_SAN_CFLAGS])
  AX_APPEND_LINK_FLAGS([-fsanitize=address -fsanitize=undefined], [ARB_SAN_LDFLAGS])
fi
AC_SUBST([ARB_SAN_CFLAGS])
AC_SUBST([ARB_SAN_LDFLAGS])

AX_APPEND_COMPILE_FLAGS([-fPIC], [ARB_PIC_CFLAGS])
AC_SUBST([ARB_PIC_CFLAGS])

AC_CONFIG_FILES([Makefile c-arbint.pc])
AC_OUTPUT

AC_MSG_NOTICE([
  c-arbint $PACKAGE_VERSION
  AVX-512 kernels:   ${ARB_AVX512_CFLAGS:+yes}
  x86-64 kernels:    $arb_is_x64
  compiler (arbc):   $arb_cc
  GNU MP for tests:  $arb_gmp
])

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

AC_SEARCH_LIBS([clock_gettime], [rt])
AC_SEARCH_LIBS([sqrt], [m])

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

AX_APPEND_COMPILE_FLAGS([-Wall -Wextra -Wshadow -Wpointer-arith -Wwrite-strings \
  -Wmissing-prototypes -Wstrict-prototypes -Wredundant-decls \
  -Wno-unused-parameter -Wvla -Wformat=2 -Wundef], [ARB_WARN_CFLAGS])
AC_SUBST([ARB_WARN_CFLAGS])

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
  x86-64 kernels:    $arb_is_x64
])

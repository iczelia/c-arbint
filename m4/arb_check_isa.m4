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

dnl  ARB_CHECK_ISA(WHAT, FLAGS, INCLUDES, BODY, DEFINE, DESCRIPTION, VARIABLE)
dnl  Try to compile BODY with FLAGS.  On success define DEFINE and set VARIABLE to FLAGS.
AC_DEFUN([ARB_CHECK_ISA],
[AC_MSG_CHECKING([for $1])
arb_isa_save_CFLAGS=$CFLAGS
CFLAGS="$CFLAGS $2"
AC_COMPILE_IFELSE([AC_LANG_PROGRAM([$3], [$4])],
  [AC_MSG_RESULT([yes])
   AC_DEFINE([$5], [1], [$6])
   $7="$2"],
  [AC_MSG_RESULT([no])])
CFLAGS=$arb_isa_save_CFLAGS
])

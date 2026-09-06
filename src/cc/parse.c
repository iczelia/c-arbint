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

#include "cc/cc.h"

#include <ctype.h>
#include <stdarg.h>
#include <stdlib.h>

void cc_grow(void ** p, int * cap, int elt) {
  int n = *cap ? 2 * *cap : 8;
  void * q = realloc(*p, (sz) n * (sz) elt);
  if (!q) cc_die("out of memory");
  *p = q;  *cap = n;
}

void * cc_alloc(sz n) {
  void * p = calloc(1, n ? n : 1);
  if (!p) cc_die("out of memory");
  return p;
}

void cc_die(const char * fmt, ...) {
  va_list ap;
  fflush(stdout);
  fputs("arbc: ", stderr);
  va_start(ap, fmt);  vfprintf(stderr, fmt, ap);  va_end(ap);
  fputc('\n', stderr);
  exit(1);
}

void cc_err(int line, const char * fmt, ...) {
  va_list ap;
  fflush(stdout);
  fprintf(stderr, "arbc: line %d: ", line);
  va_start(ap, fmt);  vfprintf(stderr, fmt, ap);  va_end(ap);
  fputc('\n', stderr);
  exit(1);
}

static VEC(char *) syms;

int sym_intern(const char * s, int n) {
  int i;
  char * c;
  Fi(syms.n,
    if ((int) strlen(syms.p[i]) == n && !memcmp(syms.p[i], s, (sz) n))
      return i);
  c = (char *) cc_alloc((sz) n + 1);
  memcpy(c, s, (sz) n);
  vpush(syms, c);
  return syms.n - 1;
}

int sym_count(void) { return syms.n; }

const char * sym_name(int s) { return s >= 0 && s < syms.n ? syms.p[s] : "?"; }

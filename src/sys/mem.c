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

#include "sys/mem.h"
#include <stdio.h>
#include <stdlib.h>

static void * libc_alloc(sz n) { return malloc(n); }
static void * libc_realloc(void * p, sz o, sz n) {
  (void) o;  return realloc(p, n);
}

static void libc_free(void * p, sz n) { (void) n;  free(p); }

az_alloc_fn arb_alloc_fn = libc_alloc;
az_realloc_fn arb_realloc_fn = libc_realloc;
az_free_fn arb_free_fn = libc_free;

void az_set_memory_functions(az_alloc_fn a, az_realloc_fn r, az_free_fn f) {
  arb_alloc_fn = a ? a : libc_alloc;
  arb_realloc_fn = r ? r : libc_realloc;
  arb_free_fn = f ? f : libc_free;
}

static void default_error(const char * what) {
  fprintf(stderr, "arbint: %s\n", what);
  fflush(stderr);
  abort();
}

static az_error_fn error_fn = default_error;

void az_set_error_handler(az_error_fn f) { error_fn = f ? f : default_error; }

void arb_fatal(const char * what) {
  error_fn(what);
  abort();
}

void * arb_alloc(sz n) {
  void * p = arb_alloc_fn(n ? n : 1);
  if (UNLIKELY(!p)) arb_fatal("out of memory");
  return p;
}

void * arb_realloc(void * p, sz o, sz n) {
  if (!p) return arb_alloc(n);
  p = arb_realloc_fn(p, o, n ? n : 1);
  if (UNLIKELY(!p)) arb_fatal("out of memory");
  return p;
}

void arb_free(void * p, sz n) { if (p) arb_free_fn(p, n); }

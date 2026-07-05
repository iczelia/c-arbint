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

ARB_TLS arb_tstack arb_ts;

#define CHUNK_MIN ((sz) 1 << 16)
#define CHUNK_HDR ((sizeof (arb_chunk) + 63) & ~(sz) 63)

static u8 * chunk_base(arb_chunk * c) { return (u8 *) c + CHUNK_HDR; }

static arb_chunk * chunk_new(sz need, arb_chunk * prev) {
  sz size = prev ? prev->size * 2 : CHUNK_MIN;
  void * raw;
  arb_chunk * c;
  while (size < need) size *= 2;
  raw = malloc(size + CHUNK_HDR + 64);
  if (!raw) arb_fatal("out of memory");
  c = (arb_chunk *) (((uintptr_t) raw + 63) & ~(uintptr_t) 63);
  c->raw = raw;
  c->prev = prev;  c->next = NULL;  c->size = size;
  c->end = chunk_base(c) + size;
  if (prev) prev->next = c;
  else arb_ts.first = c;
  return c;
}

void * arb_talloc_slow(sz n) {
  arb_chunk * c = arb_ts.cur, * nx;
  u8 * p;
  if (c && arb_ts.top && (sz) (arb_ts.end - arb_ts.top) >= n) {
    p = arb_ts.top;  arb_ts.top += n;
    return p;
  }
  nx = c ? c->next : arb_ts.first;
  if (nx && nx->size < n) {
    while (nx) { arb_chunk * t = nx->next;  free(nx->raw);  nx = t; }
    if (c) c->next = NULL;
    else arb_ts.first = NULL;
  }
  if (!nx) nx = chunk_new(n, c);
  arb_ts.cur = nx;
  arb_ts.end = nx->end;
  p = chunk_base(nx);
  arb_ts.top = p + n;
  return p;
}

void arb_tfree_slow(const arb_tmark * m) {
  arb_chunk * c = m->cur;
  if (!c && (c = arb_ts.first)) {
    arb_ts.cur = c;  arb_ts.top = chunk_base(c);  arb_ts.end = c->end;  return;
  }
  arb_ts.cur = c;
  arb_ts.top = m->top;
  arb_ts.end = c ? c->end : NULL;
}

void az_scratch_release(void) {
  arb_chunk * c = arb_ts.first;
  while (c) { arb_chunk * t = c->next;  free(c->raw);  c = t; }
  arb_ts.cur = arb_ts.first = NULL;  arb_ts.top = arb_ts.end = NULL;
}

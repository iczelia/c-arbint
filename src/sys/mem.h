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

#ifndef ARB_MEM_H
#define ARB_MEM_H

#include "sys/common.h"

extern az_alloc_fn arb_alloc_fn;
extern az_realloc_fn arb_realloc_fn;
extern az_free_fn arb_free_fn;

void * arb_alloc(sz n);
void * arb_realloc(void * p, sz old_n, sz new_n);
void arb_free(void * p, sz n);
#define arb_alloc_limbs(n) ((lp) arb_alloc((n) * sizeof (limb)))
#define arb_free_limbs(p, n) arb_free((p), (n) * sizeof (limb))

#if defined(ARB_HAVE_TLS)
#define ARB_TLS __thread
#else
#define ARB_TLS
#endif

typedef struct arb_chunk arb_chunk;
struct arb_chunk { arb_chunk * prev, * next;  u8 * end;  sz size;
                  void * raw; };
typedef struct { u8 * top, * end;  arb_chunk * cur, * first; } arb_tstack;
typedef struct { u8 * top;  arb_chunk * cur; } arb_tmark;

extern ARB_TLS arb_tstack arb_ts;
void * arb_talloc_slow(sz n);
void arb_tfree_slow(const arb_tmark * m);

static INLINE void * arb_talloc(sz n) {
  u8 * p = arb_ts.top;
  n = (n + 63) & ~(sz) 63;
  if (UNLIKELY((sz) (arb_ts.end - p) < n || !p)) return arb_talloc_slow(n);
  arb_ts.top = p + n;
  return p;
}

static INLINE void arb_tfree(const arb_tmark * m) {
  if (UNLIKELY(arb_ts.cur != m->cur)) arb_tfree_slow(m);
  else arb_ts.top = m->top;
}

#define TMP_DECL arb_tmark tmark_
#define TMP_MARK (tmark_.top = arb_ts.top, tmark_.cur = arb_ts.cur)
#define TMP_FREE arb_tfree(&tmark_)
#define TMP_LIMBS(n) ((lp) arb_talloc((sz) (n) * sizeof (limb)))
#define TMP_BYTES(n) ((u8 *) arb_talloc((sz) (n)))

#endif

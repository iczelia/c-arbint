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

#ifndef ARB_CC_X86_H
#define ARB_CC_X86_H

#include "cc/cc.h"

#include <stdlib.h>

enum { RAX, RCX, RDX, RBX, RSP, RBP, RSI, RDI, R8, R9, R10, R11, R12, R13, R14,
  R15 };

enum { XR, XM, XP, XI };
typedef struct { u8 k, r;  i32 d;  i64 i;  const void * p; } xo;

static INLINE int fits8(i64 v) { return v >= -128 && v <= 127; }

typedef struct { u8 sec;  int off, lab; } xfix;
typedef struct { u8 sec;  int off, end;  const void * p; } xabs;
typedef struct {
  VEC(u8) s[2];
  int cs, pend;
  VEC(int) lab;
  VEC(xfix) fix;
  VEC(xabs) abs;
} xasm;

static void xb(xasm * a, int b) { vpush(a->s[a->cs], (u8) b); }
static void x32(xasm * a, u32 v) {
  int i;  Fi(4, xb(a, (int) (v >> (8 * i)) & 0xFF));
}

static void x64(xasm * a, u64 v) {
  int i;  Fi(8, xb(a, (int) (v >> (8 * i)) & 0xFF));
}

static int xhere(xasm * a) { return a->s[a->cs].n; }

static void xrex(xasm * a, int w, int r, const xo * m, int force) {
  int rex = 0x40 | (w ? 8 : 0) | (r & 8 ? 4 : 0) |
      ((m->k == XR || m->k == XM) && (m->r & 8) ? 1 : 0);
  if (rex != 0x40 || force) xb(a, rex);
}

static void xmodrm(xasm * a, int r, const xo * m) {
  int base = m->r & 7;
  r &= 7;
  if (m->k == XR) { xb(a, 0xC0 | r << 3 | base);  return; }
  if (m->k == XP) {
    xabs f;
    xb(a, 0x05 | r << 3);
    f.sec = (u8) a->cs;  f.off = xhere(a);  f.end = 0;  f.p = m->p;
    vpush(a->abs, f);
    a->pend = a->abs.n - 1;
    x32(a, 0);
    return;
  }
  if (m->d == 0 && base != RBP) {
    xb(a, r << 3 | base);
    if (base == RSP) xb(a, 0x24);
  } else if (fits8(m->d)) {
    xb(a, 0x40 | r << 3 | base);
    if (base == RSP) xb(a, 0x24);
    xb(a, m->d & 0xFF);
  } else {
    xb(a, 0x80 | r << 3 | base);
    if (base == RSP) xb(a, 0x24);
    x32(a, (u32) m->d);
  }
}

#endif

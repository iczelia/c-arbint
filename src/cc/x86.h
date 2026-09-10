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

static INLINE xo xr(int r) {
  xo o;  memset(&o, 0, sizeof o);  o.k = XR;  o.r = (u8) r;  return o;
}

static INLINE int fits8(i64 v) { return v >= -128 && v <= 127; }
static INLINE int fits32(i64 v) { return v >= INT32_MIN && v <= INT32_MAX; }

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

static void xend(xasm * a) {
  if (a->pend >= 0) { a->abs.p[a->pend].end = xhere(a);  a->pend = -1; }
}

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

static void xaluw(xasm * a, int op, int w, xo d, xo s) {
  if (s.k == XI) {
    if (fits8(s.i)) {
      xrex(a, w, 0, &d, 0);  xb(a, 0x83);  xmodrm(a, op, &d);
      xb(a, (int) s.i & 0xFF);
    } else { xrex(a, w, 0, &d, 0);  xb(a, 0x81);  xmodrm(a, op, &d);
            x32(a, (u32) s.i); }
  } else if (s.k == XR) { xrex(a, w, s.r, &d, 0);  xb(a, op * 8 + 1);
                         xmodrm(a, s.r, &d); }
  else { xrex(a, w, d.r, &s, 0);  xb(a, op * 8 + 3);  xmodrm(a, d.r, &s); }
  xend(a);
}
#define xalu(a, op, d, s) xaluw((a), (op), 1, (d), (s))

static void xmov(xasm * a, xo d, xo s) {
  if (s.k == XI) {
    if (d.k == XR) {
      if (s.i >= 0 && s.i <= (i64) UINT32_MAX) {
        if (d.r & 8) xb(a, 0x41);
        xb(a, 0xB8 + (d.r & 7));  x32(a, (u32) s.i);
      } else if (fits32(s.i)) { xrex(a, 1, 0, &d, 0);  xb(a, 0xC7);
                               xmodrm(a, 0, &d);  x32(a, (u32) s.i); }
      else {
        xb(a, 0x48 | (d.r & 8 ? 1 : 0));  xb(a, 0xB8 + (d.r & 7));
        x64(a, (u64) s.i);
      }
    } else { xrex(a, 1, 0, &d, 0);  xb(a, 0xC7);  xmodrm(a, 0, &d);
            x32(a, (u32) s.i); }
  } else if (s.k == XR) {
    if (d.k == XR && d.r == s.r) return;
    xrex(a, 1, s.r, &d, 0);  xb(a, 0x89);  xmodrm(a, s.r, &d);
  } else { xrex(a, 1, d.r, &s, 0);  xb(a, 0x8B);  xmodrm(a, d.r, &s); }
  xend(a);
}

static void xzero(xasm * a, int r) {
  xo o = xr(r);  xrex(a, 0, r, &o, 0);  xb(a, 0x31);  xmodrm(a, r, &o);
  xend(a);
}

static void xlea(xasm * a, int r, xo m) {
  xrex(a, 1, r, &m, 0);  xb(a, 0x8D);  xmodrm(a, r, &m);  xend(a);
}

static void ximul(xasm * a, int r, xo s) {
  if (s.k == XI) {
    xo o = xr(r);
    xrex(a, 1, r, &o, 0);
    if (fits8(s.i)) {
      xb(a, 0x6B);  xmodrm(a, r, &o);  xb(a, (int) s.i & 0xFF);
    } else { xb(a, 0x69);  xmodrm(a, r, &o);  x32(a, (u32) s.i); }
  } else { xrex(a, 1, r, &s, 0);  xb(a, 0x0F);  xb(a, 0xAF);
          xmodrm(a, r, &s); }
  xend(a);
}

static void xun(xasm * a, int ext, xo d) {
  xrex(a, 1, 0, &d, 0);  xb(a, 0xF7);  xmodrm(a, ext, &d);  xend(a);
}

static void xshift(xasm * a, int ext, xo d, int n) {
  xrex(a, 1, 0, &d, 0);
  if (n < 0) { xb(a, 0xD3);  xmodrm(a, ext, &d); }
  else { xb(a, 0xC1);  xmodrm(a, ext, &d);  xb(a, n); }
  xend(a);
}

static void xtest(xasm * a, xo d, xo s) {
  if (s.k == XI) {
    xrex(a, 1, 0, &d, 0);  xb(a, 0xF7);  xmodrm(a, 0, &d);  x32(a, (u32) s.i);
  } else { xrex(a, 1, s.r, &d, 0);  xb(a, 0x85);  xmodrm(a, s.r, &d); }
  xend(a);
}

static void xtzcnt(xasm * a, int r, xo s) {
  xb(a, 0xF3);  xrex(a, 1, r, &s, 0);  xb(a, 0x0F);  xb(a, 0xBC);
  xmodrm(a, r, &s);  xend(a);
}

static void xcmov(xasm * a, int cc, int r, xo s) {
  xrex(a, 1, r, &s, 0);  xb(a, 0x0F);  xb(a, 0x40 + cc);  xmodrm(a, r, &s);
  xend(a);
}

static void xsetal(xasm * a, int cc) {
  xb(a, 0x0F);  xb(a, 0x90 + cc);  xb(a, 0xC0);  xb(a, 0x0F);  xb(a, 0xB6);
  xb(a, 0xC0);
}

static void xjcc(xasm * a, int cc, int l) {
  xfix f;
  xb(a, 0x0F);  xb(a, 0x80 + cc);
  f.sec = (u8) a->cs;  f.off = xhere(a);  f.lab = l;
  vpush(a->fix, f);
  x32(a, 0);
}

static void xjmp(xasm * a, int l) {
  xfix f;
  xb(a, 0xE9);
  f.sec = (u8) a->cs;  f.off = xhere(a);  f.lab = l;
  vpush(a->fix, f);
  x32(a, 0);
}

static void xjmpabs(xasm * a, const void * p, int call) {
  xabs f;
  xb(a, call ? 0xE8 : 0xE9);
  f.sec = (u8) a->cs;  f.off = xhere(a);  f.end = f.off + 4;  f.p = p;
  vpush(a->abs, f);
  x32(a, 0);
}

static void xcallm(xasm * a, xo m) {
  xrex(a, 0, 0, &m, 0);  xb(a, 0xFF);  xmodrm(a, 2, &m);  xend(a);
}

static void xjmpm(xasm * a, xo m) {
  xrex(a, 0, 0, &m, 0);  xb(a, 0xFF);  xmodrm(a, 4, &m);  xend(a);
}

static void xpush(xasm * a, int r) {
  if (r & 8) xb(a, 0x41);
  xb(a, 0x50 + (r & 7));
}

static void xpop(xasm * a, int r) {
  if (r & 8) xb(a, 0x41);
  xb(a, 0x58 + (r & 7));
}

static void xret(xasm * a) { xb(a, 0xC3); }
static void xcqo(xasm * a) { xb(a, 0x48);  xb(a, 0x99); }

static void xlink(xasm * a, u8 * p) {
  int i, h = a->s[0].n;
  memcpy(p, a->s[0].p, (sz) a->s[0].n);
  if (a->s[1].n) memcpy(p + h, a->s[1].p, (sz) a->s[1].n);
  Fi(a->fix.n,
    xfix * f = &a->fix.p[i];
    int l = a->lab.p[f->lab], at = f->off + (f->sec ? h : 0), to;
    i32 rel;
    if (l < 0) cc_die("internal error: unbound label %d", f->lab);
    to = (l & ((1 << 30) - 1)) + ((l >> 30) ? h : 0);
    rel = (i32) (to - (at + 4));
    memcpy(p + at, &rel, 4));
  Fi(a->abs.n,
    xabs * f = &a->abs.p[i];
    int at = f->off + (f->sec ? h : 0), end = f->end + (f->sec ? h : 0);
    sd rel = (const u8 *) f->p - (p + end);
    i32 r32 = (i32) rel;
    if (rel != (sd) r32) cc_die("internal error: an address is out of reach");
    memcpy(p + at, &r32, 4));
}

#endif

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

#include "z/z.h"
#include <ctype.h>

static u8 dval[2][256];
static int dval_ready;

static void dval_make(void) {
  int t, c;
  for (t = 0; t < 2; t++)
    for (c = 0; c < 256; c++) {
      int v = 0xFF;
      if (c >= '0' && c <= '9') v = c - '0';
      else if (c >= 'A' && c <= 'Z') v = c - 'A' + 10;
      else if (c >= 'a' && c <= 'z') v = c - 'a' + (t ? 36 : 10);
      else if (isspace(c)) v = 0xFE;
      dval[t][c] = (u8) v;
    }
  __atomic_store_n(&dval_ready, 1, __ATOMIC_RELEASE);
}

#if LB == 64
#define HX_L UINT64_C(0x0101010101010101)

static INLINE u64 hex8(u32 v, u64 c) {
  u64 x = (v >> 24) | ((v >> 8) & 0xff00u) | ((v << 8) & 0xff0000u) |
      ((u64) (v << 24) & 0xff000000u), m;
  x = (x | x << 16) & UINT64_C(0x0000ffff0000ffff);
  x = (x | x << 8) & UINT64_C(0x00ff00ff00ff00ff);
  x = ((x >> 4) & 0x0f * HX_L) | ((x & 0x0f * HX_L) << 8);
  m = ((x + 0x06 * HX_L) >> 4) & HX_L;
  return x + 0x30 * HX_L + m * c;
}

#endif

int az_set_str(az_ptr r, const char * s, int base) {
  int neg = 0, v;
  sz len, i, cap, rn;
  u8 * dig;
  lp t;
  TMP_DECL;
  if (base != 0 && (base < 2 || base > 62)) return -1;
  if ((unsigned) (*s - '0') >= 10) {
    while (isspace((unsigned char) *s)) s++;
    if (*s == '-') { neg = 1;  s++; }
  }
  if (!__atomic_load_n(&dval_ready, __ATOMIC_ACQUIRE)) dval_make();
  if (dval[base > 36][(unsigned char) *s] >= (base ? base : 10)) return -1;
  if (!base) {
    base = 10;
    if (*s == '0') {
      if (s[1] == 'x' || s[1] == 'X') { base = 16;  s += 2; }
      else if (s[1] == 'b' || s[1] == 'B') { base = 2;  s += 2; }
      else { base = 8;  s++; }
      if (!*s) { r->n = 0;  return 0; }
    }
  }
  len = (sz) strlen(s);
  TMP_MARK;
  dig = TMP_BYTES(len + 1);
  cap = 0;
  { const u8 * tv = dval[base > 36];
    u8 bad = 0;
    for (i = 0; i < len; i++) {
      u8 x = tv[(unsigned char) s[i]];
      if (x == 0xFE) continue;
      bad |= (u8) (x >= (u8) base);
      dig[cap++] = x;
    }
    if (bad) { TMP_FREE;  return -1; }
  }
  (void) v;
  if (!cap) { r->n = 0;  TMP_FREE;  return 0; }
  rn = (sz) ((double) cap * 5.96 / LB) + 2;
  t = TMP_LIMBS(rn);
  rn = an_set_str(t, dig, cap, base);
  z_setmag(r, t, rn, neg);
  TMP_FREE;
  return 0;
}

size_t az_sizeinbase(az_srcptr a, int base) {
  ptrdiff_t s = a->n;
  sz n = (sz) (s < 0 ? -s : s);
#if LB == 64
  if ((base == 10 || base == -10) && s) {
    limb h, l,
     bits = (limb) (n * LB - (LB - 1)) +
         (limb) ((LB - 1) ^ arb_clz(a->d[n - 1]));
    UMUL(h, l, bits, UINT64_C(0x4d104d427de7fbcd));
    (void) l;
    return (size_t) h + 1;
  }
#endif
  if (base < 0) base = -base;
  if (s && base >= 2 && !(base & (base - 1))) {
    sz k = (sz) arb_ctz((limb) base), bits = n * LB - (sz) arb_clz(a->d[n - 1]);
    return (size_t) ((bits + k - 1) / k);
  }
  return (size_t) an_sizeinbase(a->d, n, base);
}

char * az_get_str(char * s, int base, az_srcptr a) {
  static const char lo[] =
      "0123456789abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ";
  static const char up[] =
      "0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";
  const char * tab = lo;
  sz n = ZN(a), len, cap;
  int own = s == NULL;
  lp t;
  char * p;
  TMP_DECL;
  if (base < 0) { base = -base;  tab = up; }
  if (base > 36) tab = up;
  if (base < 2 || base > 62) return NULL;
#if LB == 64
  if (base == 16 && n) {
    u64 c = tab == lo ? 39 : 7;
    limb x = a->d[n - 1];
    sz top = (sz) (LB + 3 - arb_clz(x)) / 4, i;
    char hx[16];
    len = top + 16 * (n - 1);
    if (own) s = (char *) arb_alloc(len + 1 + (sz) ZNEG(a));
    p = s;
    if (ZNEG(a)) *p++ = '-';
    arb_st64le(hx, hex8((u32) (x >> 32), c));
    arb_st64le(hx + 8, hex8((u32) x, c));
    memcpy(p, hx + 16 - top, (size_t) top);
    p += top;
    for (i = n - 1; i-- > 0; p += 16) {
      x = a->d[i];
      arb_st64le(p, hex8((u32) (x >> 32), c));
      arb_st64le(p + 8, hex8((u32) x, c));
    }
    *p = 0;
    return s;
  }
#endif
  cap = an_sizeinbase(a->d, n, base) + 2;
  if (own) s = (char *) arb_alloc(cap);
  p = s;
  if (ZNEG(a)) *p++ = '-';
  TMP_MARK;
  t = TMP_LIMBS(n + 1);
  an_copy(t, a->d, n);
  len = an_get_str(p, base, tab, t, n);
  p[len] = 0;
  TMP_FREE;
  if (own) {
    sz used = (sz) (p - s) + len + 1;
    if (used != cap) s = (char *) arb_realloc(s, cap, used);
  }
  return s;
}

size_t az_out_str(FILE * f, int base, az_srcptr a) {
  char * s;
  size_t n, w;
  if (!f) f = stdout;
  s = az_get_str(NULL, base, a);
  if (!s) return 0;
  n = strlen(s);
  w = fwrite(s, 1, n, f);
  arb_free(s, (sz) n + 1);
  return w;
}

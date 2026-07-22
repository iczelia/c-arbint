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
static INLINE u64 asc8(u64 x) {
  u64 t;
  if (((x & UINT64_C(0xF0F0F0F0F0F0F0F0)) |
       (((x + UINT64_C(0x0606060606060606)) & UINT64_C(0xF0F0F0F0F0F0F0F0)) >>
        4)) != UINT64_C(0x3333333333333333))
    return ~(u64) 0;
  t = x - UINT64_C(0x3030303030303030);
  t = (t * 10 + (t >> 8)) & UINT64_C(0x00FF00FF00FF00FF);
  t = (t * 100 + (t >> 16)) & UINT64_C(0x0000FFFF0000FFFF);
  return (t * 10000 + (t >> 32)) & UINT64_C(0xFFFFFFFF);
}

static INLINE u64 asc_part(const char * s, sz m) {
  u64 x = 0;
  sz i;
  if (ARB_LE && ((uintptr_t) s & 4095) <= 4088) x = arb_ld64le(s);
  else for (i = 0; i < m; i++) x |= (u64) (unsigned char) s[i] << (8 * i);
  return x << (8 * (8 - m)) | UINT64_C(0x3030303030303030) >> (8 * m);
}

#define DEC_FAST 24

static int all_dec(const char * s, sz len) {
  u64 acc = 0;
  sz i;
  for (i = 0; i + 8 <= len; i += 8) {
    u64 x = arb_ld64le(s + i);
    acc |= ((x & UINT64_C(0xF0F0F0F0F0F0F0F0)) |
            (((x + UINT64_C(0x0606060606060606)) &
              UINT64_C(0xF0F0F0F0F0F0F0F0)) >> 4)) ^
                  UINT64_C(0x3333333333333333);
  }
  for (; i < len; i++) acc |= (unsigned) (s[i] - '0') >= 10;
  return !acc;
}

static int set_dec(az_ptr r, const char * s, sz len, int neg) {
  u64 w[19 * DEC_FAST / 8 + 2], bad = 0, x;
  limb h, l, c;
  sz nw = 0, m = len & 7, g, j, rn;
  const char * e = s + len;
  lp rp;
  while ((sz) (e - s) >= 8) {
    e -= 8;  x = arb_ld64le(e);  bad |= w[nw++] = asc8(x);
  }
  if (m) bad |= w[nw++] = asc8(asc_part(s, m));
  if (bad >> 63) return 0;
  w[nw] = 0;
  g = (nw + 1) / 2;
  rp = z_room(r, DEC_FAST + 1);
  rp[0] = w[2 * g - 1] * 100000000 + w[2 * g - 2];
  rn = rp[0] != 0;
  while (--g) {
    c = w[2 * g - 1] * 100000000 + w[2 * g - 2];
    if (rn > 4) {
      limb v = c;
      c = an_mul_1(rp, rp, rn, UINT64_C(10000000000000000));
      c += an_add_1(rp, rp, rn, v);
    } else
      for (j = 0; j < rn; j++) {
        UMUL(h, l, rp[j], UINT64_C(10000000000000000));
        l += c;  h += l < c;
        rp[j] = l;  c = h;
      }
    if (c || !rn) rp[rn++] = c;
  }
  r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
  return 1;
}
#endif

#if LB == 64
#define HX_L UINT64_C(0x0101010101010101)
#define HX_H UINT64_C(0x8080808080808080)

static INLINE u64 unhex8(const char * p, u64 * bad) {
  u64 x = arb_ld64le(p), xs = x | HX_H, ys = xs | 0x20 * HX_L, v;
  u64 dig = ((xs - 0x30 * HX_L) & ~(xs - 0x3a * HX_L)) & HX_H;
  u64 let = ((ys - 0x61 * HX_L) & ~(ys - 0x67 * HX_L)) & HX_H;
  *bad |= ((dig | let) ^ HX_H) | (x & HX_H);
  v = (x & 0x0f * HX_L) + ((x >> 6) & HX_L) * 9;
  v = (v << 4 | v >> 8) & UINT64_C(0x00ff00ff00ff00ff);
  v = (v << 8 | v >> 16) & UINT64_C(0x0000ffff0000ffff);
  return (v << 16 | v >> 32) & 0xffffffffu;
}

static INLINE u64 hex8(u32 v, u64 c) {
  u64 x = (v >> 24) | ((v >> 8) & 0xff00u) | ((v << 8) & 0xff0000u) |
      ((u64) (v << 24) & 0xff000000u), m;
  x = (x | x << 16) & UINT64_C(0x0000ffff0000ffff);
  x = (x | x << 8) & UINT64_C(0x00ff00ff00ff00ff);
  x = ((x >> 4) & 0x0f * HX_L) | ((x & 0x0f * HX_L) << 8);
  m = ((x + 0x06 * HX_L) >> 4) & HX_L;
  return x + 0x30 * HX_L + m * c;
}

static int set_hex(az_ptr r, const char * s, sz len, int neg) {
  sz rn = (len + 15) / 16, i = 0;
  const char * e = s + len;
  u64 bad = 0;
  lp rp = z_room(r, rn);
  while (e - s >= 16) {
    e -= 16;
    rp[i] = unhex8(e, &bad) << 32;
    rp[i++] |= unhex8(e + 8, &bad);
  }
  if (e > s) {
    char t[16];
    memset(t, '0', 16);
    memcpy(t + 16 - (e - s), s, (size_t) (e - s));
    rp[i] = unhex8(t, &bad) << 32;
    rp[i] |= unhex8(t + 8, &bad);
  }
  if (bad) return 0;
  rn = an_norm(rp, rn);
  r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
  return 1;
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
#if LB == 64
  if (base == 10 || (!base && (unsigned) (*s - '1') < 9)) {
    len = (sz) strlen(s);
    if (len && len <= 19 * DEC_FAST && set_dec(r, s, len, neg)) return 0;
    if (len > 19 * DEC_FAST && all_dec(s, len)) {
      rn = an_set_str_text(z_room(r, (sz) ((double) len * 3.33 / LB) + 4), s,
                           len, 10);
      r->n = neg ? -(ptrdiff_t) rn : (ptrdiff_t) rn;
      return 0;
    }
    base = 10;
  }
  if (base == 16 && (len = (sz) strlen(s)) && set_hex(r, s, len, neg)) return 0;
#endif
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

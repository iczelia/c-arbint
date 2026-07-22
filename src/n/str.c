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

#include "n/n.h"
#include <math.h>

typedef struct { limb big;  int per, bits; } radix;

static void radix_of(radix * r, int base) {
  limb b = 1;
  int k = 0;
#if LB == 64
  if (base == 10) {
    r->big = UINT64_C(10000000000000000000);  r->per = 19;  r->bits = 0;
    return;
  }
#endif
  r->bits = 0;
  if (!(base & (base - 1))) r->bits = arb_ctz((limb) base);
  while (b <= LMAX / (limb) base) { b *= (limb) base;  k++; }
  r->big = b;  r->per = k;
}

sz an_sizeinbase(clp a, sz n, int base) {
  sz bits;
  radix r;
  n = an_norm(a, n);
  if (!n) return 1;
  bits = n * LB - (sz) arb_clz(a[n - 1]);
  if (base == 10) return (sz) ((double) bits * 0.30102999566398121) + 1;
  radix_of(&r, base);
  if (r.bits) return (bits + (sz) r.bits - 1) / (sz) r.bits;
  return (sz) ((double) bits * (log(2.0) / log((double) base))) + 1;
}

static const char DIG2[201] =
  "0001020304050607080910111213141516171819202122232425262728293031323334353637"
  "3839"
  "4041424344454647484950515253545556575859606162636465666768697071727374757677"
  "7879"
  "8081828384858687888990919293949596979899";

#if LB == 64
static INLINE void dec4(char * s, unsigned v) {
  unsigned h = v / 100;
  memcpy(s, DIG2 + 2 * h, 2);  memcpy(s + 2, DIG2 + 2 * (v - h * 100), 2);
}

static INLINE void dec8(char * s, unsigned v) {
  unsigned h = v / 10000;
  dec4(s, h);  dec4(s + 4, v - h * 10000);
}
#endif

static INLINE void chunk_chars(char * s, limb x, int base, int k,
                               const char * tab) {
#if LB == 64
  if (base == 10) {
    char t[20];
    limb a = x / 100000000, a2 = a / 100000000;
    unsigned c = (unsigned) (x - a * 100000000),
           b = (unsigned) (a - a2 * 100000000), h = (unsigned) a2 / 100;
    t[0] = (char) ('0' + h);
    memcpy(t + 1, DIG2 + 2 * ((unsigned) a2 - h * 100), 2);
    dec8(t + 3, b);  dec8(t + 11, c);
    if (k == 19) memcpy(s, t, 19);
    else memcpy(s, t + 19 - k, (size_t) k);
    return;
  }
#endif
  if (base == 10) {
    while (k >= 2) {
      limb q = x / 100;
      unsigned d = (unsigned) (x - q * 100);
      k -= 2;
      memcpy(s + k, DIG2 + 2 * d, 2);
      x = q;
    }
    if (k) s[0] = (char) ('0' + x);
    return;
  }
  while (k--) { s[k] = tab[x % (limb) base];  x /= (limb) base; }
}

static INLINE int ndigits(limb x, int base) {
  int k = 0;
#if LB == 64
  if (base == 10) {
    static const limb P10[20] = {
      UINT64_C(1), UINT64_C(10), UINT64_C(100), UINT64_C(1000), UINT64_C(10000),
      UINT64_C(100000), UINT64_C(1000000), UINT64_C(10000000),
      UINT64_C(100000000), UINT64_C(1000000000), UINT64_C(10000000000),
      UINT64_C(100000000000), UINT64_C(1000000000000), UINT64_C(10000000000000),
      UINT64_C(100000000000000), UINT64_C(1000000000000000),
      UINT64_C(10000000000000000), UINT64_C(100000000000000000),
      UINT64_C(1000000000000000000),
      UINT64_C(10000000000000000000) };
    if (!x) return 0;
    k = ((LB - arb_clz(x)) * 1233) >> 12;
    return k + (x >= P10[k]);
  }
#endif
  while (x) { x /= (limb) base;  k++; }
  return k;
}

static sz gs_basecase(char * s, lp a, sz n, int base, const radix * r, sz pad,
                      const char * tab) {
  char * buf, * e;
  sz cap = 0, len;
  limb top;
  int k;
  TMP_DECL;
  n = an_norm(a, n);
  TMP_MARK;
  if (pad) { buf = s;  e = s + pad; }
  else {
    cap = (n * LB / (sz) arb_ilog2(r->big) + 2) * (sz) r->per;
    buf = (char *) TMP_BYTES(cap);
    e = buf + cap;
  }
  while (n > 1 || (n == 1 && a[0] >= r->big)) {
    limb x = an_divrem_1(a, a, n, r->big);
    n -= !a[n - 1];
    e -= r->per;
    chunk_chars(e, x, base, r->per, tab);
  }
  top = n ? a[0] : 0;
  k = ndigits(top, base);
  e -= k;
  chunk_chars(e, top, base, k, tab);
  if (pad) { memset(s, '0', (size_t) (e - s));  TMP_FREE;  return pad; }
  if (e == buf + cap) { s[0] = '0';  TMP_FREE;  return 1; }
  if (!k) while (*e == '0') e++;
  len = (sz) (buf + cap - e);
  memcpy(s, e, (size_t) len);
  TMP_FREE;
  return len;
}

typedef struct { lp p[48];  sz n[48], z[48], digits[48];  int count; } powtab;

static void powtab_make(powtab * t, const radix * r, sz need) {
  sz e[48], x = need / 2;
  int m = 0, k;
  while (x > 1 && m < 46) { e[m++] = x;  x /= 2; }
  e[m++] = 1;
  t->p[0] = TMP_LIMBS(1);  t->p[0][0] = r->big;  t->n[0] = 1;  t->z[0] = 0;
  t->digits[0] = (sz) r->per;
  for (k = 1; k < m; k++) {
    sz ex = e[m - 1 - k], h = t->n[k - 1], qn, s = 0;
    lp q = TMP_LIMBS(2 * h + 1);
    an_sqr(q, t->p[k - 1], h);
    qn = an_norm(q, 2 * h);
    if (ex != 2 * e[m - k]) {
      q[qn] = an_mul_1(q, q, qn, r->big);  qn += q[qn] != 0;
    }
    while (!q[s]) s++;
    t->p[k] = q + s;  t->n[k] = qn - s;  t->z[k] = 2 * t->z[k - 1] + s;
    t->digits[k] = ex * (sz) r->per;
  }
  t->count = m;
}

static sz gs_dc(char * s, lp a, sz n, int base, const radix * r, sz pad,
                const powtab * t, int k, const char * tab) {
  lp q, rem;
  sz qn, done, hi_pad, z, pn;
  TMP_DECL;
  n = an_norm(a, n);
  if (n < an_k.str_dc || k < 0) return gs_basecase(s, a, n, base, r, pad, tab);
  while (k >= 0 && (t->n[k] + t->z[k] > n
                    || (t->n[k] + t->z[k] == n &&
                        an_cmp(a + t->z[k], t->p[k], t->n[k]) < 0))) k--;
  if (k < 0) return gs_basecase(s, a, n, base, r, pad, tab);
  TMP_MARK;
  z = t->z[k];  pn = t->n[k] + z;
  qn = n - pn + 1;
  q = TMP_LIMBS(qn);  rem = TMP_LIMBS(pn);
  an_tdiv_qr(q, rem + z, a + z, n - z, t->p[k], t->n[k]);
  an_copy(rem, a, z);
  hi_pad = pad ? pad - t->digits[k] : 0;
  done = gs_dc(s, q, qn, base, r, hi_pad, t, k - 1, tab);
  done += gs_dc(s + done, rem, pn, base, r, t->digits[k], t, k - 1, tab);
  TMP_FREE;
  return done;
}

static sz gs_pow2(char * s, clp a, sz n, int bits, const char * tab) {
  sz nbits = n * LB - (sz) arb_clz(a[n - 1]),
   nd = (nbits + (sz) bits - 1) / (sz) bits, i;
  limb mask = ((limb) 1 << bits) - 1;
  for (i = 0; i < nd; i++) {
    sz bit = (nd - 1 - i) * (sz) bits, w = bit / LB;
    unsigned o = (unsigned) (bit % LB);
    limb v = a[w] >> o;
    if (o + (unsigned) bits > LB && w + 1 < n) v |= a[w + 1] << (LB - o);
    s[i] = tab[v & mask];
  }
  return nd;
}

sz an_get_str(char * s, int base, const char * tab, lp a, sz n) {
  radix r;
  powtab t;
  sz len;
  TMP_DECL;
  n = an_norm(a, n);
  if (!n) { s[0] = '0';  return 1; }
  radix_of(&r, base);
  if (r.bits) return gs_pow2(s, a, n, r.bits, tab);
  if (n < an_k.str_dc) return gs_basecase(s, a, n, base, &r, 0, tab);
  TMP_MARK;
  powtab_make(&t, &r, n);
  len = gs_dc(s, a, n, base, &r, 0, &t, t.count - 1, tab);
  TMP_FREE;
  return len;
}

#if LB == 64
static INLINE u64 dig8(const u8 * s, unsigned off) {
  u64 x = arb_ld64le(s) - off * UINT64_C(0x0101010101010101);
  x = (x * 10 + (x >> 8)) & UINT64_C(0x00FF00FF00FF00FF);
  x = (x * 100 + (x >> 16)) & UINT64_C(0x0000FFFF0000FFFF);
  return (x * 10000 + (x >> 32)) & UINT64_C(0xFFFFFFFF);
}
#endif

static sz ss_basecase(lp r, const u8 * s, sz len, int base, const radix * rx,
                      unsigned off) {
  sz rn = 0, i = 0, first = len % (sz) rx->per;
  int j;
  if (!first) first = (sz) rx->per;
  while (i < len) {
    sz take = i == 0 ? first : (sz) rx->per;
    limb v = 0, m = 1, c;
#if LB == 64
    if (base == 10 && take == 19) {
      v = (limb) dig8(s + i, off) * UINT64_C(100000000000) +
          (limb) dig8(s + i + 8, off) * 1000 +
          (limb) s[i + 16] * 100 + (limb) s[i + 17] * 10 + s[i + 18] - off *
              111;
      m = rx->big;
    } else
#endif
    for (j = 0; j < (int) take; j++) {
      v = v * (limb) base + s[i + (sz) j] - off;  m *= (limb) base;
    }
    i += take;
    if (!rn) { if (v) { r[0] = v;  rn = 1; } continue; }
    c = an_mul_1(r, r, rn, m);
    c += an_add_1(r, r, rn, v);
    if (c) r[rn++] = c;
  }
  return rn;
}

static sz ss_dc(lp r, const u8 * s, sz len, int base, const radix * rx,
                const powtab * t, int k, unsigned off) {
  sz hn, ln, rn, z;
  lp hi, lo;
  TMP_DECL;
  while (k >= 0 && t->digits[k] >= len) k--;
  if (k < 0 || len < (sz) rx->per * an_k.str_dc * 2)
    return ss_basecase(r, s, len, base, rx, off);
  TMP_MARK;
  hi = TMP_LIMBS(len / (sz) rx->per + 2);
  z = t->z[k];
  lo = TMP_LIMBS(t->n[k] + z + 1);
  hn = ss_dc(hi, s, len - t->digits[k], base, rx, t, k - 1, off);
  ln = ss_dc(lo, s + len - t->digits[k], t->digits[k], base, rx, t, k - 1, off);
  if (!hn) { an_copy(r, lo, ln);  TMP_FREE;  return ln; }
  if (hn >= t->n[k]) an_mul(r + z, hi, hn, t->p[k], t->n[k]);
  else an_mul(r + z, t->p[k], t->n[k], hi, hn);
  rn = hn + t->n[k] + z;
  if (ln <= z) { an_copy(r, lo, ln);  an_zero(r + ln, z - ln); }
  else {
    limb c;
    an_copy(r, lo, z);
    c = an_add(r + z, r + z, rn - z, lo + z, ln - z);
    if (c) r[rn++] = c;
  }
  rn = an_norm(r, rn);
  TMP_FREE;
  return rn;
}

static sz ss_pow2(lp r, const u8 * s, sz len, int bits, unsigned off) {
  sz rn = (len * (sz) bits + LB - 1) / LB, i;
  an_zero(r, rn);
  for (i = 0; i < len; i++) {
    sz bit = (len - 1 - i) * (sz) bits, w = bit / LB;
    unsigned o = (unsigned) (bit % LB);
    limb v = s[i] - off;
    r[w] |= v << o;
    if (o + (unsigned) bits > LB) r[w + 1] |= v >> (LB - o);
  }
  return an_norm(r, rn);
}

static sz set_str(lp r, const u8 * s, sz len, int base, unsigned off) {
  radix rx;
  powtab t;
  sz rn;
  TMP_DECL;
  while (len && *s == off) { s++;  len--; }
  if (!len) return 0;
  radix_of(&rx, base);
  if (rx.bits) return ss_pow2(r, s, len, rx.bits, off);
  if (len < (sz) rx.per * an_k.str_dc * 2)
    return ss_basecase(r, s, len, base, &rx, off);
  TMP_MARK;
  powtab_make(&t, &rx, len / (sz) rx.per + 1);
  rn = ss_dc(r, s, len, base, &rx, &t, t.count - 1, off);
  TMP_FREE;
  return rn;
}

sz an_set_str(lp r, const u8 * s, sz len, int base) {
  return set_str(r, s, len, base, 0);
}

sz an_set_str_text(lp r, const char * s, sz len, int base) {
  return set_str(r, (const u8 *) s, len, base, '0');
}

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
#include "sys/cpu.h"

static INLINE void lg(lp r, clp a, clp b, sz n, int op) {
  sz i;
  if (n > 8) { an_logic(r, a, b, n, op);  return; }
  switch (op) {
  case AN_AND: Fi(n, r[i] = a[i] & b[i]);  break;
  case AN_IOR: Fi(n, r[i] = a[i] | b[i]);  break;
  case AN_XOR: Fi(n, r[i] = a[i] ^ b[i]);  break;
  case AN_ANDN: Fi(n, r[i] = a[i] & ~b[i]);  break;
  default: Fi(n, r[i] = a[i] | ~b[i]);  break;
  }
}

static INLINE sz lg_short(lp r, clp a, sz an, clp b, sz bn, int bneg, int op,
                          int neg, sz n) {
  limb ba = 1, bb = (limb) bneg, cc = (limb) neg, x, y, v;
  sz i;
  for (i = 0; i < n; i++) {
    x = i < an ? a[i] : 0;  y = i < bn ? b[i] : 0;
    v = x - ba;  ba = x < ba;  x = v;
    v = y - bb;  bb = y < bb;  y = v;
    v = op == AN_AND ? y & ~x : op == AN_IOR ? x & ~y : op == AN_XOR ? x ^ y :
        op == AN_ANDN ? x | y : x & y;
    x = v + cc;  cc = x < cc;
    r[i] = x;
  }
  if (cc) r[n++] = 1;
  return n;
}

static INLINE void lg2(lp r, clp x0, clp y0, clp x, clp y, sz lo, sz m,
                       int op) {
  lg(r, x0, y0, lo, op);
  if (m > lo) lg(r + lo, x + lo, y + lo, m - lo, op);
}

static NOINLINE void logic_neg(az_ptr r, az_srcptr a, az_srcptr b, int op) {
  sz an = ZN(a), bn = ZN(b), m, n;
  int neg;
  lp rp, ap, bq;
  clp bp;
  limb c;
  TMP_DECL;
  if (a->n >= 0) { az_srcptr t = a;  a = b;  b = t;  SWAP(sz, an, bn); }
  { sz za = 0, zb = 0, lo, i;
    int bneg = b->n < 0, lop, sw;
    limb ta[8], tb[8];
    clp lng;
    m = MIN(an, bn);
    if (an == 1 && bn == 1) {
      limb x = a->d[0] - 1, y = b->d[0], v;
      if (!bneg) v = op == AN_AND ? y & ~x : op == AN_IOR ? x & ~y : x ^ y;
      else { y--;  v = op == AN_AND ? x | y : op == AN_IOR ? x & y : x ^ y; }
      neg = bneg ? op != AN_XOR : op != AN_AND;
      rp = z_need(r, 2);
      if (!neg) { rp[0] = v;  r->n = v != 0;  return; }
      rp[0] = v + 1;  rp[1] = 1;
      r->n = v + 1 ? -1 : -2;
      return;
    }
    if (an <= 5 && bn <= 5) {
      if (!bneg) neg = op != AN_AND;
      else neg = op != AN_XOR;
      n = !bneg ? (op == AN_AND ? bn : op == AN_IOR ? an : MAX(an, bn)) :
          op == AN_IOR ? m : MAX(an, bn);
      rp = z_need(r, n + 1);
      ap = a->d;  bp = b->d;
      if (!bneg) {
        if (op == AN_AND) n = lg_short(rp, ap, an, bp, bn, 0, AN_AND, 0, n);
        else if (op == AN_IOR)
          n = lg_short(rp, ap, an, bp, bn, 0, AN_IOR, 1, n);
        else n = lg_short(rp, ap, an, bp, bn, 0, AN_XOR, 1, n);
      } else {
        if (op == AN_AND) n = lg_short(rp, ap, an, bp, bn, 1, AN_ANDN, 1, n);
        else if (op == AN_IOR)
          n = lg_short(rp, ap, an, bp, bn, 1, AN_IORN, 1, n);
        else n = lg_short(rp, ap, an, bp, bn, 1, AN_XOR, 0, n);
      }
      z_fix(r, n, neg);
      return;
    }
    if (a->d[0] && (!bneg || b->d[0])) lo = 1;
    else {
      while (!a->d[za]) za++;
      if (bneg) while (!b->d[zb]) zb++;
      lo = MAX(za, zb) + 1;
    }
    if (lo <= m && lo <= 8) {
      if (!bneg) {
        if (op == AN_AND) { lop = AN_ANDN;  sw = 1;  n = bn;  neg = 0; }
        else if (op == AN_IOR) { lop = AN_ANDN;  sw = 0;  n = an;  neg = 1; }
        else { lop = AN_XOR;  sw = 0;  n = MAX(an, bn);  neg = 1; }
      } else {
        sw = 0;
        if (op == AN_AND) { lop = AN_IOR;  n = MAX(an, bn);  neg = 1; }
        else if (op == AN_IOR) { lop = AN_AND;  n = m;  neg = 1; }
        else { lop = AN_XOR;  n = MAX(an, bn);  neg = 0; }
      }
      rp = z_need(r, n + 1);
      ap = a->d;  bp = b->d;
      if (lo == 1) { ta[0] = ap[0] - 1;  tb[0] = bp[0] - (limb) bneg; }
      else Fi(lo, ta[i] = i < za ? LMAX : i == za ? ap[i] - 1 : ap[i];
                  tb[i] = !bneg || i > zb ? bp[i] : i < zb ? LMAX : bp[i] - 1);
      if (sw) lg2(rp, tb, ta, bp, ap, lo, m, AN_ANDN);
      else if (lop == AN_ANDN) lg2(rp, ta, tb, ap, bp, lo, m, AN_ANDN);
      else if (lop == AN_XOR) lg2(rp, ta, tb, ap, bp, lo, m, AN_XOR);
      else if (lop == AN_IOR) lg2(rp, ta, tb, ap, bp, lo, m, AN_IOR);
      else lg2(rp, ta, tb, ap, bp, lo, m, AN_AND);
      lng = an > bn ? ap : bp;
      if (n > m && rp != lng) an_copy(rp + m, lng + m, n - m);
      if (neg) {
        for (i = 0; i < n && rp[i] == LMAX; i++) rp[i] = 0;
        if (i < n) rp[i]++;
        else rp[n++] = 1;
      }
      z_fix(r, n, neg);
      return;
    }
  }
  TMP_MARK;
  ap = TMP_LIMBS(an + bn);
  an_sub_1(ap, a->d, an, 1);
  bq = NULL;
  if (b->n < 0) { bq = ap + an;  an_sub_1(bq, b->d, bn, 1); }
  m = MIN(an, bn);
  if (!bq) {
    if (op == AN_AND) {
      rp = z_need(r, bn);  bp = b->d;
      lg(rp, bp, ap, m, AN_ANDN);
      if (rp != bp) an_copy(rp + m, bp + m, bn - m);
      z_fix(r, bn, 0);
      TMP_FREE;
      return;
    }
    n = op == AN_IOR ? an : MAX(an, bn);
    rp = z_need(r, n + 1);  bp = b->d;
    if (op == AN_IOR) lg(rp, ap, bp, m, AN_ANDN);
    else {
      lg(rp, ap, bp, m, AN_XOR);  if (bn > an) an_copy(rp + m, bp + m, bn - m);
    }
    if (an > m) an_copy(rp + m, ap + m, an - m);
    neg = 1;
  } else {
    clp hi = an >= bn ? ap : bq;
    n = op == AN_IOR ? m : MAX(an, bn);
    rp = z_need(r, n + 1);
    if (op == AN_AND) lg(rp, ap, bq, m, AN_IOR);
    else if (op == AN_IOR) lg(rp, ap, bq, m, AN_AND);
    else lg(rp, ap, bq, m, AN_XOR);
    if (n > m) an_copy(rp + m, hi + m, n - m);
    neg = op != AN_XOR;
  }
  if (neg) {
    c = an_add_1(rp, rp, n, 1);
    rp[n] = c;
    n += c != 0;
  }
  z_fix(r, n, neg);
  TMP_FREE;
}

static INLINE void logic(az_ptr r, az_srcptr a, az_srcptr b, int op) {
  sz an, bn, m;
  lp rp;
  if (a->n < 0 || b->n < 0) { logic_neg(r, a, b, op);  return; }
  an = (sz) a->n;  bn = (sz) b->n;
  if (op == AN_AND) {
    m = MIN(an, bn);
    rp = z_need(r, m);
    lg(rp, a->d, b->d, m, AN_AND);
    z_fix(r, m, 0);
    return;
  }
  if (an < bn) { az_srcptr t = a;  a = b;  b = t;  SWAP(sz, an, bn); }
  rp = z_need(r, an);
  lg(rp, a->d, b->d, bn, op);
  if (rp != a->d && an > bn) an_copy(rp + bn, a->d + bn, an - bn);
  z_fix(r, an, 0);
}

void az_and(az_ptr r, az_srcptr a, az_srcptr b) { logic(r, a, b, AN_AND); }
void az_ior(az_ptr r, az_srcptr a, az_srcptr b) { logic(r, a, b, AN_IOR); }
void az_xor(az_ptr r, az_srcptr a, az_srcptr b) { logic(r, a, b, AN_XOR); }

static NOINLINE void com_run(az_ptr r, az_srcptr a, sz n) {
  clp ap;
  lp rp;
  sz i = 0;
  int pos = a->n >= 0;
  limb c;
  rp = z_need(r, n + pos);
  ap = a->d;
  if (pos) {
    while (i < n && ap[i] == LMAX) rp[i++] = 0;
    if (i == n) { rp[n] = 1;  r->n = -(ptrdiff_t) (n + 1);  return; }
    rp[i] = ap[i] + 1;
  } else {
    while (!ap[i]) rp[i++] = LMAX;
    rp[i] = ap[i] - 1;
  }
  if (rp != ap && ++i < n) an_copy(rp + i, ap + i, n - i);
  c = rp[n - 1];
  r->n = pos ? -(ptrdiff_t) n : (ptrdiff_t) (n - !c);
}

void az_com(az_ptr r, az_srcptr a) {
  sz n = ZN(a), i;
  lp rp;
  clp ap;
  limb x;
  int pos = a->n >= 0;
  if (a->n == 1 && r->cap >= 2) {
    x = a->d[0] + 1;
    rp = r->d;
    rp[0] = x;  rp[1] = 1;
    r->n = x ? -1 : -2;
    return;
  }
  if (LIKELY(n - 2 < 15)) {
    ap = a->d;  x = ap[0];
    if (UNLIKELY(r == a || r->cap <= (size_t) n || x == (pos ? LMAX : 0))) {
      com_run(r, a, n);  return;
    }
    rp = r->d;
    rp[0] = pos ? x + 1 : x - 1;
    r->n = pos ? -(ptrdiff_t) n : (ptrdiff_t) n;
    if (n <= 4) {
      rp[1] = ap[1];  rp[n - 1] = ap[n - 1];
      if (n == 4) rp[2] = ap[2];
      return;
    }
    for (i = 1; i + 2 <= n; i += 2) {
      limb y = ap[i], z = ap[i + 1];  rp[i] = y;  rp[i + 1] = z;
    }
    if (i < n) rp[i] = ap[i];
    return;
  }
  if (n <= 1) {
    limb v = n ? a->d[0] : 0;
    if (pos) {
      rp = z_need(r, 2);
      rp[0] = v + 1;  rp[1] = 1;
      r->n = v + 1 ? -1 : -2;
    } else {
      z_need(r, 1)[0] = v - 1;
      r->n = v != 1;
    }
    return;
  }
  com_run(r, a, n);
}

#if ARB_X64 && LB == 64
static INLINE sz popc1(limb x) {
  limb c;
  __asm__("popcnt %1, %0" : "=r" (c) : "rm" (x));
  return (sz) c;
}
#define POPC_OK(n) ((n) <= 8 && an_k.tier >= CPU_AVX2)
#define POPC_M(x, c) (popc1(x) & -(sz) (c))
#define POPC_8(x, o) \
  (popc1(x((o))) + popc1(x((o) + 2)) + popc1(x((o) + 4)) + \
   popc1(x((o) + 6)) + (popc1(x((o) + 1)) + popc1(x((o) + 3)) + \
                        popc1(x((o) + 5)) + popc1(x((o) + 7))))
#define POPC_UP8(c, n, x, o) do { \
  if ((n) <= 2) { \
    c = (n) ? popc1(x((o))) : 0; \
    if ((n) == 2) c += popc1(x((o) + 1)); \
  } else if ((n) <= 4) { \
    c = popc1(x((o))) + popc1(x((o) + 1)) + popc1(x((o) + (n) - 1)) + \
        POPC_M(x((o) + 2), (n) == 4); \
  } else if ((n) == 8) { \
    c = POPC_8(x, o); \
  } else { \
    sz c1_ = popc1(x((o) + 1)) + popc1(x((o) + 3)); \
    c = popc1(x((o))) + popc1(x((o) + 2)) + popc1(x((o) + (n) - 1)); \
    if ((n) >= 6) { \
      c1_ += popc1(x((o) + 4)); \
      if ((n) == 7) c += popc1(x((o) + 5)); \
    } \
    c += c1_; \
  } } while (0)
#define POPC_FEW(c, n, x) POPC_UP8(c, n, x, 0)
#else
#define POPC_OK(n) 0
#define popc1(x) ((sz) arb_popc(x))
#define POPC_FEW(c, n, x) do { (void) x(0); } while (0)
#endif

size_t az_popcount(az_srcptr a) {
  sz n = (sz) a->n, c = 0;
  if (LIKELY(POPC_OK(n))) {
    clp d = a->d;
    if ((size_t) n - 1 < 2) {
      c = popc1(d[0]);
      if (n == 2) c += popc1(d[1]);
      return (size_t) c;
    }
#define X(i) d[i]
    POPC_FEW(c, n, X);
#undef X
    return (size_t) c;
  }
#if ARB_X64 && LB == 64
  if (UNLIKELY(an_k.tier == CPU_AVX2) && (size_t) n < AN_POPC_VMIN)
    return (size_t) an_popcount_x64(a->d, n);
#endif
  if (a->n < 0) return SIZE_MAX;
  return (size_t) an_popcount(a->d, n);
}

static size_t hamdist_n(clp x, sz xn, clp y, sz yn) {
  sz c = 0;
  if (xn < yn) { SWAP(clp, x, y);  SWAP(sz, xn, yn); }
  if (POPC_OK(xn) && xn == yn) {
#define X(i) (x[i] ^ y[i])
    POPC_FEW(c, xn, X);
#undef X
    return (size_t) c;
  }
  if (xn == yn) return (size_t) an_hamdist(x, y, xn);
  return (size_t) (an_hamdist(x, y, yn) + an_popcount(x + yn, xn - yn));
}

size_t az_hamdist(az_srcptr a, az_srcptr b) {
  sz an = ZN(a), bn = ZN(b);
  size_t h;
  lp t;
  TMP_DECL;
  if ((a->n < 0) != (b->n < 0)) return SIZE_MAX;
  if (a->n >= 0) return hamdist_n(a->d, an, b->d, bn);
  TMP_MARK;
  t = TMP_LIMBS(an + bn);
  an_sub_1(t, a->d, an, 1);  an_sub_1(t + an, b->d, bn, 1);
  h = hamdist_n(t, an, t + an, bn);
  TMP_FREE;
  return h;
}

int (az_tstbit)(az_srcptr a, size_t bit) {
  sz n = ZN(a), w = (sz) (bit / LB), i;
  unsigned s = (unsigned) (bit % LB);
  limb x;
  if (a->n >= 0) return w < n ? (int) ((a->d[w] >> s) & 1) : 0;
  if (w >= n) return 1;
  for (i = 0; i < w && !a->d[i]; i++) ;
  x = a->d[w];
  if (i == w) x = x - 1;
  return (int) ((~x >> s) & 1);
}

static NOINLINE void bitop(az_ptr r, size_t bit, int op) {
  sz n = ZN(r), w = (sz) (bit / LB);
  limb mask = (limb) 1 << (bit % LB);
  int cur = az_tstbit(r, bit), want = op == 0 ? 1 : op == 1 ? 0 : !cur;
  if (cur == want) return;
  if (want) {
    an_sub_1(r->d + w, r->d + w, n - w, mask);
    z_fix(r, n, 1);
    return;
  }
  if (w >= n) {
    lp rp = z_need(r, w + 1);
    an_zero(rp + n, w - n);
    rp[w] = mask;
    r->n = -(ptrdiff_t) (w + 1);
    return;
  }
  { lp rp = z_need(r, n + 1);
    limb c = an_add_1(rp + w, rp + w, n - w, mask);
    rp[n] = c;
    r->n = -(ptrdiff_t) (n + (c != 0));
  }
}

static NOINLINE void bit_grow(az_ptr r, sz w, limb mask) {
  sz n = (sz) r->n;
  lp rp = z_need(r, w + 1);
  an_zero(rp + n, w - n);
  rp[w] = mask;
  r->n = (ptrdiff_t) (w + 1);
}

void az_setbit(az_ptr r, size_t bit) {
  sz w = (sz) (bit / LB);
  limb mask = (limb) 1 << (bit % LB);
  if (r->n < 0) { bitop(r, bit, 0);  return; }
  if (w < (sz) r->n) { r->d[w] |= mask;  return; }
  if (w == (sz) r->n && r->cap > (size_t) w) {
    r->d[w] = mask;  r->n = (ptrdiff_t) w + 1;  return;
  }
  bit_grow(r, w, mask);
}

void az_clrbit(az_ptr r, size_t bit) {
  sz w = (sz) (bit / LB);
  limb x;
  if (r->n < 0) { bitop(r, bit, 1);  return; }
  if (w >= (sz) r->n) return;
  x = r->d[w] & ~((limb) 1 << (bit % LB));
  r->d[w] = x;
  if (!x && w + 1 == (sz) r->n) z_fix(r, w, 0);
}

void az_combit(az_ptr r, size_t bit) {
  sz w = (sz) (bit / LB);
  limb mask = (limb) 1 << (bit % LB), x;
  if (r->n < 0) { bitop(r, bit, 2);  return; }
  if (w >= (sz) r->n) { bit_grow(r, w, mask);  return; }
  x = r->d[w] ^ mask;
  r->d[w] = x;
  if (!x && w + 1 == (sz) r->n) z_fix(r, w, 0);
}

static NOINLINE size_t scan_neg(az_srcptr a, size_t from, int want) {
  sz n = ZN(a), w = (sz) (from / LB), z = 0;
  unsigned s = (unsigned) (from % LB);
  clp d = a->d;
  limb x;
  if (w >= n) return want ? from : SIZE_MAX;
  while (!d[z]) z++;
#define TW(w) ((w) < z ? 0 : (w) == z ? -d[z] : ~d[w])
  x = (want ? TW(w) : ~TW(w)) & (LMAX << s);
  while (!x) {
    if (++w >= n) return want ? (size_t) n * LB : SIZE_MAX;
    x = want ? TW(w) : ~TW(w);
  }
#undef TW
  return (size_t) w * LB + (size_t) arb_ctz(x);
}

static INLINE size_t scan(az_srcptr a, size_t from, int want) {
  sz n = ZN(a), w = (sz) (from / LB);
  limb x;
  if (a->n < 0) return scan_neg(a, from, want);
  if (w >= n) return want ? SIZE_MAX : from;
  x = (want ? a->d[w] : ~a->d[w]) & (LMAX << (from % LB));
  while (!x) {
    if (++w >= n) return want ? SIZE_MAX : (size_t) n * LB;
    x = want ? a->d[w] : ~a->d[w];
  }
  return (size_t) w * LB + (size_t) arb_ctz(x);
}

size_t az_scan0(az_srcptr a, size_t from) { return scan(a, from, 0); }
size_t az_scan1(az_srcptr a, size_t from) { return scan(a, from, 1); }

size_t az_nbits(az_srcptr a) {
  sz n = ZN(a);
  return n ? (size_t) (n * LB - (sz) arb_clz(a->d[n - 1])) : 0;
}

static int native_big(void) {
  const u16 one = 1;
  return *(const u8 *) &one == 0;
}

static INLINE size_t byte_at(size_t j, size_t count, int order, size_t size,
                             int endian) {
  size_t w = j / size, k = j % size;
  return (order < 0 ? w : count - 1 - w) * size +
      (endian < 0 ? k : size - 1 - k);
}

#if ARB_LE && LB == 64
static INLINE u64 bswap64(u64 x) {
#if ARB_GNU
  return __builtin_bswap64(x);
#else
  x = (x >> 32) | (x << 32);
  x = ((x & UINT64_C(0xffff0000ffff0000)) >> 16) |
      ((x & UINT64_C(0x0000ffff0000ffff)) << 16);
  return ((x & UINT64_C(0xff00ff00ff00ff00)) >> 8) |
      ((x & UINT64_C(0x00ff00ff00ff00ff)) << 8);
#endif
}
#endif

static void import_bytes(lp rp, sz rn, size_t count, int order, size_t size,
                         int endian, const u8 * b) {
  size_t nb = count * size, j = 0, i;
#if ARB_LE && LB == 64
  u64 x;
  if (size == 8) {
    if (order < 0 && endian < 0) { memcpy(rp, b, nb);  return; }
    Fi(count,
      memcpy(&x, b + (order < 0 ? i : count - 1 - i) * 8, 8);
      rp[i] = endian < 0 ? x : bswap64(x));
    return;
  }
  if (size == 1 && order < 0) {
    if (nb % 8) rp[nb / 8] = 0;
    memcpy(rp, b, nb);
    return;
  }
  if (size == 1) {
    for (; j + 8 <= nb; j += 8) {
      memcpy(&x, b + nb - 8 - j, 8);  rp[j / 8] = bswap64(x);
    }
  }
#endif
  for (i = (sz) (j / sizeof (limb)); i < (size_t) rn; i++) rp[i] = 0;
  for (; j < nb; j++) rp[j / sizeof (limb)] |= (limb)
    b[byte_at(j, count, order, size, endian)] << (8 * (j % sizeof (limb)));
}

static void export_bytes(u8 * b, size_t cnt, int order, size_t size, int endian,
                         clp a, sz an) {
  size_t nb = cnt * size, j = 0, i;
#if ARB_LE && LB == 64
  if (size == 8) {
    if (order < 0 && endian < 0) { memcpy(b, a, nb);  return; }
    Fi(cnt,
      u64 x = endian < 0 ? a[i] : bswap64(a[i]);
      memcpy(b + (order < 0 ? i : cnt - 1 - i) * 8, &x, 8));
    return;
  }
  if (size == 1 && order < 0) { memcpy(b, a, nb);  return; }
  if (size == 1) {
    for (; j + 8 <= nb; j += 8) {
      u64 x = bswap64(a[j / 8]);  memcpy(b + nb - 8 - j, &x, 8);
    }
  }
#endif
  for (; j < nb; j++) {
    sz w = (sz) (j / sizeof (limb));
    b[byte_at(j, cnt, order, size, endian)] =
        (u8) (w < an ? a[w] >> (8 * (j % sizeof (limb))) : 0);
  }
  (void) i;
}

#define Z_COPYB_MAX 64

static NOINLINE void import_any(az_ptr r, size_t count, int order,
                                size_t size, int endian, size_t nails,
                                const void * p) {
  const u8 * b = (const u8 *) p;
  size_t wbits = size * 8 - nails, i, k;
  sz rn = (sz) ((count * wbits + LB - 1) / LB) + 1, bitpos = 0;
  lp rp;
  if (!endian) endian = native_big() ? 1 : -1;
  rp = z_room(r, rn);
  if (!nails) {
    import_bytes(rp, rn, count, order, size, endian, b);
    z_fix(r, (sz) ((count * size + sizeof (limb) - 1) / sizeof (limb)), 0);
    return;
  }
  an_zero(rp, rn);
  for (i = 0; i < count; i++) {
    const u8 * wd = b + (order < 0 ? i : count - 1 - i) * size;
    size_t got = 0;
    for (k = 0; k < size && got < wbits; k++) {
      u8 byte = wd[endian < 0 ? k : size - 1 - k];
      size_t take = MIN((size_t) 8, wbits - got);
      limb v = (limb) (byte & ((1u << take) - 1));
      sz w = bitpos / LB;
      unsigned o = (unsigned) (bitpos % LB);
      rp[w] |= v << o;
      if (o + take > LB) rp[w + 1] |= v >> (LB - o);
      bitpos += (sz) take;
      got += take;
    }
  }
  z_fix(r, rn, 0);
}

void az_import(az_ptr r, size_t count, int order, size_t size, int endian,
               size_t nails, const void * p) {
#if ARB_LE && LB == 64
  if (LIKELY(size == 8 && order < 0 && endian <= 0 && !nails)) {
    const u8 * b = (const u8 *) p;
    sz n = (sz) count;
    lp rp;
    u64 x;
    while (n && (memcpy(&x, b + (n - 1) * 8, 8), !x)) n--;
    rp = z_room(r, n + !n);
    r->n = (ptrdiff_t) n;
    if (n < Z_COPYB_MAX) z_copyb(rp, b, n);
    else if (!((uintptr_t) b & 7)) an_copy(rp, (clp) (const void *) b, n);
    else memcpy(rp, b, n * 8);
    return;
  }
#endif
  import_any(r, count, order, size, endian, nails, p);
}

void * az_export(void * p, size_t * count, int order, size_t size,
                 int endian, size_t nails, az_srcptr a) {
  size_t wbits = size * 8 - nails, nb, cnt, i, k;
  sz an = ZN(a), bitpos = 0;
  u8 * b;
#if ARB_LE && LB == 64
  if (size == 8 && order < 0 && endian <= 0 && !nails) {
    if (count) *count = an;
    if (!an) return p;
    if (!p) p = arb_alloc(an * 8);
    b = (u8 *) p;
    if (an < Z_COPYB_MAX) z_copyb(b, a->d, an);
    else if (!((uintptr_t) b & 7)) an_copy((lp) (void *) b, a->d, an);
    else memcpy(b, a->d, an * 8);
    return p;
  }
#endif
  if (!endian) endian = native_big() ? 1 : -1;
  nb = az_nbits(a);
  cnt = nb ? (nb + wbits - 1) / wbits : 0;
  if (count) *count = cnt;
  if (!cnt) return p;
  if (!p) p = arb_alloc((sz) (cnt * size));
  b = (u8 *) p;
  if (!nails) {
    export_bytes(b, cnt, order, size, endian, a->d, an);  return p;
  }
  for (i = 0; i < cnt; i++) {
    u8 * wd = b + (order < 0 ? i : cnt - 1 - i) * size;
    size_t got = 0;
    for (k = 0; k < size; k++) {
      u8 * dst = wd + (endian < 0 ? k : size - 1 - k);
      size_t take = got < wbits ? MIN((size_t) 8, wbits - got) : 0;
      limb v = 0;
      if (take) {
        sz w = bitpos / LB;
        unsigned o = (unsigned) (bitpos % LB);
        if (w < an) v = a->d[w] >> o;
        if (o + take > LB && w + 1 < an) v |= a->d[w + 1] << (LB - o);
        bitpos += (sz) take;
        got += take;
      }
      *dst = (u8) (v & ((1u << take) - 1));
    }
  }
  return p;
}

u64 az_hash(az_srcptr a) {
  sz n = ZN(a), i;
  u64 h = UINT64_C(0x9E3779B97F4A7C15) ^ (u64) a->n;
  Fi(n,
    u64 x = (u64) a->d[i] ^ h;
    x *= UINT64_C(0xBF58476D1CE4E5B9);
    x ^= x >> 31;
    h = (h ^ x) * UINT64_C(0x94D049BB133111EB);
    h ^= h >> 29);
  return h;
}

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

#ifndef ARB_FFTC_H
#define ARB_FFTC_H

#include "n/n.h"

static INLINE u64 mul64(u64 a, u64 b, u64 * hi) {
#if defined(__SIZEOF_INT128__)
  unsigned __int128 t = (unsigned __int128) a * b;
  *hi = (u64) (t >> 64);
  return (u64) t;
#else
  u64 a0 = a & 0xFFFFFFFFu, a1 = a >> 32, b0 = b & 0xFFFFFFFFu, b1 = b >> 32;
  u64 p00 = a0 * b0, p01 = a0 * b1, p10 = a1 * b0, p11 = a1 * b1;
  u64 m = (p00 >> 32) + (p01 & 0xFFFFFFFFu) + (p10 & 0xFFFFFFFFu);
  *hi = p11 + (p01 >> 32) + (p10 >> 32) + (m >> 32);
  return (m << 32) | (p00 & 0xFFFFFFFFu);
#endif
}

static INLINE u64 mulhi64(u64 a, u64 b) { u64 h;  mul64(a, b, &h);  return h; }

static INLINE u64 shoup_pre(u64 w, u64 p) {
#if defined(__SIZEOF_INT128__)
  return (u64) (((unsigned __int128) w << 64) / p);
#else
  u64 q = 0, r = w;
  int i;
  for (i = 0; i < 64; i++) {
    u64 top = r >> 63;
    r <<= 1;  q <<= 1;
    if (top || r >= p) { r -= p;  q |= 1; }
  }
  return q;
#endif
}

static INLINE u64 shoup_mul(u64 x, u64 w, u64 wp, u64 p) {
  return x * w - mulhi64(x, wp) * p;
}

static INLINE u64 mont_mul(u64 a, u64 b, u64 p, u64 pn) {
  u64 h, l = mul64(a, b, &h), mh, ml = mul64(l * pn, p, &mh);
  return h + mh + (ml + l < l);
}

static INLINE u64 csub(u64 x, u64 p) { return x >= p ? x - p : x; }

static INLINE u64 neginv64(u64 p) {
  u64 x = p;
  int i;
  Fi(5, x *= 2 - p * x);
  return (u64) 0 - x;
}

static INLINE u64 r2mod64(u64 p) {
  u64 r = ((u64) 0 - p) % p;
  int i;
  Fi(64, r = csub(r << 1, p));
  return r;
}

static INLINE u64 mulmod64(u64 a, u64 b, u64 p, u64 pn, u64 r2) {
  return csub(mont_mul(mont_mul(a, b, p, pn), r2, p, pn), p);
}

static INLINE u64 powmod64(u64 b, u64 e, u64 p) {
  u64 pn = neginv64(p), r2 = r2mod64(p), r = 1;
  b %= p;
  while (e) {
    if (e & 1) r = mulmod64(r, b, p, pn, r2);
    b = mulmod64(b, b, p, pn, r2);
    e >>= 1;
  }
  return r;
}

#define FFT_P0 UINT64_C(0x3fffc00000000001)
#define FFT_P1 UINT64_C(0x3fff840000000001)
#define FFT_P2 UINT64_C(0x3fff540000000001)
#define FFT_G0 11
#define FFT_G1 19
#define FFT_G2 5

typedef struct {
  u64 p[3], c01, c01p, c02, c02p, c12, c12p, p01[2];
} fft_crt;

void fft_crt_init(fft_crt * c, const u64 * p);
void fft_crt3(lp r, sz rn, const u64 * const * res, sz n, const fft_crt * c);

#endif

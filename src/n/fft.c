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

#include "n/fftc.h"
#include <stdlib.h>

typedef struct { u64 * w, * wp;  sz n; } fft_roots;

static fft_roots roots[3];
static const u64 primes[3] = { FFT_P0, FFT_P1, FFT_P2 };
static const u64 gens[3] = { FFT_G0, FFT_G1, FFT_G2 };
#if ARB_GNU
static int roots_lock;
#define LOCK() while (__sync_lock_test_and_set(&roots_lock, 1)) ;
#define UNLOCK() __sync_lock_release(&roots_lock)
#else
#define LOCK()
#define UNLOCK()
#endif

static void roots_grow(int k, sz n) {
  fft_roots * r = roots + k;
  u64 p = primes[k], * w, * wp;
  sz m;
  if (r->n >= n) return;
  w = malloc(n * sizeof *w);  wp = malloc(n * sizeof *wp);
  if (!w || !wp) arb_fatal("out of memory");
  w[0] = wp[0] = 0;
  for (m = 2; m <= n; m *= 2) {
    u64 g = powmod64(gens[k], (p - 1) / m, p), x = 1, pn = neginv64(p),
    r2 = r2mod64(p);
    sz j;
    for (j = 0; j < m / 2; j++) {
      w[m / 2 + j] = x;  wp[m / 2 + j] = shoup_pre(x, p);
      x = mulmod64(x, g, p, pn, r2);
    }
  }
  r->w = w;  r->wp = wp;  r->n = n;
}

static const fft_roots * roots_get(int k, sz n) {
  if (roots[k].n < n) {
    LOCK();
    roots_grow(k, n);
    UNLOCK();
  }
  return roots + k;
}

static void dif(u64 * a, sz m, const u64 * w, const u64 * wp, u64 p) {
  u64 p2 = 2 * p;
  while (m > 1) {
    sz h = m / 2, j;
    const u64 * ww = w + h, * wwp = wp + h;
    if (m >= 2048) {
      for (j = 0; j < h; j++) {
        u64 x = a[j], y = a[j + h];
        a[j] = csub(x + y, p2);
        a[j + h] = shoup_mul(x - y + p2, ww[j], wwp[j], p);
      }
      dif(a, h, w, wp, p);
      a += h;  m = h;
      continue;
    }
    { sz len, s;
      for (len = m; len > 1; len /= 2) {
        sz hh = len / 2;
        const u64 * w2 = w + hh, * wp2 = wp + hh;
        for (s = 0; s < m; s += len) {
          u64 * b = a + s;
          { u64 x = b[0], y = b[hh];
            b[0] = csub(x + y, p2);  b[hh] = csub(x - y + p2, p2); }
          for (j = 1; j < hh; j++) {
            u64 x = b[j], y = b[j + hh];
            b[j] = csub(x + y, p2);
            b[j + hh] = shoup_mul(x - y + p2, w2[j], wp2[j], p);
          }
        }
      }
      return;
    }
  }
}

static void dit(u64 * a, sz m, const u64 * w, const u64 * wp, u64 p) {
  u64 p2 = 2 * p;
  sz h, j;
  if (m <= 1) return;
  if (m < 2048) {
    sz len, s;
    for (len = 2; len <= m; len *= 2) {
      sz hh = len / 2;
      const u64 * w2 = w + hh, * wp2 = wp + hh;
      for (s = 0; s < m; s += len) {
        u64 * b = a + s;
        { u64 x = b[0], y = b[hh];
          b[0] = csub(x + y, p2);  b[hh] = csub(x - y + p2, p2); }
        for (j = 1; j < hh; j++) {
          u64 x = b[j], t = shoup_mul(b[j + hh], w2[hh - j], wp2[hh - j], p);
          b[j] = csub(x - t + p2, p2);
          b[j + hh] = csub(x + t, p2);
        }
      }
    }
    return;
  }
  h = m / 2;
  dit(a, h, w, wp, p);
  dit(a + h, h, w, wp, p);
  { const u64 * ww = w + h, * wwp = wp + h;
    { u64 x = a[0], y = a[h];
      a[0] = csub(x + y, p2);  a[h] = csub(x - y + p2, p2); }
    for (j = 1; j < h; j++) {
      u64 x = a[j], t = shoup_mul(a[j + h], ww[h - j], wwp[h - j], p);
      a[j] = csub(x - t + p2, p2);
      a[j + h] = csub(x + t, p2);
    }
  }
}

static void load(u64 * x, sz n, clp a, sz an, u64 p) {
  u64 p2 = 2 * p;
  sz i, wn;
#if LB == 64
  wn = an;
  Fi(wn, x[i] = csub(csub(a[i], p2), p2));
#else
  wn = (an + 1) / 2;
  Fi(wn,
    u64 v = a[2 * i] | (2 * i + 1 < an ? (u64) a[2 * i + 1] << 32 : 0);
    x[i] = csub(csub(v, p2), p2));
#endif
  for (i = wn; i < n; i++) x[i] = 0;
}

sz an_fft_size(sz need) {
  sz n = 1;
  while (n < need) n *= 2;
  return n;
}

void fft_crt_init(fft_crt * c, const u64 * p) {
  u64 h;
  c->p[0] = p[0];  c->p[1] = p[1];  c->p[2] = p[2];
  c->c01 = powmod64(p[0] % p[1], p[1] - 2, p[1]);
  c->c01p = shoup_pre(c->c01, p[1]);
  c->c02 = powmod64(p[0] % p[2], p[2] - 2, p[2]);
  c->c02p = shoup_pre(c->c02, p[2]);
  c->c12 = powmod64(p[1] % p[2], p[2] - 2, p[2]);
  c->c12p = shoup_pre(c->c12, p[2]);
  c->p01[0] = mul64(p[0], p[1], &h);  c->p01[1] = h;
}

void fft_crt3(lp r, sz rn, const u64 * const * res, sz n, const fft_crt * c) {
  u64 p0 = c->p[0], p1 = c->p[1], p2 = c->p[2];
  u64 w0 = 0, w1 = 0, w2 = 0, w3 = 0;
  sz i, wn;
#if LB == 64
  wn = rn;
#else
  wn = (rn + 1) / 2;
#endif
  for (i = 0; i < wn; i++) {
    u64 x0 = 0, x1 = 0, x2 = 0;
    if (i < n) {
      u64 v0 = res[0][i], v1, v2, h, l, t, cy;
      v1 = csub(res[1][i] + p1 - csub(v0, p1), p1);
      v1 = csub(shoup_mul(v1, c->c01, c->c01p, p1), p1);
      t = csub(v0, p2);  t = csub(t, p2);
      v2 = csub(res[2][i] + p2 - t, p2);
      v2 = csub(shoup_mul(v2, c->c02, c->c02p, p2), p2);
      v2 = csub(v2 + p2 - csub(v1, p2), p2);
      v2 = csub(shoup_mul(v2, c->c12, c->c12p, p2), p2);
      l = mul64(p0, v1, &h);
      x0 = l + v0;  cy = x0 < l;  x1 = h + cy;
      l = mul64(c->p01[0], v2, &h);
      x0 += l;  cy = x0 < l;
      t = x1 + h;  x2 = t < h;  x1 = t + cy;  x2 += x1 < cy;
      l = mul64(c->p01[1], v2, &h);
      x1 += l;  x2 += (x1 < l) + h;
    }
    { u64 s0 = w0 + x0, c0 = s0 < x0, s1 = w1 + x1, c1, s2, c2;
      c1 = s1 < x1;  s1 += c0;  c1 += s1 < c0;
      s2 = w2 + x2;  c2 = s2 < x2;  s2 += c1;  c2 += s2 < c1;
      w3 += c2;
#if LB == 64
      r[i] = s0;
#else
      r[2 * i] = (limb) s0;
      if (2 * i + 1 < rn) r[2 * i + 1] = (limb) (s0 >> 32);
#endif
      w0 = s1;  w1 = s2;  w2 = w3;  w3 = 0;
    }
  }
}

static void transform_mul(lp r, clp a, sz an, clp b, sz bn, int sqr) {
  sz rn = an + bn, words, n, i;
  u64 * res[3], * t;
  fft_crt c;
  int k;
  TMP_DECL;
#if LB == 64
  words = rn;
#else
  words = (rn + 1) / 2;
#endif
  n = an_fft_size(words);
  TMP_MARK;
  res[0] = (u64 *) TMP_BYTES(n * 8);  res[1] = (u64 *) TMP_BYTES(n * 8);
  res[2] = (u64 *) TMP_BYTES(n * 8);
  t = sqr ? NULL : (u64 *) TMP_BYTES(n * 8);
  for (k = 0; k < 3; k++) {
    u64 p = primes[k], pn = neginv64(p), r2 = r2mod64(p), * x = res[k];
    u64 ninv = powmod64(n % p, p - 2, p), f, fp;
    const fft_roots * ro = roots_get(k, n);
    f = mulmod64(ninv, csub(((u64) 0 - p) % p, p), p, pn, r2);
    fp = shoup_pre(f, p);
    load(x, n, a, an, p);
    dif(x, n, ro->w, ro->wp, p);
    if (sqr) {
      Fi(n, x[i] = shoup_mul(mont_mul(x[i], x[i], p, pn), f, fp, p));
    } else {
      load(t, n, b, bn, p);
      dif(t, n, ro->w, ro->wp, p);
      Fi(n, x[i] = shoup_mul(mont_mul(x[i], t[i], p, pn), f, fp, p));
    }
    dit(x, n, ro->w, ro->wp, p);
    Fi(n, x[i] = csub(x[i], p));
  }
  fft_crt_init(&c, primes);
  fft_crt3(r, rn, (const u64 * const *) res, n, &c);
  TMP_FREE;
}

void an_mul_fft(lp r, clp a, sz an, clp b, sz bn) {
  transform_mul(r, a, an, b, bn, 0);
}

void an_sqr_fft(lp r, clp a, sz n) { transform_mul(r, a, n, a, n, 1); }

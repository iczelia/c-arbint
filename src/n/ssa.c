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

static void mul2exp(lp r, clp a, sz e, sz n) {
  sz q = e / LB, i;
  unsigned s = (unsigned) (e % LB);
  limb yt, h;
  if (s) {
    r[n] = an_lshift(r + q, a, n - q, s);
    yt = q ? an_lshift(r, a + n - q, q, s) : 0;
    yt |= a[n] << s;
  } else {
    an_copy(r + q, a, n - q);  r[n] = 0;
    an_copy(r, a + n - q, q);
    yt = a[n];
  }
  h = 0;
  for (i = 0; i < q; i++) if (r[i]) break;
  if (i < q) {
    r[i] = -r[i];
    for (i++; i < q; i++) r[i] = ~r[i];
    h = 1;
  }
  if (an_sub_1(r + q, r + q, n - q + 1, yt) |
      an_sub_1(r + q, r + q, n - q + 1, h)) {
    r[n]++;  an_incr(r, 1);
    return;
  }
  h = r[n];  r[n] = 0;
  if (an_sub_1(r, r, n, h)) r[n] = an_add_1(r, r, n, 1);
}

static void fullnorm(lp a, sz n) {
  if (a[n] && !an_zero_p(a, n)) { a[n] = 0;  an_decr(a, 1); }
}

static void negm(lp r, clp a, sz n) {
  sz i;
  if (a[n]) { an_zero(r + 1, n);  r[0] = 1;  return; }
  Fi(n, r[i] = ~a[i]);
  r[n] = an_add_1(r, r, n, 2);
}

static void pmul(lp r, lp a, lp b, sz n, lp t) {
  fullnorm(a, n);
  if (a != b) fullnorm(b, n);
  if (a[n]) { negm(r, b, n);  return; }
  if (b[n]) { negm(r, a, n);  return; }
  if (a == b) an_sqr(t, a, n);
  else an_mul_n(t, a, b, n);
  r[n] = 0;
  if (an_sub_n(r, t, t + n, n)) r[n] = an_add_1(r, r, n, 1);
}

static void shl(lp t, clp a, unsigned s, sz n) {
  limb h = an_lshift(t, a, n, s) | a[n] << s;
  t[n] = 0;
  if (an_sub_1(t, t, n, h)) t[n] = an_add_1(t, t, n, 1);
}

static void fold(lp r, limb h, sz n) {
  if (h >> (LB - 1)) r[n] = an_add_1(r, r, n, 1);
  else {
    r[n] = 0;
    if (h && an_sub_1(r, r, n, h)) r[n] = an_add_1(r, r, n, 1);
  }
}

static void bfly(lp * px, lp * py, sz e, int neg, sz n, lp * sp) {
  sz q = e / LB;
  unsigned s = (unsigned) (e % LB);
  lp x = *px, t, o, p, m;
  limb xn = x[n], lo = 0, hi, h;
  if (s) { shl(*sp, *py, s, n);  t = *sp;  o = *py; }
  else { t = *py;  o = *sp; }
  if (neg) { p = o;  m = x; }
  else { p = x;  m = o; }
  if (q) lo = an_k.sumdiff_n(m, p, x, t + n - q, q);
  hi = an_k.sumdiff_n(p + q, m + q, x + q, t, n - q);
  h = an_sub_1(p + q, p + q, n - q, (lo & 1) + t[n]);
  fold(p, xn + (hi >> 1) - h, n);
  h = an_add_1(m + q, m + q, n - q, (lo >> 1) + t[n]);
  fold(m, xn - (hi & 1) + h, n);
  if (!s) { *sp = *py;  *py = o; }
}

static void dit(lp * A, sz K, sz e, int inv, sz n, lp * sp) {
  sz h = K / 2, j;
  if (K == 1) return;
  dit(A, h, 2 * e, inv, n, sp);
  dit(A + h, h, 2 * e, inv, n, sp);
  bfly(A, A + h, 0, 0, n, sp);
  for (j = 1; j < h; j++) {
    if (inv) bfly(A + j, A + j + h, LB * n - j * e, 1, n, sp);
    else bfly(A + j, A + j + h, j * e, 0, n, sp);
  }
}

static void bitrev(lp * A, sz K) {
  sz i, j = 0, b;
  for (i = 1; i < K; i++) {
    for (b = K >> 1; j & b; b >>= 1) j ^= b;
    j |= b;
    if (i < j) { lp t = A[i];  A[i] = A[j];  A[j] = t; }
  }
}

static sz ssa_n(sz rn, int k) {
  sz K = (sz) 1 << k, m = (rn + K - 1) / K, n = 2 * m + 1 + (sz) k / LB,
   g = K > 2 * LB ? K / (2 * LB) : 1;
  return (n + g - 1) / g * g;
}

static void split(lp * A, lp mem, clp a, sz an, sz K, sz m, sz n) {
  sz i;
  Fi(K,
    sz o = i * m, l = o >= an ? 0 : MIN(m, an - o);
    A[i] = mem + i * (n + 1);
    an_copy(A[i], a + o, l);  an_zero(A[i] + l, n + 1 - l));
}

static void fwd(lp * A, lp mem, clp a, sz an, int k, sz m, sz n, lp * sp) {
  sz K = (sz) 1 << k;
  split(A, mem, a, an, K, m, n);
  bitrev(A, K);
  dit(A, K, 2 * LB * n / K, 0, n, sp);
}

static void back(lp w, sz rw, lp * A, int k, sz m, sz n, lp * sp, lp u) {
  sz K = (sz) 1 << k, i;
  bitrev(A, K);
  dit(A, K, 2 * LB * n / K, 1, n, sp);
  an_zero(w, rw);
  for (i = 0; i < K && i * m < rw; i++) {
    sz o = i * m, l;
    mul2exp(u, A[i], LB * n - (sz) k, n);
    fullnorm(u, n);
    negm(u, u, n);
    fullnorm(u, n);
    l = an_norm(u, MIN(n, rw - o));
    if (l) an_add(w + o, w + o, rw - o, u, l);
  }
}

static void ssa_conv(lp r, sz rn, clp a, sz an, clp b, sz bn, int k, int wrap) {
  sz K = (sz) 1 << k, m = (rn + K - 1) / K, n = ssa_n(rn, k),
   rw = wrap ? rn + n : rn, i;
  int sqr = a == b && an == bn;
  lp * A, * Bp, sp, t, u, w;
  limb c;
  TMP_DECL;
  TMP_MARK;
  A = (lp *) TMP_BYTES(2 * K * sizeof (lp));  Bp = A + K;
  sp = TMP_LIMBS(n + 1);  t = TMP_LIMBS(2 * n);  u = TMP_LIMBS(n + 1);
  fwd(A, TMP_LIMBS(K * (n + 1)), a, an, k, m, n, &sp);
  if (sqr) { Fi(K, pmul(A[i], A[i], A[i], n, t)); }
  else {
    fwd(Bp, TMP_LIMBS(K * (n + 1)), b, bn, k, m, n, &sp);
    Fi(K, pmul(A[i], A[i], Bp[i], n, t));
  }
  w = wrap ? TMP_LIMBS(rw) : r;
  back(w, rw, A, k, m, n, &sp, u);
  if (wrap) {
    c = an_add(r, w, rn, w + rn, n);
    while (c) c = an_add_1(r, r, rn, c);
    for (i = 0; i < rn && r[i] == LMAX; i++) ;
    if (i == rn) an_zero(r, rn);
  }
  TMP_FREE;
}

static void ssa_mul_k(lp r, clp a, sz an, clp b, sz bn, int k) {
  ssa_conv(r, an + bn, a, an, b, bn, k, 0);
}

static const double ssa_m[2][4] =
    { { 199.8, 2.332, 11.84, -1478 }, { 135.4, 1.005, 8.282, -921.9 } };

static int ssa_k(sz rn, int sqr) {
  const double * c = ssa_m[sqr != 0];
  int k, best = 4;
  double bc = 0;
  for (k = 4; k <= 24 && (sz) 1 << k <= rn; k++) {
    sz n = ssa_n(rn, k);
    double x = (double) ((sz) 1 << k) *
        (k * (c[0] + c[1] * (double) (n + 1)) + c[2] * pow((double) n, 1.45) +
         c[3]);
    if (k == 4 || x < bc) { bc = x;  best = k; }
  }
  return best;
}

static void ssa_unb(lp r, clp a, sz an, clp b, sz bn) {
  sz lo = (an + 8 * bn - 1) / (8 * bn), hi = (an + bn - 1) / bn,
   st = MAX((hi - lo) / 24, (sz) 1);
  sz nc = lo, c, rn, K, m, n, off, l, i, j;
  int k = 4, kk;
  double bc = -1;
  lp * A, * Bp, sp, s0, t, u, w, mem;
  TMP_DECL;
  for (j = lo; j <= hi; j += st) {
    rn = (an + j - 1) / j + bn;
    for (kk = 4; kk <= 24 && (sz) 1 << kk <= rn; kk++) {
      double tr, x;
      n = ssa_n(rn, kk);
      tr = kk * (ssa_m[0][0] + ssa_m[0][1] * (double) (n + 1));
      x = (double) ((sz) 1 << kk) *
          ((double) j *
           (tr * 2 / 3 + ssa_m[0][2] * pow((double) n, 1.45) + ssa_m[0][3]) +
               tr / 3);
      if (bc < 0 || x < bc) { bc = x;  nc = j;  k = kk; }
    }
  }
  c = (an + nc - 1) / nc;  rn = c + bn;
  K = (sz) 1 << k;  m = (rn + K - 1) / K;  n = ssa_n(rn, k);
  TMP_MARK;
  A = (lp *) TMP_BYTES(2 * K * sizeof (lp));  Bp = A + K;
  sp = TMP_LIMBS(n + 1);  t = TMP_LIMBS(2 * n);  u = TMP_LIMBS(n + 1);
  w = TMP_LIMBS(rn);  mem = TMP_LIMBS(K * (n + 1));
  fwd(Bp, TMP_LIMBS(K * (n + 1)), b, bn, k, m, n, &sp);
  s0 = sp;
  for (off = 0; off < an; off += l) {
    l = MIN(c, an - off);
    sp = s0;
    fwd(A, mem, a + off, l, k, m, n, &sp);
    Fi(K, pmul(A[i], A[i], Bp[i], n, t));
    if (!off) back(r, l + bn, A, k, m, n, &sp, u);
    else {
      limb cy;
      back(w, l + bn, A, k, m, n, &sp, u);
      cy = an_add_n(r + off, r + off, w, bn);
      an_copy(r + off + bn, w + bn, l);
      an_add_1(r + off + bn, r + off + bn, l, cy);
    }
  }
  TMP_FREE;
}

void an_mul_ssa(lp r, clp a, sz an, clp b, sz bn) {
  if (an > 4 * bn) ssa_unb(r, a, an, b, bn);
  else ssa_mul_k(r, a, an, b, bn, ssa_k(an + bn, 0));
}

void an_sqr_ssa(lp r, clp a, sz n) {
  ssa_mul_k(r, a, n, a, n, ssa_k(2 * n, 1));
}

#define WRAP_SSA_MIN 1200

sz an_wrap_size_ssa(sz m) {
  sz K;
  if (m < WRAP_SSA_MIN) return an_wrap_size_c(m);
  K = (sz) 1 << ssa_k(m, 0);
  return (m + K - 1) / K * K;
}

static sz fermat_n(sz h, int k) {
  sz K = (sz) 1 << k, n = 2 * (h >> k) + 1 + (sz) k / LB,
   g = K > LB ? K / LB : 1;
  return (n + g - 1) / g * g;
}

static void fermat_fold(lp r, clp x, sz xn, sz h) {
  r[h] = 0;
  if (an_sub(r, x, h, x + h, xn - h)) r[h] = an_add_1(r, r, h, 1);
}

static void ssa_fermat(lp r, sz h, clp a, clp b, int k) {
  sz K = (sz) 1 << k, m = h >> k, n = fermat_n(h, k), th = LB * n / K,
   pn = h + n + 1, i;
  int sqr = a == b;
  lp * A, * Bp, sp, t, u, p, q;
  TMP_DECL;
  TMP_MARK;
  A = (lp *) TMP_BYTES(2 * K * sizeof (lp));  Bp = A + K;
  sp = TMP_LIMBS(n + 1);  t = TMP_LIMBS(2 * n);  u = TMP_LIMBS(n + 1);
  split(A, TMP_LIMBS(K * (n + 1)), a, h, K, m, n);
  for (i = 1; i < K; i++) { mul2exp(sp, A[i], i * th, n);  SWAP(lp, sp, A[i]); }
  bitrev(A, K);
  dit(A, K, 2 * LB * n / K, 0, n, &sp);
  if (sqr) { Fi(K, pmul(A[i], A[i], A[i], n, t)); }
  else {
    split(Bp, TMP_LIMBS(K * (n + 1)), b, h, K, m, n);
    for (i = 1; i < K; i++) {
      mul2exp(sp, Bp[i], i * th, n);  SWAP(lp, sp, Bp[i]);
    }
    bitrev(Bp, K);
    dit(Bp, K, 2 * LB * n / K, 0, n, &sp);
    Fi(K, pmul(A[i], A[i], Bp[i], n, t));
  }
  bitrev(A, K);
  dit(A, K, 2 * LB * n / K, 1, n, &sp);
  p = TMP_LIMBS(2 * pn);  q = p + pn;
  an_zero(p, 2 * pn);
  for (i = 0; i < K; i++) {
    sz l;
    lp d = p;
    mul2exp(u, A[i], th * (K - i) - (sz) k, n);
    fullnorm(u, n);
    negm(u, u, n);
    fullnorm(u, n);
    if (u[n] || u[n - 1] >> (LB - 1)) { negm(u, u, n);  d = q; }
    l = an_norm(u, n);
    if (l) an_add(d + i * m, d + i * m, pn - i * m, u, l);
  }
  u = TMP_LIMBS(h + 1);
  fermat_fold(u, p, pn, h);
  fermat_fold(r, q, pn, h);
  if (an_sub_n(r, u, r, h + 1)) {
    an_add_1(r, r, h + 1, 1);
    r[h] += 1;
  }
  TMP_FREE;
}

static int fermat_k(sz h, int sqr) {
  static const double m[2][4] =
      { { 199.8, 2.332, 11.84, -1478 + 900 },
        { 135.4, 1.005, 8.282, -921.9 + 600 } };
  const double * c = m[sqr != 0];
  int k, best = 0, z = (int) arb_ctz((limb) h);
  double bc = 0;
  for (k = 4; k <= z && k <= 24 && (h >> k) >= 2; k++) {
    sz n = fermat_n(h, k);
    double x;
    if ((sz) LB * n / ((sz) 1 << k) <= (sz) k) continue;
    x = (double) ((sz) 1 << k) *
        (k * (c[0] + c[1] * (double) (n + 1)) + c[2] * pow((double) n, 1.45) +
         c[3]);
    if (!best || x < bc) { bc = x;  best = k; }
  }
  return best;
}

int an_mul_fermat(lp r, sz h, clp a, clp b) {
  int k = fermat_k(h, a == b);
  if (!k) return 0;
  ssa_fermat(r, h, a, b, k);
  return 1;
}

void an_mul_wrap_ssa(lp r, sz m, clp a, sz an, clp b, sz bn) {
  int k;
  if (m >= WRAP_SSA_MIN) {
    k = MIN((int) arb_ctz((limb) m), ssa_k(m, a == b && an == bn));
    if (k >= 4) { ssa_conv(r, m, a, an, b, bn, k, 1);  return; }
  }
  an_mul_wrap_c(r, m, a, an, b, bn);
}

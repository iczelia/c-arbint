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
#include <immintrin.h>

typedef __m256d V;

#define C52 4503599627370496.0
#define BC(x) _mm256_set1_pd((double) (x))
#define TOP 49
#define NV 4

static INLINE V mm(V x, V y, V p, V pi) {
  V c = BC(C52), h = _mm256_mul_pd(x, y), l = _mm256_fmsub_pd(x, y, h);
  V q = _mm256_sub_pd(_mm256_fmadd_pd(h, pi, c), c);
  V r = _mm256_add_pd(_mm256_fnmadd_pd(q, p, h), l);
  return _mm256_blendv_pd(r, _mm256_add_pd(r, p), r);
}

static INLINE V am(V x, V y, V p) {
  V s = _mm256_add_pd(x, y), t = _mm256_sub_pd(s, p);
  return _mm256_blendv_pd(t, s, t);
}

static INLINE V sm(V x, V y, V p) {
  V d = _mm256_sub_pd(x, y);
  return _mm256_blendv_pd(d, _mm256_add_pd(d, p), d);
}

#define FV(s) for (v = 0; v < nv; v++) { s; }
#define W(j) w[(sz) (j) * nv + v]
#define G(j) g[(sz) (j) * nv + v]

static INLINE void pw2(V * w, sz k, sz j, u64 e, const V * P, const V * PI,
                       int nv) {
  V x[NV], y[NV], xb[NV], yb[NV], o = BC(1);
  int v, c;
  FV(x[v] = y[v] = o;  xb[v] = BC(k);  yb[v] = BC(j))
  for (c = 0;; c++) {
    if (e >> c & 1)
      FV(x[v] = mm(x[v], xb[v], P[v], PI[v]);
         y[v] = mm(y[v], yb[v], P[v], PI[v]))
    if (!(e >> c >> 1)) break;
    FV(xb[v] = mm(xb[v], xb[v], P[v], PI[v]);
       yb[v] = mm(yb[v], yb[v], P[v], PI[v]))
  }
  FV(W(k) = x[v];  W(j) = y[v])
}

static INLINE void body(u64 * r, const u64 * p, const u64 * ci, sz np, u64 e,
                        sz m, int bell, const u32 * fa, u64 * t, int nv) {
  V P[NV], PI[NV], a[NV], b[NV], z[NV], s0[NV], s1[NV], C[NV], o = BC(1), cc,
    tt;
  V * w = (V *) t, * g = w + (m + 1) * nv;
  __m256i ex[NV];
  u64 q[4 * NV];
  double d[4 * NV];
  sz h = m / 2, j, k, i;
  int v, c;
  Fi((sz) 4 * nv, d[i] = ci && i < np ? (double) ci[i] : 1);
  FV(C[v] = _mm256_loadu_pd(d + 4 * v))
  Fi((sz) 4 * nv, q[i] = p[MIN(i, np - 1)];  d[i] = (double) q[i]);
  FV(P[v] = _mm256_loadu_pd(d + 4 * v);  PI[v] = _mm256_div_pd(o, P[v]);
     ex[v] = _mm256_loadu_si256((const __m256i *) (q + 4 * v));
     ex[v] = _mm256_sub_epi64(ex[v], _mm256_set1_epi64x(2)))
  for (j = 2, k = 0; j <= m; j++)
    if (!fa[2 * j]) {
      if (k) { pw2(w, k, j, e, P, PI, nv);  k = 0; }
      else k = j;
    }
  if (k) pw2(w, k, k, e, P, PI, nv);
  FV(W(0) = _mm256_setzero_pd();  W(1) = o;  a[v] = b[v] = o)
  for (i = 0; i + h + 1 <= m; i++) {
    if (i + 2 <= h) FV(a[v] = mm(a[v], BC(i + 2), P[v], PI[v]))
    FV(b[v] = mm(b[v], BC(i + h + 1), P[v], PI[v]))
    for (k = 2 * i + 2; k <= 2 * i + 3 && k <= m; k++)
      if (fa[2 * k])
        FV(W(k) = mm(W(fa[2 * k]), W(fa[2 * k + 1]), P[v], PI[v]))
  }
  FV(a[v] = mm(a[v], b[v], P[v], PI[v]);  s0[v] = mm(a[v], C[v], P[v], PI[v]);
     z[v] = o)
  for (c = 0; c <= TOP; c++)
    FV(cc = _mm256_castsi256_pd(_mm256_slli_epi64(ex[v], 63));
       z[v] = _mm256_blendv_pd(z[v], mm(z[v], s0[v], P[v], PI[v]), cc);
       ex[v] = _mm256_srli_epi64(ex[v], 1);
       if (c < TOP) s0[v] = mm(s0[v], s0[v], P[v], PI[v]))
  FV(a[v] = mm(z[v], a[v], P[v], PI[v]);  z[v] = mm(z[v], C[v], P[v], PI[v]);
     G(m) = z[v];  G(h) = mm(z[v], b[v], P[v], PI[v]))
  for (i = 0; i + h + 2 <= m || i + 1 <= h; i++) {
    if (i + h + 2 <= m) {
      k = m - i;
      FV(G(k - 1) = mm(G(k), BC(k), P[v], PI[v]);
         if (bell) W(k) = mm(W(k), G(k), P[v], PI[v]))
    }
    if (i + 1 <= h) {
      k = h - i;
      FV(G(k - 1) = mm(G(k), BC(k), P[v], PI[v]);
         if (bell) W(k) = mm(W(k), G(k), P[v], PI[v]))
    }
  }
  FV(s0[v] = s1[v] = _mm256_setzero_pd())
  if (bell) {
    FV(W(h + 1) = mm(W(h + 1), G(h + 1), P[v], PI[v]))
    for (j = 0; j <= m; j++)
      FV(s1[v] = j & 1 ? sm(s1[v], G(j), P[v]) : am(s1[v], G(j), P[v]);
         s0[v] = am(s0[v], mm(W(m - j), s1[v], P[v], PI[v]), P[v]))
    FV(s1[v] = _mm256_setzero_pd())
  } else {
    for (j = 0; 2 * j <= m; j++)
      FV(cc = 2 * j == m ? W(j)
            : m & 1 ? sm(W(m - j), W(j), P[v]) : am(W(m - j), W(j), P[v]);
         tt = mm(mm(G(j), G(m - j), P[v], PI[v]), cc, P[v], PI[v]);
         if (j & 1) s1[v] = am(s1[v], tt, P[v]);
         else s0[v] = am(s0[v], tt, P[v]))
  }
  FV(z[v] = mm(sm(s0[v], s1[v], P[v]), a[v], P[v], PI[v]);
     _mm256_storeu_pd(d + 4 * v, z[v]))
  Fi(np, r[i] = (u64) d[i]);
}

void an_msum_fma(u64 * r, const u64 * p, const u64 * c, sz np, u64 e, sz m,
                 int bell, const u32 * fa, u64 * t) {
  switch ((np + 3) / 4) {
  case 1: body(r, p, c, np, e, m, bell, fa, t, 1);  break;
  case 2: body(r, p, c, np, e, m, bell, fa, t, 2);  break;
  case 3: body(r, p, c, np, e, m, bell, fa, t, 3);  break;
  default: body(r, p, c, np, e, m, bell, fa, t, 4);
  }
}

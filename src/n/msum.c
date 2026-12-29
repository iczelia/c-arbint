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

static INLINE u64 mm(u64 a, u64 b, u64 p, double pi) {
  u64 r = a * b - (u64) ((double) a * (double) b * pi) * p;
  r += p & (0 - (r >> 63));
  return r - (p & (0 - (u64) (r >= p)));
}

static INLINE u64 am(u64 a, u64 b, u64 p) {
  a += b;  return a - (p & (0 - (u64) (a >= p)));
}

static u64 pm(u64 b, u64 e, u64 p, double pi) {
  u64 r = 1;
  for (; e; e >>= 1, b = mm(b, b, p, pi)) if (e & 1) r = mm(r, b, p, pi);
  return r;
}

static u64 lane(u64 p, u64 c, u64 e, sz m, int bell, const u32 * fa,
                u64 * w) {
  u64 * g = w + m + 1, f = 1, s[2] = { 0, 0 }, h = 0, z;
  double pi = 1.0 / (double) p;
  sz j;
  w[0] = 0;  w[1] = 1;
  for (j = 2; j <= m; j++) {
    f = mm(f, j, p, pi);
    w[j] = fa[2 * j] ? mm(w[fa[2 * j]], w[fa[2 * j + 1]], p, pi)
                     : pm(j, e, p, pi);
  }
  z = pm(mm(f, c, p, pi), p - 2, p, pi);
  g[m] = mm(z, c, p, pi);
  for (j = m; j; j--) g[j - 1] = mm(g[j], j, p, pi);
  if (bell)
    for (j = 0; j <= m; j++) {
      h = j & 1 ? am(h, p - g[j], p) : am(h, g[j], p);
      s[0] = am(s[0], mm(mm(w[m - j], g[m - j], p, pi), h, p, pi), p);
    }
  else
    for (j = 0; j <= m; j++)
      s[(m - j) & 1] = am(s[(m - j) & 1],
                          mm(mm(w[j], g[j], p, pi), g[m - j], p, pi), p);
  return mm(am(s[0], p - s[1], p), mm(z, f, p, pi), p, pi);
}

void an_msum_c(u64 * r, const u64 * p, const u64 * c, sz np, u64 e, sz m,
               int bell, const u32 * fa, u64 * t) {
  sz i;
  Fi(np, r[i] = lane(p[i], c ? c[i] : 1, e, m, bell, fa, t));
}

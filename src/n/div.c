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
#include "sys/cpu.h"

static limb divrem_2n(lp q, lp n, sz nn, limb d1, limb d0) {
  limb r1 = n[nn - 1], r0 = n[nn - 2], qh = 0, di = arb_inv32(d1, d0);
  sz i;
  if (r1 > d1 || (r1 == d1 && r0 >= d0)) {
    SUB2(r1, r0, r1, r0, d1, d0);  qh = 1;
  }
  for (i = nn - 2; i-- > 0;) {
    limb qq, n0 = n[i];
    DIV32(qq, r1, r0, r1, r0, n0, d1, d0, di);
    q[i] = qq;
  }
  n[1] = r1;  n[0] = r0;
  return qh;
}

static void divrem_2_any(lp q, lp r, clp n, sz nn, limb d1, limb d0) {
  int s = arb_clz(d1);
  limb r1, r0, di;
  sz i;
  if (!s) {
    limb qh = 0;
    r1 = n[nn - 1];  r0 = n[nn - 2];
    di = arb_inv32(d1, d0);
    if (r1 > d1 || (r1 == d1 && r0 >= d0)) {
      SUB2(r1, r0, r1, r0, d1, d0);  qh = 1;
    }
    for (i = nn - 2; i-- > 0;) DIV32(q[i], r1, r0, r1, r0, n[i], d1, d0, di);
    q[nn - 2] = qh;
    r[0] = r0;  r[1] = r1;
    return;
  }
  d1 = (d1 << s) | (d0 >> (LB - s));  d0 <<= s;
  di = arb_inv32(d1, d0);
  r1 = n[nn - 1] >> (LB - s);
  r0 = (n[nn - 1] << s) | (nn >= 2 ? n[nn - 2] >> (LB - s) : 0);
  for (i = nn - 2; i > 0; i--)
    DIV32(q[i], r1, r0, r1, r0, (n[i] << s) | (n[i - 1] >> (LB - s)), d1, d0,
          di);
  DIV32(q[0], r1, r0, r1, r0, n[0] << s, d1, d0, di);
  r[0] = (r0 >> s) | (r1 << (LB - s));  r[1] = r1 >> s;
}

limb an_divrem_2(lp q, lp r, clp n, sz nn, clp d) {
  lp t;
  limb qh;
  TMP_DECL;
  TMP_MARK;
  t = TMP_LIMBS(nn);
  an_copy(t, n, nn);
  qh = divrem_2n(q, t, nn, d[1], d[0]);
  r[0] = t[0];  r[1] = t[1];
  TMP_FREE;
  return qh;
}

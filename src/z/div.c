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

enum { RT = 0, RF = 1, RC = 2, RM = 3 };

static NOINLINE void divqr_any(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d,
                               int mode) {
  sz nn = ZN(n), dn = ZN(d), qn;
  int nneg = ZNEG(n), dneg = mode == RM ? 0 : ZNEG(d), qneg = nneg ^ dneg, adj;
  lp qp, rp;
  TMP_DECL;
  if (mode == RM) mode = RF;
  if (!dn) ARB_DIV0();
  adj = nn && ((mode == RF && qneg) || (mode == RC && !qneg));
  if (nn < dn && !adj) {
    if (r) az_set(r, n);
    if (q) q->n = 0;
    return;
  }
  TMP_MARK;
  if (nn < dn) {
    rp = TMP_LIMBS(dn);
    an_sub(rp, d->d, dn, n->d, nn);
    if (q) { az_set_u64(q, 1);  if (qneg) q->n = -1; }
    if (r) z_setmag(r, rp, dn, mode == RF ? dneg : !dneg);
    TMP_FREE;
    return;
  }
  qn = nn - dn + 1;
  if (!r && dn > 1) {
    qp = q != n && q != d ? z_room(q, qn + 1) : TMP_LIMBS(qn + 1);
    adj = an_div_q(qp, n->d, nn, d->d, dn) &&
        ((mode == RF && qneg) || (mode == RC && !qneg));
    if (adj) { qp[qn] = an_add_1(qp, qp, qn, 1);  qn++; }
    if (qp == q->d) z_fix(q, qn, qneg);
    else z_setmag(q, qp, qn, qneg);
    TMP_FREE;
    return;
  }
  qp = q && q != n && q != d && q != r ? z_room(q, qn + 1) : TMP_LIMBS(qn + 1);
  rp = r && r != d ? (r == n ? r->d : z_room(r, dn)) : TMP_LIMBS(dn);
  if (dn == 1) { rp[0] = an_divrem_1(qp, n->d, nn, d->d[0]); }
  else an_tdiv_qr(qp, rp, n->d, nn, d->d, dn);
  adj = ((mode == RF && qneg) || (mode == RC && !qneg)) && !an_zero_p(rp, dn);
  if (adj) {
    qp[qn] = an_add_1(qp, qp, qn, 1);
    qn++;
    an_sub_n(rp, d->d, rp, dn);
  }
  if (q) {
    if (qp == q->d) z_fix(q, qn, qneg);
    else z_setmag(q, qp, qn, qneg);
  }
  if (r) {
    if (rp == r->d) z_fix(r, dn, nneg ^ adj);
    else z_setmag(r, rp, dn, nneg ^ adj);
  }
  TMP_FREE;
}

static INLINE void divqr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d,
                         int mode) {
  sz nn = ZN(n), dn = ZN(d);
  if (nn < dn) {
    int qneg = ZNEG(n) ^ (mode == RM ? 0 : ZNEG(d));
    if (mode == RT || !nn || (mode == RC ? qneg : !qneg)) {
      if (r) az_set(r, n);
      if (q) q->n = 0;
      return;
    }
  }
  divqr_any(q, r, n, d, mode);
}

void az_tdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d) {
  divqr(q, r, n, d, RT);
}

void az_tdiv_q(az_ptr q, az_srcptr n, az_srcptr d) { divqr(q, NULL, n, d, RT); }
void az_tdiv_r(az_ptr r, az_srcptr n, az_srcptr d) { divqr(NULL, r, n, d, RT); }
void az_fdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d) {
  divqr(q, r, n, d, RF);
}

void az_fdiv_q(az_ptr q, az_srcptr n, az_srcptr d) { divqr(q, NULL, n, d, RF); }
void az_fdiv_r(az_ptr r, az_srcptr n, az_srcptr d) { divqr(NULL, r, n, d, RF); }
void az_cdiv_qr(az_ptr q, az_ptr r, az_srcptr n, az_srcptr d) {
  divqr(q, r, n, d, RC);
}

void az_cdiv_q(az_ptr q, az_srcptr n, az_srcptr d) { divqr(q, NULL, n, d, RC); }
void az_cdiv_r(az_ptr r, az_srcptr n, az_srcptr d) { divqr(NULL, r, n, d, RC); }

void az_mod(az_ptr r, az_srcptr n, az_srcptr d) { divqr(NULL, r, n, d, RM); }

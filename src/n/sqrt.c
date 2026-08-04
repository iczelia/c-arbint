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
#include <float.h>
#include <math.h>

#define HB (LB / 2)
#define HMASK (((limb) 1 << HB) - 1)

static limb isqrt1(limb x) {
  limb s = (limb) (sd) sqrt((double) (sd) (x >> 1) * 2.0), top = HMASK;
  s = s > top ? top : s;
  s -= s * s > x;
  s += (s < top) & ((s + 1) * (s + 1) <= x);
  return s;
}

static limb udiv21(limb h, limb l, limb d, limb * r) {
#if ARB_X64
  limb q, rr;
  __asm__("divq %4" : "=a" (q), "=d" (rr) : "0" (l), "1" (h), "rm" (d));
  *r = rr;
  return q;
#elif ARB_DLIMB
  dlimb n = ((dlimb) h << LB) | l;
  *r = (limb) (n % d);
  return (limb) (n / d);
#else
  limb q = 0;
  int i;
  for (i = LB - 1; i >= 0; i--) {
    limb top = h >> (LB - 1);
    h = (h << 1) | ((l >> i) & 1);
    q <<= 1;
    if (top || h >= d) { h -= d;  q |= 1; }
  }
  *r = h;
  return q;
#endif
}

static limb sqrtrem2(limb * sp, limb * r0, limb n1, limb n0) {
  limb s1 = isqrt1(n1), r1 = n1 - s1 * s1, q, u, s, sov, rl, rh, qh, ql;
  limb d = 2 * s1;
  q = udiv21(r1 >> HB, (r1 << HB) | (n0 >> HB), d, &u);
  s = (s1 << HB) + q;
  sov = s < q;
  rh = u >> HB;  rl = (u << HB) | (n0 & HMASK);
  UMUL(qh, ql, q, q);
  SUB2(rh, rl, rh, rl, qh, ql);
  if ((sd) rh < 0) {
    limb tl = s << 1, th = 2 * sov + (s >> (LB - 1));
    th -= tl == 0;  tl--;
    ADD2(rh, rl, rh, rl, th, tl);
    s--;
  }
  *sp = s;  *r0 = rl;
  return rh;
}

static limb dc_sqrtrem_2(lp sp, lp np, limb approx) {
  limb s1, s0, r2, rm, q0, q, c, h, l, n0, n1, b, k;
  sd cc;
  q = sqrtrem2(&s1, &r2, np[3], np[2]);
  if (q) r2 -= s1;
  c = r2 >= s1;
  r2 -= c ? s1 : 0;
  q += c;
  q0 = udiv21(r2, np[1], s1, &rm);
  c = q0 & 1;
  s0 = (q0 >> 1) | (q << (LB - 1));
  if (UNLIKELY(s0 & approx)) { sp[0] = s0;  sp[1] = s1;  return 1; }
  q >>= 1;
  n1 = rm;
  if (c) { n1 += s1;  c = n1 < s1; }
  UMUL(h, l, s0, s0);
  n0 = np[0];
  b = n0 < l;  n0 -= l;
  k = n1 < h;  n1 -= h;  k += n1 < b;  n1 -= b;
  cc = (sd) c - (sd) (q + k);
  if (cc < 0) {
    limb t0, t1, top;
    s1 += q;  q = s1 < q;
    t0 = s0 << 1;  t1 = (s1 << 1) | (s0 >> (LB - 1));  top = s1 >> (LB - 1);
    n0 += t0;  k = n0 < t0;
    n1 += k;  k = n1 < k;  n1 += t1;  k += n1 < t1;
    cc += (sd) (top + k + 2 * q);
    k = !n0;  n0--;  n1 -= k;  cc -= (sd) (k & !(n1 + 1));
    k = !s0;  s0--;  s1 -= k;
  } else s1 += q;
  sp[0] = s0;  sp[1] = s1;  np[0] = n0;  np[1] = n1;
  return (limb) cc;
}

static limb dc_sqrtrem(lp sp, lp np, sz dn, limb approx, lp scratch) {
  sz l = dn / 2, h = dn - l;
  limb q, c, b;
  sd cc;
  if (dn == 2) return dc_sqrtrem_2(sp, np, approx);
  if (h == 1) q = sqrtrem2(sp + l, np + 2 * l, np[2 * l + 1], np[2 * l]);
  else q = dc_sqrtrem(sp + l, np + 2 * l, h, 0, scratch);
  if (q) an_sub_n(np + 2 * l, np + 2 * l, sp + l, h);
  if (h == 1) np[l] = an_divrem_1(scratch, np + l, dn, sp[l]);
  else scratch[l] = an_div_qr_norm(scratch, np + l, dn, sp + l, h);
  q += scratch[l];
  c = scratch[0] & 1;
  an_rshift(sp, scratch, l, 1);
  sp[l - 1] |= q << (LB - 1);
  if (UNLIKELY(sp[0] & approx)) return 1;
  q >>= 1;
  if (c) c = an_add_n(np + l, np + l, sp + l, h);
  an_sqr(np + dn, sp, l);
  b = q + an_sub_n(np, np, np + dn, 2 * l);
  cc = (sd) c - (sd) (l == h ? b : an_sub_1(np + 2 * l, np + 2 * l, 1, b));
  if (cc < 0) {
    q = an_add_1(sp + l, sp + l, h, q);
    cc += (sd) (an_addmul_1(np, sp, dn, 2) + 2 * q);
    cc -= (sd) an_sub_1(np, np, dn, 1);
    q -= an_sub_1(sp, sp, dn, 1);
  } else if (q) an_add_1(sp + l, sp + l, h, q);
  return (limb) cc;
}

static void dc_sqrt(lp sp, lp t, sz dn, limb mask, lp scratch) {
  sz l = (dn - 1) / 2, h = dn - l, i;
  limb q, qa, w;
  lp qp, sq, nc;
  TMP_DECL;
  q = dc_sqrtrem(sp + l, t + 2 * l, h, 0, scratch);
  if (q) an_sub_n(t + 2 * l, t + 2 * l, sp + l, h);
  TMP_MARK;
  qp = TMP_LIMBS(l + 2);
  if (l + 1 >= an_k.sqrt_appr) {
    nc = TMP_LIMBS(dn + 1);
    an_copy(nc, t + l - 1, dn + 1);
    qa = q + an_div_appr(qp, t + l - 1, dn + 1, sp + l, h);
    if (LIKELY(qa <= 1 && ((qp[1] & 1) || qp[0] >= AN_APPR_ERR + 4))) {
      an_rshift(sp, qp + 1, l, 1);
      sp[l - 1] |= qa << (LB - 1);
      TMP_FREE;
      return;
    }
    an_copy(t + l - 1, nc, dn + 1);
  }
  q += an_div_qr_norm(qp, t + l - 1, dn + 1, sp + l, h);
  if (UNLIKELY(q > 1)) { Fi(l, sp[i] = LMAX);  TMP_FREE;  return; }
  an_rshift(sp, qp + 1, l, 1);
  sp[l - 1] |= q << (LB - 1);
  if (LIKELY((qp[0] >> 2) | (qp[1] & 1) | (sp[0] & mask))) {
    TMP_FREE;  return;
  }
  w = qp[0];
  t[l - 1 + h] = an_addmul_1(t + l - 1, sp + l, h, w);
  sq = TMP_LIMBS(2 * l);
  an_sqr(sq, sp, l);
  if (an_zero_p(t + 2 * l, dn - 2 * l) && an_cmp(t, sq, 2 * l) < 0)
    an_sub_1(sp, sp, dn, 1);
  TMP_FREE;
}

static sz sqrtrem_2(lp s, lp rem, limb a1, limb a0) {
  int c = arb_clz(a1) / 2;
  limb r0, rh, x;
  if (!c) {
    rh = sqrtrem2(s, &r0, a1, a0);
    if (!rem) return 0;
    rem[0] = r0;  rem[1] = rh;
    return rh ? 2 : r0 != 0;
  }
  sqrtrem2(&x, &r0, (a1 << 2 * c) | (a0 >> (LB - 2 * c)), a0 << 2 * c);
  x >>= c;
  s[0] = x;
  if (!rem) return 0;
  rem[0] = a0 - x * x;
  return rem[0] != 0;
}

sz an_sqrtrem(lp s, lp rem, clp a, sz n) {
  sz tn, i, rn;
  int c;
  unsigned sh;
  limb rl, mask;
  lp t, sc;
  TMP_DECL;
  if (n == 1) {
    limb x = a[0], r = isqrt1(x);
    s[0] = r;
    if (rem) { rem[0] = x - r * r;  return rem[0] != 0; }
    return 0;
  }
  if (n == 2) return sqrtrem_2(s, rem, a[1], a[0]);
  TMP_MARK;
  tn = (n + 1) / 2;
  c = arb_clz(a[n - 1]) / 2;
  t = TMP_LIMBS(2 * tn + 1);
  sc = TMP_LIMBS(tn / 2 + 2);
  i = n & 1;
  t[0] = 0;
  if (c) an_lshift(t + i, a, n, (unsigned) (2 * c));
  else an_copy(t + i, a, n);
  sh = (unsigned) c + (n & 1 ? HB : 0);
  if (!rem && n >= an_k.sqrt_root && tn != 4) {
    dc_sqrt(s, t, tn, ((limb) 1 << sh) - 1, sc);
    if (sh) an_rshift(s, s, tn, sh);
    TMP_FREE;
    return 0;
  }
  if (!sh) {
    rl = dc_sqrtrem(s, t, tn, 0, sc);
    if (rem) { an_copy(rem, t, tn);  rem[tn] = rl;  rn = an_norm(rem, tn + 1); }
    else rn = 0;
    TMP_FREE;
    return rn;
  }
  mask = ((limb) 1 << sh) - 1;
  rl = dc_sqrtrem(s, t, tn, rem ? 0 : mask - 1, sc);
  if (rem) {
    limb s0 = s[0] & mask, cy;
    unsigned c2 = 2 * sh;
    lp tp = t;
    sz m = tn;
    rl += an_addmul_1(tp, s, tn, 2 * s0);
    cy = an_submul_1(tp, &s0, 1, s0);
    rl -= tn > 1 ? an_sub_1(tp + 1, tp + 1, tn - 1, cy) : cy;
    tp[tn] = rl;
    if (c2 < LB) m++;
    else { tp++;  c2 -= LB; }
    if (c2) an_rshift(rem, tp, m, c2);
    else an_copy(rem, tp, m);
    rn = an_norm(rem, m);
  } else rn = 0;
  an_rshift(s, s, tn, sh);
  TMP_FREE;
  return rn;
}

#if LB == 64
static u64 mod48(clp a, sz n) {
  u64 s0 = a[0], s1 = a[1], s2 = a[2], c0 = 0, r;
  const u64 m = (UINT64_C(1) << 48) - 1;
#if ARB_X64
  { clp p = a + 3;
    sz k = n - 3;
#define M48_3(o) \
  "addq " #o "(%[p]), %[s0]\n\tadcq " #o "+8(%[p]), %[s1]\n\t" \
  "adcq " #o "+16(%[p]), %[s2]\n\tadcq $0, %[c0]\n\t"
    __asm__("subq $9, %[k]\n\t"
            "jc 2f\n\t"
            ".p2align 4\n"
            "1:\n\t"
            M48_3(0) M48_3(24) M48_3(48)
            "leaq 72(%[p]), %[p]\n\t"
            "subq $9, %[k]\n\t"
            "jnc 1b\n"
            "2:\n\t"
            "addq $9, %[k]\n\t"
            "cmpq $3, %[k]\n\t"
            "jb 3f\n\t"
            M48_3(0)
            "leaq 24(%[p]), %[p]\n\t"
            "subq $3, %[k]\n\t"
            "cmpq $3, %[k]\n\t"
            "jb 3f\n\t"
            M48_3(0)
            "leaq 24(%[p]), %[p]\n\t"
            "subq $3, %[k]\n"
            "3:\n\t"
            "testq %[k], %[k]\n\t"
            "jz 6f\n\t"
            "cmpq $1, %[k]\n\t"
            "je 4f\n\t"
            "addq (%[p]), %[s0]\n\t"
            "adcq 8(%[p]), %[s1]\n\t"
            "jmp 5f\n"
            "4:\n\t"
            "addq (%[p]), %[s0]\n\t"
            "adcq $0, %[s1]\n"
            "5:\n\t"
            "adcq $0, %[s2]\n\t"
            "adcq $0, %[c0]\n"
            "6:"
            : [s0] "+&r" (s0), [s1] "+&r" (s1), [s2] "+&r" (s2),
              [c0] "+&r" (c0), [p] "+&r" (p), [k] "+&r" (k)
            : "m" (*(const limb (*)[]) a) : "cc");
#undef M48_3
  }
#else
  { u64 c1 = 0, c2 = 0, t;
    sz i = 3;
    for (; i + 3 <= n; i += 3) {
      t = s0 + a[i];  c1 += t < s0;  s0 = t;
      t = s1 + a[i + 1];  c2 += t < s1;  s1 = t;
      t = s2 + a[i + 2];  c0 += t < s2;  s2 = t;
    }
    if (i < n) { t = s0 + a[i];  c1 += t < s0;  s0 = t; }
    if (i + 1 < n) { t = s1 + a[i + 1];  c2 += t < s1;  s1 = t; }
    c0 += ((c1 & 0xffffffffu) << 16) + (c1 >> 32) + ((c2 & 0xffffu) << 32) +
        (c2 >> 16);
  }
#endif
  r = (s0 & m) + (s0 >> 48) + ((s1 & 0xffffffffu) << 16) + (s1 >> 32) +
      ((s2 & 0xffffu) << 32) + (s2 >> 16) + c0;
  return r;
}
#endif

#if LB == 64
#if ARB_DLIMB
static const u64 SQ_4095[64] = {
  UINT64_C(0x0002001002010213), UINT64_C(0x4200001008028001), UINT64_C(0x0000020000010004),
  UINT64_C(0x0000080200082010), UINT64_C(0x1800008200044029), UINT64_C(0x0000120080000010),
  UINT64_C(0x2200000080410400), UINT64_C(0x8100041000200800), UINT64_C(0x0800004000020100),
  UINT64_C(0x0402000400082201), UINT64_C(0x0000009004000040), UINT64_C(0x0000800002000880),
  UINT64_C(0x0018002000012000), UINT64_C(0x0000000000801208), UINT64_C(0x0026100000804010),
  UINT64_C(0x0080000080000002), UINT64_C(0x0108040040101045), UINT64_C(0x0020c00004000102),
  UINT64_C(0x00400000100c0010), UINT64_C(0x0001300000040208), UINT64_C(0x0804000020010000),
  UINT64_C(0x1008402002400080), UINT64_C(0x0201001000200040), UINT64_C(0x4402000000806000),
  UINT64_C(0x0000010402000000), UINT64_C(0x1040008001200801), UINT64_C(0x4080000000020400),
  UINT64_C(0x0010083080000002), UINT64_C(0x8220140000040000), UINT64_C(0x0800084020100000),
  UINT64_C(0x0080010400010000), UINT64_C(0x1200020108008060), UINT64_C(0x0000000180000000),
  UINT64_C(0x0400002400000018), UINT64_C(0x0000004241000200), UINT64_C(0x0000100800000000),
  UINT64_C(0x0010201008400483), UINT64_C(0xc008000208201000), UINT64_C(0x0000800420000100),
  UINT64_C(0x0002010002000410), UINT64_C(0x0000028041000000), UINT64_C(0x0004010080000024),
  UINT64_C(0x0400480010010080), UINT64_C(0x0200040028000008), UINT64_C(0x0000100810084020),
  UINT64_C(0x20c0401000080000), UINT64_C(0x1000240000220000), UINT64_C(0x0000004000020800),
  UINT64_C(0x0410000000480000), UINT64_C(0x8004008000804201), UINT64_C(0x0806020000104000),
  UINT64_C(0x2080002000211000), UINT64_C(0x0001001008001000), UINT64_C(0x0020000010024000),
  UINT64_C(0x0480200002040000), UINT64_C(0x0048200044008000), UINT64_C(0x0100000000010080),
  UINT64_C(0x0000080090400042), UINT64_C(0x0041040200800200), UINT64_C(0x0004000020100110),
  UINT64_C(0x2000400082200010), UINT64_C(0x1008200000000040), UINT64_C(0x0000002004800002),
  UINT64_C(0x0002002010000080)
};
static const u64 SQ_1649[26] = {
  UINT64_C(0x0026881b02050317), UINT64_C(0x028804b462620145), UINT64_C(0x9684160600831011),
  UINT64_C(0x8084606228106d18), UINT64_C(0x0808422fa1020109), UINT64_C(0x4114423a013c009c),
  UINT64_C(0x064001a0145181e8), UINT64_C(0x60226a303408b404), UINT64_C(0x4401200400830041),
  UINT64_C(0x00e200601006845d), UINT64_C(0x228107d088a0c1d0), UINT64_C(0xb0012110328c0d44),
  UINT64_C(0x2310118b40015460), UINT64_C(0x003418aa000b4620), UINT64_C(0x05108ac0c5302212),
  UINT64_C(0x1c002e0c14442f82), UINT64_C(0x008ae88580201801), UINT64_C(0x101a080304008012),
  UINT64_C(0x098080b440b03159), UINT64_C(0xa2085e0628a01600), UINT64_C(0x4040e400f2017108),
  UINT64_C(0x840642010217d108), UINT64_C(0x85a462d820511818), UINT64_C(0x45022023040181a0),
  UINT64_C(0x90028a011918b480), UINT64_C(0x0001a30281036045)
};
#else
static const u64 SQ_97[2] =
    { UINT64_C(0x6067981b8b451b5f), UINT64_C(0x00000001eb628b47) };
#endif
static const u64 SQ_241[4] = {
  UINT64_C(0x3c67a3116b15977f), UINT64_C(0x2fd21c174c8fa909),
  UINT64_C(0x98f24257c4cba0e1), UINT64_C(0x0001fba6a35a2317)
};
static const u64 SQ_257[5] = {
  UINT64_C(0x7e16541de6e7ab17), UINT64_C(0x1f76811c93128359),
  UINT64_C(0x6b052324e205bbe3), UINT64_C(0xa3579d9ee0a9a1fa),
  UINT64_C(0x0000000000000001)
};
static const u64 SQ_673[11] = {
  UINT64_C(0x85f744b13fa573df), UINT64_C(0xc231d5979aba4f21),
  UINT64_C(0xe944c76e98dd0c01), UINT64_C(0xd20e0f2bd993e915),
  UINT64_C(0x616259fb225208ab), UINT64_C(0x7e691a18f8b7b47c),
  UINT64_C(0x53c1c12f54412913), UINT64_C(0xdb8c8a5ea25f266f),
  UINT64_C(0xa6ae310e00c2ec65), UINT64_C(0x348bbe8613c97567),
  UINT64_C(0x00000001ef3a97f2)
};
#endif
#define SQ_T(t, r) (((t)[(r) >> 6] >> ((r) & 63)) & 1)

static NOINLINE int psq_root(clp a, sz n) {
  lp s, rem;
  sz rn;
  TMP_DECL;
  if (n == 2) {
#if LB == 64 && LDBL_MANT_DIG == 64 && ARB_DLIMB
    limb r;
    dlimb x = (dlimb) a[1] << LB | a[0], p;
    long double xs = (long double) a[1] * 18446744073709551616.0L +
        (long double) a[0];
    r = (limb) llrintl(sqrtl(xs) - 9223372036854775808.0L) +
        ((limb) 1 << (LB - 1));
    if (UNLIKELY(!r)) r = LMAX;
    p = (dlimb) r * r;
    while (p > x) { r--;  p = (dlimb) r * r; }
    while (r != LMAX && x - p > 2 * (dlimb) r) { p += 2 * (dlimb) r + 1;  r++; }
    return p == x;
#else
    limb sb[1], rb[2];
    return sqrtrem_2(sb, rb, a[1], a[0]) == 0;
#endif
  }
  if (n <= 8) {
    limb sb[5], rb[8];
    return an_sqrtrem(sb, rb, a, n) == 0;
  }
  TMP_MARK;
  s = TMP_LIMBS((n + 1) / 2 + 1);
  rem = TMP_LIMBS(n);
  rn = an_sqrtrem(s, rem, a, n);
  TMP_FREE;
  return rn == 0;
}

#if LB == 64
#define PSQ_M56(x, d) \
  ((((x) * ((UINT64_C(1) << 56) / (d) + 1)) & ((UINT64_C(1) << 56) - 1)) * \
   (d) >> 56)
#define PSQ_M32(x, d) \
  ((u32) (((u64) (u32) ((u32) (x) * (u32) (UINT32_MAX / (d) + 1)) * (d)) >> \
          32))
#define PSQ_M40(x, d) \
  ((u32) (((((u64) (x) * ((UINT64_C(1) << 40) / (d) + 1)) & \
            ((UINT64_C(1) << 40) - 1)) * (d)) >> 40))

static INLINE int psq_res(u64 v) {
  u64 x = (v & ((UINT64_C(1) << 48) - 1)) + (v >> 48), w;
#if ARB_DLIMB
#define PSQ_M64(x, d) \
  ((u64) ((dlimb) ((x) * (UINT64_MAX / (d) + 1)) * (d) >> 64))
  w = PSQ_M64(x, 4095);  if (!SQ_T(SQ_4095, w)) return 0;
  w = PSQ_M64(x, 1649);  return (int) SQ_T(SQ_1649, w);
#undef PSQ_M64
#else
  const u64 q63 = UINT64_C(0x0402483012450293),
      q65 = UINT64_C(0x218a019866014613);
  if (!((q63 >> PSQ_M56(x, 63)) & 1)) return 0;
  w = PSQ_M56(x, 65);  if (w < 64 && !((q65 >> w) & 1)) return 0;
  if (!((UINT64_C(0x1a317) >> PSQ_M56(x, 17)) & 1)) return 0;
  w = PSQ_M56(x, 97);  return (int) SQ_T(SQ_97, w);
#endif
}

static NOINLINE int psq_big(clp a, sz n) {
  u64 v = mod48(a, n), c0, c1, c2, c3;
  u32 y, z, w;
  if (!psq_res(v)) return 0;
  c0 = v & 0xfff;  c1 = (v >> 12) & 0xfff;  c2 = (v >> 24) & 0xfff;
  c3 = v >> 36;
  y = (u32) (c0 + c2 + 9 * 4097 - c1 - c3);
  z = (u32) ((v & 0xffffff) + 9 * UINT64_C(16777217) - (v >> 24));
  w = PSQ_M32(y, 241);  if (!SQ_T(SQ_241, w)) return 0;
  w = PSQ_M40(z, 257);  if (!SQ_T(SQ_257, w)) return 0;
  w = PSQ_M40(z, 673);  if (!SQ_T(SQ_673, w)) return 0;
  if (n >= 16) {
    limb r = an_mod_1(a, n, UINT64_C(2527222179689872247));
    u32 ra = (u32) (r % 159895241), rb = (u32) (r % 4391633),
        rc = (u32) (r % 3599);
#define SQ_R(x, p, m) ((m) >> ((x) % (p)))
    if (!(SQ_R(ra, 11, 0x23b) & SQ_R(ra, 19, 0x30af3) & SQ_R(ra, 23, 0x5335f) &
          SQ_R(ra, 29, 0x13d122f3) & SQ_R(ra, 31, 0x121d47b7) &
          SQ_R(ra, 37, UINT64_C(0x165e211e9b)) &
          SQ_R(rb, 41, UINT64_C(0x1b382b50737)) &
          SQ_R(rb, 43, UINT64_C(0x35883a3ee53)) &
          SQ_R(rb, 47, UINT64_C(0x4351b2753df)) &
          SQ_R(rb, 53, UINT64_C(0x12dd703303aed3)) &
          SQ_R(rc, 59, UINT64_C(0x22b62183e7b92bb)) &
          SQ_R(rc, 61, UINT64_C(0x1713e6940a59f23b)) & 1))
      return 0;
#undef SQ_R
  }
  return psq_root(a, n);
}
#endif

int an_perfect_square_p(clp a, sz n) {
  static const u64 sq256[4] = {
    UINT64_C(0x0202021202030213), UINT64_C(0x0202021202020213),
    UINT64_C(0x0202021202030212), UINT64_C(0x0202021202020212)
  };
  if (!SQ_T(sq256, a[0] & 255)) return 0;
  if (n == 1) {
    limb x = a[0], r;
    r = (limb) (sd) (sqrt((double) (sd) (x >> 1) * 2.0 +
                          (double) (sd) (x & 1)) + 0.5);
    return r * r == x;
  }
#if LB == 64
  if (n == 2) {
    const u64 m48 = (UINT64_C(1) << 48) - 1;
    return psq_res((a[0] & m48) + (a[0] >> 48) +
                   ((a[1] & 0xffffffffu) << 16) + (a[1] >> 32)) &&
           psq_root(a, n);
  }
  return psq_big(a, n);
#else
  { static const u64 q63 = UINT64_C(0x0402483012450293),
        q65lo = UINT64_C(0x218a019866014613);
    limb r = an_mod_1(a, n, 45045);
    limb r63 = r % 63, r65 = r % 65, r11 = r % 11;
    if (!((q63 >> r63) & 1)) return 0;
    if (r65 < 64 && !((q65lo >> r65) & 1)) return 0;
    if (!((0x23bu >> r11) & 1)) return 0;
  }
  return psq_root(a, n);
#endif
}

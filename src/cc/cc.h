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

#ifndef ARB_CC_H
#define ARB_CC_H

#include "arbint.h"
#include "sys/common.h"

#include <limits.h>
#include <stddef.h>
#include <stdio.h>
#include <string.h>

#define VEC(t) struct { t * p;  int n, cap; }
#define vpush(v, x) \
  do { if ((v).n == (v).cap) cc_grow((void **) &(v).p, &(v).cap, \
                                     (int) sizeof *(v).p); \
  (v).p[(v).n++] = (x); } while (0)
void cc_grow(void ** p, int * cap, int elt);
typedef VEC(int) ivec;
void * cc_alloc(sz n);
NORETURN void cc_die(const char * fmt, ...) ARB_PRINTF(1, 2);
NORETURN void cc_err(int line, const char * fmt, ...) ARB_PRINTF(2, 3);

int sym_intern(const char * s, int n);
const char * sym_name(int s);
int sym_count(void);
int cst_intern(az_srcptr z);
int cst_i64(i64 v);
az_srcptr cst_get(int k);
int cst_small(int k, i64 * v);
int cst_count(void);

enum {
  O_NOP, O_MOV, O_SWAP,
  O_ADD, O_SUB, O_MUL, O_DIV, O_QDIV, O_MOD, O_POW, O_SHL, O_SHR, O_AND, O_OR,
  O_XOR,
  O_EQ, O_NE, O_LT, O_LE, O_GT, O_GE,
  O_NEG, O_NOT, O_LNOT,
  O_ADDMUL, O_SUBMUL, O_POWM, O_DIVMOD, O_DIVLIN,
  O_CALL, O_BUILTIN, O_PRINT,
  O_COUNT
};
#define O_ISCMP(o) ((o) >= O_EQ && (o) <= O_GE)
#define O_ISBIN(o) ((o) >= O_ADD && (o) <= O_GE)

enum {
  B_GCD, B_LCM, B_ISQRT, B_ABS, B_MIN, B_MAX, B_FAC, B_BIN, B_FIB, B_ISPRIME,
  B_NEXTPRIME, B_BITS, B_POPCOUNT, B_SGN, B_NUM, B_DEN, B_FLOOR, B_CEIL,
  B_COUNT
};
extern const char * const cc_bname[B_COUNT];
extern const u8 cc_barity[B_COUNT];

enum {
  N_NUM, N_VAR, N_BIN, N_UN, N_CALL, N_ANDAND, N_OROR, N_ASSIGN, N_IF, N_WHILE,
  N_FOR, N_RET, N_PRINT, N_BREAK, N_CONT, N_EXPR, N_BLOCK
};
typedef struct node node;
struct node {
  u8 k, op;
  int line, sym, cst;
  node * a, * b, * c, * next;
};

#define NONE INT_MIN
#define ISCST(x) ((x) < 0 && (x) != NONE)
#define ISVAR(x) ((x) >= 0)
#define CST(x) (-1 - (x))
enum { F_NOOVF = 1, F_NZ = 2, F_NOMIN = 4 };
typedef struct {
  u8 op, f;
  int d, e, a, b, c, fn, na;
  int * args;
  i64 ua, ub;
} ins;

enum { K_JMP, K_BR, K_RET };
typedef struct {
  VEC(ins) c;
  u8 k, cmp, reach, header;
  int a, b, t, f;
  int depth, idom, first, npred;
  int * pred;
  u64 * lin, * lout;
} block;

typedef struct fnrt fnrt;
typedef struct func {
  int sym, line, np, nv, nins, maxargs;
  int * params;
  node * body;
  VEC(int) vsym;
  VEC(block) b;
  VEC(int) order;
  u8 * owned, * proven, * rat;
  int lw;
  fnrt * rt;
} func;

typedef struct {
  VEC(func *) f;
  func * main;
} prog;

extern prog * cc_prog;
extern int cc_hasrat;
prog * cc_parse(const char * text);
void cc_lower(prog * p);
void cc_cfg(func * f);
void cc_loop(func * f, int h, u8 * in, int * st);
void cc_live(func * f);
int cc_uses(const ins * i, int * out);
int cc_defs(const ins * i, int * out);
int cc_pure(const ins * i);
void cc_rats(func * f);
void cc_optimise(func * f, int level);
void cc_ranges(func * f);
void cc_dump(FILE * o, func * f);

#define LIVE(set, v) (((set)[(v) >> 6] >> ((v) & 63)) & 1)

enum { TG_WORD, TG_BIG, TG_RAT };
typedef struct { i64 v, tag;  az_struct z, w; } slot;
#define S_V 0
#define S_TAG 8
#define S_Z 16
#define S_W 32
#define SLOT 48

typedef char cc_slot_size[sizeof (slot) == SLOT && SLOT % 16 == 0 &&
                          offsetof(slot, w) == S_W &&
                          sizeof (aq_struct) == 2 * sizeof (az_struct) ?
                          1 : -1];

enum { C_BIG, C_INT };
struct fnrt {
  func * f;
  void ** entry;
  void * t1, * t2;
  void ** lab1;
  void ** osr2;
  u8 * prof, * cls;
  i32 * ctr, * calls;
  int recompiles, deopts, tierups;
};

typedef struct {
  int opt, tiers, hot, stats, dump_ir, spec;
  const char * dump_code;
} cc_opts;
extern cc_opts cc_o;

enum {
  R_MOV, R_ADD, R_SUB, R_MUL, R_DIV, R_MOD, R_POW, R_SHL, R_SHR, R_AND, R_OR,
  R_XOR, R_CMP, R_NEG, R_NOT, R_ADDMUL, R_SUBMUL, R_POWM, R_DIVMOD, R_BUILTIN,
  R_PRINT, R_FREE, R_OSR, R_TIERUP, R_DEOPT, R_DIVX, R_DIVLIN, R_QDIV,
  R_COUNT
};
extern void * const rt_fns[R_COUNT];

void cc_gen_init(prog * p);
void cc_gen_t1(fnrt * r);
void cc_gen_t2(fnrt * r);
void cc_run(prog * p);
void rt_init(void);
void rt_flush(void);

#endif

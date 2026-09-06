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

#include "cc/cc.h"

#include <ctype.h>
#include <stdarg.h>
#include <stdlib.h>

void cc_grow(void ** p, int * cap, int elt) {
  int n = *cap ? 2 * *cap : 8;
  void * q = realloc(*p, (sz) n * (sz) elt);
  if (!q) cc_die("out of memory");
  *p = q;  *cap = n;
}

void * cc_alloc(sz n) {
  void * p = calloc(1, n ? n : 1);
  if (!p) cc_die("out of memory");
  return p;
}

void cc_die(const char * fmt, ...) {
  va_list ap;
  fflush(stdout);
  fputs("arbc: ", stderr);
  va_start(ap, fmt);  vfprintf(stderr, fmt, ap);  va_end(ap);
  fputc('\n', stderr);
  exit(1);
}

void cc_err(int line, const char * fmt, ...) {
  va_list ap;
  fflush(stdout);
  fprintf(stderr, "arbc: line %d: ", line);
  va_start(ap, fmt);  vfprintf(stderr, fmt, ap);  va_end(ap);
  fputc('\n', stderr);
  exit(1);
}

static VEC(char *) syms;

int sym_intern(const char * s, int n) {
  int i;
  char * c;
  Fi(syms.n,
    if ((int) strlen(syms.p[i]) == n && !memcmp(syms.p[i], s, (sz) n))
      return i);
  c = (char *) cc_alloc((sz) n + 1);
  memcpy(c, s, (sz) n);
  vpush(syms, c);
  return syms.n - 1;
}

int sym_count(void) { return syms.n; }

const char * sym_name(int s) { return s >= 0 && s < syms.n ? syms.p[s] : "?"; }

static VEC(az_struct) csts;

int cst_intern(az_srcptr z) {
  int i;
  az_struct c;
  Fi(csts.n, if (!az_cmp(&csts.p[i], z)) return i);
  az_init_set(&c, z);
  vpush(csts, c);
  return csts.n - 1;
}

int cst_i64(i64 v) {
  az_t z;
  int k;
  az_init_set_i64(z, v);
  k = cst_intern(z);
  az_clear(z);
  return k;
}

az_srcptr cst_get(int k) { return &csts.p[k]; }
int cst_count(void) { return csts.n; }

int cst_small(int k, i64 * v) {
  if (!az_fits_i64(&csts.p[k])) return 0;
  if (v) *v = az_get_i64(&csts.p[k]);
  return 1;
}

enum {
  T_EOF = 256, T_NUM, T_NAME, T_FN, T_IF, T_ELSE, T_WHILE, T_FOR, T_IN,
      T_RETURN,
  T_PRINT, T_BREAK, T_CONTINUE, T_DOTDOT, T_POW, T_SHL, T_SHR, T_EQ, T_NE, T_LE,
  T_GE, T_ANDAND, T_OROR, T_OPASSIGN
};

typedef struct { const char * p;  int line, tk, sym, cst, op, tline; } lexer;
static lexer L;

static const struct { const char * s;  int tk; } kw[] = {
  { "fn", T_FN }, { "if", T_IF }, { "else", T_ELSE }, { "while", T_WHILE },
  { "for", T_FOR }, { "in", T_IN }, { "return", T_RETURN },
  { "print", T_PRINT }, { "break", T_BREAK }, { "continue", T_CONTINUE }
};

static int lex_number(void) {
  const char * p = L.p;
  char buf[64], * s = buf, * big = NULL;
  sz cap = sizeof buf, n = 0;
  int base = 10;
  az_t z;
  if (p[0] == '0' && (p[1] == 'x' || p[1] == 'X')) { base = 16;  p += 2; }
  else if (p[0] == '0' && (p[1] == 'b' || p[1] == 'B')) { base = 2;  p += 2; }
  else if (p[0] == '0' && (p[1] == 'o' || p[1] == 'O')) { base = 8;  p += 2; }
  for (;; p++) {
    int c = (unsigned char) *p, v;
    if (c == '_') continue;
    if (isdigit(c)) v = c - '0';
    else if (isalpha(c)) v = tolower(c) - 'a' + 10;
    else break;
    if (v >= base) cc_err(L.line, "bad digit '%c' in a number", c);
    if (n + 1 >= cap) {
      cap *= 2;
      big = (char *) realloc(big, cap);
      if (!big) cc_die("out of memory");
      if (s == buf) memcpy(big, buf, n);
      s = big;
    }
    s[n++] = (char) c;
  }
  if (!n) cc_err(L.line, "a number has no digits");
  s[n] = 0;
  az_init(z);
  az_set_str(z, s, base);
  L.cst = cst_intern(z);
  az_clear(z);
  free(big);
  L.p = p;
  return T_NUM;
}

static void next(void) {
  const char * p;
  int i;
  for (;;) {
    while (*L.p == ' ' || *L.p == '\t' || *L.p == '\r' || *L.p == '\n') {
      if (*L.p == '\n') L.line++;
      L.p++;
    }
    if (*L.p != '#') break;
    while (*L.p && *L.p != '\n') L.p++;
  }
  L.tline = L.line;
  p = L.p;
  if (!*p) { L.tk = T_EOF;  return; }
  if (isdigit((unsigned char) *p)) { L.tk = lex_number();  return; }
  if (isalpha((unsigned char) *p) || *p == '_') {
    while (isalnum((unsigned char) *L.p) || *L.p == '_') L.p++;
    Fi((int) ARRAY_LEN(kw),
       if ((sz) (L.p - p) == strlen(kw[i].s) &&
           !memcmp(p, kw[i].s, (sz) (L.p - p))) {
                              L.tk = kw[i].tk;  return; });
    L.sym = sym_intern(p, (int) (L.p - p));
    L.tk = T_NAME;
    return;
  }
#define OP3(s, t, o) \
  if (!strncmp(p, s, 3)) { L.p += 3;  L.tk = t;  L.op = o;  return; }
#define OP2(s, t, o) \
  if (!strncmp(p, s, 2)) { L.p += 2;  L.tk = t;  L.op = o;  return; }
  OP3("**=", T_OPASSIGN, O_POW)  OP3("<<=", T_OPASSIGN, O_SHL)
  OP3(">>=", T_OPASSIGN, O_SHR)
  OP2("**", T_POW, O_POW)  OP2("<<", T_SHL, O_SHL)  OP2(">>", T_SHR, O_SHR)
  OP2("==", T_EQ, O_EQ)  OP2("!=", T_NE, O_NE)  OP2("<=", T_LE, O_LE)
  OP2(">=", T_GE, O_GE)
  OP2("&&", T_ANDAND, 0)  OP2("||", T_OROR, 0)  OP2("..", T_DOTDOT, 0)
  OP2("+=", T_OPASSIGN, O_ADD)  OP2("-=", T_OPASSIGN, O_SUB)
  OP2("*=", T_OPASSIGN, O_MUL)
  OP2("/=", T_OPASSIGN, O_DIV)  OP2("%=", T_OPASSIGN, O_MOD)
  OP2("&=", T_OPASSIGN, O_AND)
  OP2("|=", T_OPASSIGN, O_OR)  OP2("^=", T_OPASSIGN, O_XOR)
#undef OP2
#undef OP3
  if (strchr("+-*/%&|^~!<>=(){},;", *p)) {
    L.tk = (unsigned char) *L.p++;  return;
  }
  cc_err(L.line, "unexpected character '%c'", *p);
}

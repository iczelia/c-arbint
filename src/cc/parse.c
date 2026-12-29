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

const char * const cc_bname[B_COUNT] = {
  "gcd", "lcm", "isqrt", "abs", "min", "max", "fac", "bin", "fib", "isprime",
  "nextprime", "bits", "popcount", "sgn", "num", "den", "floor", "ceil"
};
const u8 cc_barity[B_COUNT] = {
  2, 2, 1, 1, 2, 2, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1
};

enum {
  T_EOF = 256, T_NUM, T_NAME, T_FN, T_IF, T_ELSE, T_WHILE, T_FOR, T_IN,
      T_RETURN,
  T_PRINT, T_BREAK, T_CONTINUE, T_DOTDOT, T_POW, T_SHL, T_SHR, T_EQ, T_NE, T_LE,
  T_GE, T_ANDAND, T_OROR, T_OPASSIGN, T_FDIV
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
  OP3(">>=", T_OPASSIGN, O_SHR)  OP3("//=", T_OPASSIGN, O_DIV)
  OP2("**", T_POW, O_POW)  OP2("//", T_FDIV, O_DIV)  OP2("<<", T_SHL, O_SHL)
  OP2(">>", T_SHR, O_SHR)
  OP2("==", T_EQ, O_EQ)  OP2("!=", T_NE, O_NE)  OP2("<=", T_LE, O_LE)
  OP2(">=", T_GE, O_GE)
  OP2("&&", T_ANDAND, 0)  OP2("||", T_OROR, 0)  OP2("..", T_DOTDOT, 0)
  OP2("+=", T_OPASSIGN, O_ADD)  OP2("-=", T_OPASSIGN, O_SUB)
  OP2("*=", T_OPASSIGN, O_MUL)
  OP2("/=", T_OPASSIGN, O_QDIV)  OP2("%=", T_OPASSIGN, O_MOD)
  OP2("&=", T_OPASSIGN, O_AND)
  OP2("|=", T_OPASSIGN, O_OR)  OP2("^=", T_OPASSIGN, O_XOR)
#undef OP2
#undef OP3
  if (strchr("+-*/%&|^~!<>=(){},;", *p)) {
    L.tk = (unsigned char) *L.p++;  return;
  }
  cc_err(L.line, "unexpected character '%c'", *p);
}

static void expect(int tk, const char * what) {
  if (L.tk != tk) cc_err(L.tline, "expected %s", what);
  next();
}

static node * mk(int k, int line) {
  node * n = (node *) cc_alloc(sizeof *n);
  n->k = (u8) k;  n->line = line;
  return n;
}

static node * expr(void);

static node * primary(void) {
  node * n;
  int line = L.tline;
  if (L.tk == T_NUM) {
    n = mk(N_NUM, line);  n->cst = L.cst;  next();  return n;
  }
  if (L.tk == '(') { next();  n = expr();  expect(')', "')'");  return n; }
  if (L.tk == T_NAME) {
    int s = L.sym;
    next();
    if (L.tk == '(') {
      node ** tail;
      n = mk(N_CALL, line);  n->sym = s;
      tail = &n->a;
      next();
      while (L.tk != ')') {
        *tail = expr();
        tail = &(*tail)->next;
        n->cst++;
        if (L.tk != ',') break;
        next();
      }
      expect(')', "')' after the arguments");
      return n;
    }
    n = mk(N_VAR, line);  n->sym = s;
    return n;
  }
  cc_err(line, "expected an expression");
}

static node * unary(void) {
  node * n;
  int line = L.tline;
  if (L.tk == '-' || L.tk == '~' || L.tk == '!') {
    int op = L.tk == '-' ? O_NEG : L.tk == '~' ? O_NOT : O_LNOT;
    next();
    n = mk(N_UN, line);  n->op = (u8) op;  n->a = unary();
    return n;
  }
  if (L.tk == '+') { next();  return unary(); }
  n = primary();
  if (L.tk == T_POW) {
    node * p = mk(N_BIN, L.tline);
    next();
    p->op = O_POW;  p->a = n;  p->b = unary();
    return p;
  }
  return n;
}

static int binprec(int tk, int * op) {
  switch (tk) {
  case T_OROR: *op = 0;  return 1;
  case T_ANDAND: *op = 0;  return 2;
  case T_EQ: *op = O_EQ;  return 3;
  case T_NE: *op = O_NE;  return 3;
  case '<': *op = O_LT;  return 3;
  case T_LE: *op = O_LE;  return 3;
  case '>': *op = O_GT;  return 3;
  case T_GE: *op = O_GE;  return 3;
  case '|': *op = O_OR;  return 4;
  case '^': *op = O_XOR;  return 5;
  case '&': *op = O_AND;  return 6;
  case T_SHL: *op = O_SHL;  return 7;
  case T_SHR: *op = O_SHR;  return 7;
  case '+': *op = O_ADD;  return 8;
  case '-': *op = O_SUB;  return 8;
  case '*': *op = O_MUL;  return 9;
  case '/': *op = O_QDIV;  return 9;
  case T_FDIV: *op = O_DIV;  return 9;
  case '%': *op = O_MOD;  return 9;
  }
  return 0;
}

static node * binary(int minp) {
  node * l = unary();
  for (;;) {
    int op, tk = L.tk, pr = binprec(tk, &op), line = L.tline;
    node * n;
    if (!pr || pr < minp) return l;
    next();
    n = mk(tk == T_OROR ? N_OROR : tk == T_ANDAND ? N_ANDAND : N_BIN, line);
    n->op = (u8) op;  n->a = l;  n->b = binary(pr + 1);
    l = n;
  }
}

static node * expr(void) { return binary(1); }

static node * stmt(void);

static node * pblock(void) {
  node * b = mk(N_BLOCK, L.tline), ** tail = &b->a;
  expect('{', "'{'");
  while (L.tk != '}') {
    if (L.tk == T_EOF) cc_err(L.tline, "unterminated block");
    *tail = stmt();
    tail = &(*tail)->next;
  }
  next();
  return b;
}

static node * stmt(void) {
  node * n;
  int line = L.tline;
  switch (L.tk) {
  case T_IF:
    next();
    n = mk(N_IF, line);
    n->a = expr();  n->b = pblock();
    if (L.tk == T_ELSE) { next();  n->c = L.tk == T_IF ? stmt() : pblock(); }
    return n;
  case T_WHILE:
    next();
    n = mk(N_WHILE, line);
    n->a = expr();  n->b = pblock();
    return n;
  case T_FOR:
    next();
    n = mk(N_FOR, line);
    if (L.tk != T_NAME) cc_err(line, "expected the loop variable");
    n->sym = L.sym;
    next();
    expect(T_IN, "'in'");
    n->a = expr();
    expect(T_DOTDOT, "'..'");
    n->b = expr();
    n->c = pblock();
    return n;
  case T_RETURN:
    next();
    n = mk(N_RET, line);
    if (L.tk != ';') n->a = expr();
    expect(';', "';'");
    return n;
  case T_PRINT: {
    node ** tail;
    next();
    n = mk(N_PRINT, line);
    tail = &n->a;
    for (;;) {
      *tail = expr();
      tail = &(*tail)->next;
      if (L.tk != ',') break;
      next();
    }
    expect(';', "';'");
    return n;
  }
  case T_BREAK: next();  expect(';', "';'");  return mk(N_BREAK, line);
  case T_CONTINUE: next();  expect(';', "';'");  return mk(N_CONT, line);
  case '{': return pblock();
  case T_NAME: {
    lexer save = L;
    int s = L.sym;
    next();
    if (L.tk == '=' || L.tk == T_OPASSIGN) {
      n = mk(N_ASSIGN, line);
      n->sym = s;  n->op = (u8) (L.tk == '=' ? 0 : L.op);
      next();
      n->a = expr();
      expect(';', "';'");
      return n;
    }
    L = save;
    break;
  }
  }
  n = mk(N_EXPR, line);
  n->a = expr();
  expect(';', "';'");
  return n;
}

prog * cc_parse(const char * text) {
  prog * p = (prog *) cc_alloc(sizeof *p);
  node ** tail;
  func * m = (func *) cc_alloc(sizeof *m);
  m->sym = sym_intern("main", 4);  m->line = 1;
  m->body = mk(N_BLOCK, 1);
  tail = &m->body->a;
  L.p = text;  L.line = 1;
  next();
  while (L.tk != T_EOF) {
    if (L.tk == T_FN) {
      func * f = (func *) cc_alloc(sizeof *f);
      VEC(int) ps = { 0 };
      int i;
      f->line = L.tline;
      next();
      if (L.tk != T_NAME) cc_err(f->line, "expected the function's name");
      f->sym = L.sym;
      Fi(p->f.n,
        if (p->f.p[i]->sym == f->sym)
          cc_err(f->line, "%s is defined twice", sym_name(f->sym)));
      next();
      expect('(', "'('");
      while (L.tk == T_NAME) {
        Fi(ps.n,
          if (ps.p[i] == L.sym)
            cc_err(f->line, "parameter %s is repeated", sym_name(L.sym)));
        vpush(ps, L.sym);
        next();
        if (L.tk != ',') break;
        next();
      }
      expect(')', "')'");
      f->np = ps.n;  f->params = ps.p;
      f->body = pblock();
      vpush(p->f, f);
      continue;
    }
    *tail = stmt();
    tail = &(*tail)->next;
  }
  vpush(p->f, m);
  p->main = m;
  return p;
}

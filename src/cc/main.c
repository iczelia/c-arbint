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

#include <pthread.h>
#include <stdlib.h>

static void usage(void) {
  fputs("usage: arbc [options] file | -e text\n"
        "  -O0, -O1        optimisation level (1)\n"
        "  --tiers=N       1: the first tier only; 2: tier up hot code (2)\n"
        "  --hot=N         iterations before a loop tiers up (1000)\n"
        "  --no-spec       never speculate that a variable fits a word\n"
        "  --stats         report tier changes on exit\n"
        "  --dump-ir       print the optimised instructions\n"
        "  --dump-code=F   append the machine code to F\n", stderr);
  exit(2);
}

static char * slurp(const char * path) {
  FILE * f = fopen(path, "rb");
  char * s;
  long n;
  if (!f) cc_die("cannot open %s", path);
  fseek(f, 0, SEEK_END);
  n = ftell(f);
  fseek(f, 0, SEEK_SET);
  s = (char *) cc_alloc((sz) n + 1);
  if (n && fread(s, 1, (sz) n, f) != (sz) n) cc_die("cannot read %s", path);
  fclose(f);
  return s;
}

static prog * P;

static void * run(void * unused) {
  slot ret;
  void (* entry)(slot *, slot **);
  (void) unused;
  memset(&ret, 0, sizeof ret);
  entry = (void (*)(slot *, slot **)) *P->main->rt->entry;
  entry(&ret, NULL);
  if (ret.z.cap) az_clear(&ret.z);
  if (ret.w.cap) az_clear(&ret.w);
  return NULL;
}

int main(int argc, char ** argv) {
  const char * path = NULL, * text = NULL;
  int i;
  pthread_t th;
  pthread_attr_t at;
  for (i = 1; i < argc; i++) {
    const char * a = argv[i];
    if (!strcmp(a, "-O0")) cc_o.opt = 0;
    else if (!strcmp(a, "-O1") || !strcmp(a, "-O")) cc_o.opt = 1;
    else if (!strncmp(a, "--tiers=", 8)) cc_o.tiers = atoi(a + 8);
    else if (!strncmp(a, "--hot=", 6)) cc_o.hot = atoi(a + 6) > 0 ? atoi(a + 6)
      : 1;
    else if (!strcmp(a, "--no-spec")) cc_o.spec = 0;
    else if (!strcmp(a, "--stats")) cc_o.stats = 1;
    else if (!strcmp(a, "--trace")) cc_o.stats = 2;
    else if (!strcmp(a, "--dump-ir")) cc_o.dump_ir = 1;
    else if (!strncmp(a, "--dump-code=", 12)) cc_o.dump_code = a + 12;
    else if (!strcmp(a, "-e") && i + 1 < argc) text = argv[++i];
    else if (a[0] == '-' && a[1]) usage();
    else path = a;
  }
  if (!path && !text) usage();
  rt_init();
  P = cc_parse(text ? text : slurp(path));
  cc_lower(P);
  Fi(P->f.n,
    cc_optimise(P->f.p[i], cc_o.opt);
    if (cc_o.dump_ir) cc_dump(stderr, P->f.p[i]));
  cc_gen_init(P);
  Fi(P->f.n, cc_gen_t1(P->f.p[i]->rt));
  pthread_attr_init(&at);
  pthread_attr_setstacksize(&at, (sz) 1 << 30);
  if (pthread_create(&th, &at, run, NULL)) cc_die("cannot start the program");
  pthread_join(th, NULL);
  rt_flush();
  if (cc_o.stats)
    Fi(P->f.n,
      fnrt * r = P->f.p[i]->rt;
      fprintf(stderr, "%s: %d tier-ups, %d recompiles, %d deopts\n",
              sym_name(P->f.p[i]->sym), r->tierups, r->recompiles, r->deopts));
  return 0;
}

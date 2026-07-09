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

#ifndef ARB_T_HARNESS_H
#define ARB_T_HARNESS_H

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include "arbint.h"

static int t_fail, t_count;

#if defined(__GNUC__)
#define T_UNUSED __attribute__((__unused__))
#else
#define T_UNUSED
#endif

#define CHECK(c) do { t_count++;  if (!(c)) { t_fail++; \
  if (t_fail < 2000) fprintf(stderr, "%s:%d: check failed: %s\n", __FILE__, __LINE__, #c); } } while (0)

#define CHECK_MSG(c, ...) do { t_count++;  if (!(c)) { t_fail++; \
  if (t_fail < 2000) { fprintf(stderr, "%s:%d: check failed: %s: ", __FILE__, __LINE__, #c); \
  fprintf(stderr, __VA_ARGS__);  fputc('\n', stderr); } } } while (0)

static int t_finish(const char * name) {
  printf("%s: %d checks, %d failed, kernels %s\n", name, t_count, t_fail, az_kernels());
  return t_fail ? 1 : 0;
}

T_UNUSED static uint64_t t_env(const char * name, uint64_t def) {
  const char * e = getenv(name);
  return e && *e ? strtoull(e, NULL, 0) : def;
}

#endif

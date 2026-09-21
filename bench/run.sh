#!/bin/sh
#  Copyright (C) 2026 Kamila Szewczyk
#
#  This program is free software: you can redistribute it and/or modify
#  it under the terms of the GNU Affero General Public License as published
#  by the Free Software Foundation, either version 3 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU Affero General Public License for more details.
#
#  You should have received a copy of the GNU Affero General Public License
#  along with this program.  If not, see <https://www.gnu.org/licenses/>.

#  Time the programs of bench/progs under arbc and in C with GNU MP.
#
#    bench/run.sh [arbc] [gmp-prefix] [program]...

ARBC=${1:-./arbc}
GMP=${2:-}
shift 2 2>/dev/null
DIR=$(dirname "$0")/progs
TMP=${TMPDIR:-/tmp}/arbc-bench.$$
mkdir -p "$TMP"
trap 'rm -rf "$TMP"' EXIT
CFLAGS="-O2"
[ -n "$GMP" ] && CFLAGS="$CFLAGS -I$GMP/include" && LIBS="$GMP/lib/libgmp.a" || LIBS="-lgmp"

best() {
  b=
  for k in 1 2 3; do
    s=$(date +%s.%N)
    "$@" > "$TMP/out" 2>&1 || { echo FAIL; return; }
    e=$(date +%s.%N)
    t=$(echo "$e - $s" | bc)
    if [ -z "$b" ] || [ "$(echo "$t < $b" | bc)" = 1 ]; then b=$t; fi
  done
  echo "$b"
}

names=$*
[ -z "$names" ] && names=$(cd "$DIR" && ls *.arb | sed 's/\.arb$//')
printf '%-12s %10s %10s %8s\n' program arbc 'C+GMP' ratio
for n in $names; do
  cc $CFLAGS -o "$TMP/$n" "$DIR/$n.c" $LIBS -lm || continue
  "$TMP/$n" > "$TMP/want"
  "$ARBC" "$DIR/$n.arb" > "$TMP/got"
  if ! cmp -s "$TMP/want" "$TMP/got"; then echo "$n: outputs differ"; continue; fi
  ta=$(best "$ARBC" "$DIR/$n.arb")
  tc=$(best "$TMP/$n")
  printf '%-12s %10.3f %10.3f %8.2f\n' "$n" "$ta" "$tc" "$(echo "$tc / $ta" | bc -l)"
done

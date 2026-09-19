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

#  Run the programs of tests/progs under several arbc options and check their output.
#
#    ARBC=./arbc ARB_SRCDIR=. tests/t_progs.sh

ARBC=${ARBC:-./arbc}
DIR=${ARB_SRCDIR:-.}/tests/progs
TMP=${TMPDIR:-/tmp}/arbc-check.$$
trap 'rm -f "$TMP"' EXIT
n=0;  bad=0
for p in "$DIR"/*.arb; do
  for m in "" "-O0" "--tiers=1" "--hot=1" "--hot=3 --no-spec" "--hot=2 -O0"; do
    n=$((n + 1))
    # shellcheck disable=SC2086
    if ! "$ARBC" $m "$p" > "$TMP" 2>&1 || ! cmp -s "$TMP" "${p%.arb}.out"; then
      echo "FAIL $(basename "$p") [$m]"
      bad=$((bad + 1))
    fi
  done
done
echo "t_progs: $n runs, $bad failed"
[ "$bad" = 0 ]

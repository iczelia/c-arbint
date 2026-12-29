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

#  Install the FreeDOS boot floppy and the DJGPP DPMI host and sync tool
#  used by the test guest.
#
#    contrib/dos/install-freedos.sh PREFIX

set -e

prog=${0##*/}
fail() { echo "$prog: $*" >&2; exit 1; }

prefix=${1:?usage: install-freedos.sh PREFIX}
case $prefix in ''|/) fail "unsafe prefix" ;; esac

version=1.4
root=$prefix/share/c-arbint-dos
test -f "$root/version-$version" && test -f "$root/freedos.img" &&
  test -f "$root/bin/CWSDPMI.EXE" && test -f "$root/bin/SYNC.EXE" && exit 0

for tool in curl install sha256sum unzip; do
  command -v "$tool" > /dev/null || fail "$tool is required"
done

work=`mktemp -d "${TMPDIR:-/tmp}/c-arbint-freedos.XXXXXX"`
stage=$prefix.tmp.$$
trap 'rm -rf "$work" "$stage"' EXIT HUP INT TERM
mkdir -p "$work/download" "$work/djgpp" "$stage/share/c-arbint-dos/bin"

freedos=FD14-FloppyEdition.zip
freedos_url=https://download.freedos.org/1.4
freedos_mirror=https://www.ibiblio.org/pub/micro/pc-stuff/freedos/files/distributions/1.4
echo "Downloading $freedos from $freedos_url"
curl -fL --retry 3 --connect-timeout 30 --max-time 300 \
  "$freedos_url/$freedos" -o "$work/download/$freedos" || {
  echo "Trying FreeDOS mirror: $freedos_mirror"
  curl -fL --retry 3 --connect-timeout 30 --max-time 300 \
    "$freedos_mirror/$freedos" -o "$work/download/$freedos"
}
echo "45b1fa7c52dd996c3bfa5e352ffcd410781b952a6ad629f15a4c9ec4bbaefc5a  $work/download/$freedos" |
  sha256sum -c -

djgpp_url=https://www.delorie.com/pub/djgpp/current
djgpp_mirror=https://www.mirrorservice.org/sites/ftp.delorie.com/pub/djgpp/current
packages='83551a1a626de95d07dff15c5e5ab9abec7763d81185440b708f41830b8e781f v2gnu/fil41br3.zip
deacda0488e1cdd7c4a9f32fab45662b34c0ed6b2d7d4d13bc07041b62004a8c v2misc/csdpmi7b.zip'

echo "$packages" | while read sum path; do
  file=${path##*/}
  echo "Downloading DJGPP guest utility: $path"
  curl -fL --retry 3 --connect-timeout 30 --max-time 300 \
    "$djgpp_url/$path" -o "$work/download/$file" || {
    echo "Trying DJGPP mirror: $djgpp_mirror"
    curl -fL --retry 3 --connect-timeout 30 --max-time 300 \
      "$djgpp_mirror/$path" -o "$work/download/$file"
  }
  echo "$sum  $work/download/$file" | sha256sum -c -
  unzip -q -o "$work/download/$file" -d "$work/djgpp"
done

unzip -j -q "$work/download/$freedos" 144m/x86BOOT.img \
  -d "$stage/share/c-arbint-dos"
mv "$stage/share/c-arbint-dos/x86BOOT.img" \
   "$stage/share/c-arbint-dos/freedos.img"

install -m 644 "$work/djgpp/bin/CWSDPMI.EXE" \
  "$stage/share/c-arbint-dos/bin/CWSDPMI.EXE"
install -m 644 "$work/djgpp/bin/sync.exe" \
  "$stage/share/c-arbint-dos/bin/SYNC.EXE"

: > "$stage/share/c-arbint-dos/version-$version"
mkdir -p "$prefix/share"
rm -rf "$root"
mv "$stage/share/c-arbint-dos" "$root"
rm -rf "$stage"
trap - EXIT HUP INT TERM
rm -rf "$work"

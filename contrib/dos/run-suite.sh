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

#  Run t_n and t_z in a FreeDOS guest under QEMU.
#
#    contrib/dos/run-suite.sh DOS-BUILD FREEDOS-ROOT [WORKDIR]
set -e

prog=${0##*/}
fail() { echo "$prog: $*" >&2; exit 1; }

dos_build=${1:?usage: run-suite.sh DOS-BUILD FREEDOS-ROOT [WORKDIR]}
freedos_root=${2:?FreeDOS root required}
suite_root=${3:-./dos-suite}

script_dir=`cd "$(dirname "$0")" && pwd`
dos_build=`cd "$dos_build" && pwd`
freedos_root=`cd "$freedos_root" && pwd`
mkdir -p "$suite_root"
suite_root=`cd "$suite_root" && pwd`

for tool in mcopy mformat mmd mpartition qemu-system-i386 timeout truncate; do
  command -v "$tool" > /dev/null || fail "$tool is required"
done
for file in tests/t_n.exe tests/t_z.exe; do
  test -f "$dos_build/$file" || fail "$dos_build/$file not found"
done
for file in freedos.img bin/CWSDPMI.EXE bin/SYNC.EXE; do
  test -f "$freedos_root/$file" || fail "$freedos_root/$file not found"
done

: "${CC_FOR_DOS:=i586-pc-msdosdjgpp-gcc}"
command -v "$CC_FOR_DOS" > /dev/null || fail "$CC_FOR_DOS is required"

boot=$suite_root/boot.img
disk=$suite_root/tests.img
mtools=$suite_root/mtools.conf
rm -f "$boot" "$disk" "$suite_root/result.log" "$suite_root/status.txt"
cp "$freedos_root/freedos.img" "$boot"
truncate -s 528482304 "$disk"

printf 'drive d: file="%s" partition=1\n' "$disk" > "$mtools"
MTOOLSRC=$mtools
MTOOLS_NO_VFAT=1
export MTOOLSRC MTOOLS_NO_VFAT
mpartition -I d:
mpartition -c -s 63 -h 16 -t 1023 d:
mformat -v ARBTEST d:
mmd d:/BIN d:/BLD d:/TMP

mcopy "$freedos_root/bin/CWSDPMI.EXE" d:/BIN/CWSDPMI.EXE
mcopy "$freedos_root/bin/SYNC.EXE" d:/BIN/SYNC.EXE
"$CC_FOR_DOS" -Os -march=i386 -mtune=i386 \
  -o "$suite_root/EXIT.EXE" "$script_dir/qemu-exit.c"
mcopy "$suite_root/EXIT.EXE" d:/BIN/EXIT.EXE

mcopy "$dos_build/tests/t_n.exe" d:/BLD/T_N.EXE
mcopy "$dos_build/tests/t_z.exe" d:/BLD/T_Z.EXE

mcopy -o -i "$boot" "$script_dir/fdauto.bat" ::FDAUTO.BAT
mcopy -o -i "$boot" "$script_dir/fdconfig.sys" ::FDCONFIG.SYS

if test -r /dev/kvm && test -w /dev/kvm; then
  accel=kvm
  cpu=host
else
  accel=tcg
  cpu=max
fi
timeout_seconds=${ARB_DOS_TIMEOUT_SECONDS:-10800}
case $timeout_seconds in ''|*[!0-9]*) fail "invalid DOS timeout" ;; esac
memory=${ARB_DOS_MEMORY:-2047}
case $memory in ''|*[!0-9]*) fail "invalid DOS memory size" ;; esac

echo "$prog: booting FreeDOS with $accel and $memory MiB"
#  The guest writes the test output to COM1, which streams here as it runs.
rm -f "$suite_root/qemu.status"
{ timeout "$timeout_seconds" qemu-system-i386 \
  -machine pc,accel="$accel" -cpu "$cpu" -m "$memory" \
  -display none -monitor none -serial stdio -nic none -no-reboot \
  -device isa-debug-exit,iobase=0xf4,iosize=0x04 \
  -drive file="$boot",format=raw,if=floppy,readonly=on \
  -device ahci,id=ahci \
  -drive id=hd0,file="$disk",format=raw,if=none,cache=writeback \
  -device ide-hd,drive=hd0,bus=ahci.0 \
  -boot order=a,strict=on < /dev/null && s=0 || s=$?
  echo $s > "$suite_root/qemu.status"; } |
  awk '{ sub(/\r$/, ""); print; fflush() }' | tee "$suite_root/result.log"
qemu_status=`cat "$suite_root/qemu.status"`

mcopy d:/STATUS.TXT "$suite_root/status.txt" 2> /dev/null || true

test "$qemu_status" -eq 1 || fail "QEMU exited with status $qemu_status"
test -f "$suite_root/status.txt" || fail "guest status missing"
status=`tr -d '\r\n' < "$suite_root/status.txt"`
case $status in 0) ;; 1) fail "the FreeDOS suite failed" ;;
  *) fail "invalid guest status $status" ;;
esac

echo "$prog: FreeDOS suite passed"

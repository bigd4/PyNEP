#!/bin/sh
set -eu

if [ "$#" -ne 2 ]; then
    echo "Usage: sh install.sh PYNEP_ROOT LAMMPS_ROOT" >&2
    exit 2
fi
pynep=$(cd "$1" && pwd -P)
src=$(cd "$2/src" && pwd -P)
package=$src/USER-NEP
manifest=$package/.pynep-checksums
files="nep.cpp nep.h dftd3para.h pair_NEP.cpp pair_NEP.h"
source_file() {
    case "$1" in
        pair_*) printf '%s\n' "$pynep/interface/lammps/USER-NEP/$1" ;;
        *)      printf '%s\n' "$pynep/nep_cpu/src/$1" ;;
    esac
}

test -f "$src/Makefile" || { echo "Missing LAMMPS src/Makefile" >&2; exit 1; }
test ! -L "$package" || { echo "Refusing to write through $package symlink" >&2; exit 1; }
test ! -L "$manifest" || { echo "Refusing to write through $manifest symlink" >&2; exit 1; }
# Check every destination before updating any. Existing unrelated or locally
# edited files are left in place, even if they have the same names.
for file in $files; do
    input=$(source_file "$file")
    test -f "$input" || { echo "Missing $input" >&2; exit 1; }
    for target in "$package/$file" "$src/$file"; do
        if [ -L "$target" ]; then
            echo "Refusing to replace symlink $target" >&2; exit 1
        elif [ -e "$target" ] && ! cmp -s "$input" "$target"; then
            if ! { [ -f "$target" ] && [ -f "$manifest" ] &&
                   grep -Fxq "$file $(cksum < "$target")" "$manifest"; }; then
                echo "Existing file differs: $target" >&2; exit 1
            fi
        fi
    done
done
mkdir -p "$package"
changed=no
[ -f "$manifest" ] || changed=yes
for file in $files; do
    input=$(source_file "$file")
    for target in "$package/$file" "$src/$file"; do
        if ! cmp -s "$input" "$target"; then
            cp "$input" "$target"
            changed=yes
        fi
    done
done
if [ "$changed" = yes ]; then
    # A traditional build without dependency files otherwise keeps the old
    # style registry. Rebuild only the consumers of these package headers.
    rm -f "$src/Obj_serial/force.o" "$src/Obj_serial/lammps.o" \
          "$src/Obj_serial/nep.o" "$src/Obj_serial/pair_NEP.o"
fi
for file in $files; do printf '%s %s\n' "$file" "$(cksum < "$package/$file")"; done > "$manifest"
make -C "$src" serial
if [ "$(pwd -P)" != "$src" ] && [ ! -e ./lmp_serial ] && [ ! -L ./lmp_serial ]; then
    cp "$src/lmp_serial" ./lmp_serial
fi
printf 'Built %s/lmp_serial\n' "$src"

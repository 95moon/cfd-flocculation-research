#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
root=$PWD
docs=$root/documentation/v3-phase8-G2
scratch=$(cat "$docs/work.txt")
cd "$scratch/test"
grep -q '^Finalising parallel run' "$docs/log.smoke"
test "$(grep -Ec '^Time = [0-9.]+s' "$docs/log.smoke")" -eq 16
end=$(find processor0 -maxdepth 1 -type d -printf "%f\n" | grep -E '^[0-9]+([.][0-9]+)?$' | sort -g | tail -n1)
test -n "$end" && test "$end" != 60
reconstructPar -time "$end" > "$docs/log.reconstruct" 2>&1
for field in phi Uf wallShearStress yPlus; do test -s "$end/$field"; done
python3 "$docs/fields-check.py" "$PWD" "$docs/smoke-fields.csv" "$end"
dest="$root/case/v3-phase8-G2-smoke"
mkdir "$dest"
tar -cf - . | tar -xf - -C "$dest"
printf '%s\n' "$end" > "$docs/smoke-end.txt"

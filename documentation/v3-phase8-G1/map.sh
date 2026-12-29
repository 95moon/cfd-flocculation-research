#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
root=$PWD
doc=$root/documentation/v3-phase8-G1
out=$root/case/v3-phase8-G1
g0=$root/case/v3-60-mpi16
work=$(mktemp -d /tmp/g1.XXXXXXXX)
printf '%s\n' "$work" > "$doc/work.txt"
mkdir -p "$work/source/60" "$work/formal/60"
cp -r "$out/"{constant,system} "$work/formal/"
cp -r "$g0/"{constant,system} "$work/source/"
for f in U p k epsilon nut; do cp "$g0/60/$f" "$work/source/60/"; done
cp -r "$g0/60/uniform" "$work/formal/60/"
python3 "$doc/templates.py" "$root/case/v3-phase7-A0/60" "$work/formal/60"
mapFields "$work/source" -case "$work/formal" -sourceTime 60 -consistent -mapMethod interpolate -noFunctionObjects > "$doc/log.map" 2>&1
cp -r "$work/formal/60" "$out/"

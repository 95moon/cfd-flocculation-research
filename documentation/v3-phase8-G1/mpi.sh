#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
root=$PWD
doc=$root/documentation/v3-phase8-G1
work=$(cat "$doc/work.txt")
stage=$1
if [ "$stage" = smoke ]; then
 cp -a "$work/formal" "$work/smoke"
 cd "$work/smoke"
 foamDictionary system/controlDict -entry endTime -set 60.1 >/dev/null
else
 test "$stage" = formal
 test -f "$doc/smoke-passed.txt"
 cd "$work/formal"
fi
decomposePar -time 60 > "$doc/log.decompose.$stage" 2>&1
mkdir -p "$doc/$stage"
mpirun --use-hwthread-cpus --bind-to none -np 16 sh -c 'echo "$OMPI_COMM_WORLD_RANK $OMPI_COMM_WORLD_SIZE $$" > rank.$OMPI_COMM_WORLD_RANK; exec foamRun -parallel' > "$doc/log.$stage" 2>&1 &
pid=$!
python3 "$doc/../v3-60-mpi16/sample.py" "$pid" "$doc/$stage" &
sample=$!
wait "$pid"
wait "$sample"
grep -q '^Finalising parallel run' "$doc/log.$stage"
if [ "$stage" = smoke ]; then
 reconstructPar -time 60.1 > "$doc/log.reconstruct.smoke" 2>&1
else
 reconstructPar -time 60.1:75 > "$doc/log.reconstruct.formal" 2>&1
 tar --exclude='./60' --exclude='./constant' --exclude='./system' -cf - . | tar xf - -C "$root/case/v3-phase8-G1"
 touch "$root/case/v3-phase8-G1/base.foam"
fi

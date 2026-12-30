#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
root=$PWD
doc=$root/documentation/v3-phase8-G2-final
work=$(mktemp -d /var/tmp/v3-g2-formal-selected.XXXXXXXX)
printf "%s\n" "$work" > "$doc/selected-work.txt"
mkdir "$work/formal"
cp -a "$root/case/v3-phase8-G2/"{constant,system,generation.json} "$root/case/v3-phase8-G2-smoke/60" "$work/formal/"
n=$(python3 "$doc/select-mpi.py" "$doc")
cd "$work/formal"
foamDictionary system/decomposeParDict -entry numberOfSubdomains -set "$n" >/dev/null
decomposePar -time 60 > "$doc/log.decompose.selected" 2>&1
mpirun --use-hwthread-cpus --bind-to none --mca btl_vader_single_copy_mechanism none -np "$n" checkMesh -parallel -constant -noFunctionObjects -allTopology -allGeometry > "$doc/log.parallel-checkMesh.selected" 2>&1
grep -q '^Mesh OK\.' "$doc/log.parallel-checkMesh.selected"
cmp "$root/case/v3-phase8-G2/system/controlDict" system/controlDict
python3 "$doc/monitor.py" "$doc" "$n"
reconstructPar -time '60.1,65,70:75' > "$doc/log.reconstruct" 2>&1
python3 "$doc/verify-results.py" "$doc" "$PWD" "$n"
dest="$root/case/v3-phase8-G2-final"
mkdir "$dest"
tar --exclude='./rank.*' -cf - . | tar -xf - -C "$dest"
touch "$dest/base.foam"
printf 'complete\n' > "$doc/run-complete.txt"

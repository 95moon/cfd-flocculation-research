#!/usr/bin/env bash
set -eo pipefail
cd "$(dirname "$0")"
test "${WM_PROJECT_VERSION:-}" = 12
if [[ -e processor0 || -e constant/polyMesh || -e log.stage3 ]]; then
 echo 'Use a clean checkout.' >&2
 exit 1
fi
python3 -m zipfile -e mesh.zip .
touch base.foam
cp control.stage3 system/controlDict
checkMesh -allTopology -allGeometry > log.mesh 2>&1
grep -q 'Mesh OK' log.mesh
decomposePar > log.split 2>&1
for end in 3 6 9 12 15; do
 cp control.stage"$end" system/controlDict
 mpirun -np 8 foamRun -parallel > log.stage"$end" 2>&1
 reconstructPar -time "$((end-3)).1:$end" > log.reconstruct"$end" 2>&1
done
python3 audit.py
python3 monitor.py
python3 verify.py

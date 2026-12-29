#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
root=$PWD
docs="$root/documentation/v3-phase8-G2"
g2="$root/case/v3-phase8-G2"
base="$root/case/v3-60-mpi16"
test -s "$docs/quality-passed.txt"
test ! -e "$root/case/v3-phase8-G2-smoke"
scratch=$(mktemp -d /tmp/v3-g2-smoke.XXXXXXXX)
printf '%s\n' "$scratch" > "$docs/work.txt"
mkdir -p "$scratch/source/60" "$scratch/test/60" "$docs/mpi"
cp -r "$g2/"{constant,system,generation.json} "$scratch/test/"
cp -r "$base/"{constant,system} "$scratch/source/"
for f in U p k epsilon nut; do cp "$base/60/$f" "$scratch/source/60/"; done
cp -r "$base/60/uniform" "$scratch/test/60/"
python3 "$docs/../v3-phase8-G1/templates.py" "$root/case/v3-phase7-A0/60" "$scratch/test/60"
cd "$scratch/test"
mapFields "$scratch/source" -sourceTime 60 -consistent -mapMethod interpolate -noFunctionObjects > "$docs/log.map" 2>&1
python3 "$docs/fields-check.py" "$PWD" "$docs/mapped-fields.csv" 60
# Foundation 12 reads index=60800 from the restart. The next 16-step write is exactly 16 steps away.
index=$(foamDictionary 60/uniform/time -entry index -value)
test "$index" -eq 60800
test "$((index % 16))" -eq 0
foamDictionary system/controlDict -entry endTime -set 60.02 >/dev/null
foamDictionary system/controlDict -entry stopAt -set nextWrite >/dev/null
foamDictionary system/controlDict -entry writeControl -set timeStep >/dev/null
foamDictionary system/controlDict -entry writeInterval -set 16 >/dev/null
foamDictionary system/controlDict -entry runTimeModifiable -set false >/dev/null
test "$(foamDictionary system/decomposeParDict -entry numberOfSubdomains -value)" -eq 16
decomposePar -time 60 > "$docs/log.decompose" 2>&1
mpirun --use-hwthread-cpus --bind-to none -np 16 checkMesh -parallel -constant -noFunctionObjects -allTopology -allGeometry > "$docs/log.parallel-checkMesh" 2>&1
grep -q '^Mesh OK\.' "$docs/log.parallel-checkMesh"
mpirun --use-hwthread-cpus --bind-to none -np 16 sh -c 'echo "$OMPI_COMM_WORLD_RANK $OMPI_COMM_WORLD_SIZE $$" > rank.$OMPI_COMM_WORLD_RANK; exec foamRun -parallel' > "$docs/log.smoke" 2>&1 &
pid=$!
python3 "$docs/sample.py" "$pid" "$docs/mpi" &
sampler=$!
wait "$pid"
wait "$sampler"
grep -q '^Finalising parallel run' "$docs/log.smoke"
test "$(grep -Ec '^Time = [0-9.]+s' "$docs/log.smoke")" -eq 16
cd "$root"
bash "$docs/collect-smoke.sh"

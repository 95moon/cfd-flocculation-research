#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
export LC_ALL=C
root=$PWD
doc=$root/documentation/v3-phase8-G2-final
g2=$root/case/v3-phase8-G2
base=$root/case/v3-phase8-G2-smoke
test "$(nproc)" -ge 24
test ! -e "$doc/selected-work.txt"
test ! -e "$root/case/v3-phase8-G2-final"
work=$(mktemp -d /var/tmp/v3-g2-final.XXXXXXXX)
printf '%s\n' "$work" > "$doc/selected-work.txt"
mkdir "$work/formal"
cp -a "$g2/"{constant,system,generation.json} "$base/60" "$work/formal/"
diff -qr "$g2/constant" "$work/formal/constant"
for f in fvSchemes fvSolution controlDict; do cmp "$g2/system/$f" "$work/formal/system/$f"; done
test "$(cd "$work/formal" && foamDictionary 60/uniform/time -entry index -value)" = 60800
for n in 16 20 24; do
  cp -a "$work/formal" "$work/bench$n"
  cd "$work/bench$n"
  foamDictionary system/decomposeParDict -entry numberOfSubdomains -set "$n" >/dev/null
  foamDictionary system/controlDict -entry endTime -set 60.02 >/dev/null
  foamDictionary system/controlDict -entry stopAt -set nextWrite >/dev/null
  foamDictionary system/controlDict -entry writeControl -set timeStep >/dev/null
  foamDictionary system/controlDict -entry writeInterval -set 16 >/dev/null
  foamDictionary system/controlDict -entry runTimeModifiable -set false >/dev/null
  decomposePar -time 60 > "$doc/log.decompose.$n" 2>&1
  mpirun --use-hwthread-cpus --bind-to none --mca btl_vader_single_copy_mechanism none -np "$n" foamRun -parallel > "$doc/log.bench.$n" 2>&1
done
n=$(python3 "$doc/select-mpi.py" "$doc")
cd "$work/formal"
foamDictionary system/decomposeParDict -entry numberOfSubdomains -set "$n" >/dev/null
decomposePar -time 60 > "$doc/log.decompose.formal" 2>&1
mpirun --use-hwthread-cpus --bind-to none --mca btl_vader_single_copy_mechanism none -np "$n" checkMesh -parallel -constant -noFunctionObjects -allTopology -allGeometry > "$doc/log.parallel-checkMesh" 2>&1
grep -q '^Mesh OK\.' "$doc/log.parallel-checkMesh"
cmp "$g2/system/controlDict" system/controlDict
python3 "$doc/monitor.py" "$doc" "$n"
reconstructPar -time '60.1,65,70:75' > "$doc/log.reconstruct" 2>&1
python3 "$doc/verify-results.py" "$doc" "$PWD" "$n"
dest="$root/case/v3-phase8-G2-final"
mkdir "$dest"
tar --exclude='./rank.*' -cf - . | tar -xf - -C "$dest"
touch "$dest/base.foam"
printf 'complete\n' > "$doc/run-complete.txt"

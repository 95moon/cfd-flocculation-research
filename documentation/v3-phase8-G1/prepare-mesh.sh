#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
root=$PWD
out=$root/case/v3-phase8-G1
doc=$root/documentation/v3-phase8-G1
cp -r "$root/case/v3-phase7-A0/system" "$out/"
mkdir "$out/constant"
cp "$root/case/v3-phase7-A0/constant/"{MRFProperties,physicalProperties,momentumTransport} "$out/constant/"
cd "$out"
foamDictionary system/controlDict -entry writeFormat -set ascii >/dev/null
gmshToFoam full_hybrid.msh > "$doc/log.gmshToFoam" 2>&1
sed -i -E 's/(type[[:space:]]+)patch;/\1wall;/' constant/polyMesh/boundary
checkMesh -constant -noFunctionObjects -allTopology -allGeometry > "$doc/log.checkMesh" 2>&1
cp "$root/case/v3-phase7-A0/system/controlDict" system/controlDict
grep -q '^Mesh OK\.' "$doc/log.checkMesh"

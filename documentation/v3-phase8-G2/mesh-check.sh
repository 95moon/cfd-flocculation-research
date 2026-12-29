#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
project=$PWD
case_dir=$(realpath "$1")
tag=$2
docs="$project/documentation/v3-phase8-G2"
test -f "$case_dir/full_hybrid.msh"
test ! -e "$case_dir/constant"
mkdir "$case_dir/constant"
cp -r "$project/case/v3-phase7-A0/system" "$case_dir/"
cp "$project/case/v3-phase7-A0/constant/"{MRFProperties,momentumTransport,physicalProperties} "$case_dir/constant/"
cd "$case_dir"
foamDictionary system/controlDict -entry writeFormat -set ascii >/dev/null
gmshToFoam full_hybrid.msh > "$docs/log.gmshToFoam.$tag" 2>&1
sed -i -E 's/(type[[:space:]]+)patch;/\1wall;/' constant/polyMesh/boundary
cp "$project/case/v3-phase7-A0/system/controlDict" system/controlDict
checkMesh -constant -noFunctionObjects -allTopology -allGeometry > "$docs/log.checkMesh.$tag" 2>&1
grep -q '^Mesh OK\.' "$docs/log.checkMesh.$tag"

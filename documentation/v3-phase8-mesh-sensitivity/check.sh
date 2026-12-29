#!/usr/bin/env bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
work=$(mktemp -d)
mkdir -p "$work/constant" "$work/system"
cp -r ../../case/v3-60-mpi16/constant/polyMesh "$work/constant/"
cp ../../case/v3-60-mpi16/system/controlDict "$work/system/"
checkMesh -case "$work" -constant -noFunctionObjects -allTopology -allGeometry

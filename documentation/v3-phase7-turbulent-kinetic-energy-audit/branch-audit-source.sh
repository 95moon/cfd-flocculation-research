#!/usr/bin/env bash
set -eu
cd /opt/openfoam12
d=src/MomentumTransportModels/momentumTransportModels/lnInclude
files=("$d"/{epsilonWallFunctionFvPatchScalarField.C,epsilonWallFunctionFvPatchScalarField.H,wallCellWallFunctionFvPatchScalarField.C,nutWallFunctionFvPatchScalarField.C,kEpsilon.C} applications/modules/incompressibleFluid/incompressibleFluid.C applications/solvers/foamRun/foamRun.C)
sha256sum "${files[@]}"
if grep -nE 'lowReCorrection|blending' "$d"/epsilonWallFunctionFvPatchScalarField.{C,H} "$d"/wallCellWallFunctionFvPatchScalarField.{C,H}; then exit 1; else test "$?" = 1; fi
grep -nE 'const volScalarField|yb\(|yPlus|sqrt\(k|epsilon\[|patchFieldsToWallCellField|wallCellFraction|matrix.setValues|updateCoeffs|patchInternalField' "$d"/epsilonWallFunctionFvPatchScalarField.C
grep -nE 'lookupOrDefault|ypl0|ypl =|ypl >|i<10' "$d"/nutWallFunctionFvPatchScalarField.C
grep -nE 'updateCoeffs|solve\(epsEqn\)|solve\(kEqn\)|boundEpsilon|bound\(k_|correctNut' "$d"/kEpsilon.C
grep -nE 'postCorrector|correctTransport|momentumTransport->correct' applications/modules/incompressibleFluid/incompressibleFluid.C
grep -nE 'pimple.loop|postCorrector|postSolve|runTime.write' applications/solvers/foamRun/foamRun.C

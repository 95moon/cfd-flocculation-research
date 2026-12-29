#!/usr/bin/env bash
set -e
cd /opt/openfoam12/src/MomentumTransportModels/momentumTransportModels/lnInclude
sha256sum kEpsilon.C kEpsilon.H nutWallFunctionFvPatchScalarField.C epsilonWallFunctionFvPatchScalarField.C
grep -nE 'DkEff|sigmak' kEpsilon.H
grep -nE 'alphaRhoPhi|nut\(\)\*|updateCoeffs|kEqn|fvm::|kSource|fvModels|bound\(k_|boundEpsilon|correctNut' kEpsilon.C
grep -nE 'ypl0|ypl =|ypl >|kappa_|9.8' nutWallFunctionFvPatchScalarField.C
grep -nE 'yPlus|Cmu|wallCellFraction|patchInternalField|matrix.setValues|calculate\(mtm' epsilonWallFunctionFvPatchScalarField.C

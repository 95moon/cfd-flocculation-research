cd /opt/openfoam12/src
for f in $(find . -type f | grep -E "/(nutkWallFunctionFvPatchScalarField|nutUSpaldingWallFunctionFvPatchScalarField|epsilonWallFunctionFvPatchScalarField|wallShearStress|linearViscousStress|forcesBase|nutWallFunctionFvPatchScalarField|forces|kEpsilon).C$"); do
sha256sum "$f"
grep -nE "devSigma|twoSymm|Sfb|wallShearStressBf|patchInternalField|wallCells|fkUu|E_|iter|devTau|nuEff|snGrad|wallShearStress\[|Sfp|magSf|fN|fT|fV|moment|yPlus|Cmu|epsilon\[|epsilon_|uTau|magUp|magGrad|kappa|nutw|nut\[|setValues|lowRe|G\[|GName|fvm::" "$f"
done

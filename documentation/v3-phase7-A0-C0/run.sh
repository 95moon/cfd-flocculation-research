source /opt/openfoam12/etc/bashrc
set -eo pipefail
root=$PWD
dir=$root/documentation/v3-phase7-A0-C0
work=$(mktemp -d /tmp/p7.XXXXXXXX)
echo "$work" > "$dir/work.txt"
test "$WM_PROJECT_VERSION" = 12
src=/opt/openfoam12/src/MomentumTransportModels/momentumTransportModels/lnInclude
grep -E 'TypeName|dictionary' "$src/nutUSpaldingWallFunctionFvPatchScalarField.H" > "$dir/log.model"
grep -E 'magUp|magGradU|calcUTau' "$src/nutUSpaldingWallFunctionFvPatchScalarField.C" >> "$dir/log.model"
mkdir "$work/A0" "$dir/A0" "$dir/C0" "$root/case/v3-phase7-A0" "$root/case/v3-phase7-C0"
cd case/v3-60-mpi16
tar cf - constant system 60 processor{0..15}/{constant,60} | tar xf - -C "$work/A0"
cd "$work"
cp -a A0 C0
python3 "$dir/pre.py" "$dir"
for group in A0 C0; do
 cd "$work/$group"
 mpirun --use-hwthread-cpus --bind-to none -np 16 sh -c 'echo "$OMPI_COMM_WORLD_RANK $OMPI_COMM_WORLD_SIZE $$" > rank.$OMPI_COMM_WORLD_RANK; exec foamRun -parallel' > "$dir/$group/log.run" 2>&1 &
 pid=$!
 python3 "$dir/../v3-60-mpi16/sample.py" "$pid" "$dir/$group" &
 watcher=$!
 wait "$pid"
 wait "$watcher"
 grep -q '^End' "$dir/$group/log.run"
done

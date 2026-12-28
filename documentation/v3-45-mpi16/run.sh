source /opt/openfoam12/etc/bashrc
set -eo pipefail
dir=$PWD/documentation/v3-45-mpi16
out=$PWD/case/v3-45-mpi16
mkdir "$out"
work=$(mktemp -d /tmp/v345.XXXXXXXX)
echo "$work" > "$dir/work.txt"
cd case/v3-phase5
tar cf - constant system 30 | tar xf - -C "$work"
cd "$work"
nproc > "$dir/log.host"
free -m >> "$dir/log.host"
sed -i "s/endTime         30;/endTime         45;/" system/controlDict
sed -i "s/numberOfSubdomains 8;/numberOfSubdomains 16;/" system/decomposeParDict
decomposePar -time 30 > "$dir/log.split" 2>&1
for p in processor{0..15}; do for f in U p k epsilon nut phi Uf; do test -s "$p/30/$f"; done; done
mpirun --use-hwthread-cpus --bind-to none -np 16 sh -c 'echo "$OMPI_COMM_WORLD_RANK $OMPI_COMM_WORLD_SIZE $$" > rank.$OMPI_COMM_WORLD_RANK; exec foamRun -parallel' > "$dir/log.run" 2>&1 &
pid=$!
python3 "$dir/sample.py" "$pid" "$dir" &
watcher=$!
wait "$pid"
wait "$watcher"
grep -q "^End" "$dir/log.run"
reconstructPar -time "30.1:45" > "$dir/log.reconstruct" 2>&1
tar cf - . | tar xf - -C "$out"
touch "$out/base.foam"

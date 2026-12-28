source /opt/openfoam12/etc/bashrc
set -e
dir=$PWD/documentation/v3-phase5
mkdir -p "$dir"
mkdir case/v3-phase5
out=$PWD/case/v3-phase5
cd case/v3-baseline
for p in . processor{0..7}; do for n in U p k epsilon nut phi Uf; do test -s "$p/15/$n"; done; done
work=$(mktemp -d /tmp/v3run.XXXXXXXX)
echo "$work" > "$dir/work.txt"
tar cf - constant system 15 processor{0..7}/{constant,15} | tar xf - -C "$work"
cd "$work"
sed -i "s/endTime         15;/endTime         30;/" system/controlDict
mpirun -np 8 foamRun -parallel 2>&1 | tee "$dir/log.run" >/dev/null
grep -q "^End" "$dir/log.run"
reconstructPar -time "15.1:30" > "$dir/log.reconstruct" 2>&1
tar cf - . | tar xf - -C "$out"
touch "$out/base.foam"

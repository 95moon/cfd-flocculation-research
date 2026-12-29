source /opt/openfoam12/etc/bashrc
set -eo pipefail
dir=$PWD/documentation/v3-phase7-A0-C0
root=$PWD
work=$(cat "$dir/work.txt")
for g in A0 C0;do
 while ! grep -qs '^Finalising parallel run' "$dir/$g/log.run"; do
 if grep -qsE 'FATAL|MPI_ABORT' "$dir/$g/log.run"; then exit 1;fi
 sleep 10
 done
 cd "$work/$g"
 reconstructPar -time 60.1:75 > "$dir/$g/log.reconstruct" 2>&1
 tar cf - . | tar xf - -C "$root/case/v3-phase7-$g"
 touch "$root/case/v3-phase7-$g/base.foam"
done

from pathlib import Path
import csv,sys,re,math,struct
doc=Path(sys.argv[1])
case=Path((doc/'work.txt').read_text().strip())/'smoke'
log=(doc/'log.smoke').read_text()
assert 'nProcs : 16' in log and 'Time = 60.1s' in log and 'Finalising parallel run' in log
assert not re.search(r'FOAM FATAL|bounding |MPI_ABORT',log)
ranks=list(csv.DictReader((doc/'smoke/ranks.csv').open()))
assert sorted(int(r['rank']) for r in ranks)==list(range(16))
stats=[]
for name in ('U','p','k','epsilon','nut','phi','Uf','yPlus','wallShearStress'):
 data=(case/'60.1'/name).read_bytes()
 assert len(data)>100,name
 if name not in ('U','p','k','epsilon','nut'):continue
 pat=re.search(rb'internalField\s+nonuniform\s+List<(scalar|vector)>\s+(\d+)\s*\(', data)
 assert pat and int(pat[2])==346332,name
 count=int(pat[2])*(3 if pat[1]==b'vector' else 1)
 vals=[x[0] for x in struct.iter_unpack('<d',data[pat.end():pat.end()+8*count])]
 assert all(map(math.isfinite,vals))
 if name in ('k','epsilon','nut'):assert min(vals)>0,name
 stats.append((name,min(vals),max(vals)))
print('Smoke reached 60.1 s with 16 registered foamRun ranks. Reconstructed volume-field extrema')
for line in stats:print(*line)

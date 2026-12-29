from pathlib import Path
import hashlib,csv,re,sys
O=Path(sys.argv[1])
sha=lambda b:hashlib.sha256(b).hexdigest()
ref={l[66:]:l[:64] for l in (O.parent/'v3-60-mpi16/baseline.sha256').read_text().splitlines()}
changes=[]
with (O/'inputs.csv').open('x') as f:
 w=csv.writer(f);w.writerow(['file','frozen','A0','C0'])
 for p in sorted(Path('A0').rglob('*')):
  if not p.is_file():continue
  n=p.relative_to('A0');q=Path('C0')/n
  b=p.read_bytes();assert sha(b)==ref[str(n)] and q.read_bytes()==b,n
  a=b.replace(b'endTime         60;',b'endTime         75;') if str(n)=='system/controlDict' else b
  c=a
  if p.name=='nut' and p.parent.name=='60':
   c,count=re.subn(rb'(rotorWalls\s*\{\s*type\s+)nutkWallFunction;',rb'\1nutUSpaldingWallFunction;',a)
   assert count==1 and b'nutkWallFunction' in c
   changes.append(str(n))
  if a!=b:p.write_bytes(a)
  if c!=b:q.write_bytes(c)
  w.writerow([n,sha(b),sha(a),sha(c)])
assert len(changes)==17
for n,t in [('U','MRFnoSlip'),('epsilon','epsilonWallFunction'),('k','kqRWallFunction'),('p','zeroGradient')]:
 assert t.encode() in Path('A0/60',n).read_bytes()
assert 'kEpsilon' in Path('A0/constant/momentumTransport').read_text()
(O/'config.md').write_text('# A0 / C0\n\n60 s → 75 s, latestTime, 16 MPI. Inputs matched frozen SHA-256. Only rotorWalls nutkWallFunction → nutUSpaldingWallFunction. All values retained.\n\n'+'\n'.join('- '+n for n in changes)+'\n')

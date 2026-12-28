from pathlib import Path
import hashlib,sys
O=Path(__file__).resolve().parent
D=O.parents[1]/'case/v3-60-mpi16'
f=O/'baseline.sha256'
def digest(p):
 with p.open('rb') as h:return hashlib.file_digest(h,'sha256').hexdigest()
if '--record' in sys.argv:
 with f.open('x',encoding='utf8') as h:
  for p in sorted(D.rglob('*')):
   if p.is_file() and not p.name.startswith('rank.'):
    h.write(digest(p)+'  '+p.relative_to(D).as_posix()+'\n')
rows=f.read_text().splitlines()
for row in rows:
 sha,n=row.split('  ',1)
 if digest(D/n)!=sha:raise ValueError(n)
print(len(rows),'files verified')

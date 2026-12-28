import re,csv,hashlib,zipfile,json
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent
M=D/'constant/polyMesh'
sha=json.loads((D/'mesh.json').read_text(encoding='utf-8-sig'))
for name,h in sha.items():
 assert hashlib.sha256((M/name).read_bytes()).hexdigest()==h,name
if not (D/'mesh.zip').exists():
 with zipfile.ZipFile(D/'mesh.zip','x',zipfile.ZIP_DEFLATED) as z:
  for n in sha:z.write(M/n,'constant/polyMesh/'+n)
with zipfile.ZipFile(D/'mesh.zip') as z:
 for n,h in sha.items():assert hashlib.sha256(z.read('constant/polyMesh/'+n)).hexdigest()==h
def save(n,head,r):
 with (D/n).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(head.split());w.writerows(r)
probes={}
for p in sorted((D/'postProcessing/samples').glob('*/U'),key=lambda x:float(x.parent.name)):
 for l in p.read_text().splitlines():
  if l.startswith('#'):continue
  x=np.fromstring(l.replace('(',' ').replace(')',' '),sep=' ')
  if len(x)==10:probes[x[0]]=x
save('probes.csv','s x1 y1 z1 x2 y2 z2 x3 y3 z3',probes.values())
allrows=[]
for f in sorted(D.glob('log.stage*'),key=lambda x:int(x.name[9:])):
 s=f.read_text()
 if '\nEnd\n' not in s:continue
 rows=[]
 for step in s.split("Starting time loop")[-1].split('Courant Number mean:')[1:]:
  t=float(re.search(r'Time = ([\d.e+-]+)s',step)[1])
  res={a:[float(b),float(c)] for a,b,c in re.findall(r'Solving for (\w+), Initial residual = ([^,]+), Final residual = ([^,]+),',step)}
  cont=list(map(float,re.findall(r'sum local = ([^,]+), global = ([^,]+), cumulative = (\S+)',step)[-1]))
  rows.append([t,float(step.split()[2]),*cont,*[res[k][1] for k in ('Ux','Uy','Uz','p','k','epsilon')],*[res[k][0] for k in ('Ux','Uy','Uz','p','k','epsilon')]])
 allrows.extend(rows)
 a=np.array(rows);print(f.name,len(a),re.findall('ClockTime = (\\d+)',s)[-1],np.abs(a).max(0)[:5],a[-1,4:11],flush=True)
 assert np.isfinite(a).all() and a[-1,0]==int(f.name[9:])
save('residuals.csv','s Co local global cumulative Ux Uy Uz p k epsilon iUx iUy iUz ip ik iepsilon',allrows)

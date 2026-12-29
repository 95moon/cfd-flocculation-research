"""Read reconstructed A0/C0 snapshots and reproduce the branch audit."""
from pathlib import Path
import math
from collections import Counter

root=Path(__file__).resolve().parent
# Reuse the established geometry and binary reader before any CSV-producing loop.
source=(root/'audit.py').read_text(encoding='utf-8-sig')
exec(source[:source.index('acc=np.zeros')])
threshold=12.
for _ in range(10):
 threshold=math.log(max(9.8*threshold,1))/.41
if threshold>12.:
 threshold+=1
 for _ in range(10):
  threshold=math.log(max(9.8*threshold,1))/.41

previous={(x['group'],float(x['s']),int(x['face'])) for x in csv.DictReader(open(root/'shaft-anomalies.csv'))}
records=[]
configured=Counter()
rotor=~tank
owner=J[rotor]
wall_distance=distance[rotor]
face_id=np.flatnonzero(rotor)+I
for group,D in zip(('A0','C0'),dirs):
 for step in [600,*range(701,751)]:
  stamp=f'{step/10:g}'
  for field in ('epsilon','nut'):
   data=(D/stamp/field).read_bytes().split(b'boundaryField',1)[1]
   # Strip binary payloads before checking dictionary tokens.
   pattern=rb'nonuniform\s+List<scalar>\s+(\d+)\s*\('
   while match:=re.search(pattern,data):
    data=data[:match.start()]+b'BINARY'+data[match.end()+8*int(match[1]):]
   for patch in (b'tankWalls',b'rotorWalls'):
    config=data.split(patch,1)[1].split(b'{',1)[1].split(b'}',1)[0]
    kind=re.search(rb'\btype\s+(\w+)',config)[1].decode()
    values=[]
    for key,default in [(b'Cmu',.09),(b'kappa',.41),(b'E',9.8)]:
     found=re.search(rb'\b'+key+rb'\s+([\d.]+)',config)
     values.append(float(found[1]) if found else default)
    configured[(group,'restart' if step==600 else 'sampled',field,patch.decode(),kind,int(b'lowReCorrection' in config),int(b'blending' in config),*values)]+=1
  if step==600: continue
  k=raw('k')[owner]
  actual=raw('epsilon')[owner]
  boundary=raw('epsilon',1,'rotorWalls')
  yp=.09**.25*np.sqrt(k)*wall_distance/nu
  visc=2*k*nu/wall_distance**2
  log=.09**.75*k**1.5/(.41*wall_distance)
  assert np.allclose(log/visc,np.sqrt(.09)*yp/(2*.41),rtol=1e-13)
  select=yp>threshold
  residual_visc=abs(visc/actual-1)
  residual_log=abs(log/actual-1)
  error=np.where(select,residual_log,residual_visc)
  for i in np.flatnonzero(error>.01):
   assert shaft[rotor][i]
   records.append([group,float(stamp),face_id[i],owner[i],*fc[rotor][i],wall_distance[i],k[i],actual[i],boundary[i],yp[i],visc[i],log[i],log[i]/visc[i],error[i],residual_visc[i],residual_log[i], 'log' if select[i] else 'visc','log' if residual_log[i]<residual_visc[i] else 'visc'])
assert len(records)==553
assert {tuple(row[:3]) for row in records}==previous
assert all(x[5:7]==(0,0) for x in configured)
save('branch-audit-config','group phase field patch type hasLowReCorrection hasBlending Cmu_effective kappa_effective E_effective snapshots',([*k,n] for k,n in sorted(configured.items())))
save('branch-audit-ratios','group s face owner x y z d k epsInternal epsBoundary yPlusK epsVisc epsLog logOverVisc relativeErrorSnapshot relativeErrorVisc relativeErrorLog snapshotFormula closerFormula',records)
rows=[]
for g in ('A0','C0','union'):
 subset=[r for r in records if r[0]==g or g=='union']
 for label,grouped in [('all',subset),('opposite_closer',[r for r in subset if r[-1]!=r[-2]]),('same_closer',[r for r in subset if r[-1]==r[-2]])]:
  rows.append([g,label,len(grouped),len({r[2] for r in grouped}),len({(r[1],r[2]) for r in grouped}),sum(min(r[16:18])<=.01 for r in grouped)])
save('branch-audit-classes','group classification records uniqueFaces uniqueFaceTimeKeys closerWithin1Pct',rows)
print('Threshold',threshold,'ratio at threshold',math.sqrt(.09)*threshold/(2*.41))
print('Observed ratio',min(r[14] for r in records),max(r[14] for r in records))
print('Maximum boundary/internal epsilon difference',max(abs(r[9]-r[10]) for r in records))
print(*rows,sep='\n')

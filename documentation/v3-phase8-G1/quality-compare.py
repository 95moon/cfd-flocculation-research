from pathlib import Path
import csv,re,json
import numpy as np
p=Path(__file__).resolve().parent
old=p.parent/'v3-phase8-mesh-sensitivity'
def t(path,key):return {r[key]:r for r in csv.DictReader(path.open())}
def save(name,rows):
 with (p/(name+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['metric','G0','G1','deltaPct']);w.writerows(rows)
patterns={
 'cells':r'^\s*cells:\s+(\d+)',
 'maxAspect':r'Max aspect ratio = (\S+)',
 'maxSkew':r'Max skewness = (\S+)',
 'nonOrthMax':r'non-orthogonality Max: (\S+)',
 'nonOrthMean':r'non-orthogonality Max: \S+ average: (\S+)',
 'minDeterminant':r'Cell determinant .*minimum: (\S+)',
 'minVolume':r'Min volume = (\S+)',
 'maxVolume':r'Max volume = (\S+)',
 'totalVolume':r'Total volume = (\S+)\.',
}
log=[(old/'checkMesh.txt').read_text(),(p/'log.checkMesh').read_text()]
assert all('Mesh OK.' in s for s in log)
rows=[]
def add(key,a,b):
 a,b=float(str(a).rstrip(".")),float(str(b).rstrip("."));rows.append([key,a,b,100*(b/a-1) if a else ''])
for k,pattern in patterns.items():add(k,*[re.search(pattern,s,re.M)[1] for s in log])
for file,fields in [('regions',['cells','h_mm_p50','nonOrth_deg_max','hJump_p95']),('walls',['faces','centreDistance_mm_p50','normalSpan_mm_p50','faceScale_mm_p50'])]:
 a,b=[t(d/(file+'.csv'),'region') for d in (old,p)]
 for key in a.keys()&b.keys():
  for f in fields:add(key+'_'+f,a[key][f],b[key][f])
for file,keys in [('interface',['nonOrth_deg','hJump']),('vertical-layers',['dz'])]:
 data=[list(csv.DictReader((d/(file+'.csv')).open())) for d in (old,p)]
 add(file+'_count',*[len(t) for t in data])
 for k in keys:add(file+'_'+k+'_max',*[max(float(x[k]) for x in a) for a in data])
save('quality-comparison',rows)
project=p.parents[1]
a=project/'case/v3-phase7-A0'
b=project/'case/v3-phase8-G1'
fields=['constant/MRFProperties','constant/momentumTransport','constant/physicalProperties','system/fvSchemes','system/fvSolution','system/controlDict','system/decomposeParDict']
import hashlib
with (p/'config-check.csv').open('w',newline='') as f:
 w=csv.writer(f);w.writerow(['file','A0','G1'])
 for n in fields:
  hashes=[hashlib.sha256((c/n).read_bytes()).hexdigest() for c in (a,b)]
  assert hashes[0]==hashes[1],n
  w.writerow([n,*hashes])

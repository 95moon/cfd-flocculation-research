from pathlib import Path
import re,numpy as np,csv,sys
D=Path(__file__).resolve().parent
M=D/'constant/polyMesh'
def labels(n):
 return np.fromstring((M/n).read_text().split('\n(\n')[1].split(')')[0],sep=' ',dtype=int)
def vector(n):return np.fromstring(n.replace('(',' ').replace(')',' '),sep=' ').reshape(-1,3)
def field(p,count=1,kind='<f8',key=b''):
 data=p.read_bytes().split(key,1)[1] if key else p.read_bytes()
 if key and re.search(rb'value\s+uniform 0;',data[:110]):return np.zeros(12212 if key==b'tankWalls' else 2128)
 m=re.search(rb'\n(\d+)\n\(',data)
 return np.frombuffer(data,kind,int(m[1])*count,m.end()).reshape(-1,count).squeeze()
def save(name,header,rows):
 with (D/name).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
cache=D/'geometry.npz'
if not cache.exists():
 P=vector((M/'points').read_text().split('\n(\n')[1].split('\n)')[0])
 f=(M/'faces').read_text().split('\n(\n')[1].split('\n)')[0].replace('(',' ').replace(')',' ')
 a=np.fromstring(f,dtype=int,sep=' ')
 owner=labels('owner');nb=labels('neighbour')
 v=np.empty(len(owner));area=np.empty((len(owner),3));fc=area.copy();height=np.zeros(176588)
 ix=np.array([i for i in range(len(owner))])
 lines=(M/'faces').read_text().split('\n(\n')[1].split('\n)')[0].splitlines()
 size=np.array([int(x[0]) for x in lines]);off=np.cumsum(size+1)-size
 for k in (3,4):
  j=ix[size==k];q=P[a[off[j,None]+np.arange(k)]]
  fc[j]=q.mean(1);area[j]=np.cross(q[:,2]-q[:,0],q[:,-1]-q[:,1])/2
 v=(fc*area).sum(1)/3
 V=np.bincount(owner,v)-np.bincount(nb,v[:len(nb)],minlength=176588)
 assert V.min()>0 and abs(V.sum()-.031397666)<1e-8
 np.savez(cache,V=V,area=area[len(nb):],fc=fc[len(nb):],owner=owner,nb=nb)
g=np.load(cache);V=g['V'];owner=g['owner'];nb=g['nb']
proc=sorted(D.glob('processor[0-9]*'))
addresses=[field(p/'constant/polyMesh/cellProcAddressing',1,'<i4') for p in proc]
assert np.array_equal(np.sort(np.concatenate(addresses)),np.arange(len(V)))
rows=[];wall=[];loads=[];initial=[]
for t in sorted([x.name for x in proc[0].iterdir() if re.fullmatch('[0-9.]+',x.name) and float(x.name)>0],key=float):
 if not all((p/t/'yPlus').exists() for p in proc):continue
 row=[t]
 for n in ['U','k','epsilon']:
  z=np.concatenate([field(p/t/n,3 if n=='U' else 1) for p in proc])
  if n=='U':z=np.linalg.norm(z,axis=1)
  assert np.isfinite(z).all() and z.min()>=0
  row.extend([(z*V[np.concatenate(addresses)]).sum()/V.sum(),z.max()])
 rows.append(row)
 if not (D/t/'yPlus').exists():continue
 def patch(n,k=1):return np.concatenate([field(D/t/n,k,key=x) for x in (b'tankWalls',b'rotorWalls')])
 y=patch('yPlus');tau=patch('wallShearStress',3)
 A=g['area'];w=np.linalg.norm(A,axis=1);N=A/w[:,None];fc=g['fc']
 shear=np.linalg.norm(tau-N*(tau*N).sum(1)[:,None],axis=1)
 kval=field(D/t/'k')[owner[len(nb):]]
 dist=y*1.004e-6/(.09**.25*np.sqrt(kval))
 ys=dist*np.sqrt(shear)/1.004e-6
 tank=np.arange(len(w))<12212;shaft=~tank&(np.linalg.norm(fc[:,:2],axis=1)<.00501)
 pressure=field(D/t/'p')
 assert len(pressure)==len(V) and np.isfinite(pressure).all()
 vel=field(D/t/'U',3,key=b'rotorWalls')
 diff=np.linalg.norm(vel-np.cross([0,0,2*np.pi],fc[~tank]),axis=1)
 mp=-1000*np.cross(fc,A*pressure[owner[len(nb):],None])[:,2]
 mv=1000*np.cross(fc,tau*w[:,None])[:,2]
 pair=[(mp+mv)[m].sum() for m in (~tank&~shaft,shaft)]
 loads.append([t,*pair,*[x*2*np.pi for x in pair],sum(pair),diff.max()])
 for name,m in dict(blade=~tank&~shaft,shaft=shaft,upper=shaft&(fc[:,2]>.25),side=tank&(fc[:,2]>.00001)&(fc[:,2]<.349999),bottom=tank&(fc[:,2]<.00001),lid=tank&(fc[:,2]>.349999)).items():
  if t=='0.1':
   y0=dist[m]*.09**.25*np.sqrt(.001)/1.004e-6
   initial.append([name,np.average(y0,weights=w[m]),100*np.average(y0<30,weights=w[m])])
  for method,val in [('k',y),('stress',ys)]:
   b=val[m];wt=w[m]/w[m].sum()
   wall.append([t,name,method,b.min(),(wt*b).sum(),b.max(),*[100*wt[mask].sum() for mask in [b<1,(b>=1)&(b<30),(b>=30)&(b<100),(b>=100)&(b<=300),b>300]]])
 phi=field(D/t/'phi');q=patch('phi')
 net=np.bincount(owner,np.r_[phi,q])-np.bincount(nb,phi,minlength=len(V))
 for n,c in [('U',3),('nut',1),('epsilon',1),('Uf',3)]:
  values=field(D/t/n,c)
  assert len(values)==(len(nb) if n=='Uf' else len(V)) and np.isfinite(values).all()
 row.extend([q.sum(),abs(q).sum(),abs(net).sum()])
save('initial.csv','surface initialMean initialLt30',initial)
save('loads.csv','s bladeNm shaftNm bladeW shaftW totalNm maxWallSpeedError',loads)
save('bulk.csv','s speedMean speedMax kMean kMax epsMean epsMax netWall absWall sumAbsCellImbalance',rows)
save('wall.csv','s surface method min mean max lt1 from1 from30 from100 gt300',wall)
tor=[]
for p in sorted((D/'postProcessing/torque').glob('*/forces.dat')):
 for line in p.read_text().splitlines():
  if line.startswith('#'):continue
  x=np.fromstring(line.replace('(',' ').replace(')',' '),sep=' ')
  if len(x)==13:tor.append([x[0],-x[9],-x[12],-x[9]-x[12],-2*np.pi*(x[9]+x[12])])
tor=sorted({x[0]:x for x in tor}.values());save('power.csv','s pressureNm viscousNm inputNm W',tor)
print(rows[-1],tor[-1])
for lo in np.arange(0,float(rows[-1][0])-.49,.5):
 b=np.array([r[1:7:2] for r in rows if lo<float(r[0])<=lo+.5]);pw=np.array([x[-1] for x in tor if lo<x[0]<=lo+.5])
 print(lo,np.round(b.mean(0),7),pw.mean(),pw.min(),pw.max())

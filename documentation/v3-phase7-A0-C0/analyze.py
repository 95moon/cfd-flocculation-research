from pathlib import Path
import numpy as np,re,csv
O=Path(__file__).resolve().parent
import sys
group=sys.argv[1];assert group in ('A0','C0')
D=O.parents[1]/('case/v3-phase7-'+group)
O=O/group
M=D/'constant/polyMesh'
def save(name,head,rows):
 with (O/(name+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(head.split());w.writerows(rows)
def block(n):return (M/n).read_text().split('\n(\n',1)[1].split('\n)')[0]
def raw(name,c=1,key='',t=None):
 s=(D/(t or stamp)/name).read_bytes()
 if key:s=s.split(b'boundaryField')[-1].split(key.encode())[1]
 else:s=s.split(b'internalField',1)[1]
 a=re.search(rb'nonuniform\s+List<\w+>\s+(\d+)\s*\(',s)
 return np.frombuffer(s,'<f8',int(a[1])*c,a.end()).reshape(-1,c).squeeze()
def wall(n,c=1):return np.concatenate([raw(n,c,p) for p in ['tankWalls','rotorWalls']])
def length(v):return np.linalg.norm(v,axis=-1)
P=np.fromstring(block('points').translate(str.maketrans('()','  ')),sep=' ').reshape(-1,3)
o,b=[np.fromstring(block(f),int,sep=' ') for f in ['owner','neighbour']]
I=len(b);J=o[I:];N=176588
L=block('faces').splitlines()
S=np.zeros((len(o),3));F=S.copy();V=np.zeros(N);C=np.zeros((N,3))
def net(q):return np.bincount(o,q,minlength=N)-np.bincount(b,q[:I],minlength=N)
for n in [3,4]:
 ix=np.array([i for i,l in enumerate(L) if int(l[0])==n]);p=P[np.array([list(map(int,L[i][2:-1].split())) for i in ix])]
 F[ix]=p.mean(1)
 for l in range(1,n-1):
  A,B,H=p[:,0],p[:,l],p[:,l+1];s=np.cross(B-A,H-A)/2;S[ix]+=s
  v=(s*A).sum(1)/3
  for ids,sign in [(o,1),(b,-1)]:
   ok=ix<len(ids);ii=ids[ix[ok]]
   np.add.at(V,ii,sign*v[ok]);np.add.at(C,ii,sign*(v[:,None]*(A+B+H)/4)[ok])
C/=V[:,None];assert V.min()>0
x,y,z=C.T;r=np.hypot(x,y);assert r.min()>0
rot=(r<.085)&(z>.1)&(z<.25)
zone=np.fromstring((M/'cellZones').read_text().split('rotor\n{')[1].split('\n(\n')[1].split(')')[0],int,sep=' ')
assert np.array_equal(np.where(rot)[0],np.sort(zone))
interface=np.where(rot[o[:I]]!=rot[b])[0]
def cells(j):
 m=np.zeros(N,bool);m[j]=1;return m
W=length(S[I:]);normal=S[I:]/W[:,None];fc=F[I:]
distance=abs(((fc-C[J])*normal).sum(1))
tank=np.arange(len(J))<12212;shaft=~tank&(length(fc[:,:2])<.00501);blade=~tank&~shaft;tip=blade&(length(fc[:,:2])>.0749)
def quant(v,w,p):
 idx=v.argsort();return v[idx][np.searchsorted(np.cumsum(w[idx]),np.array(p)*w.sum())]
groups=dict(blade=blade,tip=tip,shaft=shaft,upper=shaft&(fc[:,2]>.25),bottom=tank&(fc[:,2]<1e-6),lid=tank&(fc[:,2]>.349999),side=tank&(fc[:,2]>1e-6)&(fc[:,2]<.349999))
mid=abs(z-.175)<.04;bulk=~cells(J)
A=cells(J[blade]);B=(r>.075)&(r<.12)&mid&bulk;H=(r>.115)&~mid&bulk
assert (A.astype(int)+B+H).max()==1
zones=dict(A=A,B=B,C=H,rest=~(A|B|H),all=np.ones(N,bool),tip=cells(J[tip]),rotor=rot)

target=length(C-[0,-.07615470066667,.139]).argmin()
assert length(C[target]-[0,-.07615470066667,.139])<1e-8
s=(O/'log.run').read_text()
assert 'nProcs : 16' in s and 'Create mesh for time = 60' in s and '\nEnd\n' in s
steps=[];last=0
for p in s.split('Starting time loop')[-1].split('Courant Number mean:')[1:]:
 t=float(re.search(r'Time = ([\d.e+-]+)s',p)[1]);dt=float(re.search(r'deltaT = (\S+)',p)[1])
 cpu=float(re.search(r'ExecutionTime = (\S+)',p)[1])
 cont=list(map(float,re.findall(r'sum local = ([^,]+), global = ([^,]+), cumulative = (\S+)',p)[-1]))
 res={a:float(c) for a,b1,c in re.findall(r'Solving for (\w+), Initial residual = ([^,]+), Final residual = ([^,]+),',p)}
 steps.append([t,dt,float(p.split()[2]),cpu-last,*cont,*[res[k] for k in ('Ux','Uy','Uz','p','k','epsilon')]])
 last=cpu
save('steps','s dt Co cpuDelta local global cumulative Ux Uy Uz p k epsilon',steps)
assert steps[-1][0]==75 and np.isfinite(steps).all()
print('run',group,len(steps),np.abs(steps).max(0),re.findall('ClockTime = (\\d+)',s)[-1])
def times(n):
 return np.array([np.fromstring(l.replace('(',' ').replace(')',' '),sep=' ') for l in (D/'postProcessing'/n).read_text().splitlines() if l and not l.startswith('#')])
f=times('torque/60/forces.dat');pr=times('samples/60/U')
assert np.allclose(f[:,0],pr[:,0]) and np.allclose(np.diff(f[:,0]),.01)
tor=-f[:,9]-f[:,12]
series=np.c_[f[:,0],tor,2*np.pi*tor,length(pr[:,1:].reshape(-1,3,3)),-f[:,9],-f[:,12]]
ph='s torque power probe1 probe2 probe3 pressure viscous'
save('torque',ph,series)
zs=[];ws=[];ms=[];paired=[];acc=0
for it in range(601,751):
 stamp=f'{it/10:g}'
 nu=1.004e-6;u=raw('U',3);k=raw('k');e=raw('epsilon');nut=raw('nut')
 tau=wall('wallShearStress',3);ut=np.sqrt(length(tau-normal*(normal*tau).sum(1)[:,None]));uk=.09**.25*np.sqrt(k[J])
 ys=distance*ut/nu;yk=distance*uk/nu;model=wall('yPlus')
 U=np.vstack([raw('Uf',3),np.zeros((12212,3)),raw('U',3,'rotorWalls')])
 G=np.stack([net(a*c)/V for a in U.T for c in S.T],1).reshape(-1,3,3)
 grad=length(G.reshape(-1,9));strain=length((G+G.transpose(0,2,1)).reshape(-1,9))/np.sqrt(2)
 ur=(x*u[:,0]+y*u[:,1])/r;vt=(x*u[:,1]-y*u[:,0])/r;om=vt/r

 assert np.isfinite(np.c_[u,k,e,nut,grad]).all() and min(k.min(),e.min())>=0
 speed=length(u);stress=1000*ut**2
 avg=lambda v,m:np.average(v[m],weights=V[m])
 for name,m in zones.items():
  if name in ['rest','rotor']:continue
  zs.append([it/10,name,*[avg(a,m) for a in [speed,ur,vt,u[:,2],om,k,e,nut,nut/nu,grad,strain]],*quant(e[m],V[m],[.95,.99]),e[m].max()])
 for name in ['blade','tip','shaft','side']:
  m=groups[name];w=W[m];av=lambda v:np.average(v[m],weights=w)
  ws.append([it/10,name,av(ys),av(yk),av(model),100*av(ys<30),av(stress),*quant(stress[m],w,[.95,.99]),*quant(ys[m],w,[.5,.95,.99])])
 idx=target;high=e>=np.percentile(e,99)
 def wm(v,m):return np.average(v[m],weights=W[m])
 ms.append([it/10,avg(speed,zones['all']),avg(k,zones['all']),avg(e,zones['all']),avg(e,A),avg(e,B),avg(e,H),e[idx],k[idx],grad[idx],strain[idx],wm(stress,J==idx),wm(stress,blade),wm(stress,tip),e.argmax(),avg(u[:,2],(z>.215)&(r<.065)),avg(u[:,2],(z<.135)&(r<.065)),avg(om,zones['all'])])
 pred=.09**.75*k[J[blade]]**1.5/(.41*distance[blade])
 paired.append([it/10,min(yk[blade]),max(abs(pred/e[J[blade]]-1))])
 if it>700:
  acc=acc+np.c_[u,k,e,grad,strain,nut]/50
  if it==701:face=[]
  face.append(np.stack([k[J[blade]],e[J[blade]],stress[blade],ys[blade]],1))
 if it==750:
  print('nut type',re.search(rb'rotorWalls\s*\{\s*type\s+(\w+)',(D/'75/nut').read_bytes())[1])
  np.save(O/'top.npy',high)
np.save(O/'volume.npy',V);np.save(O/'area.npy',W[blade]);np.save(O/'mean.npy',acc);np.save(O/'blade.npy',face)
save('regions','s zone speed ur vt uz omega k eps nut ratio grad strain P95 P99 max',zs)
save('walls','s surface yStress yK native lt30 tauPa tau95 tau99 y50 y95 y99',ws)
save('law','s minYK maxRelativeError',paired)
mh='s speed k eps A B C target targetK grad strain targetPa bladePa tipPa maxID upper lower omega'
save('monitor',mh,ms)
stats=[]
for a,head in [(series,ph),(np.array(ms),mh)]:
 for i,key in enumerate(head.split()[1:],1):
  prev=None
  for t in (60,65,70):
   m=(a[:,0]>t)&(a[:,0]<=t+5);q=a[m,i];v=q.mean()
   stats.append([key,t,v,q.std(),100*(v/prev-1) if prev else '',500*np.polyfit(a[m,0],q,1)[0]/v if v else '',np.ptp(q)])
   prev=v
save('windows','metric start mean sd change drift range',stats)
print('max law error',np.max(paired,0),'target',target)

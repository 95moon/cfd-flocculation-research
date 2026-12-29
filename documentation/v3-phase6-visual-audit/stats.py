import re
from pathlib import Path
import numpy as np,csv,shutil
from PIL import Image,ImageDraw
O=Path(__file__).resolve().parent
D=O.parents[1]/'case/v3-60-mpi16'
M=D/'constant/polyMesh'
def labels(n):
 return np.fromstring((M/n).read_text().split('\n(\n')[1].split(')')[0],sep=' ',dtype=int)
def vector(n):return np.fromstring(n.replace('(',' ').replace(')',' '),sep=' ').reshape(-1,3)
def field(p,count=1,kind='<f8',key=b''):
 data=p.read_bytes().split(key,1)[1] if key else p.read_bytes()
 if key and re.search(rb'value\s+uniform 0;',data[:110]):return np.zeros(12212 if key==b'tankWalls' else 2128)
 m=re.search(rb'\n(\d+)\n\(',data)
 return np.frombuffer(data,kind,int(m[1])*count,m.end()).reshape(-1,count).squeeze()
def save(n,h,a):
 with (O/(n+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(h.split());w.writerows(a)
B=D.parent/'v3-baseline'
for name in ['points','faces','owner','neighbour','boundary','cellZones']:assert (M/name).read_bytes()==(B/'constant/polyMesh'/name).read_bytes()
g=np.load(B/'geometry.npz');V=g['V'];o=g['owner'];b=g['nb'];i=len(b);j=o[i:];F=g['fc'];A=g['area'];norm=lambda x:np.linalg.norm(x,axis=1)
w=norm(A);n=A/w[:,None]
def patch(f,c=1):return np.concatenate([field(D/'60'/f,c,key=m) for m in [b'tankWalls',b'rotorWalls']])
k,e,u,nuT=[field(D/'60'/f,c) for f,c in [('k',1),('epsilon',1),('U',3),('nut',1)]]
nu=1.004e-6
Y=patch('yPlus');T=patch('wallShearStress',3)
ut=np.sqrt(norm(T-n*(T*n).sum(1)[:,None]));uk=.09**.25*np.sqrt(k[j]);d=Y*nu/uk;Z=d*ut/nu
tank=np.arange(len(w))<12212;shaft=~tank&(norm(F[:,:2])<.00501);blade=~tank&~shaft
groups=dict(blade=blade,shaft=shaft,upper=shaft&(F[:,2]>.25),side=tank&(F[:,2]>.00001)&(F[:,2]<.349999),bottom=tank&(F[:,2]<.00001),lid=tank&(F[:,2]>.349999))
stats=[]
for name,m in groups.items():
 for method,v in [('k',Y),('stress',Z)]:
  a=v[m];wt=w[m]/w[m].sum();ix=a.argsort();q=a[ix][np.searchsorted(wt[ix].cumsum(),[.1,.5,.9])]
  pct=np.histogram(a,[0,1,30,100,300.0000000001,np.inf],weights=wt*100)[0]
  stats.append([name,method,len(a),a.min(),a.max(),a@wt,np.median(a),*q,*pct])
save('walls','wall method faces min max mean medianFace P10 P50 P90 lt1 from1 from30 from100 gt300',stats)
P=vector((M/'points').read_text().split('\n(\n')[1].split('\n)')[0])
lines=(M/'faces').read_text().split('\n(\n')[1].split('\n)')[0].splitlines()
S=np.zeros((len(o),3));C=np.zeros((len(V),3));cnt=np.zeros(len(V))
for size in [3,4]:
 ids=np.array([l for l,s in enumerate(lines) if int(s[0])==size])
 p=P[np.array([list(map(int,lines[l][2:-1].split())) for l in ids])]
 S[ids]=np.cross(p[:,2]-p[:,0],p[:,-1]-p[:,1])/2
 for owner in [o,b]:
  mask=ids<len(owner);idx=owner[ids[mask]]
  np.add.at(C,idx,p[mask].sum(1));np.add.at(cnt,idx,size)
C/=cnt[:,None]
assert np.allclose(S[i:],A)
dg=abs(((C[j]-F)*n).sum(1))
save('faces','id owner group x y z area k distModel distNormal uk ut yK yStress delta',zip(np.arange(i,len(o)),j,np.select(list(groups.values()),list(groups),default='?'),*F.T,w,k[j],d,dg,uk,ut,Y,Z,Y-Z))
for m in [blade,np.ones(len(w),bool)]:
 l=np.argmax(abs(Y-Z)*m);print(i+l,F[l],Y[l],Z[l],uk[l],ut[l],d[l],dg[l])
U=np.vstack((field(D/'60/Uf',3),np.zeros((12212,3)),field(D/'60/U',3,key=b'rotorWalls')))
def net(a):return np.bincount(o,a,minlength=len(V))-np.bincount(b,a[:i],minlength=len(V))
G=np.stack([net(x*y)/V for x in U.T for y in S.T],1).reshape(-1,3,3)
grad=norm(G.reshape(-1,9));strain=norm((G+G.transpose(0,2,1)).reshape(-1,9))/np.sqrt(2)
phi=net(np.r_[field(D/'60/phi'),patch('phi')])
ratio=np.ones(len(V));h=V**(1/3)
for a,c in [(o[:i],b),(b,o[:i])]:np.maximum.at(ratio,a,h[c]/h[a])
x,y,z=C.T;r=norm(C[:,:2]);ur=(x*u[:,0]+y*u[:,1])/r
rot=(r<.085)&(z>.1)&(z<.25);assert rot.sum()==45740
interface=np.zeros(len(V),bool);idx=rot[o[:i]]!=rot[b];interface[o[:i][idx]]=interface[b[idx]]=1
def cells(m):
 a=np.zeros(len(V),bool);a[j[m]]=1;return a
front=(F[:,0]*n[:,1]-F[:,1]*n[:,0])
masks=dict(leading=cells(blade&(front<-.008)),trailing=cells(blade&(front>.008)),tip=cells(blade&(norm(F[:,:2])>.0749)),interface=interface,discharge=(r>.075)&(r<.12)&(abs(z-.175)<.04)&(ur>0),returnIn=(r>.04)&(abs(z-.175)>.06)&(ur<0),corner=(abs(x)>.12)&(abs(y)>.12),bottom=z<.015,lowK=k<=np.percentile(k,10),highE=e>=np.percentile(e,99),all=np.ones(len(V),bool))

ids=np.fromstring((M/'cellZones').read_text().split('rotor\n{')[1].split('\n(\n')[1].split(')')[0],sep=' ',dtype=int)
assert np.array_equal(np.sort(ids),np.where(rot)[0])
speed=norm(u);utheta=(x*u[:,1]-y*u[:,0])/r
wall=cells(w>0);mid=abs(z-.175)<.04;ring=(r>.075)&(r<.12)
masks.update(A=cells(blade),B=ring&mid&~wall,C=(r>.115)&~mid&~wall,lower=ring&(z<.12),upper=ring&(z>.23))
for tag,m in [('inner',r<.065),('outer',r>.12)]:
 for side,q in [('low',z<.135),('high',z>.215)]:masks[tag+side]=m&q
rows=[]
for name,m in masks.items():
 a=m[j];l=np.argmax(e*m)
 rows.append([name,m.sum(),*[np.average(v[m],weights=V[m]) for v in [speed,ur,utheta,u[:,2],grad,strain,k,e,nuT/nu,h,ur>0,speed<.05]],e[l],l,*[np.average(v[a],weights=w[a]) if a.any() else '' for v in [Y,Z]]])
save('regions','zone N speed ur swirl uz grad strain k eps nutRatio h outFraction slowFraction epsMax id yK yTau',rows)
print('ranges',P.min(0),P.max(0),F[blade].min(0),F[blade].max(0),F[shaft].min(0),F[shaft].max(0),idx.sum())
l=e.argmax();print('peak',l,C[l],e[l],ratio[l],phi[l],interface[l])
for v in [grad,speed,k]:
 for q in [k,e]:
  a=v>=np.percentile(v,95);c=q>=np.percentile(q,95)
  print('overlap',sum(a&c)/sum(a))
print('tip',np.mean((abs(z-.175)<.05)[e>=np.percentile(e,99)]& (abs(r-.075)<.01)[e>=np.percentile(e,99)]))
for n in ('leading','trailing','tip'):
 a=masks[n][j]&blade
 print(n,np.average(field(D/'60/p')[j[a]],weights=w[a]))
save('hotspots','id x y z speed grad strain k eps nutRatio h ratio interface imbalance',zip(*[v[masks['highE']] for v in [np.arange(len(V)),x,y,z,speed,grad,strain,k,e,nuT/nu,h,ratio,interface,phi]]))

from pathlib import Path
import numpy as np,re,csv
O=Path(__file__).resolve().parent
D=O.parents[1]/'case/v3-60-mpi16'
M=D/'constant/polyMesh'
def save(name,head,rows):
 with (O/(name+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(head.split());w.writerows(rows)
def block(n):return (M/n).read_text().split('\n(\n',1)[1].split('\n)')[0]
def raw(name,c=1,key='',t='60'):
 s=(D/t/name).read_bytes()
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
nu=1.004e-6;u=raw('U',3);k=raw('k');e=raw('epsilon');nut=raw('nut')
tau=wall('wallShearStress',3);ut=np.sqrt(length(tau-normal*(normal*tau).sum(1)[:,None]));uk=.09**.25*np.sqrt(k[J])
ys=distance*ut/nu;yk=distance*uk/nu;model=wall('yPlus')
def quant(v,w,p):
 idx=v.argsort();return v[idx][np.searchsorted(np.cumsum(w[idx]),np.array(p)*w.sum())]
groups=dict(blade=blade,tip=tip,shaft=shaft,upper=shaft&(fc[:,2]>.25),bottom=tank&(fc[:,2]<1e-6),lid=tank&(fc[:,2]>.349999),side=tank&(fc[:,2]>1e-6)&(fc[:,2]<.349999))
rows=[]
for name,m in groups.items():
 for method,v in [('stressNormal',ys),('kNormal',yk),('foam',model),('stressModelDistance',model*ut/uk)]:
  a=v[m];w=W[m];rows.append([name,method,len(a),w.sum(),a.min(),a.max(),np.average(a,weights=w),np.median(a),*quant(a,w,[.5,.9,.95,.99]),*[100*w[a<t].sum()/w.sum() for t in [1,5,30,100]],*quant(distance[m]*1000,w,[.5,.95]),*quant(nu/ut[m]*1e6,w,[.05,.5])])
save('yplus','wall method faces area min max mean faceMedian P50 P90 P95 P99 lt1 lt5 lt30 lt100 d50mm d95mm y1P05um y1P50um',rows)
save('pairs','face cell x y z area projected modelDistance kOwner friction tauPa yStress yK foam',zip(np.arange(I,len(o)),J,*fc.T,W,distance,model*nu/uk,k[J],ut,1000*ut**2,ys,yk,model))
print('wall mismatch',np.count_nonzero(abs(yk-model)>.001),max(abs(yk-model)))
U=np.vstack([raw('Uf',3),np.zeros((12212,3)),raw('U',3,'rotorWalls')])
G=np.stack([net(a*c)/V for a in U.T for c in S.T],1).reshape(-1,3,3)
grad=length(G.reshape(-1,9));strain=length((G+G.transpose(0,2,1)).reshape(-1,9))/np.sqrt(2)
ur=(x*u[:,0]+y*u[:,1])/r;vt=(x*u[:,1]-y*u[:,0])/r;om=vt/r
mid=abs(z-.175)<.04;bulk=~cells(J)
A=cells(J[blade]);B=(r>.075)&(r<.12)&mid&bulk;H=(r>.115)&~mid&bulk
assert (A.astype(int)+B+H).max()==1
zones=dict(A=A,B=B,C=H,rest=~(A|B|H),all=np.ones(N,bool),tip=cells(J[tip]),rotor=rot)
rows=[]
for name,m in zones.items():
 w=V[m];a=m[J]
 rows.append([name,m.sum(),w.sum(),*[np.average(v[m],weights=w) for v in [length(u),ur,vt,ur>0,om,grad,strain,k,e,nut/nu,V**(1/3)]],np.average(om[m],weights=w*r[m]**2),ur[m].mean(),vt[m].mean(),(ur[m]>0).mean(),*quant(e[m],w,[.95,.99]),e[m].max(),*quant(nut[m]/nu,w,[.95,.99]),max(nut[m]/nu),100*w[nut[m]/nu>1000].sum()/w.sum(),*[np.average(v[a],weights=W[a]) if a.any() else '' for v in [ys,yk]]])
save('zones','zone N V speed ur vt out omega grad strain k eps ratio h omegaL urN vtN outN e95 e99 eMax ratio95 ratio99 ratioMax gt1000 yStress yK',rows)
rows=[]
for q in range(551,601):
 a=raw('epsilon',t=f'{q/10:g}');v=[np.average(a[m],weights=V[m]) for m in [A,B,H]]
 rows.append([q/10,*v,v[0]/v[2],a.argmax(),a[73464]])
save('time','s A B C AC maxID tip',rows);print('AC min max',np.min(rows,0),np.max(rows,0))

l=73464
def nearest(ids):
 best=1.;face=None
 for a in ids:
  p=P[list(map(int,L[a][2:-1].split()))];v=C[l]-p
  edges=np.roll(p,-1,axis=0)-p
  if (np.cross(edges,v)@S[a]>=-1e-20).all():q=abs(v[0]@S[a])/length(S[a])
  else:q=min(length(v-edges*np.clip((v*edges).sum(1)/(edges**2).sum(1),0,1)[:,None]))
  if q<best:best=q;face=a
 return face,best
print('blade/interface',nearest(np.where(blade)[0]+I),nearest(interface))
neighbors=np.r_[b[o[:I]==l],o[:I][b==l]]
ix=np.r_[l,neighbors]
save('tip','cell x y z V h Ux Uy Uz speed grad strain k eps ratio xx xy xz yx yy yz zx zy zz',zip(*[v[ix] for v in [np.arange(N),x,y,z,V,V**(1/3),*u.T,length(u),grad,strain,k,e,nut/nu,*G.reshape(-1,9).T]]))
print('nut mismatch',np.percentile(abs(nut*e/(.09*k**2)-1),[50,99,100]),'max cell',nut.argmax(),C[nut.argmax()])
print('blade checks',ys[J==l],yk[J==l],distance[J==l])

diff=abs(yk-model)>.001
print('distance differences',[(n,int((diff&m).sum())) for n,m in groups.items()])
print('multiwall',sum(np.bincount(J)[J[diff]]>1))
print('coverage',sum(V[A|B|H])/sum(V))
print('omega r bins',[(a,np.average(om[m],weights=V[m])) for a in [0,.05,.10,.15] for m in [(r>a)&(r<=a+.05)]])
print('finite',np.isfinite(np.c_[u,k,e,nut]).all(),min(e),min(k))
print('prior match')
for p in csv.DictReader(open(O.parent/'v3-phase6-visual-audit/regions.csv')):
 if p['zone'] in ['A','B','C']:
  q=zones[p['zone']]
  print(p['zone'],int(q.sum()),max(abs(np.average(v[q],weights=V[q])-float(p[key])) for key,v in zip('speed ur swirl grad strain k eps nutRatio h'.split(),[length(u),ur,vt,grad,strain,k,e,nut/nu,V**(1/3)])))
fi=np.where((o[:I]==l)|(b==l))[0]
print('Uf deviation from centre line interpolation')
for j1 in fi:
 a,c=o[j1],b[j1];ds=abs((C[[a,c]]-F[j1])@S[j1]);interp=np.average(u[[a,c]],axis=0,weights=ds[::-1])
 print(j1,length(U[j1]-interp))
print('peak strain percentile',100*(strain[A]<strain[l]).mean())
print('peak wall formula',.09**.75*k[l]**1.5/(.41*distance[J==l]),e[l])

ep=.09**.75*k[J]**1.5/(.41*distance)
for tag,m in [('blade',blade),('tip',tip)]:
 rel=abs(ep[m]/e[J[m]]-1)
 print(tag,'wall closure relative errors median/max, within 0.1%',np.median(rel),rel.max(),sum(rel<.001))
for name in ['nut','k','epsilon','wallShearStress']:
 data=(D/'60'/name).read_bytes()
 print(name,re.search(rb'dimensions\s+([^;]+)',data)[1],re.findall(rb'type\s+(\w+);',data.split(b'boundaryField')[-1]))
print('B ratio',np.average(vt[B],weights=V[B])/np.average(ur[B],weights=V[B]))

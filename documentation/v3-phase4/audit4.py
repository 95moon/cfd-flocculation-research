import re
from pathlib import Path
import numpy as np,csv,shutil
from PIL import Image,ImageDraw
O=Path(__file__).resolve().parent
D=O.parents[1]/'case/v3-baseline'
src=(D/'monitor.py').read_text()
exec(src[src.index("M=D/"):src.index('def save')])
def save(n,h,a):
 with (O/(n+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(h.split());w.writerows(a)
g=np.load(D/'geometry.npz');V=g['V'];o=g['owner'];b=g['nb'];i=len(b);j=o[i:];F=g['fc'];A=g['area'];norm=lambda x:np.linalg.norm(x,axis=1)
w=norm(A);n=A/w[:,None]
def patch(f,c=1):return np.concatenate([field(D/'15'/f,c,key=m) for m in [b'tankWalls',b'rotorWalls']])
k,e,u,nuT=[field(D/'15'/f,c) for f,c in [('k',1),('epsilon',1),('U',3),('nut',1)]]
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
  old=next(r for r in csv.reader(open(D/'wall.csv')) if r[:3]==['15',name,method])
  assert np.allclose([a.min(),a@wt,a.max(),*pct],np.array(old[3:],float))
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
U=np.vstack((field(D/'15/Uf',3),np.zeros((12212,3)),field(D/'15/U',3,key=b'rotorWalls')))
def net(a):return np.bincount(o,a,minlength=len(V))-np.bincount(b,a[:i],minlength=len(V))
G=np.stack([net(x*y)/V for x in U.T for y in S.T],1).reshape(-1,3,3)
grad=norm(G.reshape(-1,9));strain=norm((G+G.transpose(0,2,1)).reshape(-1,9))/np.sqrt(2)
phi=net(np.r_[field(D/'15/phi'),patch('phi')])
ratio=np.ones(len(V));h=V**(1/3)
for a,c in [(o[:i],b),(b,o[:i])]:np.maximum.at(ratio,a,h[c]/h[a])
x,y,z=C.T;r=norm(C[:,:2]);ur=(x*u[:,0]+y*u[:,1])/r
rot=(r<.085)&(z>.1)&(z<.25);assert rot.sum()==45740
interface=np.zeros(len(V),bool);idx=rot[o[:i]]!=rot[b];interface[o[:i][idx]]=interface[b[idx]]=1
def cells(m):
 a=np.zeros(len(V),bool);a[j[m]]=1;return a
front=(F[:,0]*n[:,1]-F[:,1]*n[:,0])
masks=dict(leading=cells(blade&(front<-.008)),trailing=cells(blade&(front>.008)),tip=cells(blade&(norm(F[:,:2])>.0749)),interface=interface,discharge=(r>.075)&(r<.12)&(abs(z-.175)<.04)&(ur>0),returnIn=(r>.04)&(abs(z-.175)>.06)&(ur<0),corner=(abs(x)>.12)&(abs(y)>.12),bottom=z<.015,lowK=k<=np.percentile(k,10),highE=e>=np.percentile(e,99),all=np.ones(len(V),bool))
rows=[]
for name,m in masks.items():
 a=m[j];l=np.argmax(e*m)
 rows.append([name,m.sum(),*[np.median(v[m]) for v in [h,grad,strain,k,e,nuT/nu,ratio]],np.percentile(e[m],95),e[l],l,*C[l],*[np.average(v[a],weights=w[a]) if a.any() else '' for v in [Y,Z]],100*cells(w>0)[m].mean(),abs(phi[m]).max()])
save('regions','region count h grad strain k eps nutRatio neighborRatio eps95 max id x y z yK yTau wallPct maxFluxError',rows)
a=masks['highE'];save('hot','id x y z h ratio grad strain k epsilon wall interface imbalance',zip(np.where(a)[0],*[v[a] for v in [x,y,z,h,ratio,grad,strain,k,e,cells(w>0),interface,abs(phi)]]))
def data(f):return np.loadtxt(D/(f+'.csv'),delimiter=',',skiprows=1)
p=data('power');a=data('bulk');res=data('residuals')
assert np.allclose(p[:,4],2*np.pi*(p[:,1]+p[:,2]))
im=Image.new('RGB',(950,1100),'white');draw=ImageDraw.Draw(im);rows=[]
for l,(title,t,v) in enumerate([('Power W',p[:,0],p[:,4]),('Torque Nm',p[:,0],p[:,3]),('Speed m/s',a[:,0],a[:,1]),('k m2/s2',a[:,0],a[:,3]),('epsilon m2/s3',a[:,0],a[:,5])]):
 top=l*220;mx=v[t>.1].max()
 draw.text((12,top+3),title+'    t > 0.1 s',fill='black')
 for j1 in range(0,16,3):
  xx=90+55*j1;draw.line((xx,top+22,xx,top+185),'lightgrey');draw.text((xx,top+188),str(j1)+' s',fill='black')
 for f in [0,.5,1]:draw.text((5,top+175-f*155),f'{mx*f:.5g}',fill='black')
 draw.line([(90+55*x,top+185-155*y/mx) for x,y in zip(t,v) if x>.1],fill='#006688',width=3)
 for start in [0,5,10,13,14]:
  mask=(t>start)&(t<=min(15,start+5))
  rows.append([title,start,t[mask][-1],v[mask].mean(),v[mask].std(),np.polyfit(t[mask],v[mask],1)[0]])
save('trend','metric start end mean sd slope',rows);im.save(O/'trend.png')
print('last5',abs(res[res[:,0]>10,2:11]).max(0),abs(a[-50:,-3:]).max(0))
print('power',p[p[:,0]==10],p[-1],a[99],a[-1])
for f in ['power.csv','bulk.csv','loads.csv','gradient.png','dissipation.png','streamlines.png','horizontal.png']:shutil.copyfile(D/f,O/f)
rows=[]
for t in [3,6,9,10,12,15]:
 U=field(D/str(t)/'U',3);sel=(r>.075)&(r<.085)&(abs(z-.175)<.04)
 rows.append([t,np.average(((x*U[:,1]-y*U[:,0])/r)[sel],weights=V[sel])])
print(rows);save('swirl','s tangential',rows)
for f in D.glob('log.stage*'):shutil.copyfile(f,O/f.name)
print('done')

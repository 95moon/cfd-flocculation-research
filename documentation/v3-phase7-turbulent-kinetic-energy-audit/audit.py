"""Analyse saved snapshots using the established mesh and binary-field reader."""
from pathlib import Path
import csv, hashlib, sys
root=Path(__file__).resolve().parent
prior=root.parent/'v3-phase7-mechanism-audit'
sys.argv=['audit','A0']
old=root.parent/'v3-phase7-A0-C0'
source=(old/'analyze.py').read_text()
exec(source[:source.index('steps=[]')].replace('Path(__file__).resolve().parent','old'))
O=root
dirs=[root.parents[1]/'case'/('v3-phase7-'+g) for g in ('A0','C0')]
for f in ['points','faces','owner','neighbour','boundary']:
 assert (dirs[0]/'constant/polyMesh'/f).read_bytes()==(dirs[1]/'constant/polyMesh'/f).read_bytes()
R=~tank
owners=J[R]; face=np.where(R)[0]+I; pos=fc[R]; d=distance[R]
speed_w=2*np.pi*np.c_[-pos[:,1],pos[:,0],np.zeros(len(pos))]
alignment=(speed_w*normal[R]).sum(1)/length(speed_w)
lead=blade[R] & (alignment<-.8)
trail=blade[R] & (alignment>.8)
near=(r>=.073)&(r<=.088)&(abs(z-.175)<=.052)
selection=near|A|B|H
idx=np.where(selection)[0]
regions={'A':A,'B':B,'C':H,'tip':zones['tip'],'nearTip':near,'leading':cells(owners[lead]),'trailing':cells(owners[trail]),'target':np.arange(N)==target}
nu=1.004e-6
lam=12.
for _ in range(10):lam=np.log(max(9.8*lam,1))/.41
factor=.09**.25
acc=np.zeros((2,len(idx),4))
history=[]; anomalies=[]; wallRows=[]; matched=[]
for it in range(701,751):
 stamp=f'{it/10:g}'
 for gi,D in enumerate(dirs):
  group=('A0','C0')[gi]
  k=raw('k');e=raw('epsilon');kw=raw('k',1,'rotorWalls');ew=raw('epsilon',1,'rotorWalls')
  nut=raw('nut')
  U=np.vstack([raw('Uf',3),np.zeros((tank.sum(),3)),raw('U',3,'rotorWalls')])
  G=np.stack([net(a*b)/V for a in U.T for b in S.T],1).reshape(-1,3,3)
  grad=length(G.reshape(N,9)); strain=length((G+G.transpose(0,2,1)).reshape(N,9))/np.sqrt(2)
  acc[gi]+=np.c_[k[idx],grad[idx],strain[idx],nut[idx]]/50
  for name,m in regions.items():
   ids=np.flatnonzero(m); peak=ids[k[ids].argmax()]
   history.append([it/10,group,name,len(ids),np.average(k[ids],weights=V[ids]),k[peak],peak,*C[peak]])
  for name,m in [('leading',lead),('trailing',trail),('tip',tip[R]),('blade',blade[R])]:
   wallRows.append([it/10,group,name,np.average(kw[m],weights=W[R][m]),np.average(k[owners[m]],weights=W[R][m]),abs(kw[m]-k[owners[m]]).max()])
  ko=k[owners];eo=e[owners]
  y=factor*d*np.sqrt(ko)/nu
  hi=.09**.75*ko**1.5/(.41*d);lo=2*ko*nu/d**2
  predicted=np.where(y>lam,hi,lo); error=abs(predicted/eo-1)
  impliedHigh=(eo*.41*d/.09**.75)**(2/3)
  impliedLow=eo*d**2/(2*nu)
  for q in np.flatnonzero(error>.01):
   assert shaft[R][q]
   inferred='high' if abs(hi[q]/eo[q]-1)<abs(lo[q]/eo[q]-1) else 'low'
   inferredError=abs((hi if inferred=='high' else lo)[q]/eo[q]-1)
   effectiveK=(impliedHigh if inferred=='high' else impliedLow)[q]
   effectiveY=factor*d[q]*np.sqrt(effectiveK)/nu
   matched.append([group,it,face[q],inferred,inferredError,effectiveY])
   anomalies.append([it/10,group,'rotorWalls',face[q],owners[q],*pos[q],d[q],ko[q],kw[q],eo[q],ew[q],y[q],lam,'high' if y[q]>lam else 'low',inferred,hi[q],lo[q],predicted[q],error[q],inferredError,effectiveK,effectiveY])
save('k-time','s group region n kMean kMax peakCell x y z',history)
save('k-wall','s group region kBoundaryAreaMean kOwnerAreaMean maxAbsDiff',wallRows)
save('shaft-anomalies','s group patch face owner x y z d kOwner kWall epsOwner epsWall yPlusK threshold branchSnapshot nearestBranch epsHigh epsLow epsSnapshot relativeError nearestRelativeError impliedK impliedYPlus',anomalies)
save('k-space','cell x y z volume A B C tip nearTip leading trailing k_A0 gradU_A0 strain_A0 nut_A0 k_C0 gradU_C0 strain_C0 nut_C0 deltaK deltaGradU deltaStrain deltaNut',([cell,*C[cell],V[cell],*[int(regions[n][cell]) for n in ['A','B','C','tip','nearTip','leading','trailing']],*acc[0,i],*acc[1,i],*(acc[1,i]-acc[0,i])] for i,cell in enumerate(idx)))
print('threshold and high/low at crossing',lam,lam/(2*.41))
old_keys={(x['group'],round(10*float(x['s'])),int(x['face'])) for x in csv.DictReader(open(prior/'exceptions.csv'))}
assert old_keys=={tuple(x[:3]) for x in matched} and len(matched)==553
print('boundary field discrepancy for k',max(x[-1] for x in wallRows),'epsilon anomalies',max(abs(x[11]-x[12]) for x in anomalies))
summary=[]
for group in ('A0','C0'):
 rows=[x for x in anomalies if x[1]==group]
 for selected,inferred in [('low','high'),('high','low'),('low','low'),('high','high')]:
  sub=[x for x in rows if x[15:17]==[selected,inferred]]
  if sub:summary.append([group,selected,inferred,len(sub),len({x[3] for x in sub}),max(x[21] for x in sub),sum((x[23]>lam)==(inferred=='high') for x in sub)])
save('shaft-classes','group snapshotBranch nearestBranch records uniqueFaces maxNearestError inferredYConsistent',summary)
a,bsets=[{(x[1],x[2]) for x in matched if x[0]==g} for g in ('A0','C0')]
print('paired overlap',len(a&bsets),'face overlap',len({x[1] for x in a}&{x[1] for x in bsets}))
for name,m in regions.items():
 p=m[idx]; weights=V[idx[p]]
 two=acc[:,p]; means=np.average(two,weights=weights,axis=1)
 delta=two[1]-two[0]
 print(name,p.sum(),means[:,0],100*(means[1,0]/means[0,0]-1),'delta Pearson',np.corrcoef(delta.T)[0,1:] if p.sum()>2 else [],'mean field peaks',idx[p][np.argmax(two[:,:,0],axis=1)])
 if name in ('tip','nearTip','target'):
  for group in ('A0','C0'):
   sub=[x for x in history if x[1:3]==[group,name]]
   print(group,'instantaneous peak IDs',sorted(set(x[6] for x in sub)),'kMean range',min(x[4] for x in sub),max(x[4] for x in sub))

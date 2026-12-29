from pathlib import Path
import sys, csv, hashlib
root=Path(__file__).resolve().parent
old=root.parent/'v3-phase7-A0-C0'
sys.argv=['audit','A0']
src=(old/'analyze.py').read_text()
exec(src[:src.index('steps=[]')].replace('Path(__file__).resolve().parent','old'))
O=root
dirs=[root.parents[1]/('case/v3-phase7-'+g) for g in ['A0','C0']]
for f in ['points','faces','owner','neighbour','boundary']:
 assert len({hashlib.sha256((d/'constant/polyMesh'/f).read_bytes()).digest() for d in dirs})==1
for g in ['A0','C0']:
 log=(old/g/'log.run').read_text()
 assert 'End\n' in log and 'Time = 75s' in log and 'nProcs : 16' in log
R=~tank;j=J[R];d=distance[R];n=normal[R];a=W[R];pos=fc[R];fid=np.where(R)[0]+I
assert len(np.unique(j[blade[R]]))==sum(blade)
print('counts',len(j),sum(blade),sum(tip),len(set(j)),target,C[target])
part=np.where(shaft[R],'shaft',np.where(tip[R],'tip','body'))
arm=np.where(shaft[R],'shaft',np.array(['X+','Y+','X-','Y-'])[(np.rint(np.arctan2(pos[:,1],pos[:,0])*2/np.pi).astype(int))%4])
masks={'rotor':R[R],'blade':blade[R],'body':part=='body','tip':tip[R],'shaft':shaft[R],'target':j==target,**{s:arm==s for s in ['X+','Y+','X-','Y-']}}
nu=1.004e-6
def dot(x,y):return (x*y).sum(-1)
def tan(x):return x-n*dot(n,x)[:,None]
sel=cells(j)
ii=np.where(sel[o[:I]]|sel[b])[0];oo=o[ii];bb=b[ii]
h=abs(dot(S[ii],F[ii]-C[oo]));l=abs(dot(S[ii],C[bb]-F[ii]));w=(l/(h+l))[:,None]
def gauss(q,qw):
 val=q[oo]*w+q[bb]*(1-w)
 g=np.zeros((N,q.shape[1],3))
 xx=val[:,:,None]*S[ii,None,:]
 np.add.at(g,oo,xx);np.add.at(g,bb,-xx)
 np.add.at(g,J,qw[:,:,None]*S[I:,None,:])
 return g[j]/V[j,None,None]
def torque(t):return np.cross(pos,t)[:,2]*1000*a
def get():
 k=raw('k')[j];e=raw('epsilon');ew=wall('epsilon');u=raw('U',3);uw=raw('U',3,'rotorWalls')
 nut=raw('nut',1,'rotorWalls');eff=nut+nu
 sn=(uw-u[j])/d[:,None];g=gauss(u,np.vstack([np.zeros((tank.sum(),3)),uw]))
 gn=(g@n[:,:,None])[:,:,0]
 gamma=length(tan(sn+(n[:,None,:]@g)[:,0,:]))
 t=wall('wallShearStress',3);tau=1000*length(tan(t[R]));ut=np.sqrt(tau/1000)
 yk=.09**.25*np.sqrt(k)*d/nu
 lam=11.
 for _ in range(10):lam=np.log(9.8*lam)/.41
 pred=np.where(yk>lam,.09**.75*k**1.5/(.41*d),2*k*nu/d**2)
 stress=1000*eff*gamma
 gradE=length(gauss(e[:,None],ew[:,None])[:,0])
 prod=(yk>lam)*eff*length(sn)*.09**.25*np.sqrt(k)/(.41*d)
 tankTau=1000*length(t[tank]-normal[tank]*dot(normal[tank],t[tank])[:,None])
 return np.column_stack([nut,eff,length(sn),gamma,tau,stress,ut,d*ut/nu,raw('yPlus',1,'rotorWalls'),k,e[j],ew[R],pred,gradE,length(g.reshape(len(j),9)),raw('nut')[j]/nu,prod,torque(-raw('p')[j,None]*n),torque(t[R]),.09**.25*np.sqrt(k)*d/nu]),np.average(tankTau,weights=W[tank])
keys='nut eff snGrad shearRate tau rebuilt uTau yTau native k eps epsWall theory gradE gradU nutRatio Gwall Tp Tv yK'.split()
out=[];tr=[];times=[];checked=[]
for it in range(701,751):
 stamp=f'{it/10:g}';pair=[]
 for group,D in zip(['A0','C0'],dirs):
  f,tt=get();pair.append(f)
  ref=next(x for x in csv.DictReader(open(old/group/'torque.csv')) if float(x['s'])==it/10)
  checked.append([it/10,group,tt,*[f[:,q].sum()-float(ref[key]) for q,key in [(17,'pressure'),(18,'viscous')]]])
  for name,m in masks.items():
   p,v=f[m,17:19].sum(0);tr.append([it/10,group,name,p,v,p+v])
   times.append([it/10,group,name,*[np.average(f[m,q],weights=(V[j] if 9<=q<=16 else a)[m]) for q in range(len(keys)) if q not in (17,18)]])
 out.append(pair)
save('moments','s group region pressure viscous total',tr)
save('check','s group tankStress pressureError viscousError',checked)
save('series','s group region '+' '.join(keys[:17]+keys[19:]),times)
Y=np.array(out);u,v=Y.mean(0)
np.save('data.npy',Y)
def table(name,mask,ids,xyz,wt,cols):
 header='face owner part arm x y z weight distance nu '+' '.join(keys[i]+'_'+s for i in cols for s in ['A','C','diff'])
 save(name,header,([fid[i],j[i],part[i],arm[i],*xyz[i],wt[i],d[i],nu,*[q for k in cols for q in (u[i,k],v[i,k],v[i,k]-u[i,k])]] for i in np.where(mask)[0]))
table('faces',R[R],fid,pos,a,list(range(9))+[17,18,19])
table('owners',blade[R],j,C[j],V[j],range(9,17))
table('tip',tip[R],j,C[j],V[j],range(20))
for name in ['tip','blade','shaft','target','body']:
 m=masks[name];X=Y[:,:,m,:]
 print(name)
 for q,k in enumerate(keys):
  val=X[:,:,:,q].mean(0)
  z1,z2=val.sum(1) if q in (17,18) else np.average(val,weights=(V[j] if 9<=q<=16 else a)[m],axis=1)
  print(k,'%.7g %.7g %.3f'%(z1,z2,100*(z2/z1-1) if z1 else float("nan")))
 print('check yk min, max eWall-e, theory/e error, tau error',X[:,:,:,19].min(),abs(X[:,:,:,11]-X[:,:,:,10]).max(),abs(X[:,:,:,12]/X[:,:,:,10]-1).max(),abs(X[:,:,:,4]-X[:,:,:,5]).max())
 A1,C1=X.transpose(1,0,2,3)
 for i,h in [(1,3),(3,1)]:
  print('stress delta term',keys[i],np.average(((C1[:,:,i]-A1[:,:,i])*(C1[:,:,h]+A1[:,:,h])*500).mean(0),weights=a[m]))
 print('epsilon ratio error',abs(C1[:,:,10]/A1[:,:,10]-(C1[:,:,9]/A1[:,:,9])**1.5).max())
print('max torque errors',abs(np.array([r[3:] for r in checked])).max(0))
for group in ['A0','C0']:
 print(group,np.mean([r[2] for r in checked if r[1]==group]))
 for name in masks:print(name,np.mean([r[3:] for r in tr if r[1:3]==[group,name]],0))
# face-constant polygons for wall and original owner cell surfaces
def geometry(file,ids,ix):
 polys=[list(map(int,L[i][2:-1].split())) for i in ids]
 used,inv=np.unique(np.concatenate(polys),return_inverse=True)
 with open(file+'.vtk','w') as st:
  def line(*x):print(*x,file=st)
  line('# vtk DataFile Version 3.0\n70-75 s\nASCII\nDATASET POLYDATA')
  line('POINTS',len(used),'double');np.savetxt(st,P[used])
  line('POLYGONS',len(ids),len(inv)+len(ids));k0=0
  for p in polys:line(len(p),*inv[k0:k0+len(p)]);k0+=len(p)
  line('CELL_DATA',len(ids));fields={'ID':j[ix]}
  for q in ([4,1] if file.endswith('wall') else [9,10,14,15]):
   for suffix,data in zip(['A0','C0','delta'],[u,v,v-u]):fields[keys[q]+'_'+suffix]=data[ix,q]
  line('FIELD Data',len(fields))
  for name,data in fields.items():line(name,1,len(ids),'double');np.savetxt(st,data)
geometry('endwall',fid[tip[R]],np.where(tip[R])[0])
geometry('wall',fid[blade[R]],np.where(blade[R])[0])
mapper=np.full(N,-1);mapper[j]=np.arange(len(j))
ids=np.where(A[o]^np.r_[A[b],np.zeros(len(J),bool)])[0]
idx=mapper[np.where(A[o[ids]],o[ids],np.r_[b,-np.ones(len(J),int)][ids])]
assert min(idx)>=0
geometry('volume',ids,idx)
sel=tip[R][idx];geometry('endvolume',ids[sel],idx[sel])
def hist(g,tab,name,region=None):
 return np.array([float(x[name]) for x in csv.DictReader(open(old/g/(tab+'.csv'))) if float(x['s'])>60 and (not region or x.get('zone')==region)])
rows=[]
for key,tab,name,region in [('tipTau','monitor','tipPa',None),('tipE','regions','eps','tip'),('tipK','regions','k','tip'),('A','monitor','A',None),('C','monitor','C',None),('target','monitor','target',None)]:
 aa,cc=[hist(g,tab,name,region) for g in ['A0','C0']]
 for i,h in [(0,50),(50,100),(100,150),(100,125),(125,150)]:
  a1,c1=aa[i:h],cc[i:h];ratio=100*(c1/a1-1)
  rows.append([key,60+i/10,60+h/10,a1.mean(),c1.mean(),100*(c1.mean()/a1.mean()-1),ratio.std(),np.corrcoef(a1,c1)[0,1],*[100*len(z)*np.polyfit(np.arange(len(z)),z,1)[0]/z.mean() for z in (a1,c1)]])
save('windows','metric start end A0 C0 changePct ratioSDpp corr driftA driftC',rows)

err=abs(Y[:,:,:,12]/Y[:,:,:,10]-1)
save('exceptions','s group face owner part yK theory actual',([60+10+(i+1)/10,['A0','C0'][g],fid[h],j[h],part[h],Y[i,g,h,19],Y[i,g,h,12],Y[i,g,h,10]] for i,g,h in zip(*np.where(err>.01))))
for name in ('tip','blade'):
 m=masks[name]
 A1,C1=Y[:,:,m,:].transpose(1,0,2,3)
 ePred=A1[:,:,10]*(C1[:,:,9]/A1[:,:,9])**1.5
 print(name,'k-only predicted C0',np.average(ePred.mean(0),weights=V[j[m]]),'distance',d[m].min(),d[m].max())

import numpy as np
from pathlib import Path
import csv
D=Path(__file__).resolve().parent
def read(n):
 return np.loadtxt(D/(n+'.csv'),delimiter=',',skiprows=1)
b,l,p,q,r=map(read,['bulk','loads','power','probes','residuals'])
end=int(b[-1,0]);times=np.arange(1,end*10+1)/10
for arr in [b,l,p,q,r]:
 assert np.all(np.isfinite(arr)) and np.all(np.diff(arr[:,0])>0),arr.shape
assert np.array_equal(times,b[:,0]) and np.array_equal(times,l[:,0])
assert r[-1,0]==end and np.all(r[:,5:11].max(0)<=[1e-5,1e-5,1e-5,1e-6,1e-5,1e-5])
for t in times:
 d=D/f'{t:g}'
 for f in 'U p k epsilon nut phi Uf yPlus wallShearStress'.split():
  assert (d/f).stat().st_size>700,(t,f)
for i in range(3,end+1,3):
 for n in ['stage','reconstruct']:
  assert 'End' in (D/f'log.{n}{i}').read_text().splitlines()[-6:]
with (D/'wall.csv').open() as f:wall=list(csv.DictReader(f))
assert len(wall)==len(times)*12
for x in wall:
 assert abs(sum(float(x[k]) for k in ['lt1','from1','from30','from100','gt300'])-100)<1e-6
shared,ia,ib=np.intersect1d(l[:,0],p[:,0],return_indices=True)
err=max(abs(l[ia,5]-p[ib,3]))
print(len(shared),'matched loads, max error',err,'U error',l[:,-1].max())
assert err<1e-7 and l[:,-1].max()<1e-10
print('flux',abs(b[:,-3:]).max(0),'Co peak',r[:,1].max(),'steps',len(r),'residuals',r[:,5:11].max(0))
print('continuity',abs(r[:,2:5]).max(0))
def windows(a,lo):
 return a[(a[:,0]>lo)&(a[:,0]<=lo+.5)]
out=[]
for lo in np.arange(0,end,.5):
 u=windows(q,lo)[:,1:].reshape(-1,3,3)
 out.append([lo+.5,*windows(b,lo)[:,[1,3,5]].mean(0),windows(p,lo)[:,-1].mean(),*np.linalg.norm(u,axis=2).mean(0)])
np.savetxt(D/'windows.csv',out,delimiter=',',header='end,speed,k,epsilon,power,s1,s2,s3',comments='',fmt='%.9g')
a=np.array(out)
print(a[-4:])
print('change %',100*(a[-1,1:]/a[-2,1:]-1))
print('last',b[-1],l[-1],q[-1])

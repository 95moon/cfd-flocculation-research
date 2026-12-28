from pathlib import Path
import re,csv,numpy as np,hashlib
O=Path(__file__).resolve().parent
D=O.parents[1]/'case/v3-60-mpi16'
B=D.parent/'v3-45-mpi16'
def save(n,h,rows):
 with (O/(n+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(h.split());w.writerows(rows)
def binary(p,c=1):
 s=p.read_bytes();m=re.search(rb'\n(\d+)\n\(',s)
 a=np.frombuffer(s,'<f8',int(m[1])*c,m.end()).reshape(-1,c).squeeze()
 assert np.isfinite(a).all()
 return a
for n in ['constant','system','45']+[f'processor{i}/{p}' for i in range(16) for p in ['45','constant']]:
 for p in (B/n).rglob('*'):
  if not p.is_file() or p.name=='cellProc':continue
  q=D/p.relative_to(B)
  assert p.read_bytes().replace(b'endTime         45;',b'endTime         60;')==q.read_bytes(),p
g=np.load(B.parent/'v3-baseline/geometry.npz');V=g['V'];owner=g['owner'];nb=g['nb']
M=D/'constant/polyMesh'
P=np.fromstring((M/'points').read_text().split('\n(\n')[1].split('\n)')[0].replace('(',' ').replace(')',' '),sep=' ').reshape(-1,3)
C=np.zeros((len(V),3));cnt=np.zeros(len(V))
lines=(M/'faces').read_text().split('\n(\n')[1].split('\n)')[0].splitlines()
for size in [3,4]:
 ids=np.array([i for i,s in enumerate(lines) if int(s[0])==size])
 p=P[np.array([list(map(int,lines[l][2:-1].split())) for l in ids])]
 for a in [owner,nb]:
  mask=ids<len(a);idx=a[ids[mask]]
  np.add.at(C,idx,p[mask].sum(1));np.add.at(cnt,idx,size)
C/=cnt[:,None]
x,y,z=C.T;r=np.hypot(x,y);band=(r>.075)&(r<.085)&(abs(z-.175)<.04)
near=(r<.085)&(abs(z-.175)<.05)
tip=2*np.pi*.075
def series(f):
 return np.array([np.fromstring(l.replace('(',' ').replace(')',' '),sep=' ') for l in f.read_text().splitlines() if l and not l.startswith('#')])
f=series(D/'postProcessing/torque/45/forces.dat')
pr=series(D/'postProcessing/samples/45/U')
assert np.allclose(f[:,0],pr[:,0])
T=-f[:,9]-f[:,12]
power=np.c_[f[:,0],T,T*2*np.pi,np.linalg.norm(pr[:,1:].reshape(-1,3,3),axis=2)]
save('power','s torque power probe1 probe2 probe3',power)
s=(O/'log.run').read_text()
assert 'Create mesh for time = 45' in s and 'nProcs : 16' in s and '\nEnd\n' in s
steps=[]
for part in s.split('Starting time loop')[-1].split('Courant Number mean:')[1:]:
 t=float(re.search(r'Time = ([\d.e+-]+)s',part)[1])
 res={a:float(c) for a,b,c in re.findall(r'Solving for (\w+), Initial residual = ([^,]+), Final residual = ([^,]+),',part)}
 cont=list(map(float,re.findall(r'sum local = ([^,]+), global = ([^,]+), cumulative = (\S+)',part)[-1]))
 steps.append([t,float(part.split()[2]),*cont,*[res[k] for k in ('Ux','Uy','Uz','p','k','epsilon')]])
steps=np.array(steps)
assert steps[-1,0]==60 and np.isfinite(steps).all()
sh='Co local global cumulative Ux Uy Uz p resK resEpsilon'
save('steps','s '+sh,steps)
rows=[];hot=[];sets=[]
for i in range(450,601):
 t=i/10;d=D/f'{t:g}'
 u=binary(d/'U',3);k=binary(d/'k');e=binary(d/'epsilon');phi=binary(d/'phi')
 assert len(binary(d/'p'))==len(V) and min(k.min(),e.min())>=0
 q=[]
 for patch,count in [(b'tankWalls',12212),(b'rotorWalls',2128)]:
  a=(d/'phi').read_bytes().split(patch)[1]
  m=re.search(rb'\n(\d+)\n\(',a)
  q.extend(np.zeros(count) if re.search(rb'value\s+uniform 0;',a[:110]) else np.frombuffer(a,'<f8',count,m.end()))
 net=np.bincount(owner,np.r_[phi,q])-np.bincount(nb,phi,minlength=len(V))
 swirl=np.average(((x*u[:,1]-y*u[:,0])/r)[band],weights=V[band])
 l=(e*near).argmax();idx=np.where(near&(e>=np.percentile(e[near],99)))[0]
 hs=set(idx);sets.append(hs)
 hot.append([t,l,*C[l],e[l],len(idx),len(hs&sets[0])/len(hs|sets[0]),np.mean(r[idx]),np.mean(z[idx]),np.mean(e[idx]),np.percentile(e[near],99),len(hs&sets[max(0,len(sets)-51)])/len(hs|sets[max(0,len(sets)-51)])])
 vals=[np.average(a,weights=V) for a in (np.linalg.norm(u,axis=1),k,e)]
 if i==450:
  assert np.allclose(vals,np.loadtxt(O.parent/'v3-45-mpi16/monitor.csv',delimiter=',',skiprows=1)[-1,[6,7,8]])
  continue
 def pick(arr):return arr[(arr[:,0]>round(t-.1,1))&(arr[:,0]<=t),1:]
 rows.append([t,*pick(power).mean(0),*vals,swirl,tip-swirl,e[l],abs(sum(q)),sum(abs(net)),*abs(pick(steps)).max(0)])
head='s torque power probe1 probe2 probe3 speed k eps swirl gap peak netWall cellAbs '+sh
save('monitor',head,rows)
save('hot','s id x y z peak count Jaccard45 meanRadius meanZ hotMean p99 overlap5s',hot)
a=np.array(rows);assert np.isfinite(a).all()
stats=[]
for j,name in enumerate(head.split()[1:],1):
 prev=None
 src=power if j<=5 else a
 for lo in (45,50,55):
  ix=(src[:,0]>lo)&(src[:,0]<=lo+5);v=src[ix,j];avg=v.mean()
  trend=np.polyval(np.polyfit(src[ix,0],v,1),src[ix,0])
  stats.append([name,lo,lo+5,len(v),avg,v.std(),100*(avg/prev-1) if prev else '',500*np.polyfit(src[ix,0],v,1)[0]/avg if avg else '',v.max(),v.min(),np.ptp(v),np.std(v-trend),np.ptp(v-trend)])
  prev=avg
save('windows','metric start end n mean sd changePct driftPct max min range detrendedSD detrendedRange',stats)
print('steps',len(steps),'max',abs(steps).max(0),'flux',a[:,12:14].max(0))
print('hot',hot[::50]);print('power',power[::500]);print('overlap',[len(sets[i]&sets[i+50])/len(sets[i]|sets[i+50]) for i in (0,50,100)])
from PIL import Image,ImageDraw,ImageFont
im=Image.new('RGB',(1360,1080),'white');draw=ImageDraw.Draw(im)
try:ft=ImageFont.truetype('arial.ttf',20)
except OSError:ft=ImageFont.load_default()
for i,(j,title) in enumerate([(2,'Rotor power   W'),(1,'Torque   N m'),(6,'Mean speed   m/s'),(7,'Mean k   m2/s2'),(8,'Mean epsilon   m2/s3'),(11,'Local peak epsilon   m2/s3'),(9,'Ring swirl   m/s'),(10,'Tip minus swirl   m/s')]):
 x0=124+680*(i%2);y0=50+268*(i//2);v=a[:,j];low=v.min();span=max(v.max()-low,1e-10)
 draw.text((x0,y0-36),title,font=ft,fill='#203447')
 for t in [45,50,55,60]:
  xx=x0+34*(t-45);draw.line((xx,y0,xx,y0+175),'#aabbcc');draw.text((xx-12,y0+185),str(t)+' s',font=ft,fill='#203447')
 for h in [0,.5,1]:
  yy=y0+175*(1-h);draw.line((x0,yy,x0+510,yy),'#ccddee');draw.text((6+680*(i%2),yy-10),f'{low+span*h:.5g}',font=ft,fill='#203447')
 draw.line(list(zip(x0+34*(a[:,0]-45),y0+175*(1-(v-low)/span))),fill='#007678',width=3)
im.save(O/'curves.png')
ranks=list(csv.DictReader(open(O/'ranks.csv')))
assert sorted(int(r['rank']) for r in ranks)==list(range(16)) and len(set(r['pid'] for r in ranks))==16
usage=np.loadtxt(O/'usage.csv',delimiter=',',skiprows=1)
assert np.all(usage[:,1]==16)
print('samples',len(usage),'cpu mean',usage[:,2].mean(),'rss mean/peak',usage[:,3].mean(),usage[:,3].max(),'available min',usage[:,4].min())
print('seconds',re.findall(r'ClockTime = (\d+)',s)[-1])
print('first step',steps[0,0],'last',steps[-1,0])
print('nProcs',re.findall('nProcs : .*',s))
assert np.isclose(power[0,2],np.loadtxt(O.parent/'v3-45-mpi16/power.csv',delimiter=',',skiprows=1)[-1,2],rtol=.0001)

for j in [0,50,100]:
 h=np.array(hot[j+1:j+51]);print('hot window',j, h[:,[7,8,9,10,11,12]].mean(0),np.unique(h[:,1],return_counts=True))
for i in range(16):
 for f in 'U p k epsilon nut phi Uf'.split(): assert (D/f'processor{i}/60'/f).stat().st_size>600
assert len(power)==1501 and len(steps)==15000

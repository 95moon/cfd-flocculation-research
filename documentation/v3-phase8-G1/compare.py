from pathlib import Path
import csv,re
import numpy as np
from PIL import Image,ImageDraw,ImageFont
root=Path(__file__).resolve().parent
old=root.parent/'v3-phase7-A0-C0'
def table(p):return list(csv.DictReader(Path(p).open()))
def put(name,header,rows):
 with (root/(name+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(header.split());w.writerows(rows)
def read_forces(path):
 rows=[]
 for line in path.read_text().splitlines():
  if line and not line.startswith('#'):
   values=np.fromstring(line.replace('(',' ').replace(')',' '),sep=' ')
   rows.append([values[0],-values[9],-values[12]])
 a=np.array(rows)
 return np.c_[a,a[:,1]+a[:,2],2*np.pi*(a[:,1]+a[:,2])]
cases=[old/'A0', root]
log=(root/'log.formal').read_text(encoding='utf8')
assert 'nProcs : 16' in log and 'Create mesh for time = 60' in log and 'Time = 75s' in log and 'Finalising parallel run' in log
assert not re.search('FOAM FATAL|MPI_ABORT',log)
steps=[]
prev_dt=.001
for step in log.split('Starting time loop')[-1].split('Courant Number mean:')[1:]:
 m=re.search(r'Time = ([\d.]+)s',step)
 if not m:continue
 time=float(m[1]);co0=float(step.split()[2]);dt=float(re.search(r'deltaT = (\S+)',step)[1])
 local,g,cum=map(float,re.findall(r'sum local = ([^,]+), global = ([^,]+), cumulative = (\S+)',step)[-1])
 res={name:float(f) for name,f in re.findall(r'Solving for (\w+), Initial residual = [^,]+, Final residual = ([^,]+),',step)}
 steps.append([time,dt,co0,co0*dt/prev_dt,local,g,cum,*[res[k] for k in ['Ux','Uy','Uz','p','k','epsilon']]])
 prev_dt=dt
assert len(steps)>15000 and np.isfinite(steps).all()
put('G1-steps','s dt Co_reported_before_dt Co_rescaled local global cumulative Ux Uy Uz p k epsilon',steps)
forces=[read_forces(p) for p in [root.parents[1]/'case/v3-phase7-A0/postProcessing/torque/60/forces.dat',root.parents[1]/'case/v3-phase8-G1/postProcessing/torque/60/forces.dat']]
for g,a in zip(('G0','G1'),forces):put(g+'-torque','s pressure viscous torque power',a)
def scalar(g,file,key,subset=''):
 a=table(root/f'{g}-{file}.csv')
 return np.array([[float(r['s']),float(r[key])] for r in a if not subset or r.get('zone',r.get('surface'))==subset])
series={}
for k in ['pressure','viscous','torque','power']:series[k]=[scalar(g,'torque',k) for g in ('G0','G1')]
for subset in ('all','A','A02','A25','A510','B','C','tip'):
 for k in ('speed','k','eps','grad','strain','epsP90','epsP95','epsP99','epsMax'):
  series[subset+'_'+k]=[scalar(g,'fields',k,subset) for g in ('G0','G1')]
for subset in ('blade','tip'):
 for k in ('tauPa','tauP95','tauP99','nativeYplus'):
  series[subset+'_'+k]=[scalar(g,'wall',k,subset) for g in ('G0','G1')]
for k in ('highVolume','cx','cy','cz','peakX','peakY','peakZ','spanX','spanY','spanZ'):
 series['tip_'+k]=[scalar(g,'tip',k) for g in ('G0','G1')]
def means(a,t):
 if not np.isfinite(a[:,1]).all():
  v=a[(a[:,0]>t)&(a[:,0]<=t+5),1]
  return np.nanmean(v),np.nanstd(v),np.nan
 # Resample both grids at equal physical time intervals for force series.
 dt=.01 if len(a)>500 else .1
 x=t+np.arange(1,round(5/dt)+1)*dt
 assert a[0,0]<=x[0]+.001 and a[-1,0]>=x[-1]-.02
 y=np.interp(x,a[:,0],a[:,1])
 m=y.mean()
 return m,y.std(),100*np.polyfit(x,y,1)[0]*5/m if abs(m)>1e-12 else np.nan
out=[];windows=[]
for key,pair in series.items():
 results=[]
 for g,a in zip(('G0','G1'),pair):
  prev=None
  for t in (60,65,70):
   m,sd,drift=means(a,t)
   change=100*(m/prev-1) if prev and abs(prev)>1e-12 else np.nan
   windows.append([key,g,t,m,sd,drift,change])
   prev=m
  results.append((m,sd))
 ((a,sa),(c,sc))=results
 out.append([key,a,c,c-a,100*(c/a-1) if abs(a)>1e-12 else np.nan,sa,sc])
put('comparison','metric G0 G1 delta percent sdG0 sdG1',out)
put('windows','metric grid windowStart mean sd slopePct adjacentPct',windows)
print('G1 steps',len(steps),'max pre and rescaled Co',np.array(steps)[:,2:4].max(0),'end cumulative',steps[-1][6])
for r in out:
 if r[0] in ['torque','power','all_speed','all_k','all_eps','A_eps','A_grad','A_strain','B_eps','C_eps','tip_eps','tip_epsP90','tip_epsP95','tip_epsP99','tip_epsMax','tip_highVolume','blade_tauPa','tip_tauPa','tip_cx','tip_cy','tip_cz']:print(*r)
for key,group,t,m,sd,slope,chg in windows:
 if key in ['torque','all_speed','all_k','all_eps','A_eps','B_eps','C_eps','tip_epsP99','tip_highVolume'] and (abs(slope)>2 or abs(chg)>2):print('above 2 percent',key,group,t,slope,chg)
im=Image.new('RGB',(1440,880),'white');canvas=ImageDraw.Draw(im)
font=ImageFont.truetype('arial.ttf',20);colors=['#146477','#b43f22']
canvas.text((50,10),'G0',font=font,fill=colors[0]);canvas.text((120,10),'G1',font=font,fill=colors[1])
items=[('torque','Torque (N m)'),('all_speed','Mean speed (m/s)'),('A_eps','A mean epsilon (m2/s3)'),('tip_epsP99','Tip epsilon P99 (m2/s3)'),('tip_highVolume','Above fixed threshold (m3)'),('blade_tauPa','Blade shear stress (Pa)')]
for j,(key,title) in enumerate(items):
 pair=series[key]
 lo=min(np.nanmin(a[:,1]) for a in pair);hi=max(np.nanmax(a[:,1]) for a in pair)
 X=155+710*(j%2);Y=75+280*(j//2)
 canvas.text((X,Y-29),title,font=font,fill='#182736')
 for u in (0,.5,1):
  y=Y+180*(1-u);canvas.text((X-146,y-10),f'{lo+u*(hi-lo):.5g}',font=font,fill='#182736');canvas.line((X,y,X+510,y),fill='#d6e1e6')
 for t in (60,65,70,75):
  x=X+34*(t-60);canvas.line((x,Y,x,Y+180),fill='#d6e1e6');canvas.text((x-12,Y+185),str(t),font=font,fill='#182736')
 for a,col in zip(pair,colors):
  canvas.line(list(zip(X+34*(a[:,0]-60),Y+180*(hi-a[:,1])/max(hi-lo,1e-30))),fill=col,width=2)
im.save(root/'timeseries.png')

import numpy as np,csv
from pathlib import Path
def rows(f):return list(csv.DictReader(open(f+'.csv')))
keys='torque power speed k eps A B C target probe1 probe2 probe3 bladePa tipPa'.split()
for g in ['A0','C0']:
 print(g)
 def read(s):return rows(g+'/'+s)
 h=read('steps')
 assert len(h)==15000 and all(float(r['dt'])==.001 for r in h)
 for key in 'Co local global cumulative Ux Uy Uz p k epsilon'.split():print(key,max(abs(float(r[key])) for r in h))
 h=read('usage')
 print('rss peak, mean CPU, ranks',max(float(r['rss_MiB']) for r in h),np.mean([float(r['cpu_pct']) for r in h]),set(r['ranks'] for r in h))
 print('minYK',min(float(r['minYK']) for r in read('law')),'max law mismatch',max(float(r['maxRelativeError']) for r in read('law')))
 print('maxIDs',set(r['maxID'] for r in read('monitor')))
 for key in keys:
  a=[x for x in read('windows') if x['metric']==key]
  print(key,*['%.5g'%float(x['mean']) for x in a],*[round(max(abs(float(x[k] or 0)) for x in a),4) for k in ['change','drift']])
 out=[]
 for key in keys:
  tab=read('torque' if key in ['torque','power','probe1','probe2','probe3'] else 'monitor')
  for t in [60,65,70]:
   y=np.array([float(x[key]) for x in tab if t<float(x['s'])<=t+5])
   a=np.arange(len(y));res=y-np.polyval(np.polyfit(a,y,1),a)
   out.append([key,t,len(y),res.std(),100*res.std()/abs(y.mean())])
 with open(g+'/scatter.csv','w',newline='') as f:
  w=csv.writer(f);w.writerow('metric start samples detrendedSD relativePercent'.split());w.writerows(out)

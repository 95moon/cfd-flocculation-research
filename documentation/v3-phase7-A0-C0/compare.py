import numpy as np,csv
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont
O=Path(__file__).resolve().parent
groups=['A0','C0']
def both(f):return [np.load(O/g/(f+'.npy')) for g in groups]
def save(n,h,rows):
 with (O/(n+'.csv')).open('w',newline='') as f:
  w=csv.writer(f);w.writerow(h.split());w.writerows(rows)
v,w=[both(k)[0] for k in ['volume','area']]
a,c=both('mean');print('mean field vector L2',np.sqrt(np.average(((a[:,:3]-c[:,:3])**2).sum(1),weights=v)/np.average((a[:,:3]**2).sum(1),weights=v)))
for i in range(3,8):print(i,np.sqrt(np.average((a[:,i]-c[:,i])**2,weights=v)/np.average(a[:,i]**2,weights=v)))
a,c=both('top');print('global top overlap',sum(a&c)/sum(a|c))
a,c=both('blade')
err=c[:,:,1]/a[:,:,1]-(c[:,:,0]/a[:,:,0])**1.5
print('ratio residual',abs(err).max())
save('lawPairs','index meanKratio meanEratio meanStressA meanStressC maxResidual',zip(range(len(w)),(c[:,:,0]/a[:,:,0]).mean(0),(c[:,:,1]/a[:,:,1]).mean(0),a[:,:,2].mean(0),c[:,:,2].mean(0),abs(err).max(0)))
out=[]
for name,selector in [('regions','zone'),('walls','surface'),('torque',''),('monitor','')]:
 tables=[list(csv.DictReader(open(O/g/(name+'.csv')))) for g in groups]
 for sub in sorted(set(r.get(selector,'') for r in tables[0])):
  for key in tables[0][0]:
   if key in ['s',selector,'maxID']:continue
   a,c=[np.array([float(r[key]) for r in tab if r.get(selector,'')==sub and float(r['s'])>70]) for tab in tables]
   x,y=a.mean(),c.mean()
   out.append([name,sub,key,x,y,y-x,(y/x-1)*100 if abs(x)>1e-9 else '',a.std(),c.std(),(c-a).std()])
save('comparison','source subset metric A0 C0 delta pct sdA sdC pairedSD',out)
im=Image.new('RGB',(1440,1200),'white');d=ImageDraw.Draw(im);ft=ImageFont.truetype('arial.ttf',21)
def txt(x,y,s,color='#1c374b'):d.text((x,y),s,font=ft,fill=color)
txt(60,12,'A0    nutkWallFunction','#006d77');txt(440,12,'C0    nutUSpaldingWallFunction','#c34218');txt(1060,12,'V3    /    60 - 75 s')
for i,(key,title) in enumerate(zip(['torque','bladePa','speed','k','A','B','C','target'],['Rotor torque (N m)','Blade shear (Pa)','Mean speed (m/s)','Mean k (m2/s2)','A epsilon (m2/s3)','B epsilon (m2/s3)','C epsilon (m2/s3)','Tip cell epsilon (m2/s3)'])):
 pts=[np.array([[float(r['s']),float(r[key])] for r in csv.DictReader(open(O/g/('torque.csv' if i==0 else 'monitor.csv'))) if float(r['s'])>60]) for g in groups]
 low=min(p[:,1].min() for p in pts);hi=max(p[:,1].max() for p in pts)
 X=150+710*(i%2);Y=94+283*(i//2);txt(X,Y-37,title)
 for h in [0,.5,1]:
  y=Y+190*(1-h);txt(X-138,y-10,f'{low+h*(hi-low):.6g}');d.line((X,y,X+504,y),'#cedbe1')
 for j in range(4):
  x=X+168*j;d.line((x,Y,x,Y+190),'#d6e1e6');txt(x-16,Y+197,str(60+j*5))
 for p,col in zip(pts,['#006d77','#c34218']):d.line(list(zip(X+(p[:,0]-60)*33.6,Y+190*(hi-p[:,1])/(hi-low))),col,3)
im.save(O/'compare.png')

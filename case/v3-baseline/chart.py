from PIL import Image,ImageDraw,ImageFont
from pathlib import Path
import numpy as np
D=Path(__file__).resolve().parent
a=np.loadtxt(D/'windows.csv',skiprows=1,delimiter=',')
im=Image.new('RGB',(1640,1100),'white');d=ImageDraw.Draw(im)
def font(size):
 for n in ('arial.ttf','DejaVuSans.ttf'):
  try:return ImageFont.truetype(n,size)
  except OSError:pass
 return ImageFont.load_default()
ink='#172D45'
def label(x,y,s,size=22,c=ink):d.text((x,y),s,font=font(size),fill=c)
label(70,30,'V3   /   MRF     60 rpm     |     Flow development',42)
label(70,94,'0.5 s sample means     /     rigid lid     /     176,588 cells     /     time in seconds',24)
for idx,(title,y) in enumerate(zip(['Volume mean speed   (m/s)','Rotor input power   (W)','Volume mean k   (m2/s2)','Volume mean epsilon   (m2/s3)','Probe 1 and 2 speed   (m/s)','Probe 3 speed   (m/s)'],[a[:,1],a[:,4],a[:,2],a[:,3],a[:,5:7],a[:,7]])):
 x=145+800*(idx%2);top=220+306*(idx//2)
 label(x-70,top-54,title,27)
 high=y.max()*1.08
 for z in [0,.5,1]:
  w=top+185*(1-z);d.line((x,w,x+600,w),'#cbd7dd',2);label(x-95,w-12,f'{high*z:.3g}',20)
 for t in range(0,int(a[-1,0])+1,3):
  u=x+600*t/a[-1,0];d.line((u,top,u,top+185),'#dae4eb',1);label(u-7,top+195,str(t))
 for col,c in zip(y.reshape(len(a),-1).T,['#067978','#c44923']):
  d.line(list(zip(x+600*a[:,0]/a[-1,0],top+185*(1-col/high))),c,5)
 if idx==4:label(x+410,top-50,'1',26,'#067978');label(x+450,top-50,'2',26,'#c44923')
im.save(D/'summary.png')

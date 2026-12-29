"""Render identical physical cuts through the three native polyMeshes."""
import gc
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw,ImageFont
from mesh import ROOT,PROJECT,load,faces_vertices

folder=ROOT/'figures'
folder.mkdir(exist_ok=True)
font=ImageFont.truetype('arial.ttf',21)
small=ImageFont.truetype('arial.ttf',16)
specs=[
 ('tip-lower','Lower tip and adjacent fluid','x = 0.37 mm',0,.00037,(-.084,-.067,.127,.143),('y','z')),
 ('tip-upper','Upper tip and adjacent fluid','x = 0.37 mm',0,.00037,(-.084,-.067,.207,.223),('y','z')),
 ('blade-sides','Tip and blade side collars','z = 175 mm',2,.175,(-.008,.008,-.084,-.044),('x','y')),
 ('outflow','Discharge ring and MRF transition','z = 175 mm',2,.175,(-.028,.028,-.124,-.069),('x','y')),
]
images={}
for name,title,cut,*rest in specs:
    image=Image.new('RGB',(1500,580),'white')
    draw=ImageDraw.Draw(image)
    draw.text((32,16),title+'   |   '+cut,font=font,fill='#122b39')
    draw.text((32,550),'Axes in mm. Thin lines are native mesh faces on the cut. Blank blade regions are solid.',font=small,fill='#374a59')
    images[name]=(image,draw)

def segments(m,axis,plane,bounds):
    F=m['F'];S=m['S'];P=m['P']
    axes=[i for i in range(3) if i!=axis]
    lo,hi,bottom,top=bounds
    near=(F[:,axes[0]]>=lo-.012)&(F[:,axes[0]]<=hi+.012)&(F[:,axes[1]]>=bottom-.012)&(F[:,axes[1]]<=top+.012)
    interface=set(m['interface'])
    if axis==2:
        z=np.unique(np.round(P[:,2],11))
        lower=z[np.searchsorted(z,plane,side='right')-1]
        sel=np.flatnonzero(near&np.isclose(F[:,2],lower,atol=1e-9)&(abs(S[:,2])>0))
        for f,idx in zip(sel,faces_vertices(m,sel)):
            q=P[idx][:,:2]
            for a,b in zip(q,np.roll(q,-1,axis=0)):
                radius=np.linalg.norm([a,b],axis=1)
                yield a,b,bool(np.all(np.abs(radius-.085)<1e-8))
    else:
        sel=np.flatnonzero(near&(abs(F[:,axis]-plane)<.012))
        for f,idx in zip(sel,faces_vertices(m,sel)):
            p=P[idx]
            if not (p[:,axis].min()<plane<p[:,axis].max()):
                continue
            points=[]
            for a,b in zip(p,np.roll(p,-1,axis=0)):
                if (a[axis]<plane)!=(b[axis]<plane):
                    q=a+(b-a)*((plane-a[axis])/(b[axis]-a[axis]))
                    points.append(q[axes])
            if len(points)==2:
                yield *points,f in interface

def render(m,n,label):
    for name,_,_,axis,plane,bounds,axes in specs:
        image,draw=images[name]
        left=40+n*490; top=70
        lo,hi,bot,high=bounds
        scale=min(430/(hi-lo),440/(high-bot))
        width=(hi-lo)*scale
        height=(high-bot)*scale
        dx=left+(430-width)/2
        dy=top+(440-height)/2
        tile=Image.new('RGB',(round(width)+2,round(height)+2),'#f9fbfc')
        td=ImageDraw.Draw(tile)
        pos=lambda p:((p[0]-lo)*scale,(high-p[1])*scale)
        for a,b,marked in segments(m,axis,plane,bounds):
            td.line([pos(a),pos(b)],fill='#b6612c' if marked else '#4f6878',width=2 if marked else 1)
        image.paste(tile,(round(dx),round(dy)))
        draw.rectangle((dx,dy,dx+width,dy+height),outline='#8095a3')
        draw.text((left+8,48),label,font=font,fill='#122b39')
        draw.text((dx,dy+height+6),f'{axes[0]} {lo*1000:g} to {hi*1000:g}',font=small,fill='#263746')
        draw.text((dx+4,dy+4),f'{axes[1]} {bot*1000:g} to {high*1000:g}',font=small,fill='#263746')

for n,(label,folder_name,size) in enumerate([
    ('G0','v3-phase7-A0',176588),('G1','v3-phase8-G1',346332),('G2','v3-phase8-G2',None)]):
    mesh=load(PROJECT/'case'/folder_name,size)
    render(mesh,n,label)
    del mesh
    gc.collect()
for name,(image,_) in images.items():
    image.save(folder/f'{name}.png')

"""Same physical masks, quadrature and statistics for the two grids."""
from pathlib import Path
import csv,json,re,sys
import numpy as np
root=Path(__file__).resolve().parent
project=root.parents[1]
level=sys.argv[1]
assert level in ('G0','G1')
old=root.parent/'v3-phase7-A0-C0'
D=Path(sys.argv[2]) if len(sys.argv)>2 else project/'case'/('v3-phase7-A0' if level=='G0' else 'v3-phase8-G1')
start=int(sys.argv[3]) if len(sys.argv)>3 else 601
stop=int(sys.argv[4]) if len(sys.argv)>4 else 750
base=(old/'analyze.py').read_text().split('target=')[0]
N=176588 if level=='G0' else 346332
wallcount=int(re.search(r'tankWalls\s*\{[^}]*nFaces\s+(\d+)',(D/'constant/polyMesh/boundary').read_text(),re.S)[1])
base=base.replace("group=sys.argv[1]","group='A0'").replace("D=O.parents[1]/('case/v3-phase7-'+group)","").replace("Path(__file__).resolve().parent","old").replace('N=176588',f'N={N}').replace('12212',str(wallcount))
base=re.sub(r'^zone=.*$',lambda _:r"zone=np.fromstring(re.search(r'rotor\s*\{[^}]*cellLabels\s+(?:List<label>\s*)?\d+\s*\(([^)]*)\)',(M/'cellZones').read_text())[1],int,sep=' ')",base,flags=re.M)
exec(base)
O=root
rectangles=[(.01,.075,-.002,.002),(-.075,-.01,-.002,.002),(-.002,.002,.01,.075),(-.002,.002,-.075,-.01)]
def box_distance(p,lo,hi):
    return length(np.maximum(np.maximum(np.array(lo)-p,p-np.array(hi)),0))
from quadrature import overlap
def region_flags(points):
    xx,yy,zz=points.T
    rr=np.hypot(xx,yy)
    wb=np.minimum.reduce([box_distance(points,(x0,y0,.135),(x1,y1,.215)) for x0,x1,y0,y1 in rectangles])
    wt=np.minimum(np.minimum(.15-abs(xx),.15-abs(yy)),np.minimum(zz,.35-zz))
    ws=np.hypot(np.maximum(rr-.005,0),np.maximum(.10-zz,0))
    clear=np.minimum(np.minimum(wb,wt),ws)
    return dict(all=np.ones(len(rr),bool),A=wb<.01,A02=wb<.002,A25=(wb>=.002)&(wb<.005),A510=(wb>=.005)&(wb<.01),
                B=(rr>=.075)&(rr<.12)&(abs(zz-.175)<.04)&(clear>=.002),
                C=(rr>.115)&(abs(zz-.175)>=.04)&(clear>=.002),
                tip=(rr>=.073)&(rr<=.088)&(abs(zz-.175)<=.052))
cache=root/f'{level}-overlap.npz'
if cache.exists():
    fractions=dict(np.load(cache))
else:
    fractions=overlap(P,F,S,C,o,b,[list(map(int,l[2:-1].split())) for l in L],region_flags)
    np.savez_compressed(cache,**fractions)
weights={name:V*frac for name,frac in fractions.items()}
masks={name:weight>0 for name,weight in weights.items()}
def wmean(q,m,weight):
    return np.average(q[m],weights=weight[m],axis=0)
threshold_path=root/'tip-threshold.txt'
# Fixed G0 70–75 s volume-time P90, computed once from G0.
if level=='G0' and not threshold_path.exists():
    values=np.concatenate([raw('epsilon',t=f'{it/10:g}')[masks['tip']] for it in range(701,751)])
    threshold_path.write_text(str(quant(values,np.tile(weights['tip'][masks['tip']],50),[.90])[0])+'\n')
threshold=float(threshold_path.read_text())
data=[]
hot=[]
tau_rows=[]
mean=0
for it in range(start,stop+1):
    stamp=f'{it/10:g}'
    U=raw('U',3); eps=raw('epsilon'); k=raw('k')
    assert np.isfinite(np.c_[U,eps,k]).all() and eps.min()>0 and k.min()>0
    faceU=np.vstack([raw('Uf',3),np.zeros((tank.sum(),3)),raw('U',3,'rotorWalls')])
    grad=np.stack([net(a*b)/V for a in faceU.T for b in S.T],1).reshape(N,3,3)
    fields=np.c_[length(U),k,eps,length(grad.reshape(N,9)),length((grad+grad.transpose(0,2,1)).reshape(N,9))/np.sqrt(2)]
    for name,m in masks.items():
        data.append([it/10,name,m.sum(),weights[name][m].sum(),*wmean(fields,m,weights[name]),*quant(eps[m],weights[name][m],[.9,.95,.99]),eps[m].max()])
    m=masks['tip']; q=m&(eps>threshold)
    peak=np.flatnonzero(m)[eps[m].argmax()]
    hot.append([it/10,threshold,weights["tip"][q].sum(),*(wmean(C,q,weights["tip"]) if q.any() else [np.nan]*3),*C[peak],eps[peak],*(np.ptp(C[q],axis=0) if q.any() else [0]*3)])
    t=raw('wallShearStress',3,'rotorWalls'); n=normal[~tank]
    tau=1000*length(t-n*np.sum(t*n,axis=1)[:,None])
    for name,m in [('blade',blade[~tank]),('tip',tip[~tank])]:
        a=W[~tank][m]
        yplus=raw('yPlus',t=stamp,key='rotorWalls')[m]
        tau_rows.append([it/10,name,np.average(tau[m],weights=a),*quant(tau[m],a,[.95,.99]),np.average(yplus,weights=a)])
    if it>=701:mean=mean+np.c_[U,fields]/50
    if it==750:
        np.save(root/f'{level}-centres.npy',C)
        np.save(root/f'{level}-volume.npy',V)
        np.save(root/f'{level}-75.npy',np.c_[U,fields])
if stop==750 and start<=701:np.save(root/f'{level}-mean.npy',mean)
tag=level if start==601 and stop==750 else f'{level}-{start}-{stop}'
save(tag+'-fields','s zone n volume speed k eps grad strain epsP90 epsP95 epsP99 epsMax',data)
save(tag+'-tip','s threshold highVolume cx cy cz peakX peakY peakZ peakEps spanX spanY spanZ',hot)
save(tag+'-wall','s surface tauPa tauP95 tauP99 nativeYplus',tau_rows)

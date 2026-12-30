from pathlib import Path
import sys,csv,gc
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent; docs=root.parent
sys.path.insert(0,str(docs/'v3-phase8-G2'))
from mesh import load
nu=1.004e-6; threshold=0.04773475878468852
cases={'G0':('v3-phase7-A0',176588),'G1':('v3-phase8-G1',346332),'G2':('v3-phase8-G2-final',750044)}
rows=[]
for grid,(case,n) in cases.items():
 print('Processing',grid,flush=True)
 m=load(docs.parent/'case'/case,n)
 d=docs/('v3-phase8-G2-final' if grid=='G2' else 'v3-phase8-G1')
 frac=dict(np.load(d/(grid+'-overlap.npz')))
 vol=np.load(docs/'v3-phase8-G2-final'/(grid+'-volume.npy'))
 ws={z:vol*frac[z] for z in ('all','A','B','C','tip')}
 tot={z:np.zeros(4) for z in ws}
 with (docs/'v3-phase8-G2-final'/(grid+'-701-750-fields.csv')).open(newline='') as f:
  stats=list(csv.DictReader(f))
 for i in range(701,751):
  e=m['raw']('epsilon',t=f'{i/10:g}')
  if not (np.isfinite(e).all() and (e>0).all()): raise ValueError('epsilon invalid')
  g=np.sqrt(e/nu); eta=(nu**3/e)**.25
  for z,w in ws.items():
   v=w.sum(); tot[z]+=np.array([np.dot(w,g)/v,np.dot(w,eta)/v,np.dot(w,e>threshold),np.dot(w,e)/v])/50
 for z,w in ws.items():
  s=[x for x in stats if x['zone']==z]; assert len(s)==50
  p95=np.mean([float(x['epsP95']) for x in s]); p99=np.mean([float(x['epsP99']) for x in s]); pmax=np.mean([float(x['epsMax']) for x in s]); absolute=max(float(x['epsMax']) for x in s)
  gmean,etamean,high,eps=tot[z]; assert abs(eps-np.mean([float(x['eps']) for x in s]))<1e-10
  rows.append(dict(grid=grid,region=z,frames=50,volume_m3=w.sum(),epsilon_mean=eps,G_from_epsilon_mean=np.sqrt(eps/nu),eta_from_epsilon_mean_um=(nu**3/eps)**.25*1e6,G_field_mean=gmean,eta_field_mean_um=etamean*1e6,epsilon_P95_frame_mean=p95,epsilon_P99_frame_mean=p99,epsilon_max_frame_mean=pmax,epsilon_window_max=absolute,G_from_epsilon_P95=np.sqrt(p95/nu),G_from_epsilon_P99=np.sqrt(p99/nu),G_from_epsilon_window_max=np.sqrt(absolute/nu),eta_from_epsilon_P95_um=(nu**3/p95)**.25*1e6,eta_from_epsilon_P99_um=(nu**3/p99)**.25*1e6,eta_from_epsilon_window_max_um=(nu**3/absolute)**.25*1e6,threshold_epsilon=threshold,threshold_volume_mean_m3=high,threshold_volume_fraction_pct=high/w.sum()*100,example_d500_over_eta_from_mean_epsilon=500/((nu**3/eps)**.25*1e6)))
 # Native cell centres and actual 75 s reconstructed field; narrow slice displayed as cell-centre points.
 centers=np.load(docs/'v3-phase8-G2-final'/(grid+'-centres.npy')); field=np.load(docs/'v3-phase8-G2-final'/(grid+'-75.npy')); zplane=centers[np.argmin(np.abs(centers[:,2]-.175)),2]; sel=np.abs(centers[:,2]-zplane)<1e-7
 np.savez_compressed(root/(grid+'-slice-data.npz'),x=centers[sel,0],y=centers[sel,1],epsilon=field[sel,5],zplane=zplane)
 del m,frac,ws,tot,vol,centers,field;gc.collect()
with (root/'risk-metrics.csv').open('w',newline='',encoding='utf-8-sig') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
fig,axes=plt.subplots(2,3,figsize=(12,8),constrained_layout=True)
for col,grid in enumerate(cases):
 q=np.load(root/(grid+'-slice-data.npz')); e=q['epsilon']
 for row,(value,title,vmin,vmax) in enumerate([((nu**3/e)**.25*1e6,'Modelled Kolmogorov scale η (µm)',30,200),(np.sqrt(e/nu),'ε-derived G (s⁻¹)',0,500)]):
  ax=axes[row,col];h=ax.scatter(q['x']*1000,q['y']*1000,c=value,s=1,cmap='viridis' if row==0 else 'magma',vmin=vmin,vmax=vmax,rasterized=True);ax.set_aspect('equal');ax.set_xlim(-150,150);ax.set_ylim(-150,150);ax.set_title(grid+' · 75 s · z=%.2f mm'%(q['zplane']*1000));ax.set_xlabel('x (mm)');ax.set_ylabel('y (mm)');fig.colorbar(h,ax=ax,label=title)
fig.suptitle('Native cell centres at the nearest layer to z = 175 mm; layers differ across grids',fontsize=10)
fig.savefig(root/'figures'/'three-grid-midplane-75s.png',dpi=190);plt.close(fig)
print('Finished',flush=True)

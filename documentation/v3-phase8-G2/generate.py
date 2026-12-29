"""G2 planar collars and symmetric 85-layer extrusion, based on the G1 exporter."""
from pathlib import Path
import sys
base=Path(__file__).resolve().parents[1]/'v3-phase8-G1'/'generate.py'
source=base.read_text(encoding='utf8')
start=source.index("geo+='parts[]=")
stop=source.index("(R/'cross_section.geo')",start)
source=source[:start]+r"""
tip_widths=np.array([.65,.79,.96,1.16,1.40])*1e-3
tip_edges=.075+np.r_[0,np.cumsum(tip_widths)]
side_edges=.002+np.r_[0,np.cumsum([.92e-3,1.12e-3,1.36e-3])]
strips=[]
for axis in (0,1):
 for sign in (-1,1):
  for l,h in zip(tip_edges,tip_edges[1:]):
   l,h=sorted((sign*l,sign*h))
   rect=(l,-.002,h-l,.004) if axis==0 else (-.002,l,.004,h-l)
   strips.append((rect,'tip',axis))
  lo,hi=sorted((sign*.010,sign*.075))
  for side in (-1,1):
   for l,h in zip(side_edges,side_edges[1:]):
    l,h=sorted((side*l,side*h))
    rect=(lo,l,hi-lo,h-l) if axis==0 else (l,lo,h-l,hi-lo)
    strips.append((rect,'side',axis))
  for side in (-1,1):
   for a,b in zip(tip_edges,tip_edges[1:]):
    u,v=sorted((sign*a,sign*b))
    for c,d in zip(side_edges,side_edges[1:]):
     l,h=sorted((side*c,side*d))
     rect=(u,l,v-u,h-l) if axis==0 else (l,u,h-l,v-u)
     strips.append((rect,'corner',axis))
for t,(rect,_,_) in enumerate(strips,16):
 geo+=f'Rectangle({t})={{{rect[0]:.12g},{rect[1]:.12g},0,{rect[2]:.12g},{rect[3]:.12g}}};\n'
geo+=f'parts[]=BooleanFragments{{Surface{{1:9}};Delete;}}{{Surface{{10:{15+len(strips)}}};Delete;}};\n'
"""+source[stop:]
source=source.replace("classes={};outer=[]","classes={};outer=[];collars={}")
source=source.replace(" classes[s]=cl",""" for (rx,ry,dx,dy),kind,axis in strips:
  if abs(cx-(rx+dx/2))<1e-8 and abs(cy-(ry+dy/2))<1e-8:
   assert abs(a-dx*dy)<1e-10
   collars[s]=(kind,axis)
   break
 classes[s]=cl""")
start=source.index('gmsh.model.mesh.setSize(')
stop=source.index('gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary"',start)
source=source[:start]+"""
assert len(collars)==len(strips),(len(collars),len(strips))
curve_counts={}
for s,(kind,axis) in collars.items():
 for _,e in gmsh.model.getBoundary([(2,s)],oriented=False):
  x0,y0,_,x1,y1,_=gmsh.model.getBoundingBox(1,e)
  direction=int((y1-y0)>(x1-x0))
  count=1 if kind=='corner' else ((4 if direction!=axis else 1) if kind=='tip' else (38 if direction==axis else 1))
  assert e not in curve_counts or curve_counts[e]==count
  curve_counts[e]=count
  gmsh.model.mesh.setTransfiniteCurve(e,count+1)
 gmsh.model.mesh.setTransfiniteSurface(s)
 gmsh.model.mesh.setRecombine(2,s)
gmsh.model.mesh.setSize(gmsh.model.getEntities(0),.0055)
interface_curves=[]
gap_curves=[]
tip_curves=[]
for _,e in gmsh.model.getEntities(1):
 box=gmsh.model.getBoundingBox(1,e)
 bounds=np.max(np.abs(np.array([box[:2],box[3:5]])),axis=0)
 if np.max(bounds)<.011 and e not in curve_counts:
  gap_curves.append(e)
 if max(bounds)>.0749 and max(bounds)<.0801:
  tip_curves.append(e)
 lo,hi=gmsh.model.getParametrizationBounds(1,e)
 xy=gmsh.model.getValue(1,e,np.linspace(lo[0],hi[0],5)).reshape(-1,3)[:,:2]
 if np.all(np.abs(np.linalg.norm(xy,axis=1)-.005)<1e-6):
  gmsh.model.mesh.setTransfiniteCurve(e,17)
 if np.all(np.abs(np.linalg.norm(xy,axis=1)-.085)<1e-6):
  interface_curves.append(e)
  gmsh.model.mesh.setTransfiniteCurve(e,99)
field=gmsh.model.mesh.field
def threshold(edges,h,d0,d1):
 if not edges:
  raise RuntimeError('Missing source curves')
 distance=field.add('Distance')
 field.setNumbers(distance,'CurvesList',edges)
 field.setNumber(distance,'Sampling',60)
 index=field.add('Threshold')
 for key,value in {'InField':distance,'SizeMin':h,'SizeMax':.0055,'DistMin':d0,'DistMax':d1}.items():
  field.setNumber(index,key,value)
 return index
minimum=field.add('Min')
field.setNumbers(minimum,'FieldsList',[
 threshold(gap_curves,.00105,.0015,.006),
 threshold(tip_curves,.0018,.0005,.006),
 threshold(interface_curves,float(sys.argv[sys.argv.index('--ring')+1]) if '--ring' in sys.argv else .00405,.004,.026),
])
field.setAsBackgroundMesh(minimum)
"""+source[stop:]
source=source.replace('round(L/.010)','round(L/.008)')
source=source.replace('gmsh.model.mesh.generate(2)',"gmsh.option.setNumber('Mesh.RandomSeed',1)\ngmsh.option.setNumber('Mesh.Smoothing',int(sys.argv[sys.argv.index('--smooth')+1]) if '--smooth' in sys.argv else 6)\ngmsh.model.mesh.generate(2)")
start=source.index('breaks=[0,.10,.135')
stop=source.index('nodekeys=',start)
source=source[:start]+"""ladder=np.array([1.60,1.90,2.25,2.70,3.20,3.80])
wall_ladder=np.array([1.8,2.15,2.55,3.05,3.65,4.35,5.2,6.2,7.4])
interface_ladder=np.array([5.55,4.65])
wall_to_interface=np.r_[wall_ladder[:-2],np.repeat((100-wall_ladder[:-2].sum()-interface_ladder.sum())/12,12),interface_ladder]
outer_steps=wall_to_interface[::-1]
middle_steps=np.r_[ladder,np.repeat(49.1/11,11),ladder[::-1]]
rotor_edge_steps=np.r_[ladder,[4.40,4.80,5.10,5.25]]
steps=np.r_[outer_steps[::-1],rotor_edge_steps[::-1],middle_steps,rotor_edge_steps,outer_steps]
zs=(np.round(np.r_[0,np.cumsum(steps)],9)/1000).tolist()
assert len(steps)==85 and zs[-1]==.35
assert all(boundary in zs for boundary in (.10,.135,.215,.25))
"""+source[stop:]
source=source.replace('vols=[];facebook={}',"""estimated=sum(present(cl,(lo+hi)/2) for lo,hi in zip(zs,zs[1:]) for _,_,cl,_ in cells)
print(f'{len(cells)} planar cells; {estimated} active volume cells; {len(steps)} layers',flush=True)
if '--planar-only' in sys.argv:
 arc={}
 for _,ns,_,_ in cells:
  xy=np.array([coords[n][:2] for n in ns])
  area=abs(xy[:,0]@np.roll(xy[:,1],-1)-xy[:,1]@np.roll(xy[:,0],-1))/2
  for a,b in zip(ns,ns[1:]+ns[:1]):
   if all(abs(np.linalg.norm(coords[n][:2])-.085)<1e-8 for n in (a,b)):
    arc.setdefault(tuple(sorted((a,b))),[]).append(area)
 ratios=[(max(v)/min(v))**(1/3) for v in arc.values() if len(v)==2]
 print('Cylindrical planar paired edges',len(ratios),'max cube-root ratio',max(ratios),flush=True)
 sys.exit(0)
assert 600000<=estimated<=800000,estimated
vols=[];facebook={}""")
source=source.replace('regenerate with ../build_full_hybrid.py','regenerate with documentation/v3-phase8-G2/generate.py')
exec(compile(source,str(base),'exec'))

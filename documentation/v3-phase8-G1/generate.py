"""Conformal layered mesh from a shared Gmsh planar partition. SI units."""
from pathlib import Path
import sys, gmsh, numpy as np, json, collections, math, shutil
R=Path(sys.argv[1]).resolve(); R.mkdir()
geo='''SetFactory("OpenCASCADE");
// Shared x-y partition; lengths in metres. Extrusion performed by build_full_hybrid.py.
'''
tag=1
for i,(x,dx) in enumerate([(-.15,.03),(-.12,.24),(.12,.03)]):
 for j,(y,dy) in enumerate([(-.15,.03),(-.12,.24),(.12,.03)]):
  geo+=f'Rectangle({tag})={{{x},{y},0,{dx},{dy}}};\n';tag+=1
geo+='Disk(10)={0,0,0,0.085,0.085};\nDisk(11)={0,0,0,0.005,0.005};\n'
rects=[(.010,-.002,.065,.004),(-.075,-.002,.065,.004),(-.002,.010,.004,.065),(-.002,-.075,.004,.065)]
for t,rect in enumerate(rects,12):geo+=f'Rectangle({t})={{{rect[0]},{rect[1]},0,{rect[2]},{rect[3]}}};\n'
geo+='parts[]=BooleanFragments{Surface{1:9};Delete;}{Surface{10:15};Delete;};\n'
(R/'cross_section.geo').write_text(geo)
gmsh.initialize();gmsh.option.setNumber('General.Terminal',1);gmsh.open(str(R/'cross_section.geo'));gmsh.logger.start()
surfaces=gmsh.model.getEntities(2);classes={};outer=[]
for _,s in surfaces:
 bb=gmsh.model.getBoundingBox(2,s);cx,cy,_=gmsh.model.occ.getCenterOfMass(2,s);a=gmsh.model.occ.getMass(2,s)
 if abs(a-math.pi*.005**2)<1e-9:cl='shaft'
 elif abs(a-.065*.004)<1e-9:cl='blade'
 elif max(abs(bb[0]),abs(bb[1]),abs(bb[3]),abs(bb[4]))<.08501:cl='rotor_fluid'
 else:cl='outer_fluid'
 classes[s]=cl
 if max(abs(bb[0]),abs(bb[1]),abs(bb[3]),abs(bb[4]))>.149:
  curves=[t for d,t in gmsh.model.getBoundary([(2,s)],oriented=False) if d==1]
  if len(curves)==4:outer.append(s)
# Same counts on shared straight edges; curved surfaces remain triangulated.
for s in outer:
 for d,e in gmsh.model.getBoundary([(2,s)],oriented=False):
  if d!=1:continue
  L=gmsh.model.occ.getMass(1,e);gmsh.model.mesh.setTransfiniteCurve(e,max(2,round(L/.010)+1))
 gmsh.model.mesh.setTransfiniteSurface(s);gmsh.model.mesh.setRecombine(2,s)
gmsh.model.mesh.setSize(gmsh.model.getEntities(0),.0055)
# Refine independently of the outer shell, around blade faces, tip and shaft.
curves=[]
for _, edge in gmsh.model.getEntities(1):
    box=gmsh.model.getBoundingBox(1,edge)
    if max(abs(box[0]),abs(box[1]),abs(box[3]),abs(box[4])) < .076:
        curves.append(edge)
assert curves
field=gmsh.model.mesh.field
distance=field.add("Distance")
field.setNumbers(distance,"CurvesList",curves)
field.setNumber(distance,"Sampling",60)
near=field.add("Threshold")
for key,value in {"InField":distance,"SizeMin":.0031,"SizeMax":.0055,"DistMin":.002,"DistMax":.007}.items():
    field.setNumber(near,key,value)
field.setAsBackgroundMesh(near)
gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary",0)
gmsh.option.setNumber('Mesh.MeshSizeFromCurvature',16)
gmsh.option.setNumber('Mesh.Algorithm',6)
gmsh.option.setNumber('Mesh.MshFileVersion',2.2)
gmsh.model.mesh.generate(2)
nt,xyz,_=gmsh.model.mesh.getNodes();coords={int(n):np.array(x) for n,x in zip(nt,np.array(xyz).reshape(-1,3))}
cells=[]
for _,s in surfaces:
 types,ids,nodes=gmsh.model.mesh.getElements(2,s)
 for typ,ns in zip(types,nodes):
  if typ not in (2,3):raise RuntimeError('Unexpected surface element')
  for ns0 in np.array(ns).reshape(-1,3 if typ==2 else 4):cells.append((typ,list(map(int,ns0)),classes[s],s))
gmsh.write(str(R/'planar.msh'));(R/'log.gmsh').write_text('\n'.join(gmsh.logger.get()));gmsh.finalize()
# All layers share precisely the same node identities; no coincident interfaces.
breaks=[0,.10,.135,.215,.25,.35];zs=[0.]
for lo,hi in zip(breaks,breaks[1:]):
 count=math.ceil(round((hi-lo)/(.005 if abs(lo-.135)<1e-8 else .006),9));zs.extend(np.linspace(lo,hi,count+1)[1:].tolist())
nodekeys=sorted(coords);N=len(nodekeys);index={n:i+1 for i,n in enumerate(nodekeys)}
def node(n,k):return k*N+index[n]
def present(cl,z):return not(cl=='shaft' and z>=.10 or cl=='blade' and .135<=z<.215)
vols=[];facebook={};counts=collections.Counter();geom={};vid=0
for k,(z0,z1) in enumerate(zip(zs,zs[1:])):
 z=(z0+z1)/2
 for typ,ns,cl,s in cells:
  if not present(cl,z):continue
  # Enforce CCW polygon.
  xy=np.array([coords[n][:2] for n in ns]);area=sum(xy[i,0]*xy[(i+1)%len(ns),1]-xy[(i+1)%len(ns),0]*xy[i,1] for i in range(len(ns)))
  if area<0:ns=ns[::-1]
  b=[node(n,k) for n in ns];t=[node(n,k+1) for n in ns];vs=b+t
  # Circle is a Gmsh partition; label based on polygon's parent, not centroid.
  inrot=cl in ('rotor_fluid','blade','shaft') and .10<z<.25
  phys=1 if inrot else 2;vt=6 if typ==2 else 5;vid+=1;vols.append((vt,phys,s,vs));counts[(vt,phys)]+=1
  fs=[b[::-1],t]+[[b[i],b[(i+1)%len(b)],t[(i+1)%len(b)],t[i]] for i in range(len(b))]
  for f in fs:
   key=tuple(sorted(f))
   if key in facebook:facebook[key]=None
   else:facebook[key]=f
# Export only referenced nodes, preserving identity across interfaces.
used=set(n for _,_,_,ns in vols for n in ns)
allcoords={node(n,k):(coords[n][0],coords[n][1],z) for k,z in enumerate(zs) for n in nodekeys}
boundary=[]
for f in facebook.values():
 if f is None:continue
 q=np.array([allcoords[n] for n in f]);iswall=any(np.all(np.abs(q[:,d]-v)<1e-9) for d,lim in enumerate([[-.15,.15],[-.15,.15],[0,.35]]) for v in lim)
 boundary.append((2 if len(f)==3 else 3,3 if iswall else 4,f))
with (R/'full_hybrid.msh').open('w') as f:
 f.write('$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$PhysicalNames\n4\n3 1 "rotor"\n3 2 "fluid"\n2 3 "tankWalls"\n2 4 "rotorWalls"\n$EndPhysicalNames\n')
 f.write('$Nodes\n%d\n'%len(used))
 for n in sorted(used):f.write(str(n)+' '+' '.join('%.16g'%a for a in allcoords[n])+'\n')
 f.write('$EndNodes\n$Elements\n%d\n'%(len(vols)+len(boundary)));eid=0
 for typ,phys,ns in boundary:
  eid+=1;f.write(f'{eid} {typ} 2 {phys} {phys} '+' '.join(map(str,ns))+'\n')
 for typ,phys,s,ns in vols:
  eid+=1;f.write(f'{eid} {typ} 2 {phys} {100+s} '+' '.join(map(str,ns))+'\n')
 f.write('$EndElements\n')
(R/'full_hybrid.geo').write_text('// Full layered mesh; regenerate with ../build_full_hybrid.py\nMerge "full_hybrid.msh";\n')
(R/'generation.json').write_text(json.dumps(dict(nodes=len(used),cells=len(vols),layers=len(zs)-1,counts={str(k):v for k,v in counts.items()},surface_classes=classes,structured_shell_surfaces=outer),indent=2))

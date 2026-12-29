from pathlib import Path
import hashlib
root=Path(__file__).resolve().parent
old=root.parent/'v3-phase7-A0-C0'
source=(old/'analyze.py').read_text()
exec(source[:source.index('target=')].replace("Path(__file__).resolve().parent","old").replace("'case/v3-phase7-'+group","'case/v3-60-mpi16'").replace("group=sys.argv[1]","group='A0'"))
O=root
hybrid=root.parents[1]/'case/mixing-tank-v3-mesh-repair/full_hybrid_v1/constant/polyMesh'
mesh_names=['points','faces','owner','neighbour','boundary','cellZones']
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
save('mesh-hashes','file frozen originalHybrid A0 C0',([n,digest(M/n),digest(hybrid/n),*[digest(root.parents[1]/'case'/f'v3-phase7-{g}'/'constant/polyMesh'/n) for g in ['A0','C0']]] for n in mesh_names))
h=np.cbrt(V)
sz=np.unique(np.round(P[:,2],12))
steps=np.diff(sz)
save('vertical-layers','layer z0 z1 dz ratioToPrevious',([i,z0,z1,dz,dz/steps[i-1] if i else ''] for i,(z0,z1,dz) in enumerate(zip(sz[:-1],sz[1:],steps))))
verts=[set() for _ in range(N)]
faceverts=[list(map(int,l[2:-1].split())) for l in L]
for f,owner in enumerate(o):
 verts[owner].update(faceverts[f])
 if f<I:verts[b[f]].update(faceverts[f])
nverts=np.array([len(v) for v in verts])
bbox=np.array([np.ptp(P[list(v)],axis=0) for v in verts])
extent=bbox.max(1)/bbox.min(1)
align=np.sum((2*np.pi*np.c_[-fc[:,1],fc[:,0],np.zeros(len(J))])*normal,axis=1)
wall_motion=2*np.pi*length(fc[:,:2])
leading=blade&(align<-.8*wall_motion);trailing=blade&(align>.8*wall_motion)
joint=blade&(length(fc[:,:2])<.018)
iface_cells=cells(np.r_[o[interface],b[interface]])
regions={**zones,'leading':cells(J[leading]),'trailing':cells(J[trailing]),'innerBlade':cells(J[joint]),'interface':iface_cells}
delta=C[b]-C[o[:I]]
cos=np.sum(delta*S[:I],axis=1)/(length(delta)*length(S[:I]))
angle=np.degrees(np.arccos(np.clip(cos,-1,1)))
# Normal-plane line intersection and offset normalized by local equivalent scale.
normal_i=S[:I]/length(S[:I])[:,None]
q=np.sum((F[:I]-C[o[:I]])*normal_i,axis=1)/np.sum(delta*normal_i,axis=1)
intersection=C[o[:I]]+q[:,None]*delta
skew_proxy=length(F[:I]-intersection)/((h[o[:I]]+h[b])/2)
ratio=np.maximum(h[b]/h[o[:I]],h[o[:I]]/h[b])
def stats(a):return [a.min(),*np.percentile(a,[5,50,95]),a.max(),a.mean()]
def header(keys):return ' '.join(f'{key}_{s}' for key in keys for s in ['min','p05','p50','p95','max','mean'])
save('regions','region cells prisms hexes volumeTotal '+header(['V_m3','h_mm','bboxRatio','nonOrth_deg','skewProxy','hJump']),([name,m.sum(),sum(nverts[m]==6),sum(nverts[m]==8),V[m].sum(),*stats(V[m]),*stats(1000*h[m]),*stats(extent[m]),*stats(angle[f]),*stats(skew_proxy[f]),*stats(ratio[f])] for name,m in regions.items() for f in [m[o[:I]]|m[b]]))
save('interface','face x y z nonOrth_deg skewProxy hJump rotor_h_mm static_h_mm',([i,*F[i],angle[i],skew_proxy[i],ratio[i],1000*h[o[i] if rot[o[i]] else b[i]],1000*h[b[i] if rot[o[i]] else o[i]]] for i in interface))
wall_span=np.array([np.ptp(P[list(verts[c])]@n) for c,n in zip(J,normal)])
save('walls','region faces '+header(['centreDistance_mm','normalSpan_mm','axialCell_mm','faceScale_mm']),([name,m.sum(),*stats(1000*distance[m]),*stats(1000*wall_span[m]),*stats(1000*bbox[J[m],2]),*stats(1000*np.sqrt(W[m]))] for name,m in {**groups,'leading':leading,'trailing':trailing,'innerBlade':joint}.items()))
print('layers',len(steps),'dz min/max mm',steps.min()*1000,steps.max()*1000,'max jump',max(np.maximum(steps[1:]/steps[:-1],steps[:-1]/steps[1:])))
print('interface faces',len(interface),'angle',stats(angle[interface]),'skewProxy',stats(skew_proxy[interface]),'hJump',stats(ratio[interface]))
print('cell count',N,'types',np.unique(nverts,return_counts=True))

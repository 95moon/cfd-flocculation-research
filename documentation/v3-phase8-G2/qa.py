"""Cross-grid geometry, quality, projected growth and mapped friction y+."""
import csv
import gc
import re
import sys
import numpy as np
from mesh import ROOT,PROJECT,load,faces_vertices,determinant

CASES={'G0':PROJECT/'case/v3-phase7-A0','G1':PROJECT/'case/v3-phase8-G1',
       'G2':PROJECT/'case'/sys.argv[1]}
LOGS={'G0':ROOT.parent/'v3-phase8-mesh-sensitivity/checkMesh.txt',
      'G1':ROOT.parent/'v3-phase8-G1/checkMesh.txt',
      'G2':ROOT/f'log.checkMesh.{sys.argv[2]}'}
sizes={'G0':176588,'G1':346332,'G2':None}
results={}
tip_data={}
local_rows=[]
def write(name,header,rows):
    with (ROOT/name).open('w',newline='',encoding='utf8') as f:
        out=csv.writer(f)
        out.writerow(header)
        out.writerows(rows)

def normal_growth(m,pick):
    o,b,I,C,P = [m[k] for k in 'o b I C P'.split()]
    owners=m['J'][pick]
    wanted=np.zeros(m['N'],bool)
    wanted[owners]=True
    adjacent={}
    for face in np.flatnonzero(wanted[o[:I]]|wanted[b]):
        a,c=o[face],b[face]
        if wanted[a]:
            adjacent.setdefault(a,[]).append(c)
        if wanted[c]:
            adjacent.setdefault(c,[]).append(a)
    wanted[np.array(list({c for seq in adjacent.values() for c in seq}))]=True
    vertices={}
    fids=np.flatnonzero(np.r_[wanted[o[:I]]|wanted[b],wanted[o[I:]]])
    for f,vs in zip(fids,faces_vertices(m,fids)):
        if wanted[o[f]]:
            vertices.setdefault(o[f],set()).update(vs)
        if f<I and wanted[b[f]]:
            vertices.setdefault(b[f],set()).update(vs)
    ratios=[]
    widths=[]
    for f,c in zip(np.flatnonzero(pick),owners):
        n=-m['normal'][f]
        width=np.ptp(P[list(vertices[c])]@n)
        widths.append(width)
        neighbours=np.array(adjacent[c])
        d=C[neighbours]-C[c]
        alignment=(d@n)/np.linalg.norm(d,axis=1)
        best=alignment.argmax()
        if alignment[best]>=.55:
            width2=np.ptp(P[list(vertices[neighbours[best]])]@n)
            ratios.append(width2/width)
    return np.asarray(widths),np.asarray(ratios)

def boxes(m):
    x,y,z=m['C'].T
    r=np.hypot(x,y)
    # Like-for-like centre-selected diagnostic of plane-edge scales.
    return {'B':(r>=.075)&(r<.12)&(z>.135)&(z<.215),
            'C':(r>.115)&((z<=.135)|(z>=.215))}

def metrics(grid,m,log):
    def from_log(pattern):
        return float(re.search(pattern,log,re.M)[1].rstrip("."))
    n=m['N']
    S,F,C,P,V,I,J,W,rot,iface,fc,normal,tank,blade = [m[k] for k in
        'S F C P V I J W rot interface fc normal tank blade'.split()]
    result={'cells':n,'rotor_cells':int(rot.sum()),'static_cells':int((~rot).sum()),
            'domain_volume_m3':V.sum(),'rotor_volume_m3':V[rot].sum(),
            'tank_area_m2':W[tank].sum(),'rotor_wall_area_m2':W[~tank].sum(),
            'blade_area_m2':W[blade].sum(),'interface_faces':len(iface)}
    assert rot[J[blade]].all()
    assert re.findall(r'(?m)^\s*(tankWalls|rotorWalls)\s*\n', (m['M']/'boundary').read_text())==['tankWalls','rotorWalls']
    dims=np.unique(np.round(P[:,2],11))
    dz=np.diff(dims)
    result.update(z_layers=len(dz),z_blade_layers=np.sum((dims[:-1]>=.135-1e-10)&(dims[1:]<=.215+1e-10)),
                  z_layer_min_mm=dz.min()*1000,z_layer_max_mm=dz.max()*1000,
                  z_growth_max=max(np.maximum(dz[1:]/dz[:-1],dz[:-1]/dz[1:])))
    for edge,name in [(.135,'lower'),(.215,'upper')]:
        i=np.argmin(abs(dims-edge))
        result[f'z_{name}_below_mm']=dz[i-1]*1000
        result[f'z_{name}_above_mm']=dz[i]*1000
    for key,pattern in {'prisms':r'prisms:\s+(\d+)','hexes':r'hexahedra:\s+(\d+)',
        'min_volume_m3':r'Min volume = ([\de.+-]+)','max_volume_m3':r'Max volume = ([\de.+-]+)',
        'nonorth_max_deg':r'non-orthogonality Max: ([\de.+-]+)','nonorth_mean_deg':r'non-orthogonality Max: [\de.+-]+ average: ([\de.+-]+)',
        'skew_max':r'Max skewness = ([\de.+-]+)','aspect_max':r'Max aspect ratio = ([\de.+-]+)',
        'det_min':r'Cell determinant .*minimum: ([\de.+-]+)'}.items():
        result[key]=from_log(pattern)
    assert 'Mesh OK.' in log
    d=determinant(m)
    assert np.isclose(d.min(),result['det_min'],rtol=1e-5)
    result['det_below_0p05']=int((d<.05).sum())
    a=m['o'][iface]
    b=m['b'][iface]
    h=np.cbrt(V)
    interface_ratio=np.maximum(h[a]/h[b],h[b]/h[a])
    result['interface_h_jump_p95'],result['interface_h_jump_max']=np.percentile(interface_ratio,[95,100])
    ifids=faces_vertices(m,iface)
    xyz=P[np.unique(np.concatenate(ifids))]
    result['interface_z_min_m']=xyz[:,2].min()
    result['interface_z_max_m']=xyz[:,2].max()
    result['interface_max_radius_m']=np.linalg.norm(xyz[:,:2],axis=1).max()
    outer_r=1e3*np.linalg.norm(xyz[:,:2],axis=1)
    result['interface_arc_vertices']=len(np.unique(xyz[abs(outer_r-85)<1e-4,:2],axis=0))
    result['interface_h_mm_p50']=1000*np.median(h[np.unique(np.r_[a,b])])
    for area,pick in boxes(m).items():
        result[f'{area}_centre_cells']=int(pick.sum())
        result[f'{area}_h_mm_p50']=1000*np.median(h[pick])
    boundary_ids=np.flatnonzero(blade)
    verts=faces_vertices(m,I+boundary_ids)
    lower=np.array([P[ids].min(0) for ids in verts])
    upper=np.array([P[ids].max(0) for ids in verts])
    groups={}
    ends=np.zeros(len(W),bool)
    for axis,name in enumerate('xy'):
        other=1-axis
        for sign in (-1,1):
            end=np.isclose(lower[:,axis],sign*.075,atol=1e-9)&np.isclose(upper[:,axis],sign*.075,atol=1e-9)
            idx=boundary_ids[end]
            assert np.isclose(W[idx].sum(),.00032) and np.allclose(normal[idx,axis],-sign)
            ends[idx]=True
            rect=np.c_[lower[end,other],upper[end,other],lower[end,2],upper[end,2]]
            groups[name+('+' if sign>0 else '-')]=(idx,rect)
            dist=m['distance'][idx]*1000
            result[f'tip_{name}{sign}_faces']=len(idx)
            result[f'tip_{name}{sign}_distance_min_mm']=dist.min()
            result[f'tip_{name}{sign}_distance_max_mm']=dist.max()
            for edge,subset in [('lower',fc[idx,2]<.141),('upper',fc[idx,2]>.209)]:
                positions=idx[subset]
                assert len(positions)>0
                local_rows.append([grid,name+str(sign),edge,len(positions),W[positions].sum(),
                                   *np.percentile(m['distance'][positions]*1000,[0,50,100])])
    align=(np.c_[-fc[:,1],fc[:,0],np.zeros(len(fc))]*normal).sum(1)
    wall_speed=np.linalg.norm(fc[:,:2],axis=1)
    leading=blade&(align<-.8*wall_speed)
    trailing=blade&(align>.8*wall_speed)
    cap_low=blade&np.isclose(fc[:,2],.135)&(abs(normal[:,2])>.99)
    cap_high=blade&np.isclose(fc[:,2],.215)&(abs(normal[:,2])>.99)
    for name,mask in [('tip',ends),('leading',leading),('trailing',trailing),('cap_lower',cap_low),('cap_upper',cap_high)]:
        distance=m['distance'][mask]*1000
        result[f'{name}_area_m2']=W[mask].sum()
        result[f'{name}_faces']=int(mask.sum())
        for k,q in zip(('min','p50','p95','max'),np.percentile(distance,[0,50,95,100])):
            result[f'{name}_wall_distance_{k}_mm']=q
        widths,growth=normal_growth(m,mask)
        result[f'{name}_normal_span_mm_p50']=1000*np.median(widths)
        result[f'{name}_growth_coverage_pct']=100*len(growth)/len(widths)
        result[f'{name}_growth_p95']=np.percentile(growth,95) if len(growth) else ''
        result[f'{name}_growth_max']=growth.max() if len(growth) else ''
    result['tip_tangent_edge_mm_min']=1000*min(np.min(rect[:,1]-rect[:,0]) for _,rect in groups.values())
    result['tip_tangent_edge_mm_max']=1000*max(np.max(rect[:,1]-rect[:,0]) for _,rect in groups.values())
    if grid=='G1':
        n=normal[~tank]
        av=np.zeros(len(n))
        for i in range(701,751):
            t=m['raw']('wallShearStress',3,'rotorWalls',f'{i/10:g}')
            tau=t-(t*n).sum(1)[:,None]*n
            av+=np.sqrt(np.linalg.norm(tau,axis=1))/50.
        tip_data[grid]=[(name,rect,av[idx-tank.sum()]) for name,(idx,rect) in groups.items()]
    if grid=='G2':
        tip_data[grid]=[(name,rect,m['distance'][idx]) for name,(idx,rect) in groups.items()]
    return result

for grid,path in CASES.items():
    m=load(path,sizes[grid])
    results[grid]=metrics(grid,m,LOGS[grid].read_text())
    del m
    gc.collect()
    print(grid,results[grid]['cells'],results[grid]['det_min'],flush=True)

def close(key,rtol):
    values=[results[g][key] for g in CASES]
    assert np.allclose(values,values[0],rtol=rtol,atol=1e-10),(key,values)
for key in ('domain_volume_m3','tank_area_m2','rotor_wall_area_m2','blade_area_m2','tip_area_m2'):
    close(key,2e-7)
close('rotor_volume_m3',.0003)
close('interface_max_radius_m',2e-7)
close('interface_z_min_m',2e-7)
close('interface_z_max_m',2e-7)
write('mesh-qa-summary.csv',['metric',*CASES],[(k,*[results[g][k] for g in CASES]) for k in results['G0']])
write('tip-edge-sizes.csv',['grid','tip','edge','faces','area_m2','d_min_mm','d_p50_mm','d_max_mm'],local_rows)

estimates=[]
for (name,r1,u),(name2,r2,d) in zip(tip_data['G1'],tip_data['G2']):
    assert name==name2
    areas=np.maximum(0,np.minimum(r1[:,None,1::2],r2[None,:,1::2])-np.maximum(r1[:,None,::2],r2[None,:,::2])).prod(2)
    assert np.isclose(areas.sum(),.00032)
    for i,j in zip(*np.nonzero(areas>1e-15)):
        estimates.append((name,i,j,areas[i,j],u[i],d[j],u[i]*d[j]/1.004e-6))
write('tip-yplus-estimates.csv',['tip','source_face_local','target_face_local','area_m2','u_tau_G1_m_s','d_G2_m','yplus_G2_est'],estimates)
summary=[]
for name in ['all','x-','x+','y-','y+']:
    selected=np.array([r[3:] for r in estimates if name=='all' or r[0]==name])
    area,u,d,y=selected.T
    inds=y.argsort()
    quant=y[inds][np.searchsorted(np.cumsum(area[inds]),area.sum()*np.array([.05,.5,.95]))]
    summary.append((name,area.sum(),np.average(u,weights=area),y.min(),*quant,y.max(),np.average(y,weights=area),
                    *[100*np.average(y<threshold,weights=area) for threshold in (11.53,30)]))
write('tip-yplus-summary.csv',['tip','area_m2','mean_source_u_tau_m_s','min','p05','p50','p95','max','mean','below11p53_pct','below30_pct'],summary)
g=results['G2']
assert 600000<=g['cells']<=800000 and g['z_layers']==85
assert g['nonorth_max_deg']<=35 and g['skew_max']<=.65 and g['det_min']>=.05
assert g['tip_wall_distance_min_mm']>=.25 and g['tip_wall_distance_max_mm']<=.40
assert .75<=g['tip_tangent_edge_mm_min']<=g['tip_tangent_edge_mm_max']<=1.000001
assert g['tip_growth_p95']<=1.40 and g['tip_growth_max']<=1.60
assert g['interface_h_jump_max']<=1.25
print('G2 engineering QA passes')

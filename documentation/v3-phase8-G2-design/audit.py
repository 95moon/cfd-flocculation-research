"""Read G0/G1 native OpenFOAM fields, matching physical wall area and space."""
from pathlib import Path
import csv
import re
import numpy as np

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]
PREV = HERE.parent / 'v3-phase8-G1'
READER = (HERE.parent/'v3-phase7-A0-C0'/'analyze.py').read_text().split('target=')[0]
READER = READER.replace("D=O.parents[1]/('case/v3-phase7-'+group)", "")
READER = READER.replace("O=Path(__file__).resolve().parent", "O=D")
READER = READER.replace("group=sys.argv[1];assert group in ('A0','C0')", "group='A0'")
READER = re.sub(r'^zone=.*$', lambda _: r"zone=np.fromstring(re.search(r'rotor\s*\{[^}]*cellLabels\s+(?:List<label>\s*)?\d+\s*\(([^)]*)\)',(M/'cellZones').read_text())[1],int,sep=' ')", READER, flags=re.M)

NU = 1.004e-6
RHO = 1000
STAMPS = np.arange(601,751) / 10
WINDOWS = [(60,65),(65,70),(70,75),(72.5,75),(74,75),(70,74.99)]
UNITS = {'tau':'Pa','nut':'m2/s','nueff':'m2/s','gradEff':'1/s','gradOwner':'1/s',
         'yplus':'1','k':'m2/s2','eps':'m2/s3','grad':'1/s','strain':'1/s'}
rows = []
def add(category, grid, window, region, metric, unit, value):
    rows.append((category,grid,window,region,metric,unit,value))

def times_forces(directory):
    p = directory/'postProcessing/torque/60/forces.dat'
    data = [np.fromstring(line.translate(str.maketrans('()','  ')),sep=' ')
            for line in p.read_text().splitlines() if line.strip() and not line.startswith('#')]
    data = np.asarray(data)
    assert data.shape[1] == 13 and np.all(np.diff(data[:,0])>0)
    return data[:,0], -data[:,9:13:3]

def subset(times, lo, hi):
    return (times>lo)&(times<=hi)

def label(lo,hi):
    return f'({lo:g},{hi:g}]'

def force_audit(cases):
    times = np.arange(6001,7501)/100
    series = {}
    for grid, case in cases.items():
        t, moments = times_forces(case)
        assert t[0] <= times[0] and t[-1] >= times[-1]-.01
        p, v = [np.interp(times,t,m) for m in moments.T]
        series[grid] = dict(pressure=p,viscous=v,total=p+v,power=2*np.pi*(p+v))
    for lo,hi in WINDOWS:
        w = subset(times,lo,hi)
        span = times[w]
        for key in series['G0']:
            a,b = [series[g][key][w] for g in cases]
            unit = 'W' if key=='power' else 'N m'
            for grid,x in [('G0',a),('G1',b),('G1-G0',b-a)]:
                add('force',grid,label(lo,hi),'rotorWalls',key+'_mean',unit,x.mean())
                add('force',grid,label(lo,hi),'rotorWalls',key+'_sd',unit,x.std())
                add('force',grid,label(lo,hi),'rotorWalls',key+'_fit_change',unit,np.polyfit(span,x,1)[0]*(hi-lo))
            add('force','G1/G0',label(lo,hi),'rotorWalls',key+'_mean_change','%',100*(b.mean()/a.mean()-1))
            ratio = b/a
            add('force','G1/G0',label(lo,hi),'rotorWalls',key+'_ratio_fit_change','percentage points',
                100*np.polyfit(span,ratio,1)[0]*(hi-lo))

def clip(poly, axis, level, above):
    if not len(poly):
        return poly
    clipped = []
    inside = lambda p: p[axis] >= level if above else p[axis]<=level
    for a,b in zip(poly,np.roll(poly,-1,axis=0)):
        if inside(a):
            clipped.append(a)
        if inside(a) != inside(b):
            f = (level-a[axis])/(b[axis]-a[axis])
            clipped.append(a+f*(b-a))
    return np.asarray(clipped)

def overlap_boxes(mesh, face_vertices, boxes):
    P,F,S,C,o,b = [mesh[k] for k in 'P F S C o b'.split()]
    bottom = np.full(len(C),-1)
    horizontal = np.flatnonzero(np.abs(S[:,2])>.999999*np.linalg.norm(S,axis=1))
    for owners in (o,b):
        ids = horizontal[horizontal<len(owners)]
        owners_for_face = owners[ids]
        low = F[ids,2] < C[owners_for_face,2]
        bottom[owners_for_face[low]] = ids[low]
    assert bottom.min()>=0
    result = {}
    for name,(lo,hi) in boxes.items():
        indices = np.flatnonzero(np.all((C>=np.array(lo)-.016)&(C<=np.array(hi)+.016),axis=1))
        cells,volumes = [],[]
        for i in indices:
            p = P[face_vertices[bottom[i]]]
            z0,z1 = p[0,2],2*C[i,2]-p[0,2]
            thickness = min(z1,hi[2])-max(z0,lo[2])
            if thickness<=0:
                continue
            q=p[:,:2]
            for axis in (0,1):
                q=clip(q,axis,lo[axis],True)
                q=clip(q,axis,hi[axis],False)
            if len(q)<3:
                continue
            a=abs(q[:,0]@np.roll(q[:,1],-1)-q[:,1]@np.roll(q[:,0],-1))/2
            if a>1e-14:
                cells.append(i)
                volumes.append(a*thickness)
        result[name]=(np.array(cells),np.array(volumes))
    return result

def face_setup(mesh, vertices):
    P,F,S,I,J,tank,normal = [mesh[k] for k in 'P F S I J tank normal'.split()]
    fid = np.flatnonzero(~tank)+I
    assert np.array_equal(fid,np.arange(fid[0],len(F)))
    lower, upper = np.array([P[vertices[i]].min(0) for i in fid]),np.array([P[vertices[i]].max(0) for i in fid])
    W = np.linalg.norm(S[fid],axis=1)
    n = normal[~tank]
    surfaces = {}
    for axis, axisname in enumerate('xy'):
        t = 1-axis
        for sign in (-1,1):
            end = np.isclose(lower[:,axis],sign*.075,atol=1e-9)&np.isclose(upper[:,axis],sign*.075,atol=1e-9)
            end &= (lower[:,t]>=-.002-1e-9)&(upper[:,t]<=.002+1e-9)
            end &= (lower[:,2]>=.135-1e-9)&(upper[:,2]<=.215+1e-9)
            ids = np.flatnonzero(end)
            assert np.allclose(n[ids,axis],-sign)
            rectangles = np.c_[lower[ids,t],upper[ids,t],lower[ids,2],upper[ids,2]]
            assert np.allclose(W[ids],np.prod(rectangles[:,1::2]-rectangles[:,::2],axis=1))
            assert np.isclose(W[ids].sum(),.004*.08)
            surfaces[axisname+('+' if sign==1 else '-')]=(ids,rectangles)
    ids=np.sort(np.concatenate([i for i,_ in surfaces.values()]))
    assert len(ids)==len(np.unique(ids))
    return fid, W, n, surfaces, ids

def load_grid(grid, case):
    boundary = (case/'constant/polyMesh/boundary').read_text()
    tankcount = re.search(r'tankWalls\s*\{[^}]*nFaces\s+(\d+)',boundary,re.S)[1]
    number = 176588 if grid=='G0' else 346332
    mesh = {'D':case}
    exec(READER.replace('12212',tankcount).replace('N=176588',f'N={number}'),mesh)
    P,F,S,C,V,I,J,tank,normal,old_tip = [mesh[k] for k in 'P F S C V I J tank normal tip'.split()]
    vertices=[list(map(int,line[2:-1].split())) for line in mesh['L']]
    fid,W,n,surfaces,ends=face_setup(mesh,vertices)
    owner=J[~tank]
    wall_distance=mesh['distance'][~tank]
    boxes = {
        'negative-y lower':((-.006,-.081,.129),(.006,-.069,.141)),
        'negative-y upper':((-.006,-.081,.209),(.006,-.069,.221)),
    }
    volumes = overlap_boxes(mesh,vertices,boxes)
    peak_log={float(r['s']):r for r in csv.DictReader((PREV/f'{grid}-tip.csv').open())}
    reference={float(r['s']):float(r['tauPa']) for r in csv.DictReader((PREV/f'{grid}-wall.csv').open()) if r['surface']=='tip'}
    wall_history=[]
    cell_history=[]
    raw=mesh['raw']
    categories={'blade':mesh['blade'][~tank], 'historical-tip':old_tip[~tank],
                'true-tip':np.isin(np.arange(len(W)),ends)}
    for name,(ids,rect) in surfaces.items():
        categories['tip-'+name]=np.isin(np.arange(len(W)),ids)
    add('wall',grid,'geometry','true-tip','historical_extra_faces','1', np.count_nonzero(categories['historical-tip']&~categories['true-tip']))
    add('wall',grid,'geometry','true-tip','historical_missing_faces','1', np.count_nonzero(categories['true-tip']&~categories['historical-tip']))
    for name,mask in categories.items():
        add('wall',grid,'geometry',name,'area','m2',W[mask].sum())
        add('wall',grid,'geometry',name,'faces','1',mask.sum())
        add('wall',grid,'geometry',name,'wall_distance_area_mean','m',np.average(wall_distance[mask],weights=W[mask]))
    for name,(ids,w) in volumes.items():
        add('edge-box',grid,'geometry',name,'cells','1',len(ids))
        add('edge-box',grid,'geometry',name,'volume','m3',w.sum())
    for time in STAMPS:
        stamp=f'{time:g}'
        wall=lambda field,width=1: raw(field,width,'rotorWalls',stamp)
        traction=wall('wallShearStress',3)
        tangential=lambda v:v-n*np.sum(v*n,axis=1)[:,None]
        tau=RHO*np.linalg.norm(tangential(traction),axis=1)
        assert abs(np.average(tau[categories['historical-tip']],weights=W[categories['historical-tip']])-reference[time])<1e-9
        nut=wall('nut')
        nueff=nut+NU
        u=raw('U',3,t=stamp)
        slip=tangential(u[owner]-wall('U',3))
        model=np.linalg.norm(slip,axis=1)/wall_distance
        eff=tau/(RHO*nueff)
        yplus=wall('yPlus')
        values=np.c_[tau,nut,nueff,eff,model,yplus]
        wall_history.append(values)
        if time <= 70:
            continue
        k=raw('k',t=stamp)
        eps=raw('epsilon',t=stamp)
        uf=np.vstack([raw('Uf',3,t=stamp),np.zeros((tank.sum(),3)),wall('U',3)])
        net=mesh['net']
        grad=np.stack([net(a*b)/V for a in uf.T for b in S.T],1).reshape(number,3,3)
        data=np.c_[eps,k,np.linalg.norm(grad.reshape(number,9),axis=1),
                   np.linalg.norm((grad+grad.transpose(0,2,1)).reshape(number,9),axis=1)/np.sqrt(2)]
        cell_history.append({name:np.average(data[ids],axis=0,weights=w) for name,(ids,w) in volumes.items()})
        p=peak_log[time]
        centre=np.array([float(p['peak'+a]) for a in 'XYZ'])
        index=np.argmin(np.linalg.norm(C-centre,axis=1))
        assert np.linalg.norm(C[index]-centre)<1e-8
        assert np.isclose(eps[index],float(p['peakEps']))
        wall_faces=np.flatnonzero(owner==index)
        all_faces=np.r_[np.flatnonzero(mesh['o']==index),np.flatnonzero(mesh['b']==index)]
        pverts=P[list(set(v for f in all_faces for v in vertices[f]))]
        for metric,unit,v in list(zip(('x','y','z'),('m',)*3,centre))+list(zip(('eps','k','grad','strain'),('m2/s3','m2/s2','1/s','1/s'),data[index]))+[
                ('volume','m3',V[index]),('h','m',np.cbrt(V[index])),('dz','m',np.ptp(pverts[:,2])),
                ('wall_faces','1',len(wall_faces)),('tip_wall_faces','1',np.isin(wall_faces,ends).sum())]:
            add('edge-peak',grid,stamp,'negative-y',metric,unit,v)
        for face in wall_faces:
            name=f"owner-wall-normal({','.join(f'{v:.4g}' for v in n[face])})"
            add('edge-peak',grid,stamp,name,'wall_distance','m',wall_distance[face])
            add('edge-peak',grid,stamp,name,'wall_epsilon','m2/s3',wall('epsilon')[face])
            add('edge-peak',grid,stamp,name,'model_yplus','1',yplus[face])
            y=wall_distance[face]
            epsilon_log=.09**.75*k[index]**1.5/(.41*y)
            add('edge-peak',grid,stamp,name,'epsilon_log_recomputed','m2/s3',epsilon_log)
            add('edge-peak',grid,stamp,name,'epsilon_log_rel_error','%',100*(epsilon_log/eps[index]-1))
    wall_history=np.array(wall_history)
    for lo,hi in WINDOWS[:3]:
        window=subset(STAMPS,lo,hi)
        for name,mask in categories.items():
            vals=np.average(wall_history[window][:,mask],axis=1,weights=W[mask])
            for key,t in zip(('tau','nut','nueff','gradEff','gradOwner','yplus'),vals.T):
                add('wall',grid,label(lo,hi),name,key,UNITS[key],t.mean())
            err=RHO*wall_history[window][:,mask,2]*wall_history[window][:,mask,4]-wall_history[window][:,mask,0]
            add('wall',grid,label(lo,hi),name,'owner_gradient_traction_MAE','Pa',
                np.average(abs(err),axis=1,weights=W[mask]).mean())
            add('wall',grid,label(lo,hi),name,'tau_abs_integral','N',vals[:,0].mean()*W[mask].sum())
    for name in volumes:
        result=np.mean([v[name] for v in cell_history],axis=0)
        for metric,v in zip(('eps','k','grad','strain'),result):
            add('edge-box',grid,'(70,75]',name,metric,UNITS[metric],v)
    return surfaces,W,wall_history

def wall_match(a,b):
    surfaces0,W0,history0=a
    surfaces1,W1,history1=b
    window=STAMPS>70
    totals=[]
    for name,(idx0,rect0) in surfaces0.items():
        idx1,rect1=surfaces1[name]
        overlap=np.maximum(np.minimum(rect0[:,None,1::2],rect1[None,:,1::2])-np.maximum(rect0[:,None,::2],rect1[None,:,::2]),0).prod(2)
        assert np.allclose(overlap.sum(1),W0[idx0],atol=1e-12)
        assert np.allclose(overlap.sum(0),W1[idx1],atol=1e-12)
        i,j=np.nonzero(overlap>1e-14)
        w=overlap[i,j]
        q0=history0[window][:,idx0[i]]
        q1=history1[window][:,idx1[j]]
        # Symmetric finite difference of rho * nu_eff * effective tangential gradient.
        delta_nu=RHO*(q1[:,:,2]-q0[:,:,2])*(q1[:,:,3]+q0[:,:,3])/2
        delta_grad=RHO*(q1[:,:,3]-q0[:,:,3])*(q1[:,:,2]+q0[:,:,2])/2
        delta=q1[:,:,0]-q0[:,:,0]
        assert np.allclose(delta,delta_nu+delta_grad)
        numbers=[]
        for key,d in [('delta_tau',delta),('viscosity_term',delta_nu),('gradient_term',delta_grad)]:
            value=np.average(d,axis=1,weights=w).mean()
            numbers.append(value)
            add('matched-wall','G1-G0','(70,75]',name,key,'Pa',value)
        totals.append(numbers)
        add('matched-wall','G0/G1','geometry',name,'covered_area','m2',w.sum())
        add('matched-wall','G0/G1','geometry',name,'overlap_pairs','1',len(w))
        add('matched-wall','G1-G0','(70,75]',name,'area_fraction_lower_tau','1',
            np.average(delta<0,axis=1,weights=w).mean())
    for key,v in zip(('delta_tau','viscosity_term','gradient_term'),np.mean(totals,axis=0)):
        add('matched-wall','G1-G0','(70,75]','all true tips',key,'Pa',v)

cases={g:PROJECT/'case'/c for g,c in [('G0','v3-phase7-A0'),('G1','v3-phase8-G1')]}
force_audit(cases)
wall_match(*(load_grid(g,c) for g,c in cases.items()))
for r in csv.DictReader((PREV/'comparison.csv').open()):
    key=r['metric']
    unit=''
    if key=='torque':
        unit='N m'
    elif key=='power':
        unit='W'
    elif key.endswith('_speed'):
        unit='m/s'
    elif key.endswith('_k'):
        unit='m2/s2'
    elif '_eps' in key:
        unit='m2/s3'
    elif key.endswith(('_grad','_strain')):
        unit='1/s'
    elif key.endswith('_highVolume'):
        unit='m3'
    elif key.endswith('_tauPa'):
        unit='Pa'
    if not unit:
        continue
    for grid in cases:
        add('prior-common-region',grid,'(70,75]','see metric',key,unit,float(r[grid]))
with (HERE/'audit-data.csv').open('w',newline='',encoding='utf8') as stream:
    output=csv.writer(stream)
    output.writerow(('category','grid','window_or_time_s','region','metric','unit','value'))
    output.writerows(rows)
print(len(rows),'audit rows')

from pathlib import Path
import re,csv,numpy as np
root=Path(__file__).resolve().parent
project=root.parents[1]
def snapshot(g1):
    if g1:
        exec((root/'mesh-audit.py').read_text().split('exec(src[src.index')[0],globals())
    else:
        phase=root.parent/'v3-phase7-A0-C0'
        text=(phase/'analyze.py').read_text().split('target=')[0]
        globals()['phase']=phase
        exec(text.replace('Path(__file__).resolve().parent','phase').replace('group=sys.argv[1]','group="A0"').replace("'case/v3-phase7-'+group","'case/v3-60-mpi16'"),globals())
    results={}
    for field in ('U','p','k','epsilon','nut'):
        a=raw(field,3 if field=='U' else 1,t='60')
        if field=='U':a=length(a)
        assert len(a)==len(V) and np.isfinite(a).all()
        if field in ('k','epsilon'):assert a.min()>0
        if field=='nut':assert a.min()>=0
        results[field]=[a.min(),a.max(),np.average(a,weights=V),np.sum(a*V)]
    return results
a=snapshot(False);c=snapshot(True)
with (root/'mapping.csv').open('w',newline='') as f:
    w=csv.writer(f);w.writerow('field G0min G0max G0mean G0integral G1min G1max G1mean G1integral meanPct'.split())
    for k in a:w.writerow([k,*a[k],*c[k],100*(c[k][2]/a[k][2]-1)])

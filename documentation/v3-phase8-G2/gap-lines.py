"""Intersect four fixed near-centreline blade-to-shaft transects with fluid cells."""
import csv,gc
import numpy as np
from mesh import ROOT,PROJECT,load,faces_vertices

rows=[]
for label,folder,size in [('G0','v3-phase7-A0',176588),('G1','v3-phase8-G1',346332),
                          ('G2','v3-phase8-G2',None)]:
    m=load(PROJECT/'case'/folder,size)
    P,F,S=m['P'],m['F'],m['S']
    z=np.unique(np.round(P[:,2],11))
    section=z[np.searchsorted(z,.175,side='right')-1]
    ids=np.flatnonzero(np.isclose(F[:,2],section,atol=1e-9)&(abs(S[:,2])>0)&(np.abs(F[:,:2]).max(1)<.015))
    polys=[P[i][:,:2] for i in faces_vertices(m,ids)]
    for name,basis in [('x+',np.array([[1,0],[0,1]])),('x-',np.array([[-1,0],[0,-1]])),
                       ('y+',np.array([[0,1],[-1,0]])),('y-',np.array([[0,-1],[1,0]]))]:
        intervals=[]
        offset=.000001
        for p in polys:
            q=p @ basis.T
            crossing=[]
            for a,b in zip(q,np.roll(q,-1,axis=0)):
                if (a[1]<offset)!=(b[1]<offset):
                    crossing.append(a[0]+(b[0]-a[0])*(offset-a[1])/(b[1]-a[1]))
            if len(crossing)==2:
                lo,hi=sorted(crossing)
                lo=max(lo,.005)
                hi=min(hi,.010)
                if hi-lo>1e-8:
                    intervals.append((lo,hi))
        intervals.sort()
        widths=np.diff(intervals).ravel()
        assert np.isclose(widths.sum(),.005)
        rows.append([label,name,offset,section,len(widths),np.sum(widths>=.0001),widths.min()*1000,widths.max()*1000])
    del m,polys
    gc.collect()
with (ROOT/'gap-lines.csv').open('w',newline='') as stream:
    w=csv.writer(stream)
    w.writerow(['grid','transect','offset_m','mesh_cross_section_m','cells','intervals_ge_0p1mm','shortest_interval_mm','longest_interval_mm'])
    w.writerows(rows)

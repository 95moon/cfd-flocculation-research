"""Read native case geometry without writing to the case."""
from pathlib import Path
import json
import re
import numpy as np

ROOT=Path(__file__).resolve().parent
PROJECT=ROOT.parents[1]
PREFIX=(ROOT.parent/'v3-phase7-A0-C0'/'analyze.py').read_text().split('target=')[0]
PREFIX=PREFIX.replace("O=Path(__file__).resolve().parent","O=D").replace("D=O.parents[1]/('case/v3-phase7-'+group)","")
PREFIX=PREFIX.replace("group=sys.argv[1];assert group in ('A0','C0')","group='A0'")
PREFIX=re.sub(r'^zone=.*$',lambda _:r"zone=np.fromstring(re.search(r'rotor\s*\{[^}]*cellLabels\s+(?:List<label>\s*)?\d+\s*\(([^)]*)\)',(M/'cellZones').read_text())[1],int,sep=' ')",PREFIX,flags=re.M)

def load(case,size=None):
    case=Path(case)
    size=size or json.loads((case/'generation.json').read_text())['cells']
    boundary=(case/'constant/polyMesh/boundary').read_text()
    count=re.search(r'tankWalls\s*\{[^}]*nFaces\s+(\d+)',boundary,re.S)[1]
    env={'D':case}
    exec(PREFIX.replace('12212',count).replace('N=176588',f'N={size}'),env)
    return env

def determinant(mesh):
    S=mesh['S'][:mesh['I']]
    o=mesh['o'][:mesh['I']]
    b=mesh['b']
    n=mesh['N']
    def combine(v):
        return np.bincount(o,v,minlength=n)+np.bincount(b,v,minlength=n)
    areas=combine(np.linalg.norm(S,axis=1))/combine(None)
    tensor=np.stack([combine(x*y) for x in S.T for y in S.T],axis=1).reshape(n,3,3)/areas[:,None,None]**2
    return np.abs(np.linalg.det(tensor))

def faces_vertices(mesh, ids):
    return [list(map(int,mesh['L'][i][2:-1].split())) for i in ids]

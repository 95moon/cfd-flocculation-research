"""Measure sampled wall-normal size changes on the unstructured planar mesh."""
import csv
import json
import re
from pathlib import Path

root = Path(__file__).resolve().parent
old = root.parent / 'v3-phase7-A0-C0'
prefix = (old / 'analyze.py').read_text().split('target=')[0]
prefix = prefix.replace("Path(__file__).resolve().parent", "old").replace("group=sys.argv[1]", "group='A0'")
results = []
for grid, case in [('G0', 'v3-phase7-A0'), ('G1', 'v3-phase8-G1')]:
    directory = root.parents[1] / 'case' / case
    boundary = (directory / 'constant/polyMesh/boundary').read_text()
    wallcount = re.search(r'tankWalls\s*\{[^}]*nFaces\s+(\d+)', boundary, re.S)[1]
    number = 176588 if grid == 'G0' else json.loads((directory / 'generation.json').read_text())['cells']
    source = prefix.replace("O.parents[1]/('case/v3-phase7-'+group)", "directory")
    source = source.replace("N=176588", f"N={number}").replace("12212", wallcount)
    source = re.sub(r'^zone=.*$', lambda _: r"zone=np.fromstring(re.search(r'rotor\s*\{[^}]*cellLabels\s+(?:List<label>\s*)?\d+\s*\(([^)]*)\)',(M/'cellZones').read_text())[1],int,sep=' ')", source, flags=re.M)
    mesh = dict(old=old, directory=directory)
    exec(source, mesh)
    np = mesh['np']
    P,C,o,b,I,J,fc,normal,blade,tip,L = [mesh[k] for k in 'P C o b I J fc normal blade tip L'.split()]
    neighbours = {}
    vertices = {}
    for fid, owner in enumerate(o):
        points = list(map(int, L[fid][2:-1].split()))
        vertices.setdefault(owner, set()).update(points)
        if fid < I:
            vertices.setdefault(b[fid], set()).update(points)
            neighbours.setdefault(owner, []).append(b[fid])
            neighbours.setdefault(b[fid], []).append(owner)
    for region, selected in [('blade', blade), ('tip', tip),
                             ('blade-inner', blade & (np.linalg.norm(fc[:,:2],axis=1)<.018))]:
        ratios = []
        for face in np.flatnonzero(selected):
            owner = J[face]
            adj = np.array(neighbours[owner])
            d = C[adj] - C[owner]
            direction = -normal[face]
            alignment = d @ direction / np.linalg.norm(d, axis=1)
            best = int(alignment.argmax())
            if alignment[best] < .55:
                continue
            width = np.ptp(P[list(vertices[owner])] @ direction)
            width2 = np.ptp(P[list(vertices[adj[best]])] @ direction)
            if width > 0:
                ratios.append(width2 / width)
        stats = [*np.percentile(ratios, [5, 50, 95]), max(ratios)] if ratios else [""] * 4
        results.append((grid, region, selected.sum(), len(ratios), *stats))

with (root / 'wall-growth.csv').open('w', newline='') as stream:
    writer = csv.writer(stream)
    writer.writerow(['grid','region','faces','matched','ratioP05','ratioP50','ratioP95','ratioMax'])
    writer.writerows(results)

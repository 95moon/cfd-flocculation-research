from pathlib import Path
import sys,re,json
root=Path(__file__).resolve().parent
src=(root.parent/'v3-phase8-mesh-sensitivity'/'audit.py').read_text()
src=src.replace("O=root\nhybrid", "O=root\nhybrid")
old=root.parent/'v3-phase7-A0-C0'
prefix=(old/'analyze.py').read_text().split('target=')[0]
D=root.parents[1]/'case/v3-phase8-G1'
N=json.loads((D/'generation.json').read_text())['cells']
wallcount=int(re.search(r'tankWalls\s*\{[^}]*nFaces\s+(\d+)',(D/'constant/polyMesh/boundary').read_text(),re.S)[1])
prefix=prefix.replace("group=sys.argv[1]","group='A0'").replace("O.parents[1]/('case/v3-phase7-'+group)","root.parents[1]/'case/v3-phase8-G1'").replace("Path(__file__).resolve().parent","old").replace('N=176588',f'N={N}').replace('12212',str(wallcount))
prefix=re.sub(r'^zone=.*$', lambda _: r"zone=np.fromstring(re.search(r'rotor\s*\{[^}]*cellLabels\s+(?:List<label>\s*)?\d+\s*\(([^)]*)\)',(M/'cellZones').read_text())[1],int,sep=' ')", prefix, flags=re.M)
exec(prefix)
O=root
assert rot.sum()+0==len(zone)
assert rot[J[blade]].all()
exec(src[src.index('h=np.cbrt(V)'):])

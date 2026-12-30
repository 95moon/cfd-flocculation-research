"""Apply the established G1 overlap quadrature and Gauss gradient to all three grids."""
from pathlib import Path
import os
import sys

root=Path(__file__).resolve().parent
prior=root.parent/"v3-phase8-G1"
sys.path.insert(0,str(prior))
source=(prior/"fields.py").read_text(encoding="utf-8")
source=source.replace("('G0','G1')","('G0','G1','G2')",1)
source=source.replace("N=176588 if level=='G0' else 346332",
                      "N={'G0':176588,'G1':346332,'G2':750044}[level]")
source=source.replace("threshold_path=root/'tip-threshold.txt'",
                      "threshold_path=root.parent/'v3-phase8-G1/tip-threshold.txt'")
# Use overlap caches already validated on G0/G1 and keep generated arrays out of Git.
source=source.replace("cache=root/f'{level}-overlap.npz'",
                      "cache=(root if level=='G2' else root.parent/'v3-phase8-G1')/f'{level}-overlap.npz'")
source=source.replace('for name,m in [(\'blade\',blade[~tank]),(\'tip\',tip[~tank])]:', 'tip_end=blade & np.any(np.isclose(abs(fc[:,:2]),.075,atol=1e-9,rtol=0)&(abs(normal[:,:2])>.99),axis=1)\n    for name,m in [(\'blade\',blade[~tank]),(\'tip\',tip_end[~tank])]:')
if len(sys.argv)==6 and sys.argv[5]=="--geometry-only":
    source=source.split("weights={name:")[0]
    print("Precomputing overlap quadrature",flush=True)
elif len(sys.argv)!=5:
    raise SystemExit("fields.py G0|G1|G2 CASE START_TENTHS STOP_TENTHS")
exec(compile(source,str(prior/"fields.py"),"exec"))

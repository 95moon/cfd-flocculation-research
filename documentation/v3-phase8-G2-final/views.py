"""Render 75 s flow panels and identical leaf-tip sections for the three grids."""
from pathlib import Path
root=Path(__file__).resolve().parent
prior=root.parent/"v3-phase8-G1"/"views.py"
s=prior.read_text(encoding="utf-8").split("plane=Plane()")[0]
s=s.replace("'v3-phase8-G1'}","'v3-phase8-G1','G2':'v3-phase8-G2-final'}")
s=s.replace("out=root/'preview' if test else root","out=root/'figures'")
s=s.replace("1.85 if field=='epsilon' else 230","3.0 if field=='epsilon' else 230")
s=s.replace("'m2/s3',1.85,'upper-tip'","'m2/s3',3.0,'upper-tip'")
exec(compile(s,str(prior),"exec"))

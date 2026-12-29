"""Locate all cells below the unchanged G2 engineering determinant limit."""
from pathlib import Path
import csv, sys
import numpy as np
from mesh import load, determinant

case=Path(sys.argv[1])
m=load(case)
d=determinant(m)
cells=np.flatnonzero(d<.05)
print('minimum',d.min(),'below .05',len(cells),'minimum centre',m['C'][d.argmin()])
with (Path(__file__).parent/f'determinant-{case.name}.csv').open('w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['cell','x_m','y_m','z_m','volume_m3','rotor','determinant'])
    for i in cells:
        w.writerow([i,*m['C'][i],m['V'][i],int(m['rot'][i]),d[i]])

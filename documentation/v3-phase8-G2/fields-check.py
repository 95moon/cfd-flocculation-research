"""Verify native mapped and reconstructed internal arrays without NumPy."""
from array import array
import csv
import json
import math
from pathlib import Path
import re
import sys

case,output=map(Path,sys.argv[1:3])
n=json.loads((case/'generation.json').read_text())['cells']
rows=[]
for stamp in sys.argv[3:]:
    for key in ('U','p','k','epsilon','nut'):
        data=(case/stamp/key).read_bytes()
        match=re.search(rb'internalField\s+nonuniform\s+List<(scalar|vector)>\s+(\d+)\s*\(',data)
        assert match and int(match[2])==n,(stamp,key)
        size=n*(3 if match[1]==b'vector' else 1)
        a=array('d')
        a.frombytes(data[match.end():match.end()+8*size])
        assert len(a)==size and all(map(math.isfinite,a)),(stamp,key)
        lo,hi=min(a),max(a)
        if key in ('k','epsilon'):
            assert lo>0,(stamp,key,lo)
        if key=='nut':
            assert lo>=0,(stamp,key,lo)
        assert b'rotorWalls' in data and b'tankWalls' in data
        rows.append([stamp,key,lo,hi,len(a)])
with output.open('w') as stream:
    w=csv.writer(stream)
    w.writerow(['time_s','field','component_min','component_max','components'])
    w.writerows(rows)

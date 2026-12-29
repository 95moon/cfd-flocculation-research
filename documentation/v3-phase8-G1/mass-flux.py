"""Integrate the actual relative volumetric flux on every closed-wall patch."""
import csv
import re
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parent
records = []
for grid, case in (('G0','v3-phase7-A0'), ('G1','v3-phase8-G1')):
    for frame in range(601,751):
        field = root.parents[1] / 'case' / case / format(frame/10,'g') / 'phi'
        walls = field.read_bytes().split(b'boundaryField')[-1]
        for patch in ('tankWalls', 'rotorWalls'):
            block = walls.split(patch.encode(),1)[1].split(b'value',1)[1].strip()
            if block.startswith(b'uniform '):
                assert float(block.split(b';',1)[0].split()[1]) == 0.0
                net = absolute = peak = 0.0
            else:
                match = re.match(rb'nonuniform\s+List<scalar>\s+(\d+)\s*\(',block)
                values = np.frombuffer(block,dtype='<f8',offset=match.end(),count=int(match[1]))
                assert np.isfinite(values).all()
                net, absolute, peak = values.sum(), np.abs(values).sum(), np.abs(values).max()
            records.append([grid, frame/10, patch, net, absolute, peak])
with (root/'mass-flux.csv').open('w',newline='') as output:
    writer = csv.writer(output)
    writer.writerow(['grid','time_s','patch','net_m3_per_s','L1_m3_per_s','maxFaceFlux_m3_per_s'])
    writer.writerows(records)

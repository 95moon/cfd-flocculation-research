"""Sample both velocity fields at the same interior physical coordinates."""
import csv
import sys
from pathlib import Path
import numpy as np
from paraview import servermanager
from paraview.simple import ForceTime, OpenFOAMReader, ResampleToImage
from vtkmodules.util.numpy_support import vtk_to_numpy
from vtkmodules.vtkCommonCore import vtkSMPTools
vtkSMPTools.Initialize(1)

root = Path(__file__).resolve().parent
project = root.parents[1]
test = '--test' in sys.argv
time = 60.1 if test else 75.0
arrays = []
for case in ('v3-phase7-A0', 'v3-phase7-A0' if test else 'v3-phase8-G1'):
    reader = OpenFOAMReader(FileName=str(project / 'case' / case / 'base.foam'))
    reader.MeshRegions = ['internalMesh']
    reader.CellArrays = ['U','epsilon']
    reader.UpdatePipelineInformation()
    assert time in reader.TimestepValues
    fixed = ForceTime(Input=reader)
    fixed.ForcedTime = time
    fixed.IgnorePipelineTime = 1
    sample = ResampleToImage(Input=fixed)
    sample.UseInputBounds = 0
    # Staggered grid avoids aligning with the tank walls and extruded layers.
    sample.SamplingBounds = [-.14817,.14867,-.14893,.14821,.00197,.34859]
    sample.SamplingDimensions = [81,81,91]
    sample.UpdatePipeline()
    image = servermanager.Fetch(sample)
    pd = image.GetPointData()
    arrays.append((vtk_to_numpy(pd.GetArray('U')).copy(),
                   vtk_to_numpy(pd.GetArray('vtkValidPointMask')).copy(),
                   vtk_to_numpy(pd.GetArray('epsilon')).copy(),
                   tuple(image.GetOrigin()), tuple(image.GetSpacing()), tuple(image.GetDimensions())))

ua, va, ea, origin, spacing, dimensions = arrays[0]
ub, vb, eb, origin_b, spacing_b, dimensions_b = arrays[1]
assert (origin, spacing, dimensions) == (origin_b, spacing_b, dimensions_b)
common = (va > 0) & (vb > 0)
assert common.sum() > .9 * len(common)
relative_l2 = np.linalg.norm(ub[common] - ua[common]) / np.linalg.norm(ua[common])
if test:
    print('Repeatability relative L2', relative_l2)
    assert relative_l2 < .001
else:
    with (root / 'spatial-velocity.csv').open('w', newline='') as stream:
        results = csv.writer(stream)
        results.writerow(['time', 'points', 'commonFluid', 'relativeVectorL2'])
        results.writerow([time, len(common), common.sum(), relative_l2])

if not test:
    def nearest95(source, target):
        projection = np.concatenate([np.linalg.norm(batch[:,None]-target[None,:],axis=2).min(axis=1)
                                     for batch in np.array_split(source, max(1,len(source)//128))])
        return np.percentile(projection,95)

    x, y, z = [offset + step * np.arange(count)
               for offset, step, count in zip(origin, spacing, dimensions)]
    zz, yy, xx = np.meshgrid(z, y, x, indexing='ij')
    positions = np.c_[xx.ravel(), yy.ravel(), zz.ravel()]
    rr = np.linalg.norm(positions[:, :2], axis=1)
    inside = common & (rr >= .073) & (rr <= .088) & (abs(positions[:,2] - .175) <= .052)
    threshold = float((root/'tip-threshold.txt').read_text())
    high0, high1 = inside & (ea > threshold), inside & (eb > threshold)
    points0, points1 = positions[high0], positions[high1]
    header = ['time','threshold','tipPoints','G0highPoints','G1highPoints','intersection',
              'union','Jaccard','G0toG1_nearest_p95_m','G1toG0_nearest_p95_m']
    with (root/'spatial-tip.csv').open('w', newline='') as stream:
        results = csv.writer(stream)
        results.writerow(header)
        results.writerow([time, threshold, inside.sum(), high0.sum(), high1.sum(),
                          (high0 & high1).sum(), (high0 | high1).sum(),
                          (high0 & high1).sum()/(high0 | high1).sum(),
                          nearest95(points0,points1),
                          nearest95(points1,points0)])
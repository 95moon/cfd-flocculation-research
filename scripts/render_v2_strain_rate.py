from paraview.simple import *

case = r"E:\CFD_Flocculation_Demo\case\mixing-tank-v2-opt\mixing-tank-v2-opt.foam"
out = r"E:\CFD_Flocculation_Demo\results\mixing_tank_v2_strain_rate_t1s.png"

reader = OpenFOAMReader(FileName=case)
reader.MeshRegions = ['internalMesh']
reader.CellArrays = ['U']
reader.UpdatePipeline(1.0)

mesh = MergeBlocks(Input=reader)
mesh.UpdatePipeline(1.0)

grad = Gradient(Input=mesh)
grad.ScalarArray = ['CELLS', 'U']
grad.ResultArrayName = 'GradU'
grad.ComputeGradient = 1
grad.UpdatePipeline(1.0)

pf = ProgrammableFilter(Input=grad)
pf.OutputDataSetType = 'vtkUnstructuredGrid'
pf.Script = """
import numpy as np
from vtk.util.numpy_support import vtk_to_numpy, numpy_to_vtk
inp = self.GetInput()
out = self.GetOutput()
out.ShallowCopy(inp)
grad = vtk_to_numpy(inp.GetCellData().GetArray('GradU'))
G = grad.reshape((-1, 3, 3))
D = 0.5*(G + np.transpose(G, (0, 2, 1)))
S = np.sqrt(2.0*np.sum(D*D, axis=(1, 2)))
arr = numpy_to_vtk(S, deep=1)
arr.SetName('StrainRateMagnitude')
out.GetCellData().AddArray(arr)
"""
pf.UpdatePipeline(1.0)

ainfo = pf.GetDataInformation().GetCellDataInformation().GetArrayInformation('StrainRateMagnitude')
print("STRAIN_RATE_RANGE", ainfo.GetComponentRange(0))

sl = Slice(registrationName='Mid-height strain-rate slice', Input=pf)
sl.SliceType = 'Plane'
sl.SliceType.Origin = [0.0, 0.0, 0.175]
sl.SliceType.Normal = [0.0, 0.0, 1.0]
sl.UpdatePipeline(1.0)

view = CreateView('RenderView')
view.ViewSize = [1400, 1000]
view.Background = [0.96, 0.97, 0.98]
view.OrientationAxesVisibility = 1
display = Show(sl, view)
display.Representation = 'Surface'
ColorBy(display, ('CELLS', 'StrainRateMagnitude'))
display.RescaleTransferFunctionToDataRange(True, False)

lut = GetColorTransferFunction('StrainRateMagnitude')
lut.ApplyPreset('Cool to Warm (Extended)', True)
bar = GetScalarBar(lut, view)
bar.Title = 'Strain-rate magnitude'
bar.ComponentTitle = 'sqrt(2 D:D) (1/s)'
bar.TitleFontSize = 16
bar.LabelFontSize = 13
display.SetScalarBarVisibility(view, True)

view.CameraFocalPoint = [0.0, 0.0, 0.175]
view.CameraPosition = [0.0, 0.0, 1.8]
view.CameraViewUp = [0.0, 1.0, 0.0]
view.CameraParallelProjection = 1
view.CameraParallelScale = 0.24
Render()
SaveScreenshot(out, view, ImageResolution=[1400, 1000])
print("STRAIN_RATE_SCREENSHOT", out)

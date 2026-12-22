from paraview.simple import *

case = r"E:\CFD_Flocculation_Demo\case\mixing-tank-v2-opt\mixing-tank-v2-opt.foam"
out = r"E:\CFD_Flocculation_Demo\results\mixing_tank_v2_velocity_slice_t025.png"

reader = OpenFOAMReader(FileName=case)
reader.MeshRegions = ['internalMesh']
reader.CellArrays = ['U']
reader.UpdatePipeline(0.25)
print("TIMESTEPS", list(reader.TimestepValues))
print("READ_TIME", reader.GetDataInformation().GetNumberOfCells())

sl = Slice(registrationName='Mid-height velocity slice', Input=reader)
sl.SliceType = 'Plane'
sl.SliceType.Origin = [0.0, 0.0, 0.175]
sl.SliceType.Normal = [0.0, 0.0, 1.0]
sl.UpdatePipeline(0.25)

view = GetActiveViewOrCreate('RenderView')
view.ViewSize = [1400, 1000]
view.Background = [0.96, 0.97, 0.98]
view.OrientationAxesVisibility = 1

display = Show(sl, view)
display.Representation = 'Surface'
ColorBy(display, ('CELLS', 'U', 'Magnitude'))
display.RescaleTransferFunctionToDataRange(True, False)

lut = GetColorTransferFunction('U')
lut.ApplyPreset('Cool to Warm (Extended)', True)
display.SetScalarBarVisibility(view, True)
bar = GetScalarBar(lut, view)
bar.Title = 'Velocity magnitude'
bar.ComponentTitle = '|U| (m/s)'
bar.TitleFontSize = 18
bar.LabelFontSize = 14

view.CameraFocalPoint = [0.0, 0.0, 0.175]
view.CameraPosition = [0.0, 0.0, 1.8]
view.CameraViewUp = [0.0, 1.0, 0.0]
view.CameraParallelProjection = 1
view.CameraParallelScale = 0.24
Render()
SaveScreenshot(out, view, ImageResolution=[1400, 1000])
print("VELOCITY_SLICE_SCREENSHOT", out)

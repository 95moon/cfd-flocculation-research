from paraview.simple import *

case = r"E:\CFD_Flocculation_Demo\case\mixing-tank-v2-opt\mixing-tank-v2-opt.foam"
out = r"E:\CFD_Flocculation_Demo\results\mixing_tank_v2_mesh_preview.png"

reader = OpenFOAMReader(FileName=case)
reader.MeshRegions = ['internalMesh', 'patch/rotorWalls', 'patch/tankWalls']
reader.CellArrays = ['U', 'p', 'k', 'epsilon', 'nut']
reader.UpdatePipeline()

info = reader.GetDataInformation()
print("POINTS", info.GetNumberOfPoints())
print("CELLS", info.GetNumberOfCells())

view = GetActiveViewOrCreate('RenderView')
view.ViewSize = [1400, 1000]
view.Background = [0.96, 0.97, 0.98]
view.OrientationAxesVisibility = 1

display = Show(reader, view)
display.Representation = 'Surface With Edges'
ColorBy(display, ('FIELD', 'vtkBlockColors'))
display.LineWidth = 1.0
display.Opacity = 1.0

view.CameraFocalPoint = [0.0, 0.0, 0.175]
view.CameraPosition = [0.72, -0.92, 0.72]
view.CameraViewUp = [0.0, 0.0, 1.0]
view.CameraParallelProjection = 1
view.CameraParallelScale = 0.28
Render()
SaveScreenshot(out, view, ImageResolution=[1400, 1000])
print("SCREENSHOT", out)

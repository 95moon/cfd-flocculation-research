from paraview.simple import *

case = r"E:\CFD_Flocculation_Demo\case\mixing-tank-v2-opt\mixing-tank-v2-opt.foam"
out = r"E:\CFD_Flocculation_Demo\results\mixing_tank_v2_geometry.png"

tank = OpenFOAMReader(FileName=case)
tank.MeshRegions = ['patch/tankWalls']
tank.UpdatePipeline()

rotor = OpenFOAMReader(FileName=case)
rotor.MeshRegions = ['patch/rotorWalls']
rotor.UpdatePipeline()

view = GetActiveViewOrCreate('RenderView')
view.ViewSize = [1400, 1000]
view.Background = [0.96, 0.97, 0.98]
view.OrientationAxesVisibility = 1

tankDisplay = Show(tank, view)
tankDisplay.Representation = 'Surface'
tankDisplay.Opacity = 0.16
ColorBy(tankDisplay, ('FIELD', 'vtkBlockColors'))

rotorDisplay = Show(rotor, view)
rotorDisplay.Representation = 'Surface With Edges'
rotorDisplay.LineWidth = 1.2
ColorBy(rotorDisplay, ('FIELD', 'vtkBlockColors'))

view.CameraFocalPoint = [0.0, 0.0, 0.175]
view.CameraPosition = [0.72, -0.92, 0.72]
view.CameraViewUp = [0.0, 0.0, 1.0]
view.CameraParallelProjection = 1
view.CameraParallelScale = 0.25
Render()
SaveScreenshot(out, view, ImageResolution=[1400, 1000])
print("GEOMETRY_SCREENSHOT", out)

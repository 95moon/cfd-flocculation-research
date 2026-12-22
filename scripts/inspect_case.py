from paraview.simple import *
case = OpenFOAMReader(FileName=r'E:\\CFD_Flocculation_Demo\\case\\mixing-tank-v1\\mixing-tank-v1.foam')
case.MeshRegions = ['internalMesh']
case.UpdatePipeline()
info = case.GetDataInformation()
print('DATASET_TYPE:', info.GetDataSetTypeAsString())
print('POINTS:', info.GetNumberOfPoints())
print('CELLS:', info.GetNumberOfCells())
print('BOUNDS:', info.GetBounds())
view = GetActiveViewOrCreate('RenderView')
rep = Show(case, view)
rep.Representation = 'Surface With Edges'
view.ResetCamera()
Render()
SaveScreenshot(r'E:\\CFD_Flocculation_Demo\\results\\mixing_tank_mesh_check.png', view, ImageResolution=[1400, 1000])
print('SCREENSHOT_SAVED')

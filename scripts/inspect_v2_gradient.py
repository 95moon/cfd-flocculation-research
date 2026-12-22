from paraview.simple import *
case = r"E:\CFD_Flocculation_Demo\case\mixing-tank-v2-opt\mixing-tank-v2-opt.foam"
reader = OpenFOAMReader(FileName=case)
reader.MeshRegions = ['internalMesh']
reader.CellArrays = ['U']
reader.UpdatePipeline(1.0)
g = Gradient(Input=reader)
g.ScalarArray = ['CELLS', 'U']
g.ResultArrayName = 'GradU'
g.ComputeGradient = 1
g.UpdatePipeline(1.0)
a = g.GetDataInformation().GetCellDataInformation().GetArrayInformation('GradU')
print("COMPONENTS", a.GetNumberOfComponents())
for i in range(a.GetNumberOfComponents()):
    print("COMPONENT", i, a.GetComponentName(i))

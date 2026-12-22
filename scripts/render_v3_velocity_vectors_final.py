from paraview.simple import *

case = r"E:\CFD_Flocculation_Demo\case\mixing-tank-v3-300k\mixing-tank-v3-300k.foam"
out = r"E:\CFD_Flocculation_Demo\results\v3_velocity_vectors_t3s.png"
t = 2.9999245

reader = OpenFOAMReader(FileName=case)
reader.MeshRegions = ['internalMesh']
reader.CellArrays = ['U']
reader.UpdatePipeline(t)

sl = Slice(registrationName='V3 mid-height slice', Input=reader)
sl.SliceType = 'Plane'
sl.SliceType.Origin = [0.0, 0.0, 0.175]
sl.SliceType.Normal = [0.0, 0.0, 1.0]
sl.UpdatePipeline(t)

ctp = CellDatatoPointData(registrationName='Velocity to points', Input=sl)
ctp.UpdatePipeline(t)

uv = Calculator(registrationName='Horizontal velocity vector', Input=ctp)
uv.ResultArrayName = 'Uxy'
uv.Function = 'U_X*iHat + U_Y*jHat'
uv.UpdatePipeline(t)

uvmag = Calculator(registrationName='Horizontal velocity magnitude', Input=uv)
uvmag.ResultArrayName = 'UxyMagnitude'
uvmag.Function = 'sqrt(U_X^2 + U_Y^2)'
uvmag.UpdatePipeline(t)

view = CreateView('RenderView')
view.ViewSize = [1600, 1200]
view.Background = [0.96, 0.97, 0.98]
view.OrientationAxesVisibility = 1
view.CameraFocalPoint = [0.0, 0.0, 0.175]
view.CameraPosition = [0.0, 0.0, 1.8]
view.CameraViewUp = [0.0, 1.0, 0.0]
view.CameraParallelProjection = 1
view.CameraParallelScale = 0.235

base = Show(uvmag, view)
base.Representation = 'Surface'
ColorBy(base, ('POINTS', 'UxyMagnitude'))
base.RescaleTransferFunctionToDataRange(True, False)
lut = GetColorTransferFunction('UxyMagnitude')
lut.ApplyPreset('Cool to Warm (Extended)', True)
bar = GetScalarBar(lut, view)
bar.Title = 'Horizontal velocity magnitude'
bar.ComponentTitle = '|Uxy| (m/s)'
bar.TitleFontSize = 18
bar.LabelFontSize = 14
base.SetScalarBarVisibility(view, True)

glyph = Glyph(registrationName='Velocity arrows', Input=uv, GlyphType='Arrow')
glyph.OrientationArray = ['POINTS', 'Uxy']
glyph.ScaleArray = ['POINTS', 'Uxy']
glyph.ScaleFactor = 0.040
glyph.GlyphMode = 'Every Nth Point'
glyph.Stride = 16
glyph.UpdatePipeline(t)

gd = Show(glyph, view)
gd.Representation = 'Surface'
gd.DiffuseColor = [0.08, 0.08, 0.08]
gd.AmbientColor = [0.08, 0.08, 0.08]
gd.Specular = 0.0
Render()
SaveScreenshot(out, view, ImageResolution=[1600, 1200])
print('V3_VECTOR_IMAGE', out)


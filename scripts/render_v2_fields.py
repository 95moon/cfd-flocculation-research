from paraview.simple import *

case = r"E:\CFD_Flocculation_Demo\case\mixing-tank-v2-opt\mixing-tank-v2-opt.foam"
outdir = r"E:\CFD_Flocculation_Demo\results"

reader = OpenFOAMReader(FileName=case)
reader.MeshRegions = ['internalMesh']
reader.CellArrays = ['U', 'k', 'epsilon']
reader.UpdatePipeline(1.0)

sl = Slice(registrationName='Mid-height slice', Input=reader)
sl.SliceType = 'Plane'
sl.SliceType.Origin = [0.0, 0.0, 0.175]
sl.SliceType.Normal = [0.0, 0.0, 1.0]
sl.UpdatePipeline(1.0)

plots = [
    ('U', 'Magnitude', 'Velocity magnitude', 'm/s', 'mixing_tank_v2_velocity_t1s.png'),
    ('k', None, 'Turbulent kinetic energy', 'm^2/s^2', 'mixing_tank_v2_k_t1s.png'),
    ('epsilon', None, 'Turbulent kinetic energy dissipation rate', 'm^2/s^3', 'mixing_tank_v2_epsilon_t1s.png')
]

for field, component, title, units, filename in plots:
    view = CreateView('RenderView')
    view.ViewSize = [1400, 1000]
    view.Background = [0.96, 0.97, 0.98]
    view.OrientationAxesVisibility = 1
    display = Show(sl, view)
    display.Representation = 'Surface'
    view.CameraFocalPoint = [0.0, 0.0, 0.175]
    view.CameraPosition = [0.0, 0.0, 1.8]
    view.CameraViewUp = [0.0, 1.0, 0.0]
    view.CameraParallelProjection = 1
    view.CameraParallelScale = 0.24

    if component:
        ColorBy(display, ('CELLS', field, component))
    else:
        ColorBy(display, ('CELLS', field))
    display.RescaleTransferFunctionToDataRange(True, False)
    lut = GetColorTransferFunction(field)
    lut.ApplyPreset('Cool to Warm (Extended)', True)
    bar = GetScalarBar(lut, view)
    bar.Title = title
    bar.ComponentTitle = units
    bar.TitleFontSize = 16
    bar.LabelFontSize = 13
    display.SetScalarBarVisibility(view, True)
    Render()
    SaveScreenshot(outdir + '\\' + filename, view, ImageResolution=[1400, 1000])
    print("SAVED_FIELD", field, filename)
    Delete(view)

print("POSTPROCESS_COMPLETE")

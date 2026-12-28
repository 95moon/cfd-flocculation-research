from paraview.simple import *
from pathlib import Path
O=Path(__file__).resolve().parent
D=O.parents[1]/'case/v3-45-mpi16'
r=OpenFOAMReader(FileName=str(D/'base.foam'));r.MeshRegions=['internalMesh'];r.CellArrays=['U','k','epsilon'];r.SkipZeroTime=0;r.UpdatePipelineInformation()
assert len(r.TimestepValues)==151
s=Slice(Input=CellDatatoPointData(Input=r));s.SliceType.Origin=[0,0,.175];s.SliceType.Normal=[0,0,1]
v=GetActiveViewOrCreate('RenderView');v.ViewSize=[680,540];v.UseColorPaletteForBackground=0;v.Background=[1]*3;v.CameraParallelProjection=1
d=Show(s,v);v.CameraPosition=[0,0,1];v.CameraFocalPoint=[0,0,.175];v.CameraViewUp=[0,1,0];v.CameraParallelScale=.187
stamp=AnnotateTimeFilter(Input=r);stamp.Format='MRF   {time:.1f} s';Show(stamp,v).Color=[0,0,0]
for name,m,unit in [('U',.55,'m/s'),('k',.022,'m2/s2'),('epsilon',.12,'m2/s3')]:
 ColorBy(d,('POINTS',name,'Magnitude') if name=='U' else ('POINTS',name))
 lut=GetColorTransferFunction(name);lut.RGBPoints=[0,.04,.10,.25,m*.32,.03,.55,.65,m*.65,.96,.82,.25,m,.78,.12,.03];lut.ColorSpace='RGB';lut.RescaleTransferFunction(0,m);lut.AutomaticRescaleRangeMode='Never'
 d.SetScalarBarVisibility(v,True);bar=GetScalarBar(lut,v);bar.TitleColor=[0,0,0];bar.LabelColor=[0,0,0];bar.Title=name+' '+unit
 for t in [30,35,40,45]:
  v.ViewTime=t;s.UpdatePipeline(t);Render(v);SaveScreenshot(str(O/(name+str(t)+'.png')),v)
 d.SetScalarBarVisibility(v,False)

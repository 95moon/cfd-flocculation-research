from paraview.simple import *
from pathlib import Path
import os
D=Path(__file__).resolve().parent
os.chdir(D)
r=OpenFOAMReader(FileName=str(D/'base.foam'));r.MeshRegions=['internalMesh'];r.CellArrays=['U','k','epsilon','p'];r.SkipZeroTime=1;r.UpdatePipelineInformation()
times=list(r.TimestepValues);assert len(times)==150 and all(abs(t-i/10)<1e-7 for i,t in enumerate(times,1));print(times,flush=True)
r=CellDatatoPointData(Input=r)
v=GetActiveViewOrCreate('RenderView');v.ViewSize=[860,720];v.UseColorPaletteForBackground=0;v.Background=[1]*3;v.CameraParallelProjection=1
def section(norm):
 s=Slice(Input=r);s.SliceType.Origin=[0,0,.175];s.SliceType.Normal=norm;return s
h=section([0,0,1]);z=section([0,1,0])
def draw(obj,name,var='U',angle=(0,0,1),scale=.188,limit=.65,vec=True):
 HideAll(v);v.ViewTime=times[-1];obj.UpdatePipeline(times[-1]);d=Show(obj,v)
 ColorBy(d,('POINTS',var,'Magnitude') if vec else ('POINTS',var))
 lut=GetColorTransferFunction(var);lut.RGBPoints=[0,.04,.10,.25,limit*.32,.03,.55,.65,limit*.65,.96,.82,.25,limit,.78,.12,.03];lut.ColorSpace='RGB';lut.RescaleTransferFunction(0,limit);lut.AutomaticRescaleRangeMode='Never'
 d.SetScalarBarVisibility(v,True);bar=GetScalarBar(lut,v);bar.TitleColor=[0,0,0];bar.LabelColor=[0,0,0];bar.Title=var+' '+dict(U='[m/s]',epsilon='[m2/s3]',k='[m2/s2]',GradU='[1/s]')[var]
 v.CameraFocalPoint=[0,0,.175];v.CameraPosition=[angle[0],angle[1],angle[2]+.175];v.CameraViewUp=[0,1,0] if angle[2]==1 else [0,0,1];v.CameraParallelScale=scale
 if name in ('detail','gradient'):
  bar.TitleColor=[1,1,1];bar.LabelColor=[1,1,1]
 Render(v);SaveScreenshot(name+'.png',v)
draw(h,'horizontal')
draw(z,'vertical',angle=(0,-1,0),scale=.2)
draw(h,'detail',scale=.099)
draw(h,'tke','k',limit=.04,vec=False)
draw(h,'dissipation','epsilon',limit=.25,vec=False)
g=Gradient(Input=r);g.ScalarArray=['POINTS','U'];g.ResultArrayName='GradU'
s=Slice(Input=g);s.SliceType.Origin=[0,0,.175];s.SliceType.Normal=[0,0,1]
draw(s,'gradient','GradU',scale=.1,limit=30)
from paraview import servermanager
from vtkmodules.util.numpy_support import vtk_to_numpy
import numpy as np
g.UpdatePipeline(times[-1])
data=servermanager.Fetch(g)
if data.IsA('vtkMultiBlockDataSet'):
 it=data.NewIterator();it.InitTraversal();block=it.GetCurrentDataObject();it.GoToNextItem();assert it.IsDoneWithTraversal();data=block
xyz=vtk_to_numpy(data.GetPoints().GetData())
pd=data.GetPointData()
radius=np.linalg.norm(xyz[:,:2],axis=1)
with open('spatial.csv','w') as out:
 print('s,region,variable,points,p50,p95,max,x,y,z',file=out)
 for region,sel in [('sweep',(radius>=.01)&(radius<=.075)&(abs(xyz[:,2]-.175)<=.040001)),('outer',radius>.115)]:
  for name in ('GradU','epsilon','k','U'):
   a0=vtk_to_numpy(pd.GetArray(name))[sel]
   u=np.linalg.norm(a0,axis=1) if a0.ndim==2 else a0
   assert np.isfinite(u).all()
   print(times[-1],region,name,len(u),*np.percentile(u,[50,95,100]),*xyz[sel][np.argmax(u)],sep=',',file=out)
a=Glyph(Input=h,GlyphType='Arrow');a.OrientationArray=['POINTS','U'];a.ScaleArray=['POINTS','U'];a.ScaleFactor=.032;a.MaximumNumberOfSamplePoints=950
draw(a,'vectors')
st=StreamTracer(Input=r,SeedType='Point Cloud');st.Vectors=['POINTS','U'];st.SeedType.Center=[0,0,.175];st.SeedType.Radius=.116;st.SeedType.NumberOfPoints=65;st.MaximumStreamlineLength=.48
draw(st,'streamlines',angle=(1,-1,.6),scale=.235)
cut=Clip(Input=r);cut.ClipType.Origin=[0,0,.175];cut.ClipType.Normal=[1,0,0]
draw(cut,'overall',angle=(1,-1,.6),scale=.29)
draw(h,'horizontal')
SaveState('baseline.pvsm')
Path('frames').mkdir(exist_ok=True)
stamp=AnnotateTimeFilter(Input=r);stamp.Format='MRF   t = {time:.1f} s';Show(stamp,v).Color=[0,0,0]
for i,t in enumerate(times):
 v.ViewTime=t;Render(v);SaveScreenshot('frames/%04d.png'%i,v)

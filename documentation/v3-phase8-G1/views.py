"""Render paired OpenFOAM fields and an epsilon difference on a common plane."""
from pathlib import Path
import sys
from paraview.simple import *
from vtkmodules.vtkCommonCore import vtkSMPTools
vtkSMPTools.Initialize(1)
root=Path(__file__).resolve().parent
project=root.parents[1]
test='--test' in sys.argv
time=60.1 if test else 75.
groups={'G0':'v3-phase7-A0','G1':'v3-phase7-A0' if test else 'v3-phase8-G1'}
out=root/'preview' if test else root
out.mkdir(exist_ok=True)
filt={}
for label,case in groups.items():
 reader=OpenFOAMReader(registrationName=label,FileName=str(project/'case'/case/'base.foam'))
 reader.MeshRegions=['internalMesh'];reader.CellArrays=['U','k','epsilon'];reader.UpdatePipelineInformation()
 assert time in reader.TimestepValues
 fixed=ForceTime(Input=reader)
 fixed.ForcedTime=time;fixed.IgnorePipelineTime=1
 gradient=Gradient(Input=fixed)
 gradient.ScalarArray=['CELLS','U'];gradient.ResultArrayName='G'
 grad=Calculator(Input=gradient);grad.AttributeType='Cell Data';grad.ResultArrayName='GradMag'
 grad.Function='sqrt('+ '+'.join(f'G_{i}^2' for i in range(9))+')'
 strain=Calculator(Input=grad);strain.AttributeType='Cell Data';strain.ResultArrayName='StrainRate'
 strain.Function='sqrt(2*(G_0^2+G_4^2+G_8^2)+(G_1+G_3)^2+(G_2+G_6)^2+(G_5+G_7)^2)'
 vel=Calculator(Input=strain);vel.AttributeType='Cell Data';vel.ResultArrayName='Speed';vel.Function='mag(U)'
 vel.UpdatePipeline(time)
 filt[label]=vel
v=GetActiveViewOrCreate('RenderView')
v.ViewSize=[760,580];v.UseColorPaletteForBackground=0;v.Background=[1]*3;v.CameraParallelProjection=1;v.ViewTime=time
tag=Text();tagd=Show(tag,v);tagd.Color=[0]*3;tagd.FontSize=14;tagd.WindowLocation='Upper Left Corner'
def camera(mode):
 if mode=='3D':pos,point,up,scale=[.7,-.75,.65],[0,0,.175],[0,0,1],.275
 elif mode=='vertical':pos,point,up,scale=[0,-1,.175],[0,0,.175],[0,0,1],.205
 elif mode in ('tip','upper-tip'):pos,point,up,scale=[0,-.075,1],[0,-.075,.139 if mode=='tip' else .2125],[0,1,0],.034
 else:pos,point,up,scale=[0,0,1],[0,0,.175],[0,1,0],.175
 v.CameraPosition=pos;v.CameraFocalPoint=point;v.CameraViewUp=up;v.CameraParallelScale=scale
def shot(proxy,field,unit,high,mode,name,label,lo=0,association='CELLS',opacity=1):
 disp=Show(proxy,v);disp.Opacity=opacity
 ColorBy(disp,(association,field))
 lut=GetColorTransferFunction(field)
 lut.RGBPoints=([lo,.1,.28,.65,0,.96,.96,.96,high,.76,.14,.11] if lo<0 else [0,.06,.13,.3,high*.4,.02,.54,.65,high*.72,.97,.82,.16,high,.77,.14,.04])
 lut.NanColor=[.2,.2,.2];lut.ColorSpace='RGB';lut.AutomaticRescaleRangeMode='Never';lut.RescaleTransferFunction(lo,high)
 disp.SetScalarBarVisibility(v,True);bar=GetScalarBar(lut,v);bar.TitleColor=[0]*3;bar.LabelColor=[0]*3
 bar.Title=field+' ['+unit+']';bar.ComponentTitle=''
 section={'3D':'3D','horizontal':'z = 0.175 m','vertical':'y = 0 m','tip':'z = 0.139 m','upper-tip':'z = 0.2125 m'}[mode]
 tag.Text=f'{label}    {time:g} s    {section}'
 camera(mode);Render(v);SaveScreenshot(str(out/(name+'.png')),v)
 disp.SetScalarBarVisibility(v,False)
 Hide(proxy,v)
for label,source in filt.items():
 h=Slice(registrationName=label+' horizontal',Input=source);h.SliceType.Normal=[0,0,1];h.SliceType.Origin=[0,0,.175]
 vcut=Slice(registrationName=label+' vertical',Input=source);vcut.SliceType.Normal=[0,1,0];vcut.SliceType.Origin=[0,0,.175]
 tip=Slice(registrationName=label+' tip',Input=source);tip.SliceType.Normal=[0,0,1];tip.SliceType.Origin=[0,0,.139]
 configs=[('Speed','m/s',.65),('k','m2/s2',.024),('epsilon','m2/s3',.12),('GradMag','1/s',65),('StrainRate','1/s',65)]
 for field,unit,hi in configs:
  shot(h,field,unit,hi,'horizontal',label+'_xy_'+field,label)
  if field=='Speed':shot(vcut,field,unit,hi,'vertical',label+'_xz_'+field,label)
  if field in ('epsilon','GradMag','StrainRate'):shot(tip,field,unit,1.85 if field=='epsilon' else 230,'tip',label+'_tip_'+field,label)
 upper=Slice(registrationName=label+' upper tip',Input=source);upper.SliceType.Normal=[0,0,1];upper.SliceType.Origin=[0,0,.2125]
 shot(upper,'epsilon','m2/s3',1.85,'upper-tip',label+'_upper-tip_epsilon',label)
 a=Show(h,v);b=Show(vcut,v);a.Opacity=.84;b.Opacity=.84
 for d in (a,b):ColorBy(d,('CELLS','Speed'))
 shot(h,'Speed','m/s',.65,'3D',label+'_3D',label,opacity=.88)
 Hide(vcut,v)
 points=CellDatatoPointData(Input=source)
 structure=Contour(Input=points);structure.ContourBy=['POINTS','Speed'];structure.Isosurfaces=[.12,.26,.43]
 outline=Outline(Input=source);outlined=Show(outline,v);outlined.DiffuseColor=[.32,.36,.41];outlined.AmbientColor=[.32,.36,.41]
 shot(structure,'Speed','m/s',.65,'3D',label+'_speed-isosurfaces',label,association='POINTS',opacity=.52)
 Hide(outline,v)
plane=Plane()
plane.Origin=[-.035,-.109,.139];plane.Point1=[.035,-.109,.139];plane.Point2=[-.035,-.041,.139];plane.XResolution=140;plane.YResolution=136
samples=[]
for g in ['G0','G1']:
 f=ResampleWithDataset(SourceDataArrays=filt[g],DestinationMesh=plane);f.PassPointArrays=0
 f.UpdatePipeline(time);samples.append(f)
import numpy as np
from paraview import servermanager
from vtkmodules.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from vtkmodules.vtkIOXML import vtkXMLPolyDataWriter
a,b=[servermanager.Fetch(f) for f in samples]
pa=a.GetPointData();pb=b.GetPointData()
valid=(vtk_to_numpy(pa.GetArray('vtkValidPointMask'))>0)&(vtk_to_numpy(pb.GetArray('vtkValidPointMask'))>0)
assert valid.any()
for field in ('epsilon','GradMag','StrainRate'):
    vals=vtk_to_numpy(pb.GetArray(field))-vtk_to_numpy(pa.GetArray(field))
    vals[~valid]=np.nan
    obj=numpy_to_vtk(vals,deep=True);obj.SetName(field+'_delta');pb.AddArray(obj)
writer=vtkXMLPolyDataWriter();writer.SetInputData(b);writer.SetFileName(str(out/'difference.vtp'))
assert writer.Write()==1
diff=XMLPolyDataReader(FileName=[str(out/'difference.vtp')])
for name,unit,lim in [('epsilon','m2/s3',.8),('GradMag','1/s',120.),('StrainRate','1/s',120.)]:
 shot(diff,name+'_delta',unit,lim,'tip','difference_'+name,'G1 - G0',-lim,'POINTS')
camera('tip');tag.Text=f'G1 - G0    {time:g} s    epsilon'
d=Show(diff,v);ColorBy(d,('POINTS','epsilon_delta'));d.SetScalarBarVisibility(v,True)
SaveState(str(out/'compare.pvsm'))

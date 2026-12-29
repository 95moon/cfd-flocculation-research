from paraview.simple import *
from pathlib import Path
O=Path(__file__).resolve().parent
D=O.parents[1]/'case/v3-60-mpi16'
reader=OpenFOAMReader(FileName=str(D/'base.foam'));reader.MeshRegions=['internalMesh'];reader.CellArrays=['U','k','epsilon'];reader.SkipZeroTime=0;reader.UpdatePipelineInformation()
assert reader.TimestepValues[-1]==60
v=GetActiveViewOrCreate('RenderView');v.ViewSize=[1260,990];v.UseColorPaletteForBackground=0;v.Background=[1]*3;v.CameraParallelProjection=1
v.ViewTime=60
r=CellDatatoPointData(Input=reader)
def cut(src,z=.175,vertical=False):
 s=Slice(Input=src);s.SliceType.Origin=[0,0,z];s.SliceType.Normal=[0,1,0] if vertical else [0,0,1];return s
h=cut(r);z=cut(r,vertical=True)
def draw(src,file,title,var='U',scale=.191,angle=[0,0,1],f=[0,0,.175],overlay=None):
 if scale<.15:
  def crop(obj):
   q=Clip(Input=obj);q.ClipType='Box';q.Invert=1
   q.ClipType.Position=[x-.8*scale for x in f];q.ClipType.Length=[1.6*scale]*3
   return q
  src=crop(src)
  if overlay:overlay=arrows(crop(c2),'InPlane',.004,True)
 HideAll(v);v.ViewTime=60;src.UpdatePipeline(60)
 d=Show(src,v);vec=var in ('U','GradU')
 ColorBy(d,('POINTS',var,'Magnitude') if vec else ('POINTS',var))
 m,unit={'U':(.55,'Speed  [m/s]'),'k':(.022,'k  [m^2/s^2]'),'epsilon':(.12,'epsilon  [m^2/s^3]'),'GradU':(40,'|grad U|  [1/s]'),'Radial':(.18,'Radial velocity  [m/s]')}[var]
 lut=GetColorTransferFunction(var);lut.RGBPoints=[0,.04,.10,.25,m*.32,.03,.55,.65,m*.65,.96,.82,.25,m,.78,.12,.03] if var!='Radial' else [-m,.03,.25,.58,0,.96,.96,.94,m,.76,.14,.04];lut.ColorSpace='RGB';lut.RescaleTransferFunction(-m if var=='Radial' else 0,m);lut.AutomaticRescaleRangeMode='Never'
 d.SetScalarBarVisibility(v,True);bar=GetScalarBar(lut,v);bar.TitleColor=bar.LabelColor=[0,0,0];bar.Title=unit
 if overlay:
  a=Show(overlay,v);a.ColorArrayName=['POINTS',''];a.DiffuseColor=[1,1,1]
 tx=Text();tx.Text=title+'    /    60 s';t=Show(tx,v);t.Color=[.06,.14,.24];t.FontSize=19;t.WindowLocation='Upper Center'
 v.CameraPosition=[a+b for a,b in zip(f,angle)];v.CameraFocalPoint=f;v.CameraViewUp=[0,1,0] if angle[2]==1 else [0,0,1];v.CameraParallelScale=scale
 Render(v);SaveScreenshot(str(O/(file+'.png')),v)
clip=Clip(Input=r);clip.ClipType.Normal=[1,0,0];clip.ClipType.Origin=[0,0,.175]
draw(clip,'01','Velocity   |   cutaway',angle=[1,-1,.63],scale=.35)
draw(h,'02','Velocity   |   z = 0.175 m')
draw(z,'03','Velocity   |   y = 0 m',angle=[0,-1,0],scale=.218)
st=StreamTracer(Input=r,SeedType='Point Cloud');st.Vectors=['POINTS','U'];st.SeedType.Center=[0,0,.175];st.SeedType.Radius=.13;st.SeedType.NumberOfPoints=55;st.MaximumStreamlineLength=.77
tube=Tube(Input=st);tube.Radius=.00072
draw(tube,'04','Streamlines',angle=[1,-1,.48],scale=.275)
draw(h,'05','Turbulent kinetic energy   |   z = 0.175 m','k')
draw(h,'06','Dissipation   |   z = 0.175 m','epsilon')
def arrows(src,key,factor,unit=False):
 a=Glyph(Input=src,GlyphType='Arrow');a.OrientationArray=['POINTS',key];a.ScaleArray=['POINTS',key];a.ScaleFactor=factor;
 if unit:a.ScaleArray=['POINTS','No scale array']
 a.MaximumNumberOfSamplePoints=450 if unit else 750;return a
draw(h,'07','Velocity vectors   |   z = 0.175 m',overlay=arrows(h,'U',.033))
g=Gradient(Input=r);g.ScalarArray=['POINTS','U'];g.ResultArrayName='GradU'
draw(cut(g),'08','Impeller   |   z = 0.175 m','GradU',scale=.11)
draw(cut(r,.139),'09','Blade tip   |   z = 0.139 m','epsilon',scale=.036,f=[0,-.075,.139])
c=Calculator(Input=h);c.ResultArrayName='Radial';c.Function='(coordsX*U_X+coordsY*U_Y)/sqrt(coordsX^2+coordsY^2)'
draw(c,'10','Radial velocity   |   z = 0.175 m','Radial')
c2=Calculator(Input=z);c2.ResultArrayName='InPlane';c2.Function='U_X*iHat+U_Z*kHat'
draw(z,'11','Projected XZ vectors   |   y = 0 m',angle=[0,-1,0],scale=.218,overlay=arrows(c2,'InPlane',.009,True))
draw(cut(r,.139),'A','A   |   lower blade edge   z = 0.139 m','epsilon',scale=.054,f=[.045,0,.139])
draw(c,'B','B   |   discharge   z = 0.175 m','Radial',scale=.056,f=[.095,0,.175])
draw(z,'C','C   |   unit directions   y = 0 m',scale=.083,f=[.10,0,.28],angle=[0,-1,0],overlay=arrows(c2,'InPlane',.115))
draw(h,'02','Velocity   |   z = 0.175 m')
SaveState(str(O/'audit.pvsm'))

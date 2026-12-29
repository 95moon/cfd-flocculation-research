from paraview.simple import *
from pathlib import Path
O=Path(__file__).resolve().parent
v=GetActiveViewOrCreate('RenderView');v.ViewSize=[580,520];v.UseColorPaletteForBackground=0;v.Background=[1]*3;v.CameraParallelProjection=1
label=Text();txt=Show(label,v);txt.Color=[0]*3;txt.FontSize=14;txt.WindowLocation='Upper Left Corner'
for src,params in [('wall',[('tau','Pa',.8,.5),('eff','m2/s',6e-6,5e-6)]),('volume',[('eps','m2/s3',.68,.05),('k','m2/s2',.016,.0015),('gradU','1/s',155,10),('nutRatio','1',60,10)])]:
 readers=[LegacyVTKReader(FileNames=[str(O/(prefix+src+'.vtk'))]) for prefix in ('','end')]
 for name,unit,hi,dx in params:
  for view in ['blade','tip']:
   r=readers[int(view=='tip')];d=Show(r,v);d.Ambient=1;d.Diffuse=0
   if view=='blade':
    v.CameraFocalPoint=[0,0,.175];v.CameraPosition=[.5,-1,.54];v.CameraParallelScale=.104
   else:
    v.CameraFocalPoint=[0,-.075,.175];v.CameraPosition=[0,-1,.175];v.CameraParallelScale=.049
   v.CameraViewUp=[0,0,1]
   for g in ['A0','C0','delta']:
    key=name+'_'+g;ColorBy(d,('CELLS',key));lut=GetColorTransferFunction(key);lut.AutomaticRescaleRangeMode='Never'
    lut.RGBPoints=[-dx,.08,.23,.64,0,.97,.97,.97,dx,.8,.15,.06] if g=='delta' else [0,.08,.1,.27,hi*.4,.02,.55,.63,hi*.75,.99,.77,.2,hi,.8,.12,.03]
    lut.ColorSpace='RGB';lut.RescaleTransferFunction(-dx if g=='delta' else 0,dx if g=='delta' else hi)
    label.Text=('C0 - A0' if g=='delta' else g)+'   '+('Wall' if src=='wall' else 'Owner cells')+'   70-75 s'
    d.SetScalarBarVisibility(v,True);bar=GetScalarBar(lut,v);bar.TitleColor=[0]*3;bar.LabelColor=[0]*3;bar.Title=name+' ['+unit+']';bar.ComponentTitle=''
    Render(v);SaveScreenshot(str(O/(view+'_'+key+'.png')),v)
    d.SetScalarBarVisibility(v,False)
   Hide(r,v)
v.CameraFocalPoint=[0,-.075,.14];v.CameraPosition=[0,-1,.14];v.CameraParallelScale=.011;label.Text='C0 - A0    owner 73464 at z=0.139 m';Show(r,v);ColorBy(d,('CELLS','eps_delta'));d.SetScalarBarVisibility(v,True);GetColorTransferFunction('eps_delta').RescaleTransferFunction(-.05,.05);Render(v);SaveScreenshot(str(O/'target.png'),v);SaveState(str(O/'audit.pvsm'))

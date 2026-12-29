from PIL import Image
from pathlib import Path
import xml.etree.ElementTree as ET
ET.parse('audit.pvsm')
for field in ['tau','eff','eps','k','gradU','nutRatio']:
 for view in ['blade','tip']:
  out=Image.new('RGB',(1740,520),'white')
  for i,g in enumerate(['A0','C0','delta']):
   img=Image.open(f'{view}_{field}_{g}.png')
   assert img.size==(580,520)
   out.paste(img,(580*i,0))
  out.save(f'{view}_{field}.png')
for f,count in [('faces',2128),('owners',1536),('tip',40),('exceptions',553),('moments',1000)]:
 assert len(Path(f+'.csv').read_text().splitlines())==1+count
print('panels, XML and CSV counts OK')

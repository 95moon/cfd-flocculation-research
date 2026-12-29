from pathlib import Path
import csv,hashlib,re
root=Path(__file__).resolve().parents[2]/'case'
with open('inputs.csv') as f:items=list(csv.DictReader(f))
for g,loc in [('frozen','v3-60-mpi16'),('A0','v3-phase7-A0'),('C0','v3-phase7-C0')]:
 d=root/loc
 diff=[]
 for x in items:
  p=d/x['file']
  actual=hashlib.sha256(p.read_bytes()).hexdigest()
  if actual!=x[g]:
   assert g=='C0' and x['file'].startswith('processor') and p.name in ('wallShearStress','yPlus'),p
   diff.append([x['file'],x[g],actual])
 print(g,len(items)-len(diff),'unchanged, regenerated diagnostics',len(diff))
 if diff:
  with open('derived.csv','w',newline='') as out:
   w=csv.writer(out);w.writerow(['file','start','after']);w.writerows(diff)
 if g=='frozen':continue
 ranks=list(csv.DictReader(open(g+'/ranks.csv')))
 assert sorted(int(x['rank']) for x in ranks)==list(range(16)) and all(x['size']=='16' and x['command']=='foamRun' for x in ranks)
 print(g,'16 ranks confirmed')
 for i in range(601,751):
  for field in 'U Uf p k epsilon nut yPlus wallShearStress'.split():
   assert (d/f'{i/10:g}'/field).stat().st_size>100
 print(g,'150 reconstructed fields sets OK')
 log=Path(g+'/log.run').read_text()
 print('warnings',sum(log.count(s) for s in ['FOAM Warning','bounding ','FOAM FATAL']))

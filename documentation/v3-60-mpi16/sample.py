from pathlib import Path
import time,sys,os,csv
out=Path(sys.argv[2]);start=time.monotonic()
prev=None
with (out/'usage.csv').open('w') as f:
 w=csv.writer(f);w.writerow('elapsed ranks cpu_pct rss_MiB available_MiB distinct_cpus'.split())
 while Path('/proc',sys.argv[1]).exists():
  try:
   ranks=[list(map(int,Path('rank.'+str(i)).read_text().split())) for i in range(16)]
   assert all(r==i and n==16 for i,(r,n,p) in enumerate(ranks))
   stats=[Path('/proc',str(p),'stat').read_text().split() for r,n,p in ranks]
   if all(s[1]=='(foamRun)' for s in stats):
    now=time.monotonic();ticks=sum(int(s[13])+int(s[14]) for s in stats)
    if prev:
     avail=int(Path('/proc/meminfo').read_text().split('MemAvailable:')[1].split()[0])
     w.writerow([round(now-start,3),len(stats),round(100*(ticks-prev[1])/(now-prev[0])/os.sysconf('SC_CLK_TCK'),2),sum(int(s[23]) for s in stats)*os.sysconf('SC_PAGE_SIZE')/1048576,avail/1024,len(set(s[38] for s in stats))]);f.flush()
    else:
     (out/'ranks.csv').write_text('rank,size,pid,command\\n'.replace('\\n',chr(10))+''.join(f'{r},{n},{p},foamRun\n' for r,n,p in ranks))
    prev=now,ticks
  except (FileNotFoundError,ValueError):pass
  time.sleep(5)

"""Sample the actual solver ranks every 0.15 s during the bounded short test."""
import csv
import os
import sys
import time
from pathlib import Path
process=Path('/proc')/sys.argv[1]
out=Path(sys.argv[2])
start=time.monotonic()
previous=None
with (out/'usage.csv').open('w') as f:
    writer=csv.writer(f)
    writer.writerow(['elapsed_s','ranks','cpu_pct','rss_MiB','available_MiB','swap_used_MiB'])
    while process.exists():
        try:
            ranks=[tuple(map(int,Path(f'rank.{i}').read_text().split())) for i in range(16)]
            assert all(r==i and n==16 for i,(r,n,p) in enumerate(ranks))
            stats=[Path(f'/proc/{p}/stat').read_text().split() for _,_,p in ranks]
            if all(s[1]=='(foamRun)' for s in stats):
                now=time.monotonic()
                ticks=sum(int(s[13])+int(s[14]) for s in stats)
                mem={row.split(':')[0]:int(row.split()[1]) for row in Path('/proc/meminfo').read_text().splitlines() if row.startswith(('MemAvailable:','SwapTotal:','SwapFree:'))}
                cpu=100*(ticks-previous[1])/(now-previous[0])/os.sysconf('SC_CLK_TCK') if previous else ''
                rss=sum(int(s[23]) for s in stats)*os.sysconf('SC_PAGE_SIZE')/1048576
                writer.writerow([now-start,16,cpu,rss,mem['MemAvailable']/1024,(mem['SwapTotal']-mem['SwapFree'])/1024])
                f.flush()
                if not previous:
                    with (out/'ranks.csv').open('w') as rf:
                        rw=csv.writer(rf)
                        rw.writerow(['rank','size','pid','command'])
                        rw.writerows((*row,'foamRun') for row in ranks)
                previous=now,ticks
        except (FileNotFoundError,ProcessLookupError,IndexError):
            pass
        time.sleep(.15)

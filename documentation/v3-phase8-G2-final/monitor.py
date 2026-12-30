"""Run one continuous solve and preserve the latest verified writes on failure."""
import csv
import math
import os
from pathlib import Path
import re
import signal
import subprocess
import sys
import time

doc = Path(sys.argv[1])
ranks = int(sys.argv[2])
fields = ("U","p","k","epsilon","nut","phi","Uf")
def check_checkpoint(stamp):
    for rank in range(ranks):
        folder = Path(f"processor{rank}") / stamp
        for field in fields:
            file = folder / field
            if not file.is_file() or file.stat().st_size < 512:
                raise RuntimeError(f"incomplete checkpoint: {file}")
        if not (folder / "uniform/time").exists():
            raise RuntimeError(f"missing time metadata: {folder}")

with (doc/"log.formal.selected").open("wb") as log, (doc/"log.formal.selected").open("r",errors="replace") as reader, (doc/"resource.csv").open("w",newline="") as samples:
    command = ["mpirun","--use-hwthread-cpus","--bind-to","none","--mca","btl_vader_single_copy_mechanism","none","-np",str(ranks),
               "sh","-c",'echo "$OMPI_COMM_WORLD_RANK $OMPI_COMM_WORLD_SIZE $$" > rank.$OMPI_COMM_WORLD_RANK; exec foamRun -parallel']
    process = subprocess.Popen(command,stdout=log,stderr=subprocess.STDOUT,start_new_session=True)
    writer = csv.writer(samples)
    writer.writerow(("wall_s","sim_s","ranks_sampled","rss_MiB","available_MiB","swap_used_MiB","cpu_pct"))
    t = 60.
    checkpoint = False
    started = time.monotonic()
    last_sample = 0.
    last_ticks = None
    active = 0
    try:
        while True:
            for line in reader:
                if not line.startswith("sigFpe") and re.search(r"FOAM FATAL|MPI_ABORT|Floating point exception|Segmentation fault",line,re.I):
                    raise RuntimeError(line.strip())
                if re.search(r"(?<!\w)(?:nan|inf)(?!\w)",line,re.I) and ("residual" in line or "Courant" in line or "continuity" in line):
                    raise RuntimeError(line.strip())
                match = re.match(r"Time = ([\d.]+)s",line)
                if match:
                    t = float(match[1])
                    if t > 65 and not checkpoint:
                        check_checkpoint("65")
                        (doc/"checkpoint-65.txt").write_text(f"65 s verified on {ranks} ranks. Continuous solve advanced to {t} s.\n")
                        checkpoint = True
                for key, limit in (("max:",5.),("global =",1e-3)):
                    if (key == "max:" and "Courant Number" in line) or (key == "global =" and "continuity errors" in line):
                        value = float(line.split(key,1)[1].strip().split(",")[0].split()[0])
                        if not math.isfinite(value) or abs(value)>limit:
                            raise RuntimeError(line.strip())
            if process.poll() is not None:
                break
            now = time.monotonic()
            if now-last_sample >= 5:
                ranks_info=[]
                for file in Path.cwd().glob("rank.*"):
                    rank,size,pid = map(int,file.read_text().split())
                    assert size == ranks
                    stat = Path("/proc")/str(pid)/"stat"
                    if stat.exists():
                        proc = stat.read_text().split()
                        if proc[1]=="(foamRun)":
                            ranks_info.append((rank,pid,proc))
                if len(ranks_info)==ranks and not active:
                    with (doc/"actual-ranks.csv").open("w",newline="") as f:
                        cw=csv.writer(f)
                        cw.writerow(("rank","size","pid","command"))
                        cw.writerows((rank,ranks,pid,"foamRun") for rank,pid,_ in sorted(ranks_info))
                    active=1
                mem = {r.split(":")[0]:int(r.split()[1]) for r in Path("/proc/meminfo").read_text().splitlines()
                       if r.startswith(("MemAvailable:","SwapTotal:","SwapFree:"))}
                rss=sum(int(p[23]) for _,_,p in ranks_info)*os.sysconf("SC_PAGE_SIZE")/2**20
                ticks=sum(int(p[13])+int(p[14]) for _,_,p in ranks_info)
                cpu=""
                if len(ranks_info)==ranks and last_ticks is not None:
                    cpu=100*(ticks-last_ticks)/(now-last_sample)/os.sysconf("SC_CLK_TCK")
                writer.writerow((now-started,t,len(ranks_info),rss,mem["MemAvailable"]/1024,
                                 (mem["SwapTotal"]-mem["SwapFree"])/1024,cpu))
                samples.flush()
                last_ticks=ticks if len(ranks_info)==ranks else None
                last_sample=now
            time.sleep(.5)
        assert process.returncode == 0 and checkpoint and active and abs(t-75)<1e-7, (process.returncode,t,checkpoint,active)
        check_checkpoint("75")
    except BaseException as exc:
        (doc/"run-stopped.txt").write_text(f"{t}: {exc}\n")
        if process.poll() is None:
            os.killpg(process.pid,signal.SIGTERM)
            try:
                process.wait(timeout=12)
            except subprocess.TimeoutExpired:
                os.killpg(process.pid,signal.SIGKILL)
        raise

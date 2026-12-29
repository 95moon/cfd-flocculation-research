"""Verify the bounded MPI solve and measure resources and partition balance."""
import csv
import re
from pathlib import Path
import numpy as np

root=Path(__file__).resolve().parent
case=root.parents[1]/'case/v3-phase8-G2-smoke'
end=(root/'smoke-end.txt').read_text().strip()
log=(root/'log.smoke').read_text(encoding='utf8')
assert 'nProcs : 16' in log and 'Create mesh for time = 60' in log and 'Finalising parallel run' in log
assert not re.search(r'FOAM FATAL|MPI_ABORT|bounding ',log)
assert (case/end/'yPlus').exists() and (case/end/'wallShearStress').exists()
ranks=list(csv.DictReader((root/'mpi/ranks.csv').open()))
assert len(ranks)==len({r['pid'] for r in ranks})==16
assert sorted(int(r['rank']) for r in ranks)==list(range(16))
assert all(r['command']=='foamRun' and int(r['size'])==16 for r in ranks)

steps=[]
old_dt=.001
for step in log.split('Starting time loop')[-1].split('Courant Number mean:')[1:]:
    time=re.search(r'Time = ([\d.]+)s',step)
    if not time:
        continue
    co=float(step.split()[2])
    dt=float(re.search(r'deltaT = (\S+)',step)[1])
    elapsed=float(re.search(r'ExecutionTime = (\S+) s',step)[1])
    local,g,cum=map(float,re.findall(r'sum local = ([^,]+), global = ([^,]+), cumulative = (\S+)',step)[-1])
    fields={name:float(f) for name,f in re.findall(r'Solving for (\w+), Initial residual = [^,]+, Final residual = ([^,]+),',step)}
    steps.append((float(time[1]),dt,co,co*dt/old_dt,elapsed,local,g,cum,*[fields[n] for n in ('Ux','Uy','Uz','p','k','epsilon')]))
    old_dt=dt
data=np.array(steps)
assert len(steps)==16 and data[-1,0]<=60.016001 and np.isfinite(data).all()

def write(name,header,rows):
    with (root/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)
write('smoke-steps.csv',['s','dt','Co_before_adjustment','Co_rescaled','elapsed_s','continuity_local','continuity_global',
                         'continuity_cumulative','Ux_final','Uy_final','Uz_final','p_final','k_final','epsilon_final'],steps)
decomp=(root/'log.decompose').read_text(encoding='utf8')
part=re.findall(r'Processor (\d+)\n\s+Number of cells = (\d+)(.*?)(?=\nProcessor |\n\nNumber of processor faces)',decomp,re.S)
assert len(part)==16
partitions=[]
for rank,count,block in part:
    shares=re.findall(r'Number of faces shared with processor (\d+) = (\d+)',block)
    partitions.append([int(rank),int(count),len(shares),sum(int(f) for _,f in shares)])
write('mpi-partitions.csv',['rank','cells','neighbor_ranks','processor_faces'],partitions)
counts=np.array([r[1] for r in partitions])
assert counts.sum()==750044
usage=np.genfromtxt(root/'mpi/usage.csv',delimiter=',',names=True)
assert len(usage)>10 and np.all(usage['ranks']==16)
wall_per_step=np.median(np.diff(data[2:,4]))
dt=np.median(data[2:,1])
steps15=15/dt
def size(paths):
    return sum(f.stat().st_size for p in paths for f in p.rglob('*') if f.is_file())
frame_serial=size([case/end])
frame_parallel=size([p/end for p in case.glob('processor*')])
stats={'steps':len(steps),'physical_end_s':data[-1,0],
       'log_elapsed_s':data[-1,4],'median_step_s':wall_per_step,'median_dt_s':dt,
       'max_pre_Co':data[:,2].max(),'max_rescaled_Co':data[:,3].max(),
       'max_final_p_residual':data[:,-3].max(),
       'max_abs_global_continuity':np.abs(data[:,6]).max(),'final_cumulative_continuity':data[-1,7],
       'rss_peak_MiB':usage['rss_MiB'].max(),'available_min_MiB':usage['available_MiB'].min(),'swap_used_peak_MiB':usage['swap_used_MiB'].max(),
       'sample_rows':len(usage),'cpu_median_pct':np.nanmedian(usage['cpu_pct']),
       'min_partition_cells':counts.min(),'max_partition_cells':counts.max(),'rank_cell_max_above_mean_pct':100*(counts.max()/counts.mean()-1),
       'min_processor_faces':min(p[3] for p in partitions),'max_processor_faces':max(p[3] for p in partitions),
       'est_steps_15s':steps15,'est_hours_15s':steps15*wall_per_step/3600,
       'serial_frame_MiB':frame_serial/2**20,'parallel_frame_MiB':frame_parallel/2**20,
       'frames_150_GiB':150*(frame_serial+frame_parallel)/2**30}
write('smoke-summary.csv',['metric','value'],stats.items())
for k,v in stats.items():
    print(k,v)

"""Verify exported G1 checkpoints and summarize numerical and MPI evidence."""
import csv
import re
from pathlib import Path
import numpy as np

root = Path(__file__).resolve().parent
case = root.parents[1] / 'case/v3-phase8-G1'
log = (root/'log.formal').read_text(encoding='utf8')
assert 'nProcs : 16' in log and 'Create mesh for time = 60' in log
assert 'Time = 75s' in log and 'Finalising parallel run' in log
assert not re.search(r'FOAM FATAL|MPI_ABORT|Floating point exception \(core dumped\)', log, re.I)
rank_rows = list(csv.DictReader((root/'formal/ranks.csv').open()))
assert sorted(int(row['rank']) for row in rank_rows) == list(range(16))
assert {int(row['size']) for row in rank_rows} == {16}
assert len({row['pid'] for row in rank_rows}) == 16
assert {row['command'] for row in rank_rows} == {'foamRun'}

times = [format(index / 10, 'g') for index in range(601, 751)]
fields = ('U','p','k','epsilon','nut','phi','Uf','yPlus','wallShearStress')
for stamp in times:
    for field in fields:
        f = case / stamp / field
        assert f.is_file() and f.stat().st_size > 128, f

usage = np.genfromtxt(root/'formal/usage.csv', delimiter=',', names=True, encoding='utf8')
steps = np.genfromtxt(root/'G1-steps.csv', delimiter=',', names=True, encoding='utf8')
used = usage[usage['ranks'] == 16]
assert len(used) >= len(usage) - 2
assert np.isclose(steps['s'][-1],75.)
assert np.isfinite(steps.view('<f8').reshape(len(steps), -1)).all()
fields = {
    'reconstructed_frames': len(times),
    'solver_steps': len(steps),
    'solver_wall_s': int(re.findall(r'ClockTime = (\d+) s', log)[-1]),
    'MPI_ranks_in_log': 16,
    'MPI_rankfiles': len(rank_rows),
    'usage_samples_total': len(usage),
    'usage_samples_with_16_ranks': len(used),
    'rank_cpu_pct_median': np.median(used['cpu_pct']),
    'rank_rss_MiB_peak': np.max(used['rss_MiB']),
    'WSL_available_MiB_min': np.min(used['available_MiB']),
    'dt_min_s': np.min(steps['dt']),
    'dt_max_s': np.max(steps['dt']),
    'Co_pre_adjustment_max': np.max(steps['Co_reported_before_dt']),
    'Co_rescaled_max': np.max(steps['Co_rescaled']),
    'abs_globalContinuity_max': np.abs(steps['global']).max(),
    'sum_localContinuity_max': np.max(steps['local']),
    'cumulativeContinuity_final': steps['cumulative'][-1],
}
for f in ('Ux','Uy','Uz','p','k','epsilon'):
    fields[f+'_finalResidual_max'] = np.max(steps[f])
with (root/'run-verification.csv').open('w', newline='') as stream:
    writer = csv.writer(stream)
    writer.writerow(['metric','G1'])
    writer.writerows(fields.items())

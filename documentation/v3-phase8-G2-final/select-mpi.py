import csv
import re
from pathlib import Path
import statistics
import sys

doc = Path(sys.argv[1])
rows = []
for ranks in (16, 20, 24):
    log = (doc / f"log.bench.{ranks}").read_text()
    starts = re.findall(r"^Time = ([\d.]+)s", log, re.M)
    cumulative = [float(x) for x in re.findall(r"ExecutionTime = ([\d.]+) s", log)]
    assert len(starts) == len(cumulative) == 16
    assert re.search(fr"nProcs\s*:\s*{ranks}\b", log)
    assert "Finalising parallel run" in log and float(starts[-1]) < 60.02
    assert not re.search(r"FOAM FATAL|MPI_ABORT|bounding ", log)
    elapsed = [b-a for a,b in zip(cumulative[2:-1], cumulative[3:])]
    rows.append((ranks, len(starts), starts[-1], statistics.median(elapsed), cumulative[-1]))
with (doc / "mpi-benchmark.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(("ranks","steps","end_s","median_step_4_to_16_s","total_solver_s"))
    writer.writerows(rows)
print(min(rows,key=lambda row: row[3])[0])

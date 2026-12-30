from pathlib import Path
import sys

doc, case = map(Path, sys.argv[1:3])
ranks = int(sys.argv[3])
assert "Finalising parallel run" in (doc/"log.formal.selected").read_text()[-500:]
for folder in ["60.1","65",*(f"{step/10:g}" for step in range(700,751))]:
    for field in ("U","p","k","epsilon","nut","phi","Uf","wallShearStress","yPlus"):
        assert (case/folder/field).stat().st_size>512, (folder,field)
for rank in range(ranks):
    for step in range(601,751):
        assert (case/f"processor{rank}"/f"{step/10:g}"/"uniform/time").exists()

"""Compare current meshes against recorded hashes and check shared physics."""
import csv
import hashlib
from pathlib import Path

docs = Path(__file__).resolve().parent
cases = docs.parents[1] / "case"
g0, g1, g2 = (cases / case for case in ("v3-phase7-A0", "v3-phase8-G1", "v3-phase8-G2"))

def digest(file):
    with file.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()

def read(file):
    with file.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))

rows = []
for label, case, manifest, filename, hashkey, prefix in (
    ("G0", g0, docs.parent / "v3-phase8-mesh-sensitivity/mesh-hashes.csv", "file", "A0", "constant/polyMesh/"),
    ("G1", g1, docs.parent / "v3-phase8-G1/mesh-files.csv", "relativePath", "sha256", ""),
    ("G2", g2, docs / "g2-file-hashes.csv", "file", "sha256", ""),
):
    for row in read(manifest):
        name = prefix + row[filename]
        assert digest(case / name) == row[hashkey].lower(), (label, name)
        rows.append((label, name, "matches prior SHA-256"))

for name in ("constant/MRFProperties", "constant/momentumTransport", "constant/physicalProperties",
             "system/fvSchemes", "system/fvSolution"):
    assert len({digest(case / name) for case in (g0, g1, g2)}) == 1, name
    rows.append(("G0/G1/G2", name, "same SHA-256"))

assert not any(child.name.startswith("processor") or child.name[0].isdigit() for child in g2.iterdir())
with (docs / "protection-check.csv").open("w", newline="") as stream:
    writer = csv.writer(stream)
    writer.writerow(("grid", "file", "status"))
    writer.writerows(rows)
print(f"{len(rows)} checks passed")

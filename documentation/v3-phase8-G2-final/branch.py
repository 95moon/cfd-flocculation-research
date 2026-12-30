"""Apply the preflight branch definition to the matched formal window."""
from pathlib import Path
import sys

output=Path(__file__).resolve().parent
preflight=output.parent/"v3-phase8-G2"
sys.path.insert(0,str(preflight))
source=(preflight/"near-wall-audit.py").read_text(encoding="utf-8")
source=source.replace("from mesh import ROOT, PROJECT, load","from mesh import PROJECT, load\nROOT=output")
source=source.replace('("G2", "v3-phase8-G2-smoke", 750044, ["60.004214"])',
                      '("G2", "v3-phase8-G2-final", 750044, [f"{i/10:g}" for i in range(701,751)])')
source=source.split('with (ROOT/"tip-yplus-estimates.csv")')[0] + source[source.index('write("yplus-branch-audit.csv"'):]
exec(compile(source,str(preflight/"near-wall-audit.py"),"exec"))

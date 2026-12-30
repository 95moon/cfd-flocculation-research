"""Summarize matched native fields, pressure/viscous torque and wall branches."""
import csv
from pathlib import Path
import re
import numpy as np

root=Path(__file__).resolve().parent
project=root.parents[1]
prior=root.parent/"v3-phase8-G1"
cases={"G0":"v3-phase7-A0","G1":"v3-phase8-G1","G2":"v3-phase8-G2-final"}

def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))

def save(path,header,data):
    with (root/path).open("w",encoding="utf8",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(header.split(","))
        writer.writerows(data)

def force_values(case):
    folder=case/"postProcessing"/"torque"
    files=sorted(folder.glob("*/forces.dat"))
    assert files, folder
    data={}
    for file in files:
        for line in file.read_text().splitlines():
            if not line or line.startswith("#"):
                continue
            row=np.fromstring(line.replace("("," ").replace(")"," "),sep=" ")
            assert len(row)==13, (file,row)
            data[row[0]]=(-row[9],-row[12])
    return np.array([[t,*data[t]] for t in sorted(data)])

summary={}
branches=rows(root/"yplus-branch-audit.csv")
for grid,case in cases.items():
    metrics={}
    def add(key, values):
        ar=np.array(values,float)
        metrics[key]=float(np.mean(ar))
    fields=rows(root/f"{grid}-701-750-fields.csv")
    walls=rows(root/f"{grid}-701-750-wall.csv")
    hot=rows(root/f"{grid}-701-750-tip.csv")
    assert len(hot)==50
    for zone in sorted({r["zone"] for r in fields}):
        z=[r for r in fields if r["zone"]==zone]
        assert len(z)==50
        for key in ("speed","k","eps","grad","strain","epsP90","epsP95","epsP99","epsMax"):
            values=[float(r[key]) for r in z]
            add(f"{zone}_{key}_frame_mean",values)
            if zone=="tip" and key=="epsMax":
                metrics["tip_eps_absolute_max"]=max(values)
    for key in ("threshold","highVolume","cx","cy","cz","peakX","peakY","peakZ"):
        vals=np.array([float(r[key]) for r in hot])
        metrics[f"tip_{key}_frame_mean"]=float(np.nanmean(vals)) if np.isfinite(vals).any() else None
    peak=max(hot,key=lambda r:float(r["peakEps"]))
    for key in ("s","peakX","peakY","peakZ"):
        metrics[f"tip_absolute_peak_{key}"]=float(peak[key])
    for surface in ("blade","tip"):
        subset=[r for r in walls if r["surface"]==surface]
        for key in ("tauPa","tauP95","tauP99"):
            add(f"{surface}_{key}_frame_mean",[float(r[key]) for r in subset])
    for r in branches:
        if r["grid"]!=grid or r["definition"]!="native_k_yplus":
            continue
        for key in ("mean","p05","p50","p95","viscous_yk_area_pct","log_yk_area_pct"):
            metrics[f"{r['region']}_yk_{key}"]=float(r[key])
    forces=force_values(project/"case"/case)
    t=np.arange(700,751)/10
    assert forces[0,0]<=70 and forces[-1,0]>=74.99
    # Sample all cases on the same field times, integrating over the closed window.
    torque=np.c_[np.interp(t,forces[:,0],forces[:,1]),np.interp(t,forces[:,0],forces[:,2])]
    weighted=(torque[:-1]+torque[1:]).mean(axis=0)/2
    metrics.update(pressure_torque_Nm=weighted[0],viscous_torque_Nm=weighted[1],
                   total_torque_Nm=weighted.sum(),input_power_W=2*np.pi*weighted.sum())
    save(f"{grid}-torque.csv","s,pressure_Nm,viscous_Nm,total_Nm,power_W",
         zip(forces[:,0],forces[:,1],forces[:,2],forces[:,1:].sum(axis=1),2*np.pi*forces[:,1:].sum(axis=1)))
    summary[grid]=metrics

def pct(a,b):
    return "" if a is None or b is None or a==0 else 100*(b-a)/a
def difference(a,b):
    return "" if a is None or b is None else b-a
save("comparison.csv","metric,G0,G1,G2,G1_vs_G0_pct,G2_vs_G1_pct,G2_vs_G0_pct,G2_minus_G1",
     ((k,a,b,c,*((pct(a,b),pct(b,c),pct(a,c)) if "_pct" not in k else ("","","")),difference(b,c))
      for k,a in summary["G0"].items() for b,c in [(summary["G1"][k],summary["G2"][k])]))

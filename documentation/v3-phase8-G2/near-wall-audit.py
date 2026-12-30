"""Read historical wall fields and recompute area/time branch diagnostics."""
import csv
import gc
import math
import re

import numpy as np

from mesh import ROOT, PROJECT, load

NU = 1.004e-6
CMU, KAPPA, E = .09, .41, 9.8

def iterate(value):
    for _ in range(10):
        value = math.log(max(E * value, 1)) / KAPPA
    return value

Y_LAM = iterate(12)
if Y_LAM > 12:
    Y_LAM = iterate(Y_LAM + 1)

def check_config(case, stamp):
    for field, kind in (("nut", "nutkWallFunction"), ("k", "kqRWallFunction"),
                        ("epsilon", "epsilonWallFunction")):
        boundary = (case / stamp / field).read_bytes().split(b"boundaryField", 1)[1]
        for patch in ("tankWalls", "rotorWalls"):
            block = re.search(rb"\b" + patch.encode() + rb"\s*\{\s*type\s+(\w+);", boundary)
            assert block and block[1].decode() == kind, (case, stamp, patch, field)
        if field == "nut":
            for entry, expected in (("Cmu", CMU), ("kappa", KAPPA), ("E", E)):
                matches = re.findall(rb"(?m)^\s*" + entry.encode() + rb"\s+([0-9.]+);", boundary)
                assert len(matches) == 2 and all(float(g) == expected for g in matches), (case, entry)
        if field == "epsilon":
            assert not re.search(rb"(?m)^\s*(lowReCorrection|blending)\s+", boundary)
    assert re.search(r"\bnu\s+1\.004e-06(?:\s+\[m\^2/s\])?\s*;", (case / "constant/physicalProperties").read_text())

def regions(m):
    f, n, tank = (m[x] for x in ("fc", "normal", "tank"))
    shaft = ~tank & (np.linalg.norm(f[:, :2], axis=1) < .00501)
    blade = ~tank & ~shaft
    end = blade & np.any(np.isclose(abs(f[:, :2]), .075, atol=1e-9, rtol=0)
                         & (abs(n[:, :2]) > .99), axis=1)
    bottom = tank & np.isclose(f[:, 2], 0)
    lid = tank & np.isclose(f[:, 2], .35)
    side = tank & ~bottom & ~lid
    assert np.isclose(m["W"][blade].sum(), .04624)
    assert np.isclose(m["W"][end].sum(), .00128)
    assert np.isclose(m["W"][side].sum(), .42)
    return dict(blade_all=blade, blade_without_tip=blade & ~end, tip_end=end,
                tank_all=tank, tank_side=side, tank_bottom=bottom, lid=lid, shaft=shaft)

def stats(values, weights):
    flat = values.ravel()
    w = np.broadcast_to(weights, values.shape).ravel()
    sort = np.argsort(flat)
    q = flat[sort][np.searchsorted(np.cumsum(w[sort]), w.sum()*np.array([.05,.5,.95,.99]))]
    fractions = [100*np.average(flat<cut,weights=w) for cut in (1,5,30,100)]
    return [flat.min(),np.average(flat,weights=w),*q,flat.max(),*fractions]

def write(name, header, rows):
    with (ROOT / name).open("w",newline="",encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(header.split(","))
        writer.writerows(rows)

main, detail = [], []
run_cases = (
    ("G0", "v3-phase7-A0", 176588, [f"{i/10:g}" for i in range(701,751)]),
    ("G1", "v3-phase8-G1", 346332, [f"{i/10:g}" for i in range(701,751)]),
    ("G2", "v3-phase8-G2-smoke", 750044, ["60.004214"]),
)
for grid, name, count, stamps in run_cases:
    case = PROJECT / "case" / name
    m = load(case, count)
    patches = ("tankWalls", "rotorWalls")
    sets = regions(m)
    window = "70.1–75 s, 50 saved frames" if len(stamps)>1 else "60.004214 s, bounded smoke snapshot"
    ybuf, sbuf, nutbuf, epsbuf = [], [], [], []
    y_error = []
    for stamp in stamps:
        check_config(case, stamp)
        raw = m["raw"]
        def wall(field, dim=1):
            return np.concatenate([raw(field,dim,p,stamp) for p in patches])
        y = wall("yPlus")
        tau = wall("wallShearStress",3)
        n = m["normal"]
        tangential = tau - (tau*n).sum(axis=1)[:,None]*n
        tau_kin = np.linalg.norm(tangential,axis=1)
        sy = np.sqrt(tau_kin)*m["distance"]/NU
        k = raw("k",t=stamp)[m["J"]]
        inferred_y = CMU**.25 * np.sqrt(k)*m["distance"]/NU
        y_error.append(abs(inferred_y-y))
        nut = wall("nut")
        assert len(y) == len(nut) == len(m["W"]) and all(np.isfinite(v).all() for v in (y,tau,k,nut))
        ybuf.append(y)
        sbuf.append(sy)
        nutbuf.append(nut)
        epsbuf.append(raw("epsilon",t=stamp)[m["J"]])
    native, stress, nut, eps = [np.stack(b) for b in (ybuf,sbuf,nutbuf,epsbuf)]
    error = np.stack(y_error)
    for region, mask in sets.items():
        w = m["W"][mask]
        actual = native[:,mask] > Y_LAM
        low_by_frame = 100*(~actual @ w)/w.sum()
        zero = 100*np.mean((nut[:,mask] == 0) @ w)/w.sum()
        mismatch = 100*np.mean(((nut[:,mask] > 0) != actual) @ w)/w.sum()
        count_area = [int(mask.sum()),w.sum()]
        main.append([grid,window,region,"native_k_yplus",len(stamps),*count_area,
                     *stats(native[:,mask],w),np.mean(low_by_frame),100-np.mean(low_by_frame),
                     low_by_frame.min(),low_by_frame.max(),zero,mismatch])
        main.append([grid,window,region,"stress_projected_yplus",len(stamps),*count_area,
                     *stats(stress[:,mask],w),*([""]*6)])
        e = eps[:,mask]
        weights = np.broadcast_to(w,e.shape)
        detail.append([grid,region,*count_area,error[:,mask].max(),
                       np.average(e,weights=weights),
                       np.average(e[~actual],weights=weights[~actual]) if (~actual).any() else "",
                       np.average(e[actual],weights=weights[actual]) if actual.any() else ""])
    print(grid, len(stamps), error.max(), flush=True)
    del m,ybuf,sbuf,nutbuf,epsbuf,native,stress,nut,eps,raw
    gc.collect()

with (ROOT/"tip-yplus-estimates.csv").open(newline="",encoding="utf-8") as f:
    estimates=list(csv.DictReader(f))
y = np.array([float(row["yplus_G2_est"]) for row in estimates])
area = np.array([float(row["area_m2"]) for row in estimates])
main.append(["G2","from G1 face-time mean friction velocity, 70.1–75 s","tip_end",
             "stress_estimate_from_G1",0,368,area.sum(),*stats(y,area),*([""]*6)])
write("yplus-branch-audit.csv","grid,window,region,definition,frames,faces,area_m2,min,mean,p05,p50,p95,p99,max,area_pct_lt1,area_pct_lt5,area_pct_lt30,area_pct_lt100,viscous_yk_area_pct,log_yk_area_pct,viscous_pct_frame_min,viscous_pct_frame_max,wall_nut_zero_area_pct,wall_nut_vs_yk_mismatch_area_pct",main)
write("near-wall-branch-evidence.csv","grid,region,faces,area_m2,max_abs_recalc_native_yplus_delta,wall_adjacent_epsilon_mean,wall_adjacent_epsilon_mean_low_yk,wall_adjacent_epsilon_mean_high_yk",detail)

"""Generate the final report and ledger entry only after the accepted 75 s archive."""
import csv
from pathlib import Path
import re
import statistics

root=Path(__file__).resolve().parent
def table(file):
    with (root/file).open(encoding="utf-8-sig",newline="") as stream:
        return list(csv.DictReader(stream))

assert (root/"run-complete.txt").read_text().strip()=="complete"
bench=table("mpi-benchmark.csv")
selected=int(min(bench,key=lambda row:float(row["median_step_4_to_16_s"]))["ranks"])
observed=table("actual-ranks.csv")
assert len(observed)==selected and {int(r["rank"]) for r in observed}==set(range(selected))
usage=table("resource.csv")
peak=max(float(r["rss_MiB"]) for r in usage)/1024
available=min(float(r["available_MiB"]) for r in usage)/1024
wall=float(usage[-1]["wall_s"])
log=(root/"log.formal.selected").read_text()
steps=re.findall(r"^Time = ([\d.]+)s",log,re.M)
assert steps[-1]=="75" and "\nEnd\n" in log
gerr=max(abs(float(x)) for x in re.findall(r"global = ([^,\s]+)",log))
max_u=max(float(x) for x in re.findall(r"Solving for U[xyz], Initial residual = [^,]+, Final residual = ([^,]+)",log))
max_p=max(float(x) for x in re.findall(r"Solving for p, Initial residual = [^,]+, Final residual = ([^,]+)",log))
step_marks=[float(x) for x in re.findall(r"ExecutionTime = ([\d.]+) s",log)]
co=re.findall(r"^Courant Number mean: [\d.e+-]+ max: ([\d.e+-]+)\s*$",log,re.M)
post_start=max(map(float,co[2:])) if len(co)>2 else float("nan")
cmp={r["metric"]:r for r in table("comparison.csv")}
def value(metric,grid="G2"):
    return float(cmp[metric][grid])
def change(metric):
    return float(cmp[metric]["G2_vs_G1_pct"])
metrics={
    "all_speed_frame_mean":"全池平均速度（m/s）",
    "total_torque_Nm":"总扭矩（N·m）",
    "input_power_W":"输入功率（W）",
    "A_grad_frame_mean":"A 区平均速度梯度（s⁻¹）",
    "A_strain_frame_mean":"A 区平均应变率（s⁻¹）",
    "A_eps_frame_mean":"A 区平均 ε（m²/s³）",
    "B_eps_frame_mean":"B 区平均 ε（m²/s³）",
    "C_eps_frame_mean":"C 区平均 ε（m²/s³）",
    "tip_epsP95_frame_mean":"叶尖 ε P95（m²/s³）",
    "tip_epsP99_frame_mean":"叶尖 ε P99（m²/s³）",
    "tip_eps_absolute_max":"叶尖 ε 窗口绝对最大值（m²/s³）",
    "tip_highVolume_frame_mean":"叶尖固定阈值平均体积（m³）",
    "blade_tauPa_frame_mean":"叶片平均切应力（Pa）",
    "tip_tauPa_frame_mean":"叶尖端面平均切应力（Pa）",
}
lines=["# V3 G2 正式计算与三网格对照","",
       "G2 使用 A0 边界及标准 k–ε，在 750,044 单元共形 MRF 网格上从同一 60 s 映射场连续推进至 75 s。"
       "全段 0.1 s 保存分区场，重构 70–75 s 全窗及 60.1、65 s。65 s 检查点通过后求解器继续推进。首次启动的监控误报已修正，正式求解从冻结 60 s 映射场重新启动。",
       "","## MPI 选型与数值行为","","| MPI 进程 | 实际步数 | 第 4–16 步中位耗时（s） | 总求解耗时（s） |",
       "| ---: | ---: | ---: | ---: |"]
for row in bench:
    lines.append(f"| {row['ranks']} | {row['steps']} | {float(row['median_step_4_to_16_s']):.4f} | {float(row['total_solver_s']):.3f} |")
lines.extend(["",f"实查 {selected} 个 foamRun 进程。正式运行 {len(steps):,} 步，求解器末步计时 {step_marks[-1]/3600:.2f} h，主机采样约 {wall/3600:.2f} h。"
       f"采样 RSS 合计峰值 {peak:.2f} GiB，WSL 最少可用内存 {available:.2f} GiB。",
       f"启动后的最大调步前 Courant 数为 {post_start:.4g}，最大绝对全局连续性误差为 {gerr:.3g}。"
       f"全日志速度、压力线性求解最终残差上限分别为 {max_u:.3g}、{max_p:.3g}（包含中间压力校正）。",
       "","## 70–75 s 同口径结果","",
       "全池及 A/B/C 区用固定物理区域与原有共形单元重叠积分近似。梯度用面速度通量按 Gauss 公式重建，"
       "应变率取对称梯度的 √(2 S:S)。场统计用 (70,75] 的 50 个等间隔帧，扭矩由 70–75 s 固定采样点上的压力、黏性分量梯形积分。"
       "叶尖高耗散体积采用统一的 G0 固定阈值 0.0477347588 m²/s³。局部云图使用同坐标截面，标题标记时刻，色标在三网格间统一。",
       "","| 指标 | G0 | G1 | G2 | G2 相对 G1 |","| --- | ---: | ---: | ---: | ---: |"])
for metric,label in metrics.items():
    lines.append(f"| {label} | {value(metric,'G0'):.6g} | {value(metric,'G1'):.6g} | {value(metric):.6g} | {change(metric):+.2f}% |")
xyz=lambda grid:", ".join(f"{1000*value('tip_absolute_peak_'+axis,grid):.2f}" for axis in ("peakX","peakY","peakZ"))
low=lambda zone:", ".join(f"{value(zone+'_yk_viscous_yk_area_pct',grid):.2f}%" for grid in ('G0','G1','G2'))
lines.extend(["",f"窗口绝对峰值的空间坐标（mm，依次为 x、y、z）在 G0 为 ({xyz('G0')})，G1 为 ({xyz('G1')})，G2 为 ({xyz('G2')})。",
              f"写盘模型 y_k⁺ 以 11.53010748 判支。G0/G1/G2 的整叶片低支比例依次为 {low('blade_all')}，叶尖端面依次为 {low('tip_end')}，"
              f"池壁依次为 {low('tank_all')}。这些面积采用实际写盘字段。ε 分支是快照推断，参见[近壁审查](../v3-phase8-G2/near-wall-audit.md)。",
              "","## 稳定性与后续使用",""])
my=table("G2-701-750-fields.csv")
for zone,key,label in (("all","speed","全池平均速度"),("A","eps","A 区平均 ε"),("B","eps","B 区平均 ε"),("C","eps","C 区平均 ε"),("tip","epsP99","叶尖 ε P99")):
    vals=[float(r[key]) for r in my if r["zone"]==zone]
    drift=100*(statistics.mean(vals[25:])/statistics.mean(vals[:25])-1)
    lines.append(f"- {label}后半个窗口比前半个窗口变化 {drift:+.2f}%。")
lines.extend(["","压力和黏性力矩分列，局部高值的对照同时保留分位数、体积与坐标。局部细化伴随壁面函数分支覆盖变化，"
               "本阶段证据用于工程网格敏感性分析。实验准确性、渐近网格收敛及长期统计稳态仍需独立证据。",
              "","[比较表](comparison.csv) · [壁面分支](yplus-branch-audit.csv) · [图集](figures) · [实测进程](actual-ranks.csv)"])
(root/"README.md").write_text("\n".join(lines)+"\n",encoding="utf8")
ledger=root.parent/"V3_MRF_审核与参数台账.md"
text=ledger.read_text(encoding="utf-8-sig")
title="## 第八阶段 G2 正式计算与三网格对照"
if title not in text:
    append=f"\n\n{title}\n\n- **数值计算已完成。** 24 MPI 正式推进 60–75 s，65 s 检查点通过。W​SL 求解 RSS 采样峰值 {peak:.2f} GiB。\n- **网格敏感性已对照。** 70–75 s 使用统一物理区域和时间窗。叶片低支面积 G0/G1/G2 为 {low('blade_all')}。详见[第八阶段正式报告](v3-phase8-G2-final/README.md)。\n- **待验证。** 独立物理验证、严格渐近网格收敛与长期统计稳态。\n"
    ledger.write_text(text.rstrip()+append.replace("W​SL","WSL"),encoding="utf8")

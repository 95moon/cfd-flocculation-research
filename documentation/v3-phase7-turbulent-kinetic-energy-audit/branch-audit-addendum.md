# Foundation 12 ε 壁面函数分支专项复核

本补充报告复核提交 f69c79b。原报告保留。两支公式在切换点的正确比值是 **4.21833**，原报告的 **14.0611** 漏乘了 $\sqrt{C_\mu}$。553 条异常及其分组计数复现。530 条记录的数值接近性只是一项分类，实际执行的分支与异常成因尚未逐条证实。

## 本机实现与边界配置

审查 /opt/openfoam12 的 Foundation 12 安装源码。复读 A0、C0 重启时刻 60 s 和 70.1–75.0 s 的 epsilon、nut 边界字段。在两组的 rotorWalls、tankWalls 上，epsilon 均为 epsilonWallFunction。转子 nut 分别为 nutkWallFunction 和 nutUSpaldingWallFunction，箱壁均为 nutkWallFunction。nut 壁面常数均为 $C_\mu=0.09$、$\kappa=0.41$、$E=9.8$。CSV 在字典缺省时列出安装源码默认值。 [配置核验](branch-audit-config.csv) · [源码散列与行号](branch-audit-source.txt)

- 本机 epsilonWallFunction 及其 wallCellWallFunction 基类没有 lowReCorrection 或 blending 选项。实读字典也无这些键，因此不存在未配置时关闭低支的默认行为。
- 两组都按源码直接分段。没有可选的连续混合类型。calculate() 先从动量输运模型读取 yb、分子运动黏度及当前邻接 k，随后在每个面上执行 C 文件第 76 行的条件判断。$y_k^+>y_{\mathrm{lam}}^+$ 时用对数支，其余用黏性支，等号归黏性支。**黏性支在两组实现中均可执行**，整个 RANS 仍是标准 k-ε。C0 的 Spalding 改动没有将 ε 分支判断改为 Spalding 自己的 yPlus 输出。
- 分支计算之后，源码将各壁面贡献映射到邻接单元，按面积组合，并按壁单元比例施加源项与矩阵约束。边界值用 patchInternalField 回填。这一处理与两支公式间的混合属于不同操作。

## 阈值与比值

在 nutWallFunctionFvPatchScalarField::yPlusLam() 中，从 12.0 开始迭代 10 次 $y^+\leftarrow\ln(\max(Ey^+,1))/\kappa$。只有结果大于 12.0 才将其加一并重迭代十次。本算例首次结果为 11.5301074845，未触发第二轮。

$$
y_k^+=C_\mu^{1/4}\frac{\sqrt{k}\,y}{\nu},\qquad
\epsilon_{\rm vis}=\frac{2k\nu}{y^2},\qquad
\epsilon_{\rm log}=\frac{C_\mu^{3/4}k^{3/2}}{\kappa y}.
$$

$$
\frac{\epsilon_{\rm log}}{\epsilon_{\rm vis}}
=\frac{C_\mu^{3/4}\sqrt{k}\,y}{2\kappa\nu}
=\frac{\sqrt{C_\mu}\,y_k^+}{2\kappa}.
$$

原值来自 $11.5301074845/(2\times0.41)=14.06110669$。补齐 $\sqrt{0.09}=0.3$ 后得到 **4.21833201**。分支仍不连续。553 条异常记录用各自 $k,y,\nu$ 重算，公式比值为 **4.18127–4.26416**。脚本对直接相除和代数化简两种结果作逐面一致性校验。阈值与每条 ε 公式值在原分析中分别计算，因此漏掉的因子只影响报告里的比值推导，未改变异常计数。 [逐条复算](branch-audit-ratios.csv) · [数值摘要](branch-audit-results.txt)

## 更新时序源码核对

| 调用位置 | 可由源码证实的顺序 |
| --- | --- |
| foamRun.C 123–153 | 时间推进后进入 PIMPLE 循环，完成压力校正后调用 postCorrector。循环结束调用 postSolve，再写盘 |
| incompressibleFluid.C 226–232 | 当 PIMPLE 允许输运校正时，调用 momentumTransport->correct |
| kEpsilon.C 约 247–283 | 计算 G，调用 epsilon 边界 updateCoeffs，随后组装与求解 ε 方程，施加约束及下限 |
| epsilonWallFunctionFvPatchScalarField.C 34–91、99–169 | 读取此刻 mtm.k() 中的邻接 k，执行逐面判支，汇入邻接单元并施加 ε 方程的矩阵约束 |
| kEpsilon.C 约 285–305、41–56 | 随后求解 k、施加约束与下限，再 correctNut。correctNut 还会调用 boundEpsilon，并更新 nut 边界 |

壁面系数更新时读取的是**该次输运校正进入 k 求解之前的当前迭代 k**。存在外循环时，它可能已包含前一次校正结果，不能笼统视为上一时间步的 k。正常写盘发生在这些步骤之后，写盘的 k 是更新后的场。源码没有在 k 求解后显式用新的 k 再执行一次 ε 壁面约束的计算。写盘的 ε 与 k 同属一个输出时间，但数值未必对应同一套判支输入。内部下限、壁单元映射和矩阵约束还可能影响保存值。现有快照未记录每次壁面函数更新所见的 k、yb、所选分支及限制前后的值，因此**运行时序可以确认，个别异常的成因仍待同步诊断验证**。

## 553 条异常的独立计数

沿用原判据 $|\epsilon_{\rm snapshot\ formula}/\epsilon_{\rm stored\ internal}-1|>1\%$。公式选择以快照内部 k 重算的 $y_k^+$ 为准。复算从原场读取 k、内外 ε 和配对网格距离，异常的组别、时间、面号三元组与原清单完全相同。边界 ε 与内部 ε 的最大差为 $1.735\times10^{-18}$ m²/s³。几何距离沿用前一轮的面法向投影复算口径，实际更新时的 yb 未单独保存。

| 组别 | 独立轴面 | 累计异常面次 | 另一支公式更接近 | 同支公式更接近 | 最接近公式误差 ≤1% |
| --- | ---: | ---: | ---: | ---: | ---: |
| A0 | 38 | 315 | 304 | 11 | 187 |
| C0 | 38 | 238 | 226 | 12 | 158 |
| 合计 | 40 | 553 | 530 | 23 | 345 |

两组共有 36 个异常面，同面同时刻共有 96 个异常键。合并组别后计 457 个不同的面号与时间组合。**“更接近”只表示误差排序**，其中 185 条虽更接近另一支，误差仍超过 1%。不得用 530 作为已捕获分支切换或已归因于更新时序的次数。 [分类 CSV](branch-audit-classes.csv)

## 对原报告的修正

1. 阈值维持 11.5301074845，跳变比改为 4.21833201。叶片高支结论与量级对比据此前逐点核对仍成立。
2. 将“主要属于分支跳变加上更新时序所造成”收紧为“快照误差集中在切换附近，源码时序提供可检验的解释，逐条成因没有运行时记录证实”。
3. 说明 Foundation 12 始终按阈值提供 ε 黏性支，且不存在 lowReCorrection 或 blending 的默认开关。无需修改冻结算例或续算来复核本轮结论。

在本目录执行 `python branch-audit.py > branch-audit-results.txt` 可复算，依赖同目录 audit.py、原始 A0/C0 快照及旧异常清单。WSL 运行 `bash branch-audit-source.sh > branch-audit-source.txt` 可重现源码证据。

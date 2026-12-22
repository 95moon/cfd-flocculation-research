# CFD Flocculation Demo — V1 简化工程搅拌池

## 项目目标
制作一个规模可控、可复现、可放入简历的机械搅拌池 CFD Demo。重点展示几何建模、网格生成、OpenFOAM 流场计算，以及速度场、湍动能和湍动能耗散率后处理。V1 不做工业设备完整设计，也不做絮体颗粒追踪或群体平衡模型。

## 几何范围（简化）
- 矩形搅拌池：宽 0.30 m，长 0.30 m，液深 0.35 m。
- 中心竖直搅拌轴：直径 0.010 m。
- 单层平板桨叶：四片径向布置，90° 均布。
- 叶轮直径：0.150 m；桨叶轴向高度 0.080 m；厚度 0.004 m。
- 叶轮中心初始放在液深中部附近。
- 暂不建模挡板、复杂轮毂、轴承、电机、气相自由液面和多级叶轮。
- 采用三维计算，因为真实叶轮旋转流动不能由二维平面模型充分表示。二维仅用于前期理论理解。

## 暂定流体与工况
- 单相、不可压缩、等温清水。
- 20 °C：密度 998.2 kg/m^3，动力黏度 1.002e-3 Pa·s。
- 叶轮转速 60 rpm（1 s^-1）。
- 暂定湍流模型：RANS k-epsilon。
- 旋转处理优先尝试 MRF 稳态近似；若旋转区域网格/收敛复杂，先做无旋转几何和网格检查，再逐步加入 MRF。
- 初始网格目标 50,000–150,000 cells，依据实际内存与网格质量调整。

## 计算输出
1. 网格和网格质量检查。
2. 速度大小、速度矢量/流线、压力分布。
3. 湍动能 k、湍动能耗散率 epsilon。
4. 后处理速度梯度及应变率强度，区分速度梯度、应变率和湍动能耗散率。
5. 识别局部高剪切/高耗散区域，并统计其空间分布。
6. 明确说明：高耗散区是潜在絮体破碎风险的流场代理指标，不等于已计算出真实破碎概率。

## 参数说明
所有尺寸和工况均为 Demo 暂定值，不冒充实际工程设备参数。后续如获得真实搅拌池尺寸、叶轮型式或转速，再替换并记录参数来源。

## 当前状态（2026-12-21）
- OpenFOAM 12 已安装。
- 官方 cavity 教程已复制到 case/cavity-test。
- blockMesh 成功生成 400 cells。
- foamRun 已完成 cavity 瞬态计算至 t=10 s，exit code 0；生成 U、p、k、epsilon、nut 等结果。
- Windows ParaView 安装曾启动 winget 下载，尚未验证安装成功。
- Gmsh 4.13.1 安装曾启动 winget 下载，尚未验证安装成功。
- 下一步：确认 ParaView/Gmsh 安装状态；建立简化搅拌池几何；生成网格并逐步增加旋转区域。


## 几何与网格进展（2026-12-21）
- [x] Gmsh 4.13.1 已通过 winget 安装；程序链接位于 %LOCALAPPDATA%\Microsoft\WinGet\Links\gmsh.exe。
- [x] 已生成 geometry\mixing_tank_v1.geo：0.30 × 0.30 × 0.35 m 矩形池；中心轴直径 0.010 m；四片平板桨叶；叶轮直径 0.150 m；叶片高度 0.080 m、厚度 0.004 m。
- [x] Gmsh 已生成 mesh\mixing_tank_v1.msh，文件约 804 kB，3330 nodes、15391 tetrahedral cells。
- [x] 已转换为 OpenFOAM 网格，算例目录 case\mixing-tank-v1。
- [x] checkMesh 返回 Mesh OK；1 个封闭 wall patch、1 个 fluid cellZone；最大非正交角 75.43°，其中 14 个面超过 70°，平均 22.33°。拓扑、体积、偏斜度检查通过。
- [ ] 当前网格是几何验证网格，不是最终计算网格；需要局部加密并改善叶片附近非正交性。
- [ ] 当前尚未建立旋转 cellZone / MRF 接口，也尚未配置完整的速度、压力、湍流边界条件；因此不能把当前网格称为已完成搅拌流场模拟。
- [ ] ParaView：winget 安装进程仍存活（PID 27448），但 winget list 尚未检测到已安装包；该进程长时间无可见安装输出，需后续判断是否卡在下载。
## ParaView 数据读取验证（2026-12-21）
- [x] 已创建 OpenFOAM ParaView 标记文件 `case\mixing-tank-v1\mixing-tank-v1.foam`。
- [x] ParaView 6.2.0 的 `pvpython` 成功读取 OpenFOAM 网格；返回 vtkMultiBlockDataSet，3330 points、15391 cells，边界范围 x/y = [-0.15, 0.15] m，z = [0, 0.35] m。
- [x] 已生成 `results\mixing_tank_mesh_check.png` 网格检查图。
- [x] `checkMesh` 再次通过；当前仅有 `walls` 一个边界 patch，cellZone `fluid` 覆盖全部 15391 个单元。
- [ ] 重要：当前还没有单独的叶轮旋转 cellZone，也没有分离 tankWall / impellerWall / shaftWall patch。下一步需改进 Gmsh 几何分区与物理组，再配置 MRF；不能直接把当前 `fluid` cellZone 当作旋转区。

## MRF 分区准备更新（2026-12-21）
- [x] 从当前网格按圆柱区域建立临时 cellZone：轴线 (0,0,0.10) 至 (0,0,0.25)，半径 0.085 m；topoSet 实际选中 2544 个单元。
- [x] 已写入 system/topoSetDict 与 constant/MRFProperties；角速度暂按 60 rpm 作为测试工况参数，后续应按研究工况调整。
- [x] 新建 geometry/mixing_tank_v2_mrf.geo，目标是将流体域划分为 rotor / fluid 两个共形体积，并将 tankWalls / rotorWalls 分开。
- [ ] V2 几何尚未重新网格化；当前旧网格仍只有 walls 单一边界 patch，不能直接用于正式 MRF 求解。
- [ ] 当前 Windows 命令行未定位到 gmsh.exe，因此暂未运行 V2 网格生成。先保留 V1 网格与算例，不覆盖。
- [ ] 后续步骤：定位 Gmsh 可执行程序 → 生成 V2 MSH → gmshToFoam → 检查 rotor cellZone 与两类壁面 patch → 补齐 0/U、p、k、epsilon、nut 及求解器字典 → 再运行稳态 MRF。
- [ ] 前台可视化：已另开 ParaView 进程并激活其窗口，命令行后台验证不等同于用户屏幕实时镜像。

## V2 MRF 网格与首轮流场计算（2026-12-21）
- [x] 生成 geometry/mixing_tank_v2_mrf.geo：将叶轮/轴实体从流体域扣除，并保留独立的 rotorWalls 与 tankWalls 壁面分组。
- [x] 生成优化网格 mesh/mixing_tank_v2_mrf_opt.msh；Gmsh 启用 Optimize、Netgen 优化与平滑。
- [x] 建立独立算例 case/mixing-tank-v2-opt，未覆盖 V1。
- [x] gmshToFoam 转换成功；OpenFOAM 网格共 16,328 个四面体单元、3,657 个点、34,474 个面，边界 patch 为 rotorWalls 和 tankWalls。
- [x] topoSet 按圆柱区域 (0,0,0.10) 至 (0,0,0.25)、半径 0.085 m 创建 rotor cellZone，共 3,500 个单元；constant/MRFProperties 使用该 cellZone，转速 60 rpm。
- [x] 修正 patch 类型为 wall；旋转壁面速度边界使用 MRFnoSlip，静止池壁使用 noSlip。
- [x] 物性采用 20 °C 水的运动黏度 nu = 1.004e-6 m^2/s；湍流模型采用 RANS kEpsilon。
- [x] checkMesh -allTopology -allGeometry 返回 Mesh OK。最大非正交角 73.69°，平均 19.34°；最大 skewness 0.973；最小 cell determinant 0.002785；未发现失败项。
- [x] foamRun -solver incompressibleFluid 瞬态计算从 t=0 推进至 t=1.0 s，deltaT=0.001 s，exit code 0；最大 Courant 数约 0.39，连续性误差保持较小。
- [x] ParaView 已读取 t=1.0 s 的 U、k、epsilon，并输出中部水平截面云图：results/mixing_tank_v2_velocity_t1s.png、results/mixing_tank_v2_k_t1s.png、results/mixing_tank_v2_epsilon_t1s.png；几何图为 results/mixing_tank_v2_geometry.png。
- [ ] 当前是首轮可运行网格和瞬态结果，不代表网格无关性或流场统计收敛；网格仍较粗，叶片及壁面附近需要局部加密/边界层处理。
- [ ] 后续重点：继续观察多转周期流场；改善叶轮附近网格；计算速度梯度、应变率强度和湍动能耗散率空间分布，再统计高剪切/高耗散区域体积分数。

- [x] ParaView Gradient + ProgrammableFilter 后处理已生成三维应变率强度场，采用速度梯度张量的对称部分计算 S = sqrt(2 D:D)；t=1.0 s 的全域单元值范围约 0.154–50.27 s^-1，截面图为 results/mixing_tank_v2_strain_rate_t1s.png。
- [ ] 应变率局部极值对网格与梯度重构敏感；当前数值只用于首轮流程验证，不作为絮体破碎阈值或工程定量结论。

## V3 约 30 万单元网格迭代（2026-12-21）
- V2 保持不变；V3 独立算例位于 case/mixing-tank-v3-300k。
- Gmsh V3 最终候选网格：60,156 nodes，360,756 linear tetrahedra；MSH 文件约 18.9 MB。约为 30 万单元目标的 1.20 倍，保留叶轮附近较高分辨率，不为凑整数继续牺牲近壁分辨率。
- 第一次试算 1,751,935 tetrahedra；第二次 770,707 tetrahedra；最终调整到 360,756 tetrahedra。前两版分别保存在 mesh/mixing_tank_v3_oversized_1p75m_cells.msh 与 mesh/mixing_tank_v3_trial_770k_cells.msh。
- gmshToFoam 转换成功。OpenFOAM 识别 rotor cellZone；rotorWalls 8,768 faces，tankWalls 822 faces。边界 patch 类型已改为 wall。
- checkMesh：最大非正交角 69.73°，平均 21.34°；最大长宽比 8.75；最大 skewness 1.147；79 个单元的 determinant < 0.001，严格检查失败 1 项。该问题需后续网格优化或局部修复，不能宣称网格质量完全合格。
- 0.1 s 瞬态测试已启动，deltaT 自适应约 0.0002 s，max Courant 约 0.5；当前连续性误差很小，残差下降正常。测试尚未完成。
- ParaView 速度矢量图脚本已准备：scripts/render_v3_velocity_vectors.py；待 0.1 s 结果写出后运行并检查箭头密度/比例。

- [x] V3 瞬态试算推进至 t=0.1 s，foamRun exit code 0；max Courant 约 0.5，速度/压力/湍流方程残差正常下降，连续性误差保持在约 10^-9 量级（局部求和）及 10^-20 量级（全局）。
- [x] ParaView 6.2 已从 V3 结果提取 z=0.175 m 水平截面，计算平面内速度矢量 Uxy=(Ux,Uy,0)，生成箭头叠加水平速度大小云图：results/v3_velocity_vectors_t01.png。箭头表示平面内方向，色彩表示水平速度大小。
- 注意：t=0.1 s 仅为 60 rpm 下 0.1 个转动周期，属于启动阶段；当前矢量图用于检查流场方向与后处理流程，不作为稳定流场结论。

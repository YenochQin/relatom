# MCDHF 径向求解与同轮双收敛

**Plan 0019 当前阶段于 2026-12-23 结项。** 源码基准为 RelAtom 102fe25（径向求解）和 a4289cb（终端报告）。串行和 MPI 共用数值路径。验收范围为普通变分 EOL 能在工作容差下达到一次同轮双通过，保留原有输入、显式覆盖、诊断和停止模式。

[用户手册](../../manual/mcdhf.md) · [同轮评价与停止契约](design-0039-mcdhf-scf-contract.md) · [结项与分项计划](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md) · [原研究记录](../archive/design-0045-plan-0019-research-record.md)

## 默认设置与停止

[串行](../../src/apps/mcdhf/read_scf_options.f90)和 [MPI](../../src/apps/mcdhf_mpi/read_scf_options_mpi.f90) 在交互前初始化 ACCY，随后按实际网格步长 H 刷新自动默认值。记实际工作容差为 $\tau$。标准构建默认 $\tau=H^6$，显式输入优先。重现旧计算应核对网格和实际 ACCY。原点相对容差独立于这个值。改变 ACCY 仍会影响阻尼、裁尾和约束筛选。

[默认模式](../../src/lib/grasp_shared/scf_policy.f90)为 `joint`。令 V 为变分列集合，$q_a$ 为广义占据，$I_a$ 为旧列和试解的共同支撑。对有效、非零当前能量，从第 2 个完整轮次起，[判据](../../src/lib/grasp_shared/scf_stopping.f90)为

$$
S_a=\sqrt{q_a}\max_{i\in I_a}(|P^{trial}_{ai}-P^{old}_{ai}|+|Q^{trial}_{ai}-Q^{old}_{ai}|),\qquad
\max_{a\in V}S_a\le\tau,\qquad
\frac{|\bar E_n-\bar E_{n-1}|}{|\bar E_n|}<10^{-3}\tau .
$$

[原始 SC_error](../../src/lib/mcdhf_common/evaluate_radial_self_consistency.f90)在归一化、阻尼和同 κ 正交前测量。两项同轮成立即停止。第 0 轮为初始对角化，第 1 轮尚无有效能量比较。全冻结只进行一次完整检查。能量禁用、分母为零、非有限量和预算耗尽按[现行契约](design-0039-mcdhf-scf-contract.md)处理。

- `joint2` 要求相邻两轮分别双通过。`legacy` 允许任一项通过。`fixed` 运行至预算，不能把正常退出解释成收敛。
- 核对[终端报告](../../src/apps/mcdhf/README.md#terminal-report)的 `SCF result`、`SCF stop reason=both` 和摘要的 `SCF radial DEFCOR=8 start=T6`。固定预算、失败和达到上限单列。保留现行模式名称。
- 未引入新的停止阈值、轨道跳过或自动父层放行。正交后原点振幅、无阻尼响应 η、延续轨迹和目标性质都用于独立评价。

## 径向路径

1. **原点六点分块解。** [原点程序](../../src/lib/core/radial_origin_solution.f90)保留核模型、起始系数和六点部分积分权。对 $P/r^\gamma,Q/r^\gamma$ 消去已知点 1，点 2–6 共十个未知量。有限核 $\gamma=|\kappa|$。旧绝对变化量乘 $r_6^\gamma$ 后可掩盖次主分量误差，旧同步迭代在部分高 κ 组也不收缩。初猜程序仍用原估计路径。
2. **独立相对精度。** [分块实现](../../src/lib/core/radial_origin_blocks.f90)用带主元的 LAPACK 求解各五阶对角块及六个右端，得到 $p=g_p+Uq,\ q=g_q+Vp$。设 $a=\|U\|_\infty,b=\|V\|_\infty$，要求 $ab<1$。若当前候选的两块映射增量范数为 $d_p,d_q$，则分别检查 $(d_p+a d_q)/(1-ab)$ 和 $(d_q+b d_p)/(1-ab)$ 相对于各自分量范数的比值，同时核验原系统 $Ax=f$ 的逐行相对残差 $|f-Ax|/(|A||x|+|f|)$。各项上限 1e−12，分母有浮点下限保护。最多 36 次更新，分解失败、无法确认收缩、非有限或超限均报告试解失败。
3. **统一 T6。** [向外传播](../../src/lib/mcdhf_common/integrate_radial_outward.f90)保留全部六个起始点，第一次推进为 6→7。齐次、有源和适用的变分解共用该入口。匹配点必须在第 6 点之后，异常分母或非有限结果走失败路径。这样避开了第 3→4 点模板不足时对高 κ 主分量的相对误差放大。
4. **八阶延迟修正。** [系数](../../src/lib/grasp_shared/radial_difference_coefficients.f90)和[调用](../../src/lib/mcdhf_common/calculate_deferred_corrections.f90)使用上一列的有效样本。对 $d_j=u_{i+(j+1)/2}-u_{i-(j-1)/2}$，完整模板为 $C_8=(-d_7+14d_5-126d_3+315d_1)/840$。实现从 $C_6=(d_5-15d_3+40d_1)/120$ 减去七阶前向差分的 1/840。旧列末点为 L 时，6 至 L−4 使用八阶，L−3 在可用时保留六阶，末两段与起始区置零。八阶指平滑内区格式。
5. **接纳和评价。** [匹配](../../src/lib/mcdhf_common/solve_radial_orbital.f90)、节点、方法切换、阻尼和正交按原流程处理。工作区间内全量更新。[保存态评价](../../src/lib/mcdhf_common/scf_radial_assessment.f90)检查原点第 2–6 点，离散区间从 6→7 起算。13 点微分残差独立列示。文件检查、同轮重建和只读试解的权限及适用范围见[评价入口](design-0039-mcdhf-scf-contract.md#2-现有评价入口及独立性)。

## 验证范围

[Cd 偶态配对记录](../reviews/evidence-0120-cd-even-outward-pair.md)采用有限核 ¹¹⁴Cd、七根、相同初猜、三档网格。下表的首过轮来自逐轮记录，连续确认轮来自实际 `joint2` 作业。AS1 沿用既有父层输入，未验证两套新 AS0 各自传到 AS1 的差异。

| 网格 | 点数 | ACCY | AS0 首过 / 连续确认 | AS1 首过 / 连续确认 | T6 继续到 100 轮 |
|---|---:|---:|---:|---:|---|
| G0，H=0.05 | 590 | 1.5625e−8 | 4 / 5 | 13 / 14 | 两层均持续通过 |
| G1，H=0.04 | 737 | 4.096e−9 | 7 / 8 | 15 / 16 | 两层均持续通过 |
| G2，H=0.03 | 983 | 7.29e−10 | 10 / 11 | 15 / 16 | AS0 持续通过，AS1 第 18 轮起失守 |

**已知反例。** AS1 G2 的 5d 在第 100 轮 S 为 7.44742e−10，峰值主要来自归一化尺度，实际接纳 L² 为 4.93e−15。它满足本阶段的一次双通过目标，同时保留为持续性反例。不能用小接纳步代替独立能量导数，也不能从单次双通过推出性质精度。

**正式接入的核验。** 原点程序复读先前 AS0、AS1 共 15,000 个局部系统，与实验版逐位一致。两根小夹具第 0–3 轮的 WFN 和 MIX 与实验版逐位一致。[径向测试](../../test/f2018/radial_defects.f90)覆盖模板矩、分块求解、失败和起点，[停止测试](../../test/f2018/check_scf_stopping.py)覆盖串行及 MPI 的输入、停止和回放。终端调整后的 17 项串行和布局检查及 4 项 MPI 回归通过，1、2、4 进程的输出配对见 [Plan 0026](../plans/plan-0026-unified-runtime-output-template.md#mcdhf-实施记录)。这些核验与临时副本上的 Cd 实验分列，未声称正式二进制已完成跨体系物理验收。

## 实验证据

| 问题 | 可复核记录 |
|---|---|
| 初始策略、停止与回放 | [统一策略](../reviews/evidence-0049-scf-policy-and-origin-quadrature.md)、[停止基线](../reviews/evidence-0055-zn-i-as2-scf-stopping.md)、[快照](../reviews/evidence-0059-scf-snapshot-replay.md)、[同轮评价](../reviews/evidence-0060-scf-snapshot-assessment.md) |
| 历史对照与失败 | [实验 112–124](../reviews/evidence-0093-scf-experiment-register.md)、[Cd 与 Zn 历史对照](../reviews/evidence-0094-scf-radial-controls.md)、[实验 125–126 与 P3a 索引](../archive/design-0045-plan-0019-research-record.md#1414-实验-125-的大块-davidson-与-mpi-对照)、[作业 141 失败](../reviews/evidence-0110-zn-as2-ci-startup.md)、[142 复验](../reviews/evidence-0111-zn-as2-ci-response.md) |
| 归因及一阶变分 | [0112 冻结与恢复](../reviews/evidence-0112-cd-as0-stationarity.md)、[0113 分项核对](../reviews/evidence-0113-cd-as0-discrete-variation.md) |
| 传播阶数与工作容差 | [0114 八阶修正](../reviews/evidence-0114-cd-as0-defcor.md)、[0115 实际停止](../reviews/evidence-0115-cd-as0-defcor-accy.md) |
| 原点及交界 | [0116 1s 分支](../reviews/evidence-0116-cd-as0-1s-origin.md)、[0117 原点分块](../reviews/evidence-0117-cd-as0-local-origin.md)、[0118 六点交界](../reviews/evidence-0118-cd-as0-origin-join.md) |
| 高 κ 与稳定性 | [0119 起点适用范围](../reviews/evidence-0119-high-kappa-outward-start.md)、[0120 T4/T6 与后续失守](../reviews/evidence-0120-cd-even-outward-pair.md) |

旧实验中的方法、阈值、模式和失败标签按原版本解释。所有未覆盖事项按[后续研究清单](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md#后续研究)分别验收。

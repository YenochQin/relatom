# MCDHF 径向求解与同轮双收敛

> **现行接口**　计算参数从 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他单层配置。额外跟踪、计时和回放由[独立诊断程序](../../src/diagnostics/README.md)执行。下文涉及旧入口的说明保留对应版本的实现背景。

**Plan 0019 径向与停止阶段、Plan 0034 稳定性开发阶段均已结项。** 源码基准为 RelAtom 102fe25（径向求解）和 a4289cb（终端报告）。串行和 MPI 共用数值路径。验收范围为普通变分 EOL 能在工作容差下达到一次同轮双通过，保留原有输入、显式覆盖、诊断和停止模式。

[用户手册](../../manual/mcdhf.md) · [同轮评价与停止契约](design-0039-mcdhf-scf-contract.md) · [结项与分项计划](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md) · [原研究记录](../archive/design-0045-plan-0019-research-record.md)

## 默认设置与停止

2026-12-24，`f06459a` 后续工作树。逐更新正交化的 EOL 关联轨道默认按更新前后的 P/Q 生产重叠定相，
显式 `origin` 可复现原点规则。谱学轨道、冻结列及原始自洽误差判据不变。
[生产定相](../../src/apps/mcdhf/common/orthogonalize_same_kappa_orbitals.f90)在阻尼、投影、正归一化与裁尾后，
对共同有效区间上的 P、Q 作径向求积。目标列参考本次更新前的列，同 κ 伙伴参考各自投影前的列。
重叠为负时同步翻转 P、Q 与原点参数。绝对重叠不超过 binary64 机器精度平方根时沿用原点规则并标记歧义。
仅轮末正交或非 EOL 的路径省略策略时沿用 `origin`，显式 `overlap` 要求逐更新正交化 EOL。
MPI 在各进程确认无失败后核对符号和歧义判定，分歧即停止。
见[输入与兼容性](../../src/apps/mcdhf/README.md#关联轨道定相)和[独立模型回归](../plans/plan-0034-scf-acceleration-scheduling.md#job-153--cd-偶分层回归与默认定相)。

[串行](../../src/apps/mcdhf/serial/read_scf_options.f90)和 [MPI](../../src/apps/mcdhf/mpi/read_scf_options_mpi.f90) 在交互前初始化 ACCY，随后按实际网格步长 H 刷新自动默认值。记实际工作容差为 $\tau$。标准构建默认 $\tau=H^6$，显式输入优先。重现旧计算应核对网格和实际 ACCY。原点相对容差独立于这个值。改变 ACCY 仍会影响阻尼、裁尾和约束筛选。

[默认模式](../../src/apps/mcdhf/common/scf_policy.f90)为 `joint`。令 V 为变分列集合，$q_a$ 为广义占据，$I_a$ 为旧列和试解的共同支撑。对有效、非零当前能量，从第 2 个完整轮次起，[判据](../../src/apps/mcdhf/common/scf_stopping.f90)为

$$
S_a=\sqrt{q_a}\max_{i\in I_a}(|P^{trial}_{ai}-P^{old}_{ai}|+|Q^{trial}_{ai}-Q^{old}_{ai}|),\qquad
\max_{a\in V}S_a\le\tau,\qquad
\frac{|\bar E_n-\bar E_{n-1}|}{|\bar E_n|}<10^{-3}\tau .
$$

[原始 SC_error](../../src/apps/mcdhf/common/evaluate_radial_self_consistency.f90)在归一化、阻尼和同 κ 正交前测量。两项同轮成立即停止。第 0 轮为初始对角化，第 1 轮尚无有效能量比较。全冻结只进行一次完整检查。能量禁用、分母为零、非有限量和预算耗尽按[现行契约](design-0039-mcdhf-scf-contract.md)处理。

- `joint2` 要求相邻两轮分别双通过。`legacy` 允许任一项通过。`fixed` 运行至预算，不能把正常退出解释成收敛。
- 核对[终端报告](../../src/apps/mcdhf/README.md#terminal-report)的 `SCF result`、`SCF stop reason=both` 和摘要的 `SCF radial DEFCOR=8 start=T6`。固定预算、失败和达到上限单列。保留现行模式名称。
- 未引入新的停止阈值、轨道跳过或自动父层放行。正交后原点振幅、无阻尼响应 η、延续轨迹和目标性质都用于独立评价。

## 径向路径

1. **原点六点分块解。** [原点程序](../../src/lib/core/radial_origin_solution.f90)保留核模型、起始系数和六点部分积分权。对 $P/r^\gamma,Q/r^\gamma$ 消去已知点 1，点 2–6 共十个未知量。有限核 $\gamma=|\kappa|$。旧绝对变化量乘 $r_6^\gamma$ 后可掩盖次主分量误差，旧同步迭代在部分高 κ 组也不收缩。初猜程序仍用原估计路径。
2. **独立相对精度。** [分块实现](../../src/lib/core/radial_origin_blocks.f90)用带主元的 LAPACK 求解各五阶对角块及六个右端，得到 $p=g_p+Uq,\ q=g_q+Vp$。设 $a=\|U\|_\infty,b=\|V\|_\infty$，要求 $ab<1$。若当前候选的两块映射增量范数为 $d_p,d_q$，则分别检查 $(d_p+a d_q)/(1-ab)$ 和 $(d_q+b d_p)/(1-ab)$ 相对于各自分量范数的比值，同时核验原系统 $Ax=f$ 的逐行相对残差 $|f-Ax|/(|A||x|+|f|)$。各项上限 1e−12，分母有浮点下限保护。最多 36 次更新，分解失败、无法确认收缩、非有限或超限均报告试解失败。
3. **统一 T6。** [向外传播](../../src/apps/mcdhf/common/integrate_radial_outward.f90)保留全部六个起始点，第一次推进为 6→7。齐次、有源和适用的变分解共用该入口。匹配点必须在第 6 点之后，异常分母或非有限结果走失败路径。这样避开了第 3→4 点模板不足时对高 κ 主分量的相对误差放大。
4. **八阶延迟修正。** [系数](../../src/apps/mcdhf/common/calculate_deferred_corrections.f90#L22)和[调用](../../src/apps/mcdhf/common/calculate_deferred_corrections.f90#L44)使用上一列的有效样本。对 $d_j=u_{i+(j+1)/2}-u_{i-(j-1)/2}$，完整模板为 $C_8=(-d_7+14d_5-126d_3+315d_1)/840$。实现从 $C_6=(d_5-15d_3+40d_1)/120$ 减去七阶前向差分的 1/840。旧列末点为 L 时，6 至 L−4 使用八阶，L−3 在可用时保留六阶，末两段与起始区置零。八阶指平滑内区格式。
5. **接纳和评价。** [匹配](../../src/apps/mcdhf/common/solve_radial_orbital.f90)后核查试解，再按[所选阻尼](design-0039-mcdhf-scf-contract.md#61-现行阻尼策略)更新并正交定相。工作区间内全量更新。[保存态评价](../../src/diagnostics/apps/mcdhf/common/scf_radial_assessment.f90)检查原点第 2–6 点，离散区间从 6→7 起算。13 点微分残差独立列示。文件检查、同轮重建和只读试解的权限及适用范围见[评价入口](design-0039-mcdhf-scf-contract.md#2-现有评价入口及独立性)。

### 方法 3 共同末点

2026-12-27，RelAtom `ebf3429` 后续工作树。[串行与 MPI 共享入口](../../src/apps/mcdhf/common/solve_radial_orbital.f90)
仅在当前方法为 3 时保留两支向外解，分别保存接点 $m$ 的 $Q_{out}$，再调用一次[向内积分](../../src/apps/mcdhf/common/integrate_radial_inward.f90)。
两支使用相同的场、能量和离散系数。五带矩阵只消元一次，齐次列 $h$ 的分布源为零，有源列 $s$ 保留全部源项，各列使用自己的 $P(m)$。

设 $u_x(j)$ 为第 $j$ 行消元后大分量右端除以对应主元，$N$ 为实际网格点数。以原工作容差 $\tau$ 选定

$$
T_x(j)=|u_x(j-1)|+|u_x(j)|,\qquad
L=\min\{j\in[m+1,N-1]:\max(T_h(j),T_s(j))\le 0.01\tau\}.
$$

每行重新检验两列。先达标的列可能再次超限，首次达标点只供诊断。无共同末点时在 $N-1$ 报
`paired_inward / tail_exhausted`。成功时令 $Q_h(L)=Q_s(L)=0$，分别回代到 $m$，
以回代后的 $J_x=Q_{x,in}(m)-Q_{x,out}(m)$ 重新计算 $\alpha=-J_s/J_h$，在共同支撑上组合 $s+\alpha h$。
这样可避免短列提前补零引起的离散残差被大匹配系数放大，再通过延迟修正进入下一轮。
组合尾幅只作诊断。方法 1、2、4 和变分方程沿用单右端路径。见 [Plan 0034 的移植与验证记录](../plans/plan-0034-scf-acceleration-scheduling.md#方法-3-共同末点正式接入)。

### P1 边界检查

`f06459a` 后续工作树采用[实际网格边界和统一故障记录](../../src/lib/core/radial_status.f90)。
接点范围为第 7 至实际网格倒数第三点。无变号、无效主元、尾端未衰减或无效投影不得作为有效试解接纳。
[向内积分](../../src/apps/mcdhf/common/integrate_radial_inward.f90)返回失败位置和原因。
试解沿用原求积，极端幅值按二进制阶码缩放并传递线性范数。MPI 使用原点伙伴的去重并集。
方法 3 关联轨道求解失败立即退出，无效候选不进入阻尼或正交化。保留谱学轨道原有的方法选择。
`guarded` 仅在方法 3 已有有效候选时评估可选方法 4。若后者不合格，使用本次有效的方法 3 候选。
[故障记录](../../src/apps/mcdhf/common/scf_report.f90)包含轨道、方法、阶段、原因、rank、轮次、更新号和网格点。
MPI 同步失败归属，再由 rank 0 报告。另查标准错误中的 Davidson 分块错误。
[结项审查](../reviews/evidence-0121-scf-stability-closeout.md)列出本次回归及其边界。

### 生产分层与结果验收

默认阻尼为 `adaptive`，显式选择 `relative` 可关闭反弹恢复并保留相对阻尼。生产 LBL 逐层冻结父层，每个 ℓ 每层最多新增一个 n，
同一 nℓ 的两个相对论伙伴可同时变分。该约定限定已验证的计算方式，不限制求解器输入。
先核对父层来源、实际定相、唯一双通过停止记录和输出完整性，再比较同 J、同宇称的各根。
[Cd 偶深层回归](../plans/plan-0034-scf-acceleration-scheduling.md#job-155--cd-偶-as3as4-深层分层验证)
中两个 J=2 态在 AS2 到 AS3 换序。先核对 CSF 对应和冻结列相位，用共同基底上的 CI 成分追踪身份；
遇到非嵌套基底或混合歧义时保留原根号并复核。单层 SCF 双通过不能证明活性空间、HFS 或同位素位移已经收敛。

## 验证范围

下表为 Plan 0019 的历史验证，早于后续稳定性改动。Plan 0034 的证据与限制见[开发结项](../plans/plan-0034-scf-acceleration-scheduling.md#稳定性开发结项)。

[Cd 偶态配对记录](../reviews/evidence-0120-cd-even-outward-pair.md)采用有限核 ¹¹⁴Cd、七根、相同初猜、三档网格。下表的首过轮来自逐轮记录，连续确认轮来自实际 `joint2` 作业。AS1 沿用既有父层输入，未验证两套新 AS0 各自传到 AS1 的差异。

| 网格 | 点数 | ACCY | AS0 首过 / 连续确认 | AS1 首过 / 连续确认 | T6 继续到 100 轮 |
|---|---:|---:|---:|---:|---|
| G0，H=0.05 | 590 | 1.5625e−8 | 4 / 5 | 13 / 14 | 两层均持续通过 |
| G1，H=0.04 | 737 | 4.096e−9 | 7 / 8 | 15 / 16 | 两层均持续通过 |
| G2，H=0.03 | 983 | 7.29e−10 | 10 / 11 | 15 / 16 | AS0 持续通过，AS1 第 18 轮起失守 |

**已知反例。** AS1 G2 的 5d 在第 100 轮 S 为 7.44742e−10，峰值主要来自归一化尺度，实际接纳 L² 为 4.93e−15。它满足本阶段的一次双通过目标，同时保留为持续性反例。不能用小接纳步代替独立能量导数，也不能从单次双通过推出性质精度。

**正式接入的核验。** 原点程序复读先前 AS0、AS1 共 15,000 个局部系统，与实验版逐位一致。两根小夹具第 0–3 轮的 WFN 和 MIX 与实验版逐位一致。[径向测试](../../test/f2018/radial_defects.f90)覆盖模板矩、分块求解、失败和起点，[停止测试](../../test/f2018/check_scf_stopping.py)覆盖串行及 MPI 的输入、停止和回放。终端调整后的 17 项串行和布局检查及 4 项 MPI 回归通过，1、2、4 进程的输出配对见 [Plan 0026](../archive/plan-0026-unified-runtime-output-template.md#mcdhf-实施记录)。这些核验与临时副本上的 Cd 实验分列，未声称正式二进制已完成跨体系物理验收。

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

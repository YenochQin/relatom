# MCDHF 同轮评价与停止策略的现行契约

> **现行接口**　计算参数从 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他单层配置。额外跟踪、计时和回放由[独立诊断程序](../../src/diagnostics/README.md)执行。下文涉及旧入口的说明保留对应版本的实现背景。

2026-12-20 · RelAtom `7d8ef54` 及拆分前工作树。文内保留原章节号，见[统一计划与编号对照](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md#14-文献依据与实验证据索引)。
实验源码优先按各证据页所列发包版本核对。

2026-12-23 · [本阶段实施与验收范围](design-0044-mcdhf-radial-scf.md)记录八阶传播、原点分块解、T6 和默认停止。历史两轮对照仍保留原模式。

本页区分生产路径、只读评价和离线分析。数值定义见[指标参考](../reference/design-0040-scf-quality-metrics.md)。
历史试验的私有插桩、候选筛查规则和报告草案不属于这些生产入口。

## 生产行为与兼容边界（原 Plan 0022 §1）

- [共享停止决策](../../src/apps/mcdhf/common/scf_stopping.f90)和[配置](../../src/apps/mcdhf/common/scf_policy.f90)
  已支持 `legacy`、`joint`、`joint2`、`fixed`。当前串行和 MPI 变分 EOL 默认使用 `joint`。
  [历史实验](../reviews/evidence-0055-zn-i-as2-scf-stopping.md)中第 9 轮退出对应 `legacy`，
  `joint` 和 `joint2` 分别在第 18、19 轮退出。复现实验须显式指定模式，勿用“默认”代替实际值。
- [现有诊断](../../src/diagnostics/apps/mcdhf/common/scf_diagnostics.f90)已记录原始试探范数和自洽误差、
  归一化及投影步长、整轮接纳的 P/Q 变化、逐根能量、混合后本征残差与判据状态。
- [证据 0056](../reviews/evidence-0056-zn-i-as2-radial-defects.md)已复读第 9–100 轮的 460 次更新，
  并用[制造解及生产积分器](../../test/f2018/radial_defects.f90)检查了给定场的内部残差。
  后续同轮结果见证据 0062，原生产匹配的单侧历史和跳过轨道的效果未验证。

**兼容边界。** 保留 `SC_error` 的原始定义和阈值比较，以及它在阻尼、排序、追加改善中的作用。终端列名与兼容字段见[报告说明](../../src/apps/mcdhf/README.md#terminal-report)。
新量先独立报告。默认更新所有变分轨道，原输入和 `.wfn`、`.mix` 格式不变。
全冻结、禁用能量检查和无效数据的处理沿用现有路径。先覆盖固定 CSF 基组的普通变分 EOL。

采集和回放已实施首版，见[证据 0059](../reviews/evidence-0059-scf-snapshot-replay.md)与[运行接口](../../src/apps/mcdhf/README.md#同轮快照和场重建)。
首版只在最终停止点额外重建内部场参照，避免影响下一轮的生产状态。
支持默认输入的逐轮独立进程回放。资源故障、任意非默认输入、同进程反复切换、场各来源单独导出
留作扩展验收；先复用已有轨迹。

## 2. 现有评价入口及独立性

现行入口使用 `mcdhf`、`mcdhf_mpi` 和 `RELATOM-EOL-1`，未提供独立的 `assess` CLI、`quality.nml` 或第二套后端。

| 入口 | 用途与限制 |
|---|---|
| [`wavefunction-quality inspect`](../../src/apps/wavefunction-quality/README.md) | 只读检查 `.wfn` 或 `.mix` 的格式、有限性、Gram 等。未绑定同轮时不能给出自洽结论 |
| [`RELATOM_SCF_CAPTURE` / `RELATOM_SCF_REPLAY`](../../src/apps/mcdhf/README.md#同轮快照和场重建) | 生产时按轮发布；另起进程读一份快照，按原布局重建权重、密度、乘子和场 |
| [`RELATOM_SCF_ASSESS`](../../src/apps/mcdhf/README.md#同轮保存态评价) | 核对密度后分块计算保存根残差，再检查同轮场、径向方程与无阻尼试解。要求成功退出且有完成标记 |
| 离线比较 | 关联现有生产日志、评价报告和漂移表。可选 [RCI 校验](../../scripts/verify_rci_restart_matrix.py) 单列，不回填 MCDHF 指标 |

**独立性限于进程与状态。** [场回放](../reviews/evidence-0059-scf-snapshot-replay.md)和
[保存态评价](../reviews/evidence-0060-scf-snapshot-assessment.md)复用生产矩阵、势和试解核；
正逆序一致能检查状态污染，不能排除共有实现错误。[制造解和 13 点导数模板](../reviews/evidence-0056-zn-i-as2-radial-defects.md)
提供不同的数值检查，仍须核对输入场。Plan 0019 §3.3 迹校验及 §4.4 方向导数另作交叉验证。

只读路径不得执行整轮 SCF 或改写输入。矩阵阶段一块用完立即释放，保留原始根和权重。
`csf_count` 在装配过程中会切换为块大小，离开过程时须恢复全局值。对快照和游标使用不同对象，
避免把文件位置或临时块大小当作持久物理状态。单轨道试解失败时可以继续检查其他轨道，
前提是所有 rank 已同步状态、恢复现场并确认下一个轨道的输入可信。否则中止本次评价。

## 同轮身份与完成条件

`RELATOM-EOL-1` 的同一主干绑定 .wfn、.mix、.context 和最后发布的 .ready。核对轮次、文件和清单摘要、
基组、核与网格、分片、轨道顺序及约束、选根和权重。恢复时不插值或重新正交化。回放只重建场；
评价另查保存根和径向试解。采集终点的场参照和摘要开销不计作纯求解性能。
快照缺少精确续算所需的求解器历史。长期扩展项见[文件与控制清单](../reference/design-0040-scf-quality-metrics.md#31-为什么还需要控制清单)。

## 6. 在同一个后端中切换阻尼

### 6.1 现行阻尼策略

`4272dea` 已把两种自适应规则并入[共享 SCF 策略](../../src/apps/mcdhf/common/scf_policy.f90)的 `update_damping`。
[串行](../../src/apps/mcdhf/serial/check_orbital_damping.f90)和 [MPI](../../src/apps/mcdhf/mpi/check_orbital_damping.f90)
的 `check_orbital_damping` 只是该过程的别名。单轨道变化存于轨道基组模块，上次触发的轨道及其变化存于
[SCF 历史](../../src/apps/mcdhf/common/scf_iteration_state.f90)。通过 `[mcdhf]` 的 `orbital_damping` 选择策略。
MPI 由 rank 0 读取、广播并在 `[configurations]` 段输出参数，见
[程序说明](../../src/apps/mcdhf/README.md#scf-数值策略)。草案中的 `--orbital-damping` 开关、
`orbital_damping_policy` 模块和按程序映射的 `legacy` 不再实施。对照时只切换**轨道阻尼**，
不得同时改变 ASF 混合阻尼、对角化初猜、轨道更新次数、正交化、截断、数值精度或 CI 修正。

设 $D_i$ 为当前可自适应的非负旧轨道权重，$e_o,e_n$ 为求解前及成功试解后的轨道束缚能参数。
D1、D2 只在 `orbital_self_consistency_errors(i) > working_tolerance` 时进入判断。
未进入时本次接纳因子为零，历史不变。`fixed=w` 在每次更新时都进入判断，直接取 $w$。

| Plan 0019 记号 | 现行选择 | 历史及判断 | 更新 |
| --- | --- | --- | --- |
| D0 | `fixed=0` | 不读写自适应历史 | $D_i'=0$ |
| D1 | `relative` | 各轨道保存上一次调用本规则的相对变化 $\delta_{i,\rm prev}$，初值为零。当前 $\delta=(e_o-e_n)/e_o$ | 若 $\delta_{i,\rm prev}\delta<-10^{-4}$，则 $D_i'=0.10+0.90D_i$，否则 $D_i'=0.50D_i$。保存当前 $\delta$ |
| D2 | `consecutive` | 保存上次调用本规则的轨道号 $j$ 和带符号绝对变化 $\Delta_{\rm prev}$。当前 $\Delta=e_o-e_n$ | 若 $i\ne j$ 或同轨道且 $\Delta_{\rm prev}\Delta>0$，则 $D_i'=0.75D_i$，否则 $D_i'=0.25+0.75D_i$。更新 $j,\Delta_{\rm prev}$ |

D2 的“连续”按实际进入判断的事件计，不能替换为相邻 SCF 轮次。D1 恰好等于阈值时走衰减分支，
D2 同轨道乘积恰为零时走增强分支。负系数仍表示固定阻尼，自适应规则不改变它。生产应用以 $d=|D_i'|$
作旧轨道权重，按[更新过程](../../src/apps/mcdhf/common/damp_orbital_update.f90)同步原点参数、归一化、
反相与尾端裁剪，随后照常正交化。只有 $d>0.01\,\mathrm{working\_tolerance}$ 才执行混合，
否则直接取归一化试解。事件记录分开保存历史系数、当次传入值、实际混合分支及接纳前后差值。

**默认反弹恢复。** `f06459a` 及后续工作树增加 [adaptive](../../src/apps/mcdhf/common/scf_damping_control.f90)。
串行与 MPI 默认 `adaptive`，显式 `relative` 仅使用 D1。默认路径从 D1 开始，对可调的变分方法 3 关联轨道，按整轮最大原始误差及其同次试解范数判断，
包括追加更新。已有五轮历史时，若误差达到前五轮最小值与工作容差两者较大者的 64 倍，且同次范数至少为 10，
下一轮开始使用 0.50 旧列权重。清空检测历史，保持至少 20 轮后再次满足条件可升至 0.75。
恢复模式对适用列直接给定权重，负系数指定的固定权重仍优先。没有自动降档或跨轮状态恢复。
`SCF large_norm` 和 [周期候选](../../src/apps/mcdhf/README.md#周期候选记录)只作诊断，不改变模式。
发生无效试解时按[径向失败处理](design-0044-mcdhf-radial-scf.md#p1-边界检查)退出。

[默认切换记录](../plans/plan-0034-scf-acceleration-scheduling.md#默认阻尼切换)列出输入迁移及验证边界。
恢复级别只在需要继续的完整轮末判定，MPI 由 rank 0 广播。停止模式和 ASF 混合阻尼独立于此选项。

**历史默认值。** 旧串行默认组合为 `hybrid/relative/scaled`，旧 MPI 默认组合为 `sum/consecutive/extended`。
[证据 0049](../reviews/evidence-0049-scf-policy-and-origin-quadrature.md)把两者统一为 `smooth/relative/scaled`，
同时改变原点求积。选回旧组合仍使用新求积，新版因此不能逐位复现 `6629d92cdb98`。旧 MPI 默认同时改变乘子、
阻尼和追加改善三项，旧新 MPI 默认之间的差异不能单独归因于阻尼。主对照固定乘子和追加改善，只改变阻尼。

### 6.2 停止与评价的边界

串行和 MPI 变分 EOL 默认使用 [joint](../../src/apps/mcdhf/README.md#停止模式和逐轮诊断)。
原始轨道与能量判据在同一完整轮通过即停止。显式选择 `joint2` 才要求连续两轮通过。fixed 为预算终点，limit 仍记超限。
保留实际停止原因、原始误差及接纳记录。离线评估不能把预算终点改标为收敛。
`assessed2` 没有在线入口。下列 R 系列为离线筛查编号。A 表示实际接纳步长，η 表示独立试解距离。R0 复现生产基线，R1–R7 不能写入生产输入。

### 6.2.1 P2.0 通用离线评价

[作业 113 的实验矩阵](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md#144-p20-框架与作业-113)
只采集固定预算生产轨迹。决策使用当前及历史轮，评分只在确认轮确定之后读取后续数据。现有
`joint2`、S、阻尼历史、更新顺序、追加改善、裁尾和能量检查均保持原行为。

- [输入](../../scripts/scf_snapshot_data.py)从 `RELATOM-EOL-1` 读取基组、布局、网格、
  轨道与 κ、冻结和谱学标志、更新顺序、根号、方法与占据，逐轮核对摘要与控制信息。
  每个更新以轮次和序号区分，保留尝试顺序、失败、追加更新、实际阻尼和归一化、投影、接纳诊断。
  记录缺失或文件错配时拒绝输入。未取得独立 η 时仍能比较无需探针的候选。
- [因果决策](../../scripts/scf_stop_screen.py)从第 2 轮开始比较连续两个全量轮。
  R0 为原 joint2，R1 为 A，R2 为 A 加无混合守卫，R3 为 A 加单根，R4 为 A 加间隔，
  R5 为 A 加单根和间隔。R1–R7 均有能量、本征残差和有效性检查。
  R6、R7 统一先过 R5，再查后一轮或两轮的裁尾 η；双探针先查后一轮，不通过则免查前一轮。
  失败后整对清零。保留单项扫描及 `--p1` 的历史 R4 首级复现，防止把首级变化归因于探针。
- [后验评价](../../scripts/compare_scf_replay.py)比较确认后至预算末端的最大单根、间隔、
  相位对齐 P/Q 和 CI 向量漂移，另报终点差。谱学节点使用明确登记的相对波瓣截止，关联轨道不套用
  类氢节点数。同块同根须双向绝对内积最高且主导 CSF 行一致。根身份或后续有效性未通过时
  暂停认证，保留原始量。近简并簇与跨基严格 ASF 重叠仍按[指标参考 §4.5](../reference/design-0040-scf-quality-metrics.md#45-mcdhf-本征对和根追踪)另验。
- [同 κ 评价](../../scripts/scf_orbital_metrics.py)按固定的轨道标签顺序，对每组至少两条变分轨道
  在共同径向梯形权重下将 P/Q 补零、加权和 QR 正交化。先保持 QR 对角符号一致，再按列对齐相位。
  设相邻或跨轮的加权正交列为 $X,Y$，$X^T Y=U\Sigma V^T$。记录
  $D_\mathrm{sub}=\|(I-XX^T)(Y-X)\|_2$ 与 $D_\mathrm{rot}=\|UV^T-I\|_F$。
  前者直接计算投影余量，避免小角度时从 1 减去近单位奇异值的平方；后者保留组内旋转。
  秩亏或相位不明时拒绝解释。两项均只作诊断，不消除旋转后直接判收敛。

跨快照的专用离线匹配不等同于提供通用 `compare` 命令。运行来源与精度对照按[复现规范](../reference/design-0043-experiment-reproducibility.md)登记。

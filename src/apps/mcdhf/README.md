# mcdhf：多组态 Dirac–Hartree–Fock

`mcdhf` 默认读取启动目录的 [relatom.toml](../../../manual/config.md)，`-c FILE` 选择其他配置。本页额外的计时、跟踪和逐项核验使用[独立诊断入口](../../diagnostics/README.md) `mcdhf_diag`。

[公共实现](common/) · [串行实现](serial/) · [MPI 实现](mpi/) · [构建入口](CMakeLists.txt)

`mcdhf` 通过自洽场（SCF）迭代优化径向轨道及组态态函数的混合系数。
串行 `mcdhf` 面向 AS0。核对描述符基组后，[串行入口](serial/rmcdhf_main.f90)一次读入全部自旋角系数，
校验各块、窗目录和贡献记录，再关闭输入文件。矩阵装配、轨道势收缩及相位诊断均访问内存。
预读所需内存不足时程序报错退出。MPI 版继续按进程、按窗读取分片。

输入包括 `nucleus.nml`、`name_desc.parquet`、`name_header.toml`、`wfn-estimator` 生成的
`name.initial.wfn`，以及 `spin-angular` 生成的 `name.spin-angular`。
程序只读取当前状态的 ANG-CSFS 文件，缺失时须用新 `spin-angular` 重新生成。

程序写出 `name.wfn` 和 `name.rmcdhf.summary`。OL/EOL 计算还写出
`name.mix`。优化后的轨道可用于 RCI 和原子性质计算。

[初猜](../wfn-estimator/README.md) · [角系数](../spin-angular/README.md) · [RCI](../ci-solver/README.md)

[SCF 计算流程](../../../docs/implemented/design-0019-rmcdhf-flow-and-state.md) · [MPI 版](mpi/README.md)

普通串行和 MPI 版的 Makefile 从 `GRASP` 指定的 Suite 构建目录或安装前缀读取模块和归档。用 `FC` 或 `FC_MPI` 指定编译器，用 `LAPACK_LIBS` 指定 LP64 BLAS/LAPACK 链接参数。[Make 构建规则](common/legacy-rmcdhf.mk)

[统一 Davidson 配置](../../lib/davidson_eigensolver/readme.md#生产配置)适用于串行和 MPI。
直接求解与冷初猜的阶数上限均为 2000。默认额外子空间列数为 80，
`davidson_profile = "compact"` 将额外列数设为 40。每根基础预算为 200。
最高可选根号为块阶数与 2000 中的较小值。参见 [Zn I 奇宇称 AS2 对照](../../../docs/reviews/evidence-0054-zn-i-as2-mcdhf-davidson.md)。

## 非对角积分实验

[SCF 径向因子](common/scf_radial_factors.f90)可在网格与核势就绪后缓存两列，供[非对角积分](common/apply_off_diagonal_integrals.f90)读取。CMake 变量 `RELATOM_SCF_FACTOR_BYTES` 是独立实验构建每 rank 的字节上限，默认 0，不改变运行授权。空间只够一列时优先网格列，核势项继续直接除以工作光速。网格变化重建两列，光速或核势变化只刷新第二列。完整程序尚未显示稳定加速，见[联合阶段 7.2 验收](../../../docs/plans/plan-0043-radial-kernels-and-reciprocals.md#stage-7-2)。

## 阶段计时

可选 `mcdhf_diag --timings NEW_FILE.csv` 在诊断时记录 SCF 迭代、乘子、轨道更新、Hamilton 矩阵装配/对角化、
势系数、径向势和轨道势收缩等阶段墙钟与字节计数。默认关闭，文件必须不存在，文件名不得与该状态的轨道、混合、摘要或核验输出同名。
`angular_preload` 记录一次预读的耗时、贡献数和各块的文件字节数，不含文件头、块表和尾标。
后续选块和扫描的读盘字节数为零。串行 MPI 等待和归约
在[报告分析器](../../../scripts/analyze_angular_profile.py)中标为不适用。字段和工具说明见
[基准与计时工具](../../../docs/implemented/design-0038-angular-baseline-and-timing.md)。

## 角系数组收缩

[本地遍历](common/angular_group_operations.f90)按原始顺序装配矩阵和收缩角系数。
[组表](common/angular_contractions.f90)只保留当前密度周期需要的未归一化组值。
[轨道势回放](common/angular_potential_replay.f90)使用当前占据权重，同一密度周期内的追加轨道更新可以复用组表。
计时中的 `contraction_scan` 覆盖建表，`potential_coefficients` 不含建表时间。

可选 `--spin-angular-verify` 在启动目录新建 `name.spin-angular.bits`，已有同名文件时拒绝覆盖。
其中 `H` 和 `H_shifted` 分别记录平移前和送入求解器前的本地矩阵，`group` 和 `normalized` 分别为原始及归一化组值，
另记录直接、交换、Y 势系数、径向势和乘子。逐项输出量大，性能测量时关闭。

## 势系数索引与计时

串行和 MPI 共用[势系数索引](common/potential_group_index.f90)。`potential_index` 默认为
`both`，同时请求直接查找表和轨道位图。设为 `lookup` 可按标签直接查找 DA、YA、XA 的首次匹配位置。
设为 `bitmap` 可在每个块和通道内按原顺序只访问含目标轨道的组。设为 `scan` 可关闭两项索引，
仍按分窗文件的格式读入并建表。索引随组表释放，预算或分配不足时各自回退。
串行位图按本次实际覆盖的轨道申请，包含拉格朗日约束所需的固定轨道。
查找表保存下标，重用时仍按当前占据权重归一化并按原序合并。

配合串行 `--timings` 或 MPI `--spin-angular-trace` 可设置 `RELATOM_POTENTIAL_PROFILE`。
`off` 为默认，`counts` 记录访问量、查找次数和大段计时，`first` 仅首个密度周期细分计时，
`timing` 每轮都细分。启用时另写 `name.spin-angular.potential.csv`。按需读盘请求不计入用表行。
各列的包含关系见[作业 177 分片复测](../../../docs/reviews/evidence-0131-angular-windowed-csc.md#10-作业-177-分片复测)。

## 稀疏密度策略

[分窗分片](../../../docs/reviews/evidence-0131-angular-windowed-csc.md#7-实验实现与测试机验收)由文件头自动识别。
同一块允许先有紧凑目录再有宽目录。读者按窗头解码，校验 slot 的首次出现顺序和组长度。
原紧凑分片可直接读取。写出宽目录后，需配套更新求解程序。
装配时按块计算径向积分，收缩时默认仅预计算当前窗的密度与对角标记。
该切片计入必要工作区。`density_mode = "direct"` 改为逐项计算。
`RELATOM_CONTRACTION_MIB=0` 可逐轨道回放，串行直接扫描内存中的数据。全块多通道扫描的跟踪记录使用 `channel=0`。

只接受分窗 ANG-CSFS（`order_kind=101..123`）。窗宽从文件头读取，求解时无需设置生成端变量。
旧全局 CSC 文件需用配套 spin-angular 全量重算，MPI 全相互作用模式设置 `reuse = false`。

串行默认使用 `RELATOM_MEMORY_POLICY=auto`，按实际需求申请收缩表及其索引，不依赖节点余量采样。
`fixed` 和 `report` 的收缩缓存默认上限为 64 MiB。MPI 版的进程间预算分配见[自适应内存管理](../../../docs/implemented/design-0048-adaptive-memory-management.md)。

- `RELATOM_CONTRACTION_MIB` 为每进程的非负整数 MiB 上限，只限制收缩表及可选索引，不限制常驻角系数。
  设为 0 或表超过指定上限时逐轨道回放，此时没有 `contraction_scan` 建表行。串行组表实际分配失败时程序报错退出。
- `density_mode = "block"` 为默认，用当前窗的密度切片和对角标记进行收缩。设为 `direct` 时逐项求值。
- `potential_index = "both"` 默认请求直接查找表和轨道位图。额度不足时优先保留完整组表，再依次尝试查找表和位图。
  两项独立申请，未获授权的部分使用顺序扫描。求解前释放组表和索引。
- `mcdhf_diag` 的 `RELATOM_MEMORY_REPORT=summary` 或 `detail` 输出工作区增量、需求和授予额度。详细报告的
  `cache_lifetime` 给出实际 `lookup_B`、`bitmap_B`。额外计时默认关闭。

[内存诊断与部署](../../../scripts/README.md#内存诊断与部署)说明如何离线分析标准错误。
详细报告中的 `operation` 可区分组表预算与求解器采样。

## 求解器内存预检

[自适应内存管理](../../../docs/implemented/design-0048-adaptive-memory-management.md) 的求解器预检默认只做尺寸校验。
在 `mcdhf_diag` 中设置 `RELATOM_MEMORY_REPORT=summary` 或 `detail` 可查看以字节计的分阶段估算。
显式设置 `RELATOM_MEMORY_POLICY=auto` 或 `fixed` 时，即使关闭报告，也会在已知安全余量不足时提前停止。
`report` 记录建议并沿用原执行路径。未知余量不触发内存拒绝，尺寸非法或溢出在所有模式下都会失败。
装配前核算本地稀疏行、值、列偏移及临时工作区。已常驻的角系数不重复计入新增需求。迭代初猜先检查上一轮向量的覆盖、
有限性和正交归一性。跳号、缺列或检查失败时预算包含冷启动的打包初猜和 LAPACK 工作区。

## 计算流程

1. 核对自旋角系数元数据和描述符基组，生成径向网格、核势与初猜轨道，设置优化状态、权重和轨道更新方式。[SCF 设置](serial/read_scf_options.f90)
2. 对 OL/EOL，每轮按块收缩自旋角系数系数和当前轨道积分来组装哈密顿量，由 Davidson 求目标本征对。用 $D_{ij}=\sum_s w_s c_{is}c_{js}$ 形成广义占据及势构造系数，更新加权级能量。[块矩阵](serial/solve_hamiltonian_blocks.f90) · [密度矩阵与权重](common/csf_density_matrix_element.f90)
3. 以核势、直接势、交换源及正交约束构造径向 Dirac 方程。试探解分别向外和向内积分，按节点与接点误差更新能量，应用阻尼和同 $\kappa$ 正交化。跟踪轨道自洽误差及加权能量变化，结束后写径向文件及报告。[单轨道求解](common/solve_radial_orbital.f90) · [迭代控制](serial/run_scf_iterations.f90)

## SCF 数值策略

串行与 MPI 在[共享模块](common/scf_policy.f90)的 `policy_defaults` 和 `default_stopping_mode` 中定义默认值。
用[单层配置](../../../manual/config.md)的 `[mcdhf]` 指定策略、[停止模式和逐轮诊断](#停止模式和逐轮诊断)与[关联轨道定相](#关联轨道定相)。MPI 由 rank 0 读取并广播。

| 配置键 | 取值 | 含义 |
|---|---|---|
| `multiplier_policy` | `smooth`、`hybrid`、`sum` | 双变分同 κ 轨道的非对角乘子。单边冻结时仍只投影可变轨道。 |
| `orbital_damping` | `adaptive`（默认）、`relative`、`consecutive`、`fixed=0.25` 等 | 默认在相对能量阻尼上监测反弹。`relative` 不启用恢复。`consecutive` 跟踪连续更新的绝对能量差。固定值直接指定旧轨道权重。固定值用十进制小数，范围为 [0,1)。 |
| `extra_updates` | `scaled`、`extended` 或非负整数 | 每轮额外改善的初始上限。全部变分轨道均为谱学轨道时，前两项分别取变分数整除 4 和该值加 4。含变分关联轨道时两者均取 0。 |
| `radial_protection` | `standard`（默认）、`guarded` | 可选的关联轨道方法 4 重试和阻尼前相位保护。 |

`fixed=` 直接指定每次改善的旧轨道权重，优先于原有逐轨道自适应设置。只影响径向轨道，
混合系数阻尼另设。指定额外更新次数时，数字可覆盖关联轨道的初始零值。
`orbital_updates_per_scf_iteration` 可覆盖初始上限，实际次数还受收敛与迭代中的上限缩减影响。

令 η 为占据差的绝对值除以两占据中的较大值。`smooth` 在 η ≤ 0.1 时使用和式，在 η ≥ 0.2
时使用差式，中间按三次平滑权重混合两个乘子。`hybrid` 在 η > 0.1 时立即使用差式，
`sum` 始终使用和式。详见[双变分投影](common/orbital_multiplier.f90)
和[数值对照](../../../docs/reviews/evidence-0049-scf-policy-and-origin-quadrature.md)。

默认组合依次为 `smooth`、`adaptive`、`scaled`、`standard`。
复现旧串行策略时可选 `hybrid`、`relative`、`scaled`、`standard`。
旧策略组合仍使用修复后的原点求积。

### 自适应阻尼恢复

默认 `adaptive` 使用[共享控制器](common/scf_damping_control.f90)。
省略 `orbital_damping` 时启用恢复。显式设置 `relative` 保留历史相对阻尼对照。
初始沿用相对能量阻尼。每轮在可调的 Method 3 关联轨道中记录最大
SC error 及同一次更新的原始范数，包含追加改善。负值指定的固定权重优先。
当误差达到前五轮最小值（以工作容差为下限）的 64 倍且对应范数至少为 10 时，
下一轮对这些轨道统一使用旧权重 0.50。清空检测历史，在此模式下完成至少 20 轮后，
若再次满足判据，下一轮提升到 0.75。每次切换只影响本次 SCF，之后不自动降低权重。
输出 `SCF rebound` 和 `SCF recovery`，其中 `effective_iter` 是首次使用新权重的轮次。
自定义策略时可在配置段核对 `multiplier_policy` 和 `orbital_damping`。未出现 `SCF recovery` 仍可有常规混合。
强阻尼下继续反弹时仅报告。原有收敛规则和无效径向解的失败处理不变。

### 周期候选记录

有变分轨道的 OL/EOL 计算在每轮结束后用[共享检测器](../../diagnostics/apps/mcdhf/common/scf_cycle_detection.f90)
检查最近至多 96 轮的末次轨道误差和带符号加权能量差。无需开启详细日志。第 0 轮能量只用于计算首次差值。
对 2–32 轮周期依次比较三个连续周期，采用[离线筛查](../../../scripts/README.md#scf-周期离线筛查)
的默认阈值。发生外层径向失败重试或 V1 反弹的轮次断开窗口。首个匹配窗口按轨道输出
`SCF cycle_candidate iter=… period=… index=… orbital=…`，其中 `iter` 为窗口末轮。
每次 SCF 只报告首个窗口，不触发阻尼切换、提前终止或容差调整。冻结及 AL/EAL 计算不筛查。

### 关联轨道定相

逐更新正交化的 EOL 计算默认使用 `overlap`，按更新前与最终归一化、裁尾后的 P/Q 生产内积为关联轨道定相。
省略 `correlation_phase` 时按正交化方式确定相位。非 EOL 或仅轮末正交化时使用 `origin`，显式请求 `overlap` 会报错。复现旧原点非负规则时设 `correlation_phase = "origin"`。显式选择的相位由 `correlation_phase` 显示。

每次更新还会处理其他同 κ 的可变关联列。目标列参考阻尼前的旧轨道，伙伴列参考各自投影前的轨道。
重叠为负时同时翻转两个分量及原点参数。接近零时（绝对值不超过 binary64 机器精度的平方根）
沿用原点定相并标记歧义。冻结轨道不更新，谱学轨道沿用原规则。该选项与混合前的 `guarded` 保护独立。

详细模式的 `SCF continuity` 输出本次目标 `target`、实际处理列 `index`、定相前生产内积 `overlap`、
`ambiguous`、原点规则建议的 `origin_sign` 与实际因子 `sign`。两个符号不同时表示同一现场的选择有差别。
原有 `SCF phase` 和 `SCF stage` 使用梯形内积，仅供诊断。`SCF trim` 仍记录含最终符号的归一化因子。
快照控制记录仅在连续定相时追加 `overlap`。无该后缀的历史快照仍表示 `origin`，回放时显式选择对应策略。

### P2 扫描诊断

显式选择停止模式后，在详细日志中按最近的 `SCF update` 和 `SCF raw` 对齐轮次、更新和尝试。
不需要改变阻尼策略。以下记录只用于观察，不能代替 `SCF stop`。

| 记录 | 解释 |
|---|---|
| `SCF phase` | 目标列阻尼后、投影后尚未定相（`before_sign`）及正交化后，与同一更新前旧列的有符号梯形内积。投影后未归一化，比较符号时同时看范数。 |
| `SCF binding` | 方法 3 的占据 q、交换源、直接势、静质量、κ 项和径向导数项 b1–b5（Eh）、原始和、初始下界及 $K_E=\sum|b_i|/|B_{\rm raw}|$。 |
| `SCF turning` | 实际使用的束缚能、当前下界和匹配点。与 `SCF lower_reset` 交叉核对。 |
| `SCF outward` | 由点 6 起，向外步矩阵的最小无穷范数倒条件数及点号，齐次传递矩阵连乘的无穷范数自然对数。分步缩放，`available=F` 表示不可估。 |
| `SCF matching` | 方法 3 齐次 h 和有源 s 的实际回代末点（两者相同）、接点 Q 的外推与内推值、匹配系数、两类相对跳量及组合、原点相消指标。 |

相对跳量为 $|Q_{in}-Q_{out}|/(|Q_{in}|+|Q_{out}|)$。`sample_condition` 用共同支撑上的 P/Q 样本欧氏范数计算
$(\|s\|+|\alpha|\,\|h\|)/\|s+\alpha h\|$，不等同于径向求积范数。`origin_condition` 为
$(1+|\alpha|)/|1+\alpha|$。比值为 −1 表示分母或尺度无法可靠表示。动态截尾和源项反馈仍会影响结果。
MPI 可另行选择[同现场相位对照](mpi/README.md#p2-同现场相位对照)。

## 关联轨道保护

默认 `standard` 保留已有方法选择。设置 `radial_protection = "guarded"` 可启用保护。

串行和 MPI 的方法 3 均使用[共同末点](../../../docs/implemented/design-0044-mcdhf-radial-scf.md#方法-3-共同末点)，无需切换输入或启用详细输出。
两列一直未能在同一行通过时，报告 `stage=paired_inward reason=tail_exhausted`。

[保护控制](common/radial_trial_control.f90)只在关联轨道的方法 3 试解有效时生效。
方法 3 失败时报告失败阶段并退出，不重求原点，也不恢复先前的 SCF 状态。

若连续 5 次更新的试探范数低于 7/15，且最近 3 次内部高频指标连续增长，则在原势上试用方法 4。
一旦接受，本次计算该轨道的后续更新会继续保留方法 3 备份并试用方法 4。日志的
`SCF radial guard accepted` 和 `rejected` 分别记录接受与回退，轨道表的 Meth 仍表示配置的方法。
这会增加触发轨道的求解成本。方法 3、4 的关联轨道在混合前若重叠为负且预测混合范数低于
0.5，则同步翻转两个分量和原点系数，记录 `aligned`。不改变谱学轨道选择及停止容差。

两种模式均拒绝失效的范数。显式方法 4 若不能构造有效归一化解，程序报告错误；
可选方法 4 失败时恢复已验证的原方法 3 候选。反复回退仍可能失稳，请核查
[试验范围与限制](../../../docs/reviews/evidence-0050-correlation-orbital-method-switch.md)。

## 停止模式和逐轮诊断

串行和 MPI 的变分 EOL 计算默认采用 `joint`。若到迭代上限仍未满足所选条件，程序报告 `limit`。通过 `stopping_mode` 独立选择停止准则。

| 模式 | 变分 EOL 的退出条件 |
| --- | --- |
| `joint`（默认） | 本轮轨道与能量同时达标。 |
| `joint2` | 连续两轮轨道与能量同时达标，任一项失败就重新计数。 |
| `legacy` | 轨道或能量任一达标。 |
| `fixed` | 执行指定的最大 SCF 轮数，用于测量后续轨迹。达到预算报告 `fixed`，不宣布收敛。 |

[共享控制逻辑](common/scf_stopping.f90)先拒绝无效数据。全部冻结的计算只需一次完整检查，
不等待能量变化。轨道判据为所有变分轨道的 `SC_error` 不大于 `working_tolerance`。
第 0 轮为初始对角化，第 1 轮完成首次更新，两者记作 `energy=first`。从第 2 轮起，
能量条件为 $|\bar E_k-\bar E_{k-1}|/|\bar E_k|<0.001\,\mathrm{working\_tolerance}$。
当前能量等于零时记 `zero`，不能通过联合判据。没有能量判据的路径保留轨道检查。
最后一轮恰好达标优先报告收敛。停止模式不改变试探解、阻尼、正交化、选根、容差或二进制格式。

<a id="radial-t6"></a>

### 径向默认设置

串行和 MPI 共用八阶 DEFCOR 与 T6，无需额外输入。初始估计程序沿用原算法。
[原点方程](../../lib/core/radial_origin_solution.f90)的 P、Q 各有五个未知量。
[分块求解](../../lib/core/radial_origin_blocks.f90)分别检查两分量的相对余程和原方程逐行残差，
两者都不大于 1e−12 才接纳。块分解失败、无法证明两步收缩或 36 次更新仍不满足要求时，试解失败。
齐次、有源和变分解都保留第 1–6 点，从第 6 点向外传播。匹配点必须在第 6 点之后。
[区间修正](../../lib/core/radial_difference_coefficients.f90)在六阶修正上减去七阶前向差分的 1/840。
该阶数描述内区格式，不能直接推定整条轨道及性质精度。

默认工作容差取实际 H⁶，有限核 H=0.05 时为 1.5625e−8。修改 H 后会刷新默认值，
后续显式 ACCY 仍优先。检查 `name.rmcdhf.summary` 的 `SCF radial` 行可确认实际配置。
默认 `joint` 只要求同一轮双通过。[Cd 试验](../../../docs/reviews/evidence-0120-cd-even-outward-pair.md)记录了
通过后再次超限的例子。需要检查后续漂移时可显式选择 `fixed`。

<a id="terminal-report"></a>

### 终端报告

[统一运行输出](../../../docs/implemented/design-0046-unified-runtime-output.md#24-scf-阶段的可读性设计)给出各阶段顺序和停止状态。`Status` 的值从第 21 列开始。检查作业时应同时核对 `SCF stop reason=` 和本次写出的文件。

串行与 MPI 共用[阶段和结果报告](common/scf_report.f90)及[迭代表](common/scf_iteration_output.f90)。
正常报告按 80 显示列排版。块选择前仍显示可选的 J/宇称和 CSF 数。确认设置后依次输出

- `[configurations]` 列出状态、选根、轨道和迭代上限。多根、自定义策略和网格等选项按分支显示。
  每个块列 J/宇称和 CSF 数。EOL 下的 `ASF root` 为块内根号，`EOL weight` 是全部所选根一起归一化后的优化权重。
  能量和 `Level … Energy = … Weight =` 仍在初始化及每轮求解后打印。
- `[Spin-angular coefficients]` 列出角数据路径、块数和 CSF 总数。
- `[Self-consistent field iterations]` 以 `Initialization` 标记第一次 Hamiltonian 求解。
  `Iteration number` 从 1 开始。存在乘子时显示 `Constraints`，有变分列时显示 `Orbital updates`。
  `Norm error` 表示试解范数减 1，`Match/Last` 是匹配点与末点，按斜线拆分。
  `Blocks` 中的 `Average energy` 是分块 Hamiltonian 对角平均，`Levels` 给出根能量和权重。
  两张表在右侧标明块号和 J/宇称。`Energies` 中的 `Weighted average energy` 是优化目标。
- `SCF result` 分开报告收敛、预算完成、迭代上限和求解失败。最大误差排除冻结列。
  能量变化为本轮加权能量减上一轮，单位 Eh。相对阈值等于工作容差的千分之一。
  保留 `SCF stop reason=` 及紧随其后的 `max_error=`、`tolerance=`，供程序解析。
  固定预算完成和达到上限都不代表收敛。是否正常结束仍需核对退出状态。
- `[Output]` 列出实际交付的轨道、混合文件和摘要。启用捕获时还列出目录和
  `sweep-<iteration>` 的 `.wfn`、`.mix`、`.context`、`.ready` 模板。只读回放不列出新结果文件。

`SCF radial_failure` 在默认模式按 80 列续行，详细模式保留单行记录。可重试的方法 1 失败在 stderr 发出告警。
不可恢复的轨道或占据数错误报告 `Failed` 和阶段错误，终止流程仍由求解器控制。

默认将 ASF 主成分和带轨道标签的占据数集中在末尾。要在保持同一停止条件时查看逐轮明细，
运行 `mcdhf_diag` 或 `mcdhf_mpi_diag`，在 `[mcdhf]` 中设置 `detailed_scf = true`。省略 `stopping_mode` 使用 `"joint"`。诊断记录为便于解析可超过 80 列。
重放和详细诊断输出不能按普通报告的固定位置解析。

### 详细输出

标准输出的 `[configurations]` 列出配置文件名及[单层配置](../../../manual/config.md)的 `conf` 和本次分支的可选参数。[详细诊断](../../diagnostics/apps/mcdhf/common/scf_diagnostics.f90)写到标准输出。
保留原有 `.wfn`、`.mix` 最终文件的覆盖行为，`fixed` 本身不归档中间二进制文件。
额外开销包括报告进程的上一轮轨道副本、同 κ 投影、每根一次矩阵乘法及 MPI 归约。
大块输出量与轨道数和目标根数有关。

| 前缀 | 字段与解释 |
| --- | --- |
| `SCF level` | 每块每根的总能量、带符号变化、归一化权重及混合阻尼。按块和根号比较，未做跨轮物理态跟踪。 |
| `SCF energy` | `eol`、带符号 `delta` 和 `relative`，`abs_weighted` 为 $\sum_i w_i|\Delta E_i|$，`max_root` 为最大绝对变化，`max_interval` 为 $\max\Delta E_i-\min\Delta E_i$。单位 Eh，相对量无量纲。第 0 轮变化列记零，第 1 轮仅报告相对初始解的变化。`relative=-1` 表示分母为零或比值不可安全表示。 |
| `SCF update`、`SCF failed`、`SCF guard` | 轮次、更新序号、轨道、是否追加、外层失败次数及保护分支试解范数。方法 4 内部重试另看 accepted/rejected 行。 |
| `SCF inward` | 齐次、有源或变分向内积分。最小主元与原行尺度比及位置、消元后系数相对行尺度的最大值、最大逐行相对残差和末两尾幅之和。 |
| `SCF paired` | 方法 3 两列首次达标行 `first_h/first_s`、首个同时达标行 `last`，未达到记 0。`h_tail/s_tail` 是末次检查的两点尾幅和，无法表示记 −1。`tol` 为工作容差的 0.01 倍。 |
| `SCF combined` | 归一化和裁尾前组合解的外区最大绝对残差 `peak` 及其位置 `worst`。`edge` 是较早的首次达标行，只有 `interior=1` 时该行的 `edge_rp/edge_rq` 有意义。`paired_sum` 为末两行带符号消元量按匹配系数组合后取绝对值求和，仅供诊断。 |
| `SCF support` | 归一化后、阻尼前补零的全支撑相位对齐 L2 步长和共同末点以外的梯形概率。原始 SC error 仍只取共同区间。 |
| `SCF projected`、`SCF gram_error` | 同 κ 投影后与投影前的范数比、两次原点系数，以及生产 Gram 矩阵与单位阵的最大元素绝对差。 |
| `SCF lower_reset` | 当前更新内的下界重置，记录轨道序号、方法、原能量和下界。保护重试也会记录。 |
| `SCF radial_failure` | 轨道、方法、阶段、原因、rank、轮次、更新号和网格点。即使关闭详细输出也报告。点号 0 表示无单一对应点，更新号 0 表示轮首。可选方法 4 失败见 rejected 行。 |
| `SCF large_norm` | 按轨道累计未归一化范数 ≥ 10 的连续更新次数，含追加改善。连续两次严格上升时标记 `warning=T`，不参与恢复或停止决策。 |
| `SCF raw` | 在原始公共支撑峰值点同时输出索引、半径、占据、试解范数、P/Q 带符号差及其尺度和形状项。这里的 `q` 表示占据数。 |
| `SCF damping`、`SCF mix`、`SCF mixed` | 判断是否执行、旧权重、相对变化历史、旧新束缚能、传入权重、是否真正混合、实际旧列权重（未混合时 `applied_weight=0`）、混合后归一化因子和裁尾前末点。历史相对变化仅对 `relative` 有意义。 |
| `SCF projection`、`SCF trim`、`SCF gram` | 同 κ 伙伴的生产投影顺序及系数，正交化再归一化因子、裁尾前后末点及被移除样本的梯形概率。Gram 分生产求积和梯形求积。 |
| `SCF stage` | 每次改善前的原轨道到阻尼步骤后、生产正交化后的相位对齐步长。两列都以同一起点为准。`old_origin` 和 `origin` 分别保留更新前和该阶段结束时的有符号原点参数。 |
| `SCF direct` | MPI 多进程出现直接系数时列出各 rank 数量、归并唯一数和实际使用数，按去重并集长度使用所有伙伴。 |
| `SCF trial` | 每次成功的单轨道试解。记录方法、占据数、未归一化范数、原 `sc_error`、传入混合步骤的权重以及归一化后、阻尼前的 `normalized_l2`、`normalized_peak` 和 `projected_l2`。追加改善时，同一轨道可出现多次。 |
| `SCF accepted` | 整轮开始到全部更新及正交化后的变化。记录轨道序号与标签、相位、旧新末点、末次 `sc_error`、`l2`、`peak` 和 P/Q 各自的最大绝对差。 |
| `SCF maxima` | 本轮末次误差的最大值、轨道阈值、所有试解的最大归一化和投影变化、整轮最大接纳步长。 |
| `SCF residual` | 对实际交付给密度更新的向量，用当前平移后的 Hamiltonian 复算本征残差与向量范数。混合阻尼可改变残差。这是对同一矩阵乘法的复核。 |
| `SCF decision` | 模式、能量状态、轨道和联合布尔值、连续达标轮数、最差轨道序号。`action` 的 0、1、2、3 分别表示继续、收敛、未达标耗尽预算、固定预算完成。 |

原 `SC_error` 在试探解归一化前计算，以占据数平方根加权，使用公共有效区间。
新径向诊断在有效末点外补零，按径向内积对齐符号，用实际半径上的梯形求积计算
$\sqrt{\int(\Delta P^2+\Delta Q^2)\,dr}$，`peak` 为 $\max_j(|\Delta P_j|+|\Delta Q_j|)$。
`projected_l2` 在副本中用两遍 Gram–Schmidt 构造其他同 κ 轨道的正交基，投影旧轨道和试探解后重新归一化。
投影退化或相位不确定时报告 −1。各诊断不参与停止决定。
该局部试解使用更新当时的势与混合系数，不能替代对同一轮最终状态的独立径向方程复核。

### 同轮快照和场重建

串行和 MPI 共用[快照模块](../../diagnostics/apps/mcdhf/common/scf_snapshot.f90)。仅在需要诊断时开启。
目前回放支持普通 EOL，使用默认设置（可另设停止模式和策略）。
保持原输入、初猜、核文件、描述符、角系数及 MPI 布局。MPI 快照目录须在各 rank 可读的共享文件系统上。
下例在已备好输入的串行算例目录执行，`relatom.toml` 包含 `conf` 和 `[mcdhf]`。第一条运行命令会实际求解并写生产输出，
后两条只读取快照、重建场。MPI 版在相同启动目录用原 MPI 启动命令替换 `mcdhf`。

```fish
set capture (mktemp -d "$PWD/scf-capture.XXXXXXXX")
env RELATOM_SCF_CAPTURE="$capture" "$RELATOM_BIN_DIR/diagnostics/mcdhf_diag" > "$capture/production.log"
set snapshot "$capture/sweep-1"
env RELATOM_SCF_REPLAY="$snapshot" "$RELATOM_BIN_DIR/diagnostics/mcdhf_diag" > "$capture/forward.log"
env RELATOM_SCF_REPLAY="$snapshot" RELATOM_SCF_ORDER=reverse "$RELATOM_BIN_DIR/diagnostics/mcdhf_diag" > "$capture/reverse.log"
```

- 采集与回放互斥。使用绝对路径和新目录。采集每轮写 `sweep-k.wfn`、`.mix`、`.context`、
  `.ready`，已有同名文件会失败。第 0 轮在首次乘子建表后、改善前取内存初始轨道，后续轮在混合与密度更新后发布。
  采集与详细诊断同时开启时，`SCF sample` 还逐点输出旧轨道和原始试解 P/Q，日志量随轨道、轮次和网格增长。
- `RELATOM-EOL-1` 文本清单绑定轮次、两个文件的 SHA-256、基组、后端、按 rank 排列的分片摘要、策略、
  核和网格、轨道和选根、原约束对、方法、占据、权重、块平移和相对能量。最后写入的 `.ready` 保存清单摘要。
  读取器要求标记完整且摘要匹配。快照用于同版本分析，缺少逐位续算所需的求解器历史。
- 回放使用单独进程，沿用正常输入初始化，随后直接读取保存轨道及混合向量，不对保存值插值、归一化或正交化。
  程序核对重新收缩的权重和占据，重算乘子及所有变分轨道的场，不执行对角化和轨道改善。
  摘要使用临时单元，不覆盖生产波函数。每次启动只读一轮。
- 采集运行在最后一次停止决策后额外输出同轮场参照。比较同一个终点的 `SCF density`、`SCF multiplier pair=`
  和 `SCF field` 行，按轨道和网格索引对齐。后者记录已包含约束及非对角项的 Y、Xᴾ、Xᑫ。
  选择 `reverse` 时只改变场的遍历顺序。采集耗时包含哈希、写盘及额外场构造，不能作为生产计时。
  仅使用 `RELATOM_SCF_REPLAY` 时不会调用径向试解。

### 同轮保存态评价

使用上节的快照主干和原始 `relatom.toml`。一次进程只评价一个快照。`RELATOM_SCF_ASSESS` 与
`RELATOM_SCF_CAPTURE`、`RELATOM_SCF_REPLAY` 互斥。MPI 使用原进程数、分片、启动目录和 `relatom.toml` 顶层 `mpi_tmp`。

```fish
env RELATOM_SCF_ASSESS="$snapshot" "$RELATOM_BIN_DIR/diagnostics/mcdhf_diag" > "$capture/quality.log"
env RELATOM_SCF_ASSESS="$snapshot" RELATOM_SCF_ORDER=reverse "$RELATOM_BIN_DIR/diagnostics/mcdhf_diag" > "$capture/quality-reverse.log"
```

本模式独立进程复读快照，重建权重、占据、稀疏 Hamiltonian 和同轮场。每个目标根只做一次矩阵乘向量，
每条变分轨道在其他轨道固定时按快照记录的方法做一次无阻尼试解。MPI 由所有进程共同装配矩阵、
归约场和归并原点直接系数，rank 0 试解并报告。试解不写回，不做守护策略的方法切换，不推进 SCF 历史。
保留普通回放的 `SCF field` 行，新增以下标准输出。

| 前缀 | 含义 |
|---|---|
| `Quality root` | 块、根号、绝对能量、系数范数、保存态本征残差及相对值、最大分量所在块内 CSF 行、Rayleigh 商、商与能量差和以商代入的残差。能量与有量纲残差用 Eh。 |
| `Quality block` | 未平移矩阵 Frobenius 范数、混合 Gram 最大绝对偏差、保存平移、该块对加权能量和加权 Rayleigh 商的贡献。按块相加得到全局量。 |
| `Quality defect` | 保存 P/Q 分别代入 `stored` 和 `estimated` 束缚能。`discrete` 为生产离散区间缺陷，`derivative` 为 13 点中心导数残差。分别给出有效索引范围、绝对量、分母、相对量、P/Q 峰值及所在半径（Bohr）。 |
| `Quality origin` | 点核或有限核原点展开，比较保存值和分块解的第 2–6 点。原点求解失败时报告不可评价。 |
| `Quality boundary` | 试解两侧共用的匹配 P、向外和向内 Q、组合后跳变、齐次和有源解跳变与末点。区分试解外边界 Q、保存末点 Q 和网格末端。 |
| `Quality trial`、`Quality fixed_point` | 试解方法、内迭代、翻相、节点、原始范数和束缚能。按生产求积对其他同 κ 伙伴做两遍正交化，报告对齐相位、投影前归一化步长、从原始试解移除的范数、投影再归一化后的 η 和 P/Q 最大差。 |
| `Quality overlap`、`Quality trial_peak` | 逐个同 κ 伙伴的固定标志、归一化试解对该伙伴的重叠，以及相位对齐的原始和归一化试解的 P/Q 绝对峰值差。 |
| `Quality eta` | `full` 复用原 η，`interior` 和 `tail` 按保存末点拆分同一差向量的求积贡献。两区 P/Q 峰值各附点号和半径，空尾点号为 0。`cut` 在试解副本按原 P 阈值同时裁 P/Q 后计算，不再归一。记录并集、裁尾末点和短缺点数。 |

要求进程成功退出且输出 `SCF assessment complete`。`Quality unavailable` 表示该项缺失，
失败或中途退出的报告不能用于判定。原点检查针对保存值，匹配单侧量来自新试解，无法从旧 .wfn
恢复原改善时的单侧数据。上述量均为诊断，未按物理漂移标定，不能套用 `SC_error` 的容差。
公式及范围见[Plan 0019](../../../docs/plans/plan-0019-wavefunction-quality-and-orbital-damping.md)
和[证据 0060](../../../docs/reviews/evidence-0060-scf-snapshot-assessment.md)。

## SCF 停止原因

- `energy` 或 `orbital` 为传统规则的单项退出。`both` 表示两项均通过，`joint2` 还要求前一轮通过。
- `frozen` 表示全部轨道固定，`limit` 表示所选判据未满足且预算耗尽，`fixed` 为计划内跑满预算。
- `invalid-tolerance`、`invalid-orbital`、`invalid-energy` 等异常触发错误退出。已有文件可能来自先前轮次。

参见 [Zn I 奇宇称 AS2 的 100 轮对照](../../../docs/reviews/evidence-0055-zn-i-as2-scf-stopping.md)。

## 逐文件计算与数据流程

以 Suite `72eaa7b0` 为基线，按当前工作树中的应用源码和 CMake 清单核对。

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`connect_mcp_files.f90`](serial/connect_mcp_files.f90) | 从 `name.spin-angular` 载入块表、基组身份与相互作用设置。 |
| [`load_csf_basis_data.f90`](serial/load_csf_basis_data.f90) | 以已经读出的自旋角系数元数据调用 RMCDHF 描述符适配器，核查轨道、CSF 和对称性块，随后装入占据及块量子数，供 SCF 用统一的全基组下标访问。 |
| [`read_eol_average_options.f90`](serial/read_eol_average_options.f90) | 逐块读取需优化的能级并登记块偏移。设置固定和关联轨道、更新次序、能级权重及混合／轨道阻尼。 |
| [`read_eol_level_weights.f90`](serial/read_eol_level_weights.f90) | 等权与统计权用标记保留到根求出后确定。自定义输入要求正权重，立即除以权重总和。 |
| [`read_scf_options.f90`](serial/read_scf_options.f90) | 读取 `nucleus.nml`、网格及收敛设置，初始化核库仑势。载入初猜径向轨道，随后设置变分轨道、能级、权重、阻尼和迭代上限。 |
| [`rmcdhf_main.f90`](serial/rmcdhf_main.f90) | 选择状态及默认设置，先打开磁盘自旋角系数通道，再核对描述符身份和块数据。设置核势、初始轨道和 SCF 选项，打开 OL/EOL 的混合输出后运行串行 SCF。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`assemble_hamiltonian_block.f90`](serial/assemble_hamiltonian_block.f90) | 先按各 CSF 的子壳层占据累加对角直接项。循自旋角系数的 T 和各阶 V 标签计算一体／二体径向积分，以 `角系数 × 积分` 散加到记录指定的稀疏矩阵位置。 |
| [`assemble_orbital_potential_coefficients.f90`](serial/assemble_orbital_potential_coefficients.f90) | 在需要时建立收缩表，按当前轨道回放归一化组值。按被优化轨道及积分标签分类，形成直接势、交换源和非对角项的系数列表。 |
| [`csf_density_matrix_element.f90`](common/csf_density_matrix_element.f90) | 用块偏移把局部 CSF 序号映射到混合数组。EOL 返回 $D_{ij}=\sum_s w_sc_{is}c_{js}$。平均层路径仅返回加权对角元。 |
| [`diagonalize_hamiltonian_block.f90`](serial/diagonalize_hamiltonian_block.f90) | 2000 个 CSF 以内直接使用前导子矩阵解。更大块首次构造冷初猜，后续按[串行和 MPI 共用的检查](common/mcdhf_initial_basis.f90)复用完整、有限、正交归一的向量。跳号或缺列时重建冷初猜。Davidson 返回非零状态时停止，避免把未收敛的根带入下一轮 SCF。 |
| [`direct_angular_coefficient.f90`](common/direct_angular_coefficient.f90) | 零阶直接项按同壳电子对数 $q(q-1)/2$ 或两壳占据乘积计算。同壳的非零阶闭壳项按相对论 3j 系数计算。 |
| [`exchange_angular_coefficient.f90`](common/exchange_angular_coefficient.f90) | 当至少一个子壳层闭合时，以占据数乘积乘相对论 3j 系数平方并取负，形成对应多极阶的交换系数。 |
| [`run_scf_iterations.f90`](serial/run_scf_iterations.f90) | 分配分块、混合和径向工作区。每轮 EOL 用当前轨道求分块哈密顿量及混合权重，更新乘子并按顺序或误差最大的轨道刷新径向函数。比较轨道误差及加权能量变化，退出后正交化并写波函数。 |
| [`solve_hamiltonian_blocks.f90`](serial/solve_hamiltonian_blocks.f90) | 从自旋角系数结构读列尾和稀疏行号，逐块代入当前径向积分，平移对角能量后求目标根。按需要跟踪和阻尼混合向量，将块平均能量及结果写入混合文件。 |
| [`update_scf_mixing.f90`](serial/update_scf_mixing.f90) | 按等权、统计或自定义标记确定当前级权重，从密度矩阵对角收缩得到每个轨道的广义占据，并计算 $\sum_s w_s E_s$ 作为 SCF 的加权能量。 |

### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`scf_multiplier_pairs.f90`](common/scf_multiplier_pairs.f90) | 首次按实际更新顺序枚举同 κ 对。闭壳层中的变分列也与冻结列配对。跳过双冻结及双变分且均满占据的轨道对。 |
| [`apply_lagrange_constraints.f90`](common/apply_lagrange_constraints.f90) | 解包与当前轨道相关的乘子，按广义占据和光速缩放。先用完整系数筛选，再分摊至各 MPI 进程。将配对轨道的径向分量加入交换源。 |
| [`apply_off_diagonal_integrals.f90`](common/apply_off_diagonal_integrals.f90) | 对非对角一电子积分的配对轨道求径向导数，用光速、核势、$\kappa$ 和系数构造耦合项，更新大、小分量的交换源。 |
| [`build_direct_radial_potential.f90`](serial/build_direct_radial_potential.f90) | 以核势为起点，根据直接势系数记录提取每个轨道对，逐阶计算 Hartree $Y^k$ 径向函数并按系数累加到当前轨道的 $Y(r)$ 势。 |
| [`build_exchange_radial_potential.f90`](serial/build_exchange_radial_potential.f90) | 解包每项的径向积分轨道与源轨道，计算 Hartree 相互作用，将它与源轨道的 $P,Q$ 乘积分别累加进大小分量交换源。 |
| [`build_orbital_potential.f90`](serial/build_orbital_potential.f90) | 依次收缩当前轨道的角系数、构造直接势及交换源，再把拉格朗日约束及非对角一电子积分并入径向方程。 |
| [`build_radial_inhomogeneous_terms.f90`](common/build_radial_inhomogeneous_terms.f90) | 按网格因子与步长组合相邻的交换源样本，加上延迟差分修正，供 $P,Q$ 向内和向外积分使用。 |
| [`build_variation_source_term.f90`](common/build_variation_source_term.f90) | 以 $-Q$ 与 $P$ 分别乘半步长、Jacobian 和 $1/c$，累加相邻网格的右端项，形成随轨道能量变化的线性响应源。 |
| [`calculate_deferred_corrections.f90`](common/calculate_deferred_corrections.f90) | 从第 6 个区间起用旧列构造八阶延迟修正。旧列末点前第三个区间退回六阶，末两段置零。 |
| [`calculate_lagrange_multipliers.f90`](serial/calculate_lagrange_multipliers.f90) | 对合格的同 $\kappa$ 轨道对，重建势和交换源后径向积分。两轨道可变时按共用乘子策略投影。 |
| [`check_orbital_damping.f90`](serial/check_orbital_damping.f90) | 保留原有阻尼接口。[共享控制器](common/scf_damping_control.f90) 选择旧轨道权重，默认使用相对能量变化。 |
| [`clear_radial_inhomogeneous_terms.f90`](common/clear_radial_inhomogeneous_terms.f90) | 把当前大小分量的两个径向源数组置零，使下一次积分先按齐次方程推进。 |
| [`damp_orbital_update.f90`](common/damp_orbital_update.f90) | 阻尼启用时按旧解权重混合新旧径向分量和原点参数，再归一化、处理首振荡符号并截断径向尾部。试探工作区保存本次更新前的径向分量和末格点。 |
| [`energy_outside_bounds.f90`](common/energy_outside_bounds.f90) | 将候选能量与当前上下界做严格开区间比较，落在区间外或等于端点时通知更新例程采取修正。 |
| [`estimate_orbital_energy.f90`](common/estimate_orbital_energy.f90) | 由 $n,\kappa$ 与选取的核电荷构造氢样 Dirac 能量尺度，建立当前轨道允许的试探能量上下界。 |
| [`evaluate_radial_self_consistency.f90`](common/evaluate_radial_self_consistency.f90) | 在新旧轨道共有的有效网格上取 $\max_r(\lvert\Delta P\rvert+\lvert\Delta Q\rvert)$，再乘广义占据的平方根，写入当前轨道的自洽误差。 |
| [`find_least_consistent_orbital.f90`](common/find_least_consistent_orbital.f90) | 在可变轨道列表中查找最大的自洽误差，返回轨道索引及误差供自适应更新顺序和停止条件使用。 |
| [`improve_orbital.f90`](serial/improve_orbital.f90) | 生成当前轨道势和差分修正，求新的径向函数与能量，按求解状态重试或作正交化。计算变化量、调整阻尼并提交更新给后续轨道。 |
| [`integrate_radial_inward.f90`](common/integrate_radial_inward.f90) | 以前向消元建立尾部五带系统的三角因子，按尾振幅与网格边界选取外端，再逆向回代至接点。 |
| [`integrate_radial_outward.f90`](common/integrate_radial_outward.f90) | 保留六点原点解，从第 6 点向第 7 点开始，用变换网格的步长、$\kappa r'/r$ 及邻点源项逐步推进耦合 $P,Q$，一直到内外解接点。 |
| [`orthogonalize_same_kappa_orbitals.f90`](common/orthogonalize_same_kappa_orbitals.f90) | 按固定／可变轨道策略从同 $\kappa$ 轨道减去相互投影，随径向分量一起变换原点系数，再做归一化及有效网格处理。 |
| [`solve_radial_eigenvalue.f90`](common/solve_radial_eigenvalue.f90) | 用当前数值轨道分别积分交换、直接势、小分量静质量、$\kappa/r$ 和导数项，将五项相加得到轨道能量参数。 |
| [`solve_radial_orbital.f90`](common/solve_radial_orbital.f90) | 为试探能量建立径向系数和原点条件，先求齐次解再按需加入交换／约束源。分别由内外积分到接点，检查节点数、能量括区和接点失配，用变分源修正能量并归一化试探轨道。 |
| [`update_trial_orbital_energy.f90`](common/update_trial_orbital_energy.f90) | 根据当前节点数、目标节点数和能量修正移动括区。选择限制步长、区间内插或重新估计能量，并传播找不到允许能量时的状态。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`finish_summary.f90`](common/finish_summary.f90) | 输出最后一轮的能量、能级权重和组态成分，按选取的平均模式完成报告并关闭相应输出单元。 |
| [`open_mixing_output.f90`](serial/open_mixing_output.f90) | 为 OL/EOL 创建混合文件并建立 `CSF--MIX` 块目录，供每轮矩阵求解写各块系数。 |
| [`rmcdhf_summary_file.f90`](common/rmcdhf_summary_file.f90) | 将状态摘要路径连接到 SCF 文本单元，检查是否成功打开，供初始设置和结束时的能量表写入。 |
| [`print_scf_results.f90`](common/print_scf_results.f90) | 列出已加载的子壳层标签，供核对变分轨道。 |
| [`write_csf_weights.f90`](common/write_csf_weights.f90) | 据每块 CSF、根和混合系数偏移扫过本征向量，选出幅值最大的组态分量，以块内 CSF 序号、符号和对称性输出。 |
| [`rmcdhf_input_summary.f90`](common/rmcdhf_input_summary.f90) | 记录核模型、离化电荷、基组规模、径向网格、优化轨道和目标能级设置，建立计算报告的输入部分。 |
| [`write_scf_energies.f90`](common/write_scf_energies.f90) | 对请求的根恢复块平均能量偏移，按 `2J+1` 和宇称标注级能量，打印 Hartree、cm⁻¹ 和 eV 及当前模式要求的能差。 |
| [`write_scf_radial_wavefunctions.f90`](common/write_scf_radial_wavefunctions.f90) | 按 `RAD--WFN` 写优化轨道和共享径向网格。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`serial_mpi_context.f90`](serial/serial_mpi_context.f90) | 声明串行内核复用的进程编号和进程数，由串行入口设为 0 和 1。 |

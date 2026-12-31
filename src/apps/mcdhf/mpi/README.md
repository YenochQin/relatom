# mcdhf_mpi：并行 MCDHF

`mcdhf_mpi` 默认读取启动目录的 [relatom.toml](../../../../manual/config.md)，`-c FILE` 选择其他配置。本页额外的计时、跟踪和逐项核验使用[独立诊断入口](../../../diagnostics/README.md) `mcdhf_mpi_diag`。

`mcdhf_mpi` 将 MCDHF 哈密顿量和轨道方程的计算分配给多个 MPI 进程。
每个 rank 只读当前临时根目录中的 `mpi_RRR.spin-angular`。核对共同代次和基组，禁止混用分片。
`[mcdhf]` 的 `spin_angular_read_batch` 控制消费窗口，物理段容量从文件头取得。

使用与 `spin-angular_mpi` 相同的基组、进程数和临时目录布局，并在永久 I/O 目录提供
`nucleus.nml`、状态的描述符文件对及 `name.initial.wfn`。程序将 `name.wfn`、SCF 摘要和
OL/EOL 计算的 `name.mix` 写入永久 I/O 目录，SCF 日志写入启动目录。

与串行版共用[八阶 DEFCOR、T6 及原点独立容差](../README.md#radial-t6)。默认 `joint` 同轮通过一次即停止。

[终端报告](../README.md#terminal-report)由 rank 0 汇总。角数据行显示 rank 0 实际读取的分片。
`[Output]` 区分启动目录中的输入日志和永久目录中的结果，启用跟踪或验证时用 `<rank>` 表示各进程工作目录。

[共享报告与停止状态](../../../../docs/implemented/design-0046-unified-runtime-output.md#24-scf-阶段的可读性设计) · [角系数程序](../../spin-angular/mpi/README.md) · [MPI 诊断](../../../../docs/implemented/design-0021-rmcdhf-mpi-diagnostics.md)

势系数复用当前密度权重下的收缩结果。[共享读取器](../../../lib/core/angular_reader.f90)

`--spin-angular-trace` 的逐 rank `.io.csv` 保留原有阶段/通道行，并增加 `source=<source>_detail` 的目录、解码、
有效载荷、累加和径向积分微阶段行；`--spin-angular-trace` 关闭时不计时。收缩循环的微阶段合并密度求值和累加并
明确标注。分析入口见[基准与计时工具](../../../../docs/implemented/design-0038-angular-baseline-and-timing.md)。

[统一 Davidson 配置](../../../lib/davidson_eigensolver/readme.md#生产配置)适用于串行和 MPI。
直接求解与冷初猜的阶数上限均为 2000。默认额外子空间列数为 80，
`davidson_profile = "compact"` 将额外列数设为 40。每根基础预算为 200。
最高可选根号为块阶数与 2000 中的较小值。参见 [Zn I 奇宇称 AS2 对照](../../../../docs/reviews/evidence-0054-zn-i-as2-mcdhf-davidson.md)。

## 角系数组收缩

[本地遍历](../common/angular_group_operations.f90)按原始顺序装配矩阵和收缩角系数。
[组表](../common/angular_contractions.f90)只保留当前密度周期需要的未归一化组值。
[轨道势回放](../common/angular_potential_replay.f90)使用当前占据权重，同一密度周期内的追加轨道更新可以复用组表。
计时中的 `contraction_scan` 覆盖建表，`potential_coefficients` 不含建表时间。

[势系数索引与计时](../README.md#势系数索引与计时)对串行和 MPI 生效。各 rank 使用同一组环境变量。
启用 `--spin-angular-trace` 和 `RELATOM_POTENTIAL_PROFILE=first` 后，逐 rank 的
`name.spin-angular.potential.csv` 可与 `.io.csv` 的轨道请求逐项配对。
索引建表包含在 `contraction_scan` 中，查找和筛选包含在 `potential_coefficients` 中。

可选 `--spin-angular-verify` 在每个 rank 工作目录写入 `name.spin-angular.bits`，沿用覆盖模式。
其中 `H` 和 `H_shifted` 分别记录平移前和送入求解器前的本地矩阵，`group` 和 `normalized` 分别为原始及归一化组值，
另记录直接、交换、Y 势系数、径向势和乘子。逐项输出量大，性能测量时关闭。

## 稀疏密度策略

[分窗分片](../../../../docs/reviews/evidence-0131-angular-windowed-csc.md#7-实验实现与测试机验收)由文件头自动识别。
同一块允许先有紧凑目录再有宽目录，各 rank 可在不同窗切换。原紧凑分片可直接读取。
写出宽目录后，需配套更新求解程序。所有 rank 的分片必须具有一致的代次、基组、布局和段容量。
装配时按块计算径向积分，收缩时默认仅预计算当前窗的密度与对角标记。
该切片计入必要工作区。`density_mode = "direct"` 改为逐项计算。
`RELATOM_CONTRACTION_MIB=0` 仍能逐轨道回放，会按通道重扫窗目录。全块多通道扫描的跟踪记录使用 `channel=0`。

只接受分窗 ANG-CSFS（`order_kind=101..123`）。窗宽从文件头读取，求解时无需设置生成端变量。
旧全局 CSC 文件需用配套 spin-angular 全量重算，MPI 全相互作用模式设置 `reuse = false`。

未设置 `RELATOM_MEMORY_POLICY` 时，MPI 收缩缓存默认使用 `auto`，按节点协调后的额度增长。
所有 rank 的策略、缓存上限、密度模式和报告级别应相同。EAL 在首次扫描前协调一次，
EOL 在更新混合系数后的下一轮扫描前重新协调。轨道或积分组循环内不发起预算集合通信。
[自适应内存管理](../../../../docs/implemented/design-0048-adaptive-memory-management.md) 的 `auto` 在已知余量下允许超过旧上限。SLURM 作业余量未证实时，基线最多 64 MiB/rank。
`fixed` 默认上限为 64 MiB，仍受可用余量约束。`report` 沿用原预算并可报告建议。

- `RELATOM_CONTRACTION_MIB` 为每进程的非负整数 MiB 上限，限制收缩表及可选索引，不含必要的解码工作区。
  设为 0 强制逐轨道回放，此时没有 `contraction_scan` 建表行。表放不下或分配失败时也回放。
- `density_mode = "block"` 为默认，用当前窗的密度切片和对角标记进行收缩。设为 `direct` 时逐项求值。
- `potential_index = "both"` 默认请求直接查找表和轨道位图。额度不足时优先保留完整组表，再依次尝试查找表和位图。
  两项独立申请，未获授权的部分使用顺序扫描。求解前释放组表和索引。
- `mcdhf_mpi_diag` 的 `RELATOM_MEMORY_REPORT=summary` 或 `detail` 输出工作区增量、需求和授予额度。详细报告的
  `cache_lifetime` 给出实际 `lookup_B`、`bitmap_B`。额外计时默认关闭。

[内存诊断与部署](../../../../scripts/README.md#内存诊断与部署)说明如何离线分析标准错误。
详细报告中的 `operation` 可区分组表预算与求解器采样。

## 求解器内存预检

[自适应内存管理](../../../../docs/implemented/design-0048-adaptive-memory-management.md) 的求解器预检默认只做尺寸校验。
在 `mcdhf_mpi_diag` 中设置 `RELATOM_MEMORY_REPORT=summary` 或 `detail` 可查看以字节计的分阶段估算。
显式设置 `RELATOM_MEMORY_POLICY=auto` 或 `fixed` 时，即使关闭报告，也会在已知安全余量不足时提前停止。
`report` 记录建议并沿用原执行路径。未知余量不触发内存拒绝，尺寸非法或溢出在所有模式下都会失败。
装配前核算本地稀疏行、值、列偏移、角系数读取器及解码窗口。迭代初猜先检查上一轮向量的覆盖、
有限性和正交归一性。跳号、缺列或检查失败时预算包含冷启动的打包初猜和 LAPACK 工作区。
各 rank 的策略和报告级别须一致。根进程承担完整 Davidson 子空间，工作进程保留结果工作区。
`private_peak_B` 是本进程各阶段新增量的最大值。`shared_B` 在共享域内只计一次。
`deficit_B` 为全作业已知的最大单项缺口，不可跨 rank 相加。

## 计算流程

1. 同步状态与网格设置，各 rank 读取并核对自己的自旋角系数文件。集体加载基组与初猜，建立相同的核势和 SCF 权重数据。[MPI 输入](rmcdhf_mpi_main.f90) · [径向与 SCF 设置](read_scf_options_mpi.f90)
2. 各 rank 对本地稀疏记录计算径向积分和哈密顿量贡献，归约块对角和以取得共同能量偏移。Davidson 矩阵乘根据本地稀疏矩阵计算并合并各 rank 的乘积。[分块哈密顿量](solve_hamiltonian_blocks_mpi.f90) · [分布式求根](diagonalize_hamiltonian_block_mpi.f90)
3. 归约广义占据和径向势，计算同 $\kappa$ 轨道的拉格朗日乘子，执行一致的轨道改善、阻尼和正交化。两个轨道均可变时调用与串行相同的乘子策略。[乘子](calculate_lagrange_multipliers_mpi.f90) · [轨道改善](improve_orbital_mpi.f90)

## SCF 数值策略

串行和 MPI 使用[同一套 SCF 设置](../README.md#scf-数值策略)。rank 0 读取配置并向所有进程广播。
默认阻尼为 [adaptive](../README.md#自适应阻尼恢复)。rank 0 在完整轮结束且需要继续时判定恢复级别，
广播后从下一轮生效。若只需相对阻尼，设置 `orbital_damping = "relative"`。旧输入省略阻尼时将使用新默认。

复现旧 MPI 策略时，设置 `multiplier_policy = "sum"`、`orbital_damping = "consecutive"` 和 `extra_updates = "extended"`，仍使用修复后的原点求积。启用[关联轨道保护](../README.md#关联轨道保护)时，设置 `radial_protection = "guarded"`。
方法 3 试解失败时终止作业，不自动重试或恢复先前轮次。
rank 0 广播方法 4 试用和翻相决定。任一 rank 拒绝方法 4 候选，全部进程都恢复方法 3。
默认关闭方法 4 和翻相保护的额外广播。两种模式均在轮首、径向试解后及接纳更新时汇总失败状态。
多进程成功路径每次汇总一次整数最小值，失败时按最小失败 rank 广播详情，见 `SCF radial_failure`。
性能日志中 `radial_failure_sync` 包含在轮次总耗时内。原点单电子伙伴按进程顺序合并并使用去重并集。

rank 0 独立维护[周期候选记录](../README.md#周期候选记录)，与串行共用检测器。
候选只写到标准输出，不增加集体通信，也不改变阻尼或停止判据。

[关联轨道定相](../README.md#关联轨道定相)在逐更新正交化 EOL 中默认 `overlap`，用 `f`、`origin` 选择原点对照。连续定相时，
各 rank 在每次成功的逐轨道正交化后，通过一次整数归约核对各列的符号和近零判定。
如有分歧，报告 `stage=correlation_phase reason=inconsistent_sign` 后终止。
此处 `rank=-1` 表示集体决策不一致，没有指定某个 rank 的结果为正确答案。

### P2 同现场相位对照

默认不开启。仅用于显式开启[详细诊断](../README.md#p2-扫描诊断)的实时变分 EOL 扫描，
不用于保存态重放。rank 0 读 `RELATOM_SCF_PHASE_PROBE` 并广播选择器。每项依次为
`轮次:常规更新序号:前序轨道索引:第二个前序轨道索引或0`，各项用逗号分隔。序号从 1 起，
前序轨道使用 `SCF update` 的 index，不能选目标、冻结列、后序列或重复伙伴。仅常规更新生效，
不包含追加改善。非法设置报错，提前收敛时未到达的位置无输出。

下列配置仅对应 Job 148 的 Zn I 奇宇称更新顺序。AS1 和 AS2 分别设置，不得跨层沿用同一组索引。
这些示例只设置变量，不启动计算。旧测试包的运行器会清理 `RELATOM_SCF_*`，后续打包须逐层显式传入。

```fish
# AS1 在 4d 和 4d- 更新前分别改变 5s 的表示
set -lx RELATOM_SCF_PHASE_PROBE '4:4:17:0,4:5:17:0'
```

```fish
# AS2 在 5f 更新前比较 6p 或 5d 伙伴，10、11 轮为无重置对照
set -lx RELATOM_SCF_PHASE_PROBE '3:6:28:0,10:6:21:0,11:6:20:0,13:6:21:20,27:6:21:0'
```

[诊断入口](../../../diagnostics/apps/mcdhf/mpi/scf_phase_probe_mpi.f90)在指定更新的生产势场构造前，重读当前角系数分片并直接收缩。
每个现场先求 A。单轨道再求 B、C；双轨道各自单翻和共同翻转共三组 B、C。只对临时系数施加
径向标签的符号乘积，保持当前目标列不动。B 冻结密度和乘子，C 还按占据奇偶对密度两端分别变号，
等价于对所有根的 CSF 系数作同一基变换，乘子与伙伴符号相消。各路不写回轨道、混合向量和乘子。
随后照常重建生产场。额外扫描和 MPI 归约有成本，只选必要位置。

- `SCF probe` 给出更新、目标、分支、翻号集合、五个能量项、原始和及相对 A 的有符号差（Eh）。
- 紧随的 `SCF probe_fields` 给出一、二电子非对角收缩在除占据前的有符号和、逐项绝对值和及各 rank 局部和的
  绝对值之和。三个量按通道类别汇总，不能解释为能量。其余字段为相对 A 的逐点最大绝对差，
  依次比较直接势、交换源、乘子增量、单电子非对角增量及总源（P、Q 分列）。
- 先核对 A 与后续生产 `SCF binding`，再核对 C 与 A 的场和能量。两项一致性检查通过后才解释 B。
  该对照不传播反号后的新轨道，不估计经后续轨道传递的间接影响，不触发重试。

## SCF 停止原因

变分 EOL 默认采用 `joint`，能量和全部变分轨道在同一轮达标即停止。原输入无需修改。
可直接用 `stopping_mode` 选择 `legacy`、`joint`、`joint2` 或 `fixed`。选 `joint2` 要求连续两轮同时达标，选 `legacy` 可恢复单项达标即退出。
详见[输入示例和诊断字段](../README.md#停止模式和逐轮诊断)。rank 0 连同原策略广播选择。
所有进程在改变外层控制流之前核对最终动作，详细模式下共同复算混合后的逐根本征残差。
只有 rank 0 保留上一轮轨道副本、计算径向诊断并写出记录。

rank 0 输出与[串行 SCF](../README.md#scf-停止原因)相同的分项停止原因。额外更新轨道前，所有 rank 核对本轮额外更新次数和实际需要更新的轨道。达到更新上限后只核对是否满足轨道判据。每次更新混合后，各 rank 还核对能量判据的状态。出现无效输入或控制分歧时，rank 0 报告 `invalid-*` 或 `inconsistent-*` 并终止 MPI 作业。此检查只核对分支决定，未要求各 rank 的浮点量逐位相同。

## 分块求解与跨轮交接

[共用 MPI Davidson](../../../lib/mpi/mpi_davidson.f90) 只在 rank 0 保存迭代基和缓存。阶数不超过 2000 的块直接采用前导子矩阵解。大块首次求解使用冷初猜，后续仅复用完整、有限、正交归一且根号可对应的上一轮向量。跳号、缺列或失效时回退到完整冷初猜。每次求解均用当前 Hamiltonian 重新计算乘积。

rank 0 先验证未阻尼本征对，再按原有顺序定相、阻尼和 Schmidt 正交化，最后广播每块能量和向量。`mcdhf_mpi_diag` 设置 `RELATOM_DAVIDSON_CHECKS=1` 可查看[迭代诊断](../../../lib/davidson_eigensolver/readme.md#mpi-诊断)及每次密度更新前的 `scf_coefficients` 和 `scf_energies` 逐位比较。阻尼后的向量不使用未阻尼本征残差判据。

## 逐文件计算与数据流程

以 Suite `72eaa7b0` 为基线，按当前工作树中的应用源码和 CMake 清单核对。

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`configure_debug_output.f90`](../../../diagnostics/apps/mcdhf/mpi/configure_debug_output.f90) | 初始化 SCF 径向、角向、矩阵与正交化诊断位，按需打开指定 `.dbg` 路径。 |
| [`configure_debug_output_mpi.f90`](../../../diagnostics/apps/mcdhf/mpi/configure_debug_output_mpi.f90) | 在 rank 0 处理调试选项并广播诊断位，使各 rank 采用相同的临时诊断设置。 |
| [`connect_mcp_files.f90`](connect_mcp_files.f90) | 打开临时根目录下的 `mpi_RRR.spin-angular`，校验分片身份及布局并安装基组和相互作用元数据。 |
| [`load_csf_basis_data_mpi.f90`](load_csf_basis_data_mpi.f90) | 调用 MPI 适配器，由 rank 0 验证并读取描述符，各 rank 对照自己的自旋角系数元数据并取得广播的占据和块信息。 |
| [`read_eol_average_options_mpi.f90`](read_eol_average_options_mpi.f90) | rank 0 读取目标根和轨道优化控制，广播各块最高根、请求根列表、权重与更新顺序，为共享波函数更新分配状态。 |
| [`read_eol_level_weights.f90`](read_eol_level_weights.f90) | 等权与统计权用标记保留到根求出后确定。自定义输入要求正权重，立即除以权重总和。 |
| [`read_scf_options_mpi.f90`](read_scf_options_mpi.f90) | 由 rank 0 读核、初猜与配置选项，广播网格、物理和 SCF 控制数据。各 rank 准备核势与等价的初始径向分量，然后选择 AL/EAL 或 OL/EOL 的目标及权重。 |
| [`rmcdhf_mpi_main.f90`](rmcdhf_mpi_main.f90) | 初始化 rank 工作目录，由 rank 0 读取状态和永久输入路径。各 rank 验证自己的自旋角系数记录，集体载入描述符并初始化 SCF，rank 0 保存轨道和相应级的结果。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`assemble_hamiltonian_block.f90`](assemble_hamiltonian_block.f90) | 先按各 CSF 的子壳层占据累加对角直接项。循自旋角系数的 T 和各阶 V 标签计算一体／二体径向积分，以 `角系数 × 积分` 散加到记录指定的稀疏矩阵位置。 |
| [`assemble_orbital_potential_coefficients.f90`](assemble_orbital_potential_coefficients.f90) | 在需要时建立收缩表，按当前轨道回放归一化组值。按被优化轨道及积分标签分类，形成直接势、交换源和非对角项的系数列表。 |
| [`csf_density_matrix_element.f90`](../common/csf_density_matrix_element.f90) | 用块偏移把局部 CSF 序号映射到混合数组。EOL 返回 $D_{ij}=\sum_s w_sc_{is}c_{js}$。平均层路径仅返回加权对角元。 |
| [`diagonalize_hamiltonian_block_mpi.f90`](diagonalize_hamiltonian_block_mpi.f90) | 从本地矩阵各取对角并归约，由 rank 0 选择冷热初猜并推进求解。各 rank 合并稀疏乘积。 |
| [`direct_angular_coefficient.f90`](../common/direct_angular_coefficient.f90) | 零阶直接项按同壳电子对数 $q(q-1)/2$ 或两壳占据乘积计算。同壳的非零阶闭壳项按相对论 3j 系数计算。 |
| [`exchange_angular_coefficient.f90`](../common/exchange_angular_coefficient.f90) | 当至少一个子壳层闭合时，以占据数乘积乘相对论 3j 系数平方并取负，形成对应多极阶的交换系数。 |
| [`run_scf_iterations_mpi.f90`](run_scf_iterations_mpi.f90) | 同步迭代和轨道选择设置，循环执行分布式矩阵组装／求根、权重与乘子更新和轨道改善。用一致的收敛判据结束循环，由输出 rank 写轨道与最终摘要。 |
| [`solve_hamiltonian_blocks_mpi.f90`](solve_hamiltonian_blocks_mpi.f90) | 各 rank 用本地自旋角系数组装块矩阵，对对角和做全归约并移去统一的平均值，然后分布式求根。rank 0 更新、分发并写出所选块的能量和系数。 |
| [`update_scf_mixing_mpi.f90`](update_scf_mixing_mpi.f90) | 依据目标根生成和归一化权重，以本 rank 的 CSF 计算轨道占据的局部加和，用 MPI 归约获得完整占据后计算加权态能量。 |

### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`scf_multiplier_pairs.f90`](../common/scf_multiplier_pairs.f90) | 首次按实际更新顺序枚举同 κ 对。闭壳层中的变分列也与冻结列配对。跳过双冻结及双变分且均满占据的轨道对。 |
| [`apply_lagrange_constraints.f90`](../common/apply_lagrange_constraints.f90) | 解包与当前轨道相关的乘子，按广义占据和光速缩放。先用完整系数筛选，再分摊至各 MPI 进程。将配对轨道的径向分量加入交换源。 |
| [`apply_off_diagonal_integrals.f90`](../common/apply_off_diagonal_integrals.f90) | 对非对角一电子积分的配对轨道求径向导数，用光速、核势、$\kappa$ 和系数构造耦合项，更新大、小分量的交换源。 |
| [`build_direct_radial_potential.f90`](build_direct_radial_potential.f90) | 以核势为起点，根据直接势系数记录提取每个轨道对，逐阶计算 Hartree $Y^k$ 径向函数并按系数累加到当前轨道的 $Y(r)$ 势。 |
| [`build_exchange_radial_potential.f90`](build_exchange_radial_potential.f90) | 解包每项的径向积分轨道与源轨道，计算 Hartree 相互作用，将它与源轨道的 $P,Q$ 乘积分别累加进大小分量交换源。 |
| [`build_orbital_potential_mpi.f90`](build_orbital_potential_mpi.f90) | 各 rank 按本地角系数生成直接、交换及非对角径向贡献，再将分布式势与源项归约为轨道求解使用的完整数组。 |
| [`build_radial_inhomogeneous_terms.f90`](../common/build_radial_inhomogeneous_terms.f90) | 按网格因子与步长组合相邻的交换源样本，加上延迟差分修正，供 $P,Q$ 向内和向外积分使用。 |
| [`build_variation_source_term.f90`](../common/build_variation_source_term.f90) | 以 $-Q$ 与 $P$ 分别乘半步长、Jacobian 和 $1/c$，累加相邻网格的右端项，形成随轨道能量变化的线性响应源。 |
| [`calculate_deferred_corrections.f90`](../common/calculate_deferred_corrections.f90) | 从第 6 个区间起用旧列构造八阶延迟修正。旧列末点前第三个区间退回六阶，末两段置零。 |
| [`calculate_lagrange_multipliers_mpi.f90`](calculate_lagrange_multipliers_mpi.f90) | 分布式生成势和一电子修正，归约约束所需的积分。按共用双变分乘子公式求各进程的贡献，再归约并记录乘子。 |
| [`check_orbital_damping.f90`](check_orbital_damping.f90) | 保留原有阻尼接口。[共享控制器](../common/scf_damping_control.f90) 支持 [adaptive](../README.md#自适应阻尼恢复)，由 rank 0 在轮末决定并广播下轮模式。 |
| [`clear_radial_inhomogeneous_terms.f90`](../common/clear_radial_inhomogeneous_terms.f90) | 把当前大小分量的两个径向源数组置零，使下一次积分先按齐次方程推进。 |
| [`damp_orbital_update.f90`](../common/damp_orbital_update.f90) | 阻尼启用时按旧解权重混合新旧径向分量和原点参数，再归一化、处理首振荡符号并截断径向尾部。试探工作区保存本次更新前的径向分量和末格点。 |
| [`energy_outside_bounds.f90`](../common/energy_outside_bounds.f90) | 将候选能量与当前上下界做严格开区间比较，落在区间外或等于端点时通知更新例程采取修正。 |
| [`estimate_orbital_energy.f90`](../common/estimate_orbital_energy.f90) | 由 $n,\kappa$ 与选取的核电荷构造氢样 Dirac 能量尺度，建立当前轨道允许的试探能量上下界。 |
| [`evaluate_radial_self_consistency.f90`](../common/evaluate_radial_self_consistency.f90) | 在新旧轨道共有的有效网格上取 $\max_r(\lvert\Delta P\rvert+\lvert\Delta Q\rvert)$，再乘广义占据的平方根，写入当前轨道的自洽误差。 |
| [`find_least_consistent_orbital.f90`](../common/find_least_consistent_orbital.f90) | 在可变轨道列表中查找最大的自洽误差，返回轨道索引及误差供自适应更新顺序和停止条件使用。 |
| [`improve_orbital_mpi.f90`](improve_orbital_mpi.f90) | 用归约后的径向势执行轨道求解，协调各 rank 的系数缓冲和更新控制。对试探解做归一化、阻尼及正交化，并记录共同误差。 |
| [`integrate_radial_inward.f90`](../common/integrate_radial_inward.f90) | 以前向消元建立尾部五带系统的三角因子，按尾振幅与网格边界选取外端，再逆向回代至接点。 |
| [`integrate_radial_outward.f90`](../common/integrate_radial_outward.f90) | 保留六点原点解，从第 6 点向第 7 点开始，用变换网格的步长、$\kappa r'/r$ 及邻点源项逐步推进耦合 $P,Q$，一直到内外解接点。 |
| [`orthogonalize_same_kappa_orbitals.f90`](../common/orthogonalize_same_kappa_orbitals.f90) | 按固定／可变轨道策略从同 $\kappa$ 轨道减去相互投影，随径向分量一起变换原点系数，再做归一化及有效网格处理。 |
| [`solve_radial_eigenvalue.f90`](../common/solve_radial_eigenvalue.f90) | 用当前数值轨道分别积分交换、直接势、小分量静质量、$\kappa/r$ 和导数项，将五项相加得到轨道能量参数。 |
| [`solve_radial_orbital.f90`](../common/solve_radial_orbital.f90) | 为试探能量建立径向系数和原点条件，先求齐次解再按需加入交换／约束源。分别由内外积分到接点，检查节点数、能量括区和接点失配，用变分源修正能量并归一化试探轨道。 |
| [`update_trial_orbital_energy.f90`](../common/update_trial_orbital_energy.f90) | 根据当前节点数、目标节点数和能量修正移动括区。选择限制步长、区间内插或重新估计能量，并传播找不到允许能量时的状态。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`finish_summary.f90`](../common/finish_summary.f90) | 输出最后一轮的能量、能级权重和组态成分，按选取的平均模式完成报告并关闭相应输出单元。 |
| [`open_mixing_output.f90`](open_mixing_output.f90) | 为 OL/EOL 创建混合文件并建立 `CSF--MIX` 块目录，供每轮矩阵求解写各块系数。 |
| [`rmcdhf_summary_file.f90`](../common/rmcdhf_summary_file.f90) | 将状态摘要路径连接到 SCF 文本单元，检查是否成功打开，供初始设置和结束时的能量表写入。 |
| [`print_radial_wavefunction.f90`](../../../diagnostics/apps/mcdhf/common/print_radial_wavefunction.f90) | 按列打印网格上的大、小分量及相关势的诊断样本，可调用 ASCII 绘图例程查看径向形状。 |
| [`print_scf_results.f90`](../common/print_scf_results.f90) | 列出已加载的子壳层标签，供核对变分轨道。 |
| [`write_csf_weights.f90`](../common/write_csf_weights.f90) | 据每块 CSF、根和混合系数偏移扫过本征向量，选出幅值最大的组态分量，以块内 CSF 序号、符号和对称性输出。 |
| [`rmcdhf_input_summary.f90`](../common/rmcdhf_input_summary.f90) | 记录核模型、离化电荷、基组规模、径向网格、优化轨道和目标能级设置，建立计算报告的输入部分。 |
| [`write_scf_energies.f90`](../common/write_scf_energies.f90) | 对请求的根恢复块平均能量偏移，按 `2J+1` 和宇称标注级能量，打印 Hartree、cm⁻¹ 和 eV 及当前模式要求的能差。 |
| [`write_scf_radial_wavefunctions.f90`](../common/write_scf_radial_wavefunctions.f90) | 按 `RAD--WFN` 写优化轨道和共享径向网格。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |

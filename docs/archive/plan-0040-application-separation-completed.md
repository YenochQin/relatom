# Plan 0040 实施归档 · 计算入口与诊断分离

本档合并原 Plan 0040-1 至 0040-17 的已实施内容。各节沿用原计划编号，按程序定位正式计算、独立诊断和专项测试。[Plan 0040 联合验收](plan-0040-application-separation.md)已归档。各批次的覆盖范围和测试名称见[证据 0158 的逐程序记录](../reviews/evidence-0158-application-separation.md#逐程序专项记录)。

| 版本 | 归档范围 |
| --- | --- |
| RelAtom `21573c3` | 计算入口、数值库、诊断实现、构建、测试和原 17 份子计划 |
| RelAtom Workflows `75255e3` | 常规计算和机器学习作业的单层配置生成与调用 |
| 工作区 `b791e81` | 固定上述两个子仓库的版本指针 |

原始逐程序计划和设计时的验收矩阵可从 RelAtom 提交 `21573c3` 的 `docs/plans/plan-0040-*.md` 逐份查阅。自旋角系数的早期实现和复核分别见[首次分离](../reviews/evidence-0155-spin-angular-separation.md)、[形参清理](../reviews/evidence-0156-spin-angular-interfaces.md)和[原生源码分离](../reviews/evidence-0157-spin-angular-native-sources.md)。这些记录保留当时的输入方式和失败原因。

## 已落实的共用规则

- **输入。** 26 个正式可执行程序中，25 个从启动目录的 `relatom.toml` 读取计算参数。`-c FILE` 只选择一份文件。`--check-config [FILE]` 和 `--help` 不启动计算。`energy-levels` 保留原有接口。工作流把跨层计划展开到每层的 TOML，跨目录估算显式传递配置路径。详见[单层配置](../../manual/config.md)、[配置校验](../../rust/src/application_config.rs)和[入口测试](../../test/test_toml_entry.py)。
- **进程与日志。** MPI 的 rank 0 在切换工作目录前读取配置，先同步状态，再分发本程序的参数。数据文件继续按各程序的工作目录规则解析。`[configurations]` 回显当前分支适用的参数，显示精度和省略规则不改变计算值。见 [MPI 入口](../../src/lib/mpi/mpi_application_config.f90)和[运行输出规范](../implemented/design-0046-unified-runtime-output.md)。
- **构建。** [正式程序](../../src/apps/)与 [21 个独立诊断程序](../../src/diagnostics/README.md)各有明确的源文件和模块目录。正式与诊断程序共用数值步骤，[CMake](../../src/diagnostics/CMakeLists.txt)按目标选择实现。区分程序用途不依赖条件编译或源码拼接。`_diag`、`_observed` 和测试模块不进入正式安装。平台通信、OpenMP、版本信息和共用容量配置分别由原有构建机制管理。见[应用布局](../implemented/design-0047-application-layout.md)和[安装保护](../../test/test_base_install.py)。
- **数值与资源。** 正式程序继续执行物理筛选、溢出及文件身份检查、真实残差验证、失败传播和内存授权。内存预留、进程布局和可用资源继续受[内存管理规则](../implemented/design-0048-adaptive-memory-management.md)约束。逐项计时、额外轨迹、内存台账和模拟快照分别由诊断程序或测试夹具持有。原有的 [Plan 0024](../plans/plan-0024-adaptive-memory-management.md) 单独跟踪内存管理研究。

## 按程序查阅

| 编号 | 正式入口 | 独立诊断入口 |
| --- | --- | --- |
| [0040-1](#plan-0040-1) | `spin-angular`、`spin-angular_mpi` | `spin-angular_diag`、`spin-angular_mpi_diag` |
| [0040-2](#plan-0040-2) | `mcdhf`、`mcdhf_mpi` | `mcdhf_diag`、`mcdhf_mpi_diag` |
| [0040-3](#plan-0040-3) | `ci-solver`、`ci-solver_mpi` | `ci-solver_diag`、`ci-solver_mpi_diag` |
| [0040-4](#plan-0040-4) | `wfn-estimator` | `wfn-estimator_diag` |
| [0040-5](#plan-0040-5) | `biorthtransform`、`biorthtransform_mpi` | `biorthtransform_diag`、`biorthtransform_mpi_diag` |
| [0040-6](#plan-0040-6) | `transition`、`transition_mpi` | `transition_diag`、`transition_mpi_diag` |
| [0040-7](#plan-0040-7) | `transition_phase` | `transition_phase_diag` |
| [0040-8](#plan-0040-8) | `isotope`、`isotope_mpi` | `isotope_diag`、`isotope_mpi_diag` |
| [0040-9](#plan-0040-9) | `isotope-line-shift` | 无 |
| [0040-10](#plan-0040-10) | `hyperfine`、`hyperfine_mpi` | `hyperfine_diag`、`hyperfine_mpi_diag` |
| [0040-11](#plan-0040-11) | `gj`、`gj_mpi` | `gj_diag`、`gj_mpi_diag` |
| [0040-12](#plan-0040-12) | `radial-density`、`radial-density_mpi` | `radial-density_diag`、`radial-density_mpi_diag` |
| [0040-13](#plan-0040-13) | `jj2lsj_omp` | `jj2lsj_omp_diag` |
| [0040-14](#plan-0040-14) | `nucleus` | 无 |
| [0040-15](#plan-0040-15) | `energy-levels` | 无 |
| [0040-16](#plan-0040-16) | `wavefunction-quality` | 无 |
| [0040-17](#plan-0040-17) | `wfn-merge` | 无 |

<a id="plan-0040-1"></a>

## 0040-1 · spin-angular 自旋角系数

串行与 MPI 共用 `[spin-angular]`。`zero_first` 选择相互作用分区，计数来自绑定头的 `block_info.zero_order_counts`。`reuse` 控制 MPI 全相互作用的父层导入，`reuse_cache_mib` 控制串行块内缓存。`window_power` 选择窗宽。`csf_descriptors` 与 `header` 指定输入文件。见[生成器说明](../../src/apps/spin-angular/README.md#正式运行与诊断)。

| 原阶段 | 已实施的改动 |
| --- | --- |
| S0、S1　基线与清理 | 定位并移除固定的 `input_format_name`、不可达问答及调试广播、未完成的稀疏摘要、无读取者的交换计数和容量字段。保留实际轨道交换、稀疏度统计、零阶限制外的对角贡献以及旧文件的读取约定。|
| S2、S3　入口与配对 | [正式运行库](../../src/apps/spin-angular/runtime.cmake)与[诊断工具](../../src/diagnostics/apps/spin-angular/)独立绑定。正式配对和系数缓冲过程不接收统计对象或计时形参。诊断端记录轨道交换前的原始贡献、探测桶数和扩容共存量。标签反解只在[测试探针](../../test/rangular/angular_diagnostics_probe.f90#L33)中使用。|
| S4　排序与发布 | 两种实现共用分窗、位置与标签编码、父层完整窗和尾窗处理、封口及重开校验。正式路径保留空间和实际写出失败处理，移除了仅用于观测的文件描述符枚举。诊断程序独立收集计时和排序前记录，按 rank 展开文件名并预检冲突。|
| S5　资源 | 内存请求和真实授权留在计算层。[预算探针](../../test/mpi_memory_budget_probe.f90#L52)负责模拟环境。对象台账、堆与映射检查以及[预算对照](../implemented/design-0048-adaptive-memory-management.md#budget-comparison)留在诊断侧。|
| S6　调用方 | 生成器、诊断程序、比较脚本和工作流使用单层配置。正式入口拒绝旧的逐项计算选项。`--timings`、`--timing-detail`、`--presort-records` 和串行 `--reuse-stats` 仅供独立诊断工具输出报告。|

[生成器](../../src/apps/spin-angular/README.md)保留旧记录的字段、单位和文件保护规则。`coefficient_buffer_allocation` 包含预算、开窗和可能的父层导入，`pair_loop_reuse_cache` 包含未命中时的计算，统计总耗时不能再加上这些阶段的子项。MPI 跨层复用时，排序前记录只含新增列。父层整窗及尾窗由正式分片另行核对。共享页的物理占用只计一次。各 rank 的峰值可能出现在不同时间，不能相加推算节点峰值。

[构建与接口检查](../../test/rangular/test_producer_interfaces.py) · [分离回归](../../test/rangular/test_separation.py) · [分窗与连续 LBL 证据](../reviews/evidence-0132-angular-storage-closeout.md) · [逐 rank 内存证据](../reviews/evidence-0135-rank-memory-ledger.md)

<a id="plan-0040-2"></a>

## 0040-2 · mcdhf 自洽场求解

`[mcdhf]` 中的 `levels_by_block` 和 `varied_orbitals` 定义根与变分轨道。`stopping_mode` 独立接受 `joint`、`joint2`、`legacy`、`fixed`。密度、势索引、Davidson 工作区和 MPI 读取批量分别由 `density_mode`、`potential_index`、`davidson_profile`、`spin_angular_read_batch` 选择。

[作业初始化](../../src/apps/mcdhf/common/scf_job.f90)和[每轮状态](../../src/apps/mcdhf/common/scf_sweeps.f90)由串行与 MPI 版共用。两者按同一分窗规则解码 ANG-CSFS，保留矩阵装配、收缩、势函数和轨道更新次序。正式径向更新和求解器不接收跟踪或打印形参。分片跟踪、势函数计数、逐轨道记录、相位探针、快照和回放由[诊断实现](../../src/diagnostics/apps/mcdhf/)持有。正式程序保留真实残差核验、rank 间决策核对和最终收敛报告。SCF 停止和快照回归与 [Davidson 迭代上限对照](../../test/f2018/check_davidson_limit.py)分别覆盖停止原因和返回位模式。

[rmcdhf_main.f90](../../src/apps/mcdhf/serial/rmcdhf_main.f90) · [rmcdhf_mpi_main.f90](../../src/apps/mcdhf/mpi/rmcdhf_mpi_main.f90) · [angular_window_operations.f90](../../src/apps/mcdhf/common/angular_window_operations.f90) · [scf_policy.f90](../../src/apps/mcdhf/common/scf_policy.f90) · [专项测试](../../test/f2018/check_scf_stopping.py)

<a id="plan-0040-3"></a>

## 0040-3 · ci-solver CI 矩阵装配与对角化

`[ci-solver]` 中，通过 `levels_by_block` 选根。冷启动在表内选择物理修正。`restart`、`save_matrix_source` 和 `reuse_matrix` 分别指定重启、封存来源和目标复用包，`davidson_profile` 选择工作区。

[物理矩阵与复用](../../src/apps/ci-solver/common/rci_matrix_reuse.f90)保留 Coulomb 和 Breit 的选择规则、同位素项、装配次序、阈值、身份与完整性检查。正式版和诊断版共用[Davidson 数值步骤](../../src/lib/davidson_eigensolver/davidson_steps.f90)。[诊断模块](../../src/diagnostics/apps/ci-solver/common/ci_profile.f90)记录磁盘矩阵乘法耗时、存储信息和分阶段计时。CI 收集器按本程序的物理阈值筛选，普通角代数库继续接收所有权重。真实残差超限、来源不匹配和损坏的重启记录仍由正式求解器处理。

[rci_main.f90](../../src/apps/ci-solver/serial/rci_main.f90) · [rci_mpi_main.f90](../../src/apps/ci-solver/mpi/rci_mpi_main.f90) · [rci_matrix_reuse.f90](../../src/apps/ci-solver/common/rci_matrix_reuse.f90) · [ci_storage_plan.f90](../../src/apps/ci-solver/common/ci_storage_plan.f90) · [专项测试](../../test/test_rci_matrix_reuse.py)

<a id="plan-0040-4"></a>

## 0040-4 · wfn-estimator 初猜轨道生成

`[wfn-estimator]` 中，`header` 可替换由 `conf` 推导的头文件。`previous_wfn`、`previous_orb` 描述父轨道，`new_add_method`、`new_add_orb` 和 `revisions` 描述补齐及重估。缺文件、控制字符或超长路径在写结果前失败。

[正式入口](../../src/apps/wfn-estimator/wfn_estimator_run.f90)将估算和正交化写出分成两个阶段。核模型、网格、投影、相位和归一化仍由正式流程处理。[诊断入口](https://github.com/YenochQin/relatom/blob/c306c0e82b8536b8b4f53a37a2520791bad4fbcd/src/diagnostics/apps/wfn-estimator/wfn_estimator_main.f90)在两阶段之间预览未正交化轨道，单独管理 `.dbg`。正式报告逐轨道列出投影、Thomas–Fermi 或类氢估算的初猜来源以及最终正交化结果。

[wfn_estimator_main.f90](../../src/apps/wfn-estimator/wfn_estimator_main.f90) · [generate_initial_radial_wavefunctions.f90](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90) · [estimate_from_saved_orbitals.f90](../../src/apps/wfn-estimator/estimate_from_saved_orbitals.f90) · [build_thomas_fermi_potential.f90](../../src/apps/wfn-estimator/build_thomas_fermi_potential.f90) · [专项测试](../../test/rwfnestimate/header_input.py)

<a id="plan-0040-5"></a>

## 0040-5 · biorthtransform 双正交变换

顶层 `conf` 指定初态。`[biorthtransform]` 中，`final_state` 指定末态，`source` 在 MCDHF 与 CI 间选择。可成对指定 `initial_two_j` 和 `final_two_j`。`batch_size` 默认 4096，`budget` 默认 `legacy`。

[共用轨道变换](../../src/apps/biorthtransform/common/transform_orbital_sets.f90)使用实际工作区长度。[闭壳层缩放](../../src/apps/biorthtransform/common/transfer_powers.f90)从组的 κ 得到满占据数 `2*abs(κ)`，消除全非活动组访问下一轨道的风险。向量更新不再重叠传递读写实参。[诊断实现](../../src/diagnostics/apps/biorthtransform/)单独记录重叠矩阵和转移步骤。`dump_angular_data` 继续选择是否写出供后续计算使用的缓存。[全非活动组](../../test/biorthogonal_closed_group.f90)有独立边界测试。

[biorthtransform_main.f90](../../src/apps/biorthtransform/serial/biorthtransform_main.f90) · [biorthtransform_mpi_main.f90](../../src/apps/biorthtransform/mpi/biorthtransform_mpi_main.f90) · [biorthogonal_transfers.f90](../../src/apps/biorthtransform/common/biorthogonal_transfers.f90) · [sort_biorthogonal_mcp.f90](../../src/apps/biorthtransform/common/sort_biorthogonal_mcp.f90) · [专项测试](../../test/test_biorthogonal_states.py)

<a id="plan-0040-6"></a>

## 0040-6 · transition 辐射跃迁

顶层 `conf` 指定初态。`[transition]` 中的 `final_state`、`source` 和 `multipoles` 分别指定末态、混合来源和多极列表。`batch_size` 默认 8192，0 表示直接落盘。

[共用的强度计算过程](../../src/apps/transition/common/transition_strengths.f90)保留物理筛选、分块、振幅归约与 CSV 事务。MPI 先把选择结果放入连续向量再核对一致性。已移除结果无人读取的 MPI 重叠循环。串行的逐对重叠及额外角系数记录位于[独立实现](../../src/diagnostics/apps/transition/)。正式程序保留两种规范、磁多极选择和缓存发布语义。

[rtransition_main.f90](../../src/apps/transition/serial/rtransition_main.f90) · [rtransition_mpi_main.f90](../../src/apps/transition/mpi/rtransition_mpi_main.f90) · [transition_angular_generation.f90](../../src/apps/transition/common/transition_angular_generation.f90) · [transition_csf_contraction.f90](../../src/apps/transition/common/transition_csf_contraction.f90) · [专项测试](../../test/test_radiative_transitions.py)

<a id="plan-0040-7"></a>

## 0040-7 · transition_phase 带符号跃迁矩阵元

与 `transition` 共用 `[transition]`，选择双状态与多极列表。该程序只提供串行版本。

[相位入口](../../src/apps/transition/serial/rtransition_phase_main.f90)选择 `signed_elements` 并调用同一个串行驱动。符号列是正式结果。普通和带符号的入口共用角向、径向和线强计算。额外的 Bessel 和角向记录由[独立相位入口](https://github.com/YenochQin/relatom/blob/c306c0e82b8536b8b4f53a37a2520791bad4fbcd/src/diagnostics/apps/transition/serial/rtransition_phase_main.f90)管理。

[rtransition_phase_main.f90](../../src/apps/transition/serial/rtransition_phase_main.f90) · [transition_serial_driver.f90](../../src/apps/transition/serial/transition_serial_driver.f90) · [transition_line_report.f90](../../src/apps/transition/common/transition_line_report.f90) · [专项测试](../../test/test_radiative_transitions.py)

<a id="plan-0040-8"></a>

## 0040-8 · isotope 同位素电子因子

`[isotope]` 中，`source` 必填，`higher_order_field_shift` 和 `save_angular_cache` 分别选择高阶场位移和写出角缓存。MPI 的 `index_method` 与 `index_budget` 分别默认 `d1` 和 `legacy`。

[正式程序](../../src/apps/isotope/)按固定分组归约一体和二体贡献，保留积分秩筛选、稀疏索引、内存不足时的回退和缓存完整性检查。串行和 MPI 的额外系数输出及内存报告由[诊断实现](../../src/diagnostics/apps/isotope/)管理。正常质量位移、比质量位移、接触密度和高阶拟合项均为正式结果。

[isotope_main.f90](../../src/apps/isotope/serial/isotope_main.f90) · [isotope_mpi_main.f90](../../src/apps/isotope/mpi/isotope_mpi_main.f90) · [isotope_fixed_groups.f90](../../src/apps/isotope/common/isotope_fixed_groups.f90) · [isotope_direct_rows.f90](../../src/apps/isotope/mpi/isotope_direct_rows.f90) · [专项测试](../../test/test_isotope_shifts.py)

<a id="plan-0040-9"></a>

## 0040-9 · isotope-line-shift 同位素谱线位移

顶层 `conf` 指定上态。在 `[isotope-line-shift]` 中用 `lower_state` 指定下态，`source` 与 `fitted_factors` 必填。选择 `report_mode`、`units` 和质量项后，按模型提供两核质量与半径平方差，或两组核形状参数。

[谱线计算](../../src/apps/isotope/isotope_line_shift_main.f90)直接使用逻辑量与数值。已删除转写成 `y`、`n` 再解释的中间步骤。状态、因子、单位和标签文件的核对属于正式路径，无独立诊断入口。线位移表继续写入 `.fi` 或 `.cifi`。

[isotope_line_shift_main.f90](../../src/apps/isotope/isotope_line_shift_main.f90) · [专项测试](../../test/ris4/isotope_line_shift_units.py)

<a id="plan-0040-10"></a>

## 0040-10 · hyperfine 超精细结构

`[hyperfine]` 中，`source` 指定 `.mix` 或 `.cimix` 的来源。核自旋及核矩来自同一计算的 `nucleus.nml`。MPI 使用默认径向设置。

[正式 MPI 流程](../../src/apps/hyperfine/mpi/hyperfine_mpi_run.f90)保留核因子、物理矩阵元归约和主报告、非对角报告发布。移除汇总过程未用的作业形参。[诊断端](../../src/diagnostics/apps/hyperfine/)管理调试输出和阶段计时，只有诊断端汇总各进程的最大耗时。

[hyperfine_main.f90](../../src/apps/hyperfine/serial/hyperfine_main.f90) · [hyperfine_mpi_main.f90](../../src/apps/hyperfine/mpi/hyperfine_mpi_main.f90) · [hyperfine_one_electron_element.f90](../../src/apps/hyperfine/common/hyperfine_one_electron_element.f90) · [专项测试](../../test/test_hyperfine_constants.py)

<a id="plan-0040-11"></a>

## 0040-11 · gj 朗德因子

在 `[gj]` 中写 `source = "mcdhf"` 或 `source = "ci"`。MPI 使用相同的表并拒绝非默认径向设置。

[正式计算](../../src/apps/gj/serial/gj_run.f90)只接收混合态、轨道和物理参数，保留普通和反常磁矩项。额外角系数及 `.dbg` 由[诊断端](../../src/diagnostics/apps/gj/)持有。串行和 MPI 使用各自的执行入口，读取混合系数时核对能级身份和块信息。

[gj.f90](../../src/apps/gj/serial/gj.f90) · [gj_mpi.f90](../../src/apps/gj/mpi/gj_mpi.f90) · [专项测试](../../test/test_lande_factors.py)

<a id="plan-0040-12"></a>

## 0040-12 · radial-density 电子径向密度

`[radial-density]` 中，`source` 必填。`order = 1` 按主导成分排列自然轨道，`order = 2` 按占据数递减并保留纯轨道，默认使用 2。

[密度求积](../../src/apps/radial-density/common/density_calculation.f90)计算各能级的密度矩阵。串行转交原数组，MPI 先按能级归约并只向 rank 0 转移结果。移除串行空归约过程。额外调试输出位于[独立入口](https://github.com/YenochQin/relatom/blob/c306c0e82b8536b8b4f53a37a2520791bad4fbcd/src/diagnostics/apps/radial-density/common/radial_density_main.f90)。自然轨道排序、密度矩阵和占据数保留在正式结果中。

[radial_density_main.f90](../../src/apps/radial-density/common/radial_density_main.f90) · [density_calculation.f90](../../src/apps/radial-density/common/density_calculation.f90) · [natural_orbitals.f90](../../src/apps/radial-density/common/natural_orbitals.f90) · [专项测试](../../test/radial_density/regression.py)

<a id="plan-0040-13"></a>

## 0040-13 · jj2lsj_omp jj 到 LSJ 变换

`jj2lsj_omp` 读取 `[jj2lsj]`。`source` 选择混合来源，`serial` 与 `post_serial` 控制串行范围。部分能级按块写入 `levels_by_block`，空串跳过该块。

转换、排序和唯一标签分配共用同一套算法。[主控过程](../../src/apps/jj2lsj/jj2lsj_driver.f90)独立于[带计时的主控过程](../../src/diagnostics/apps/jj2lsj/jj2lsj_driver.f90)。选择串在跳过空块前赋给局部变量，按混合文件顺序去重，避免临时字符串重复释放。单能级判断在普通 Fortran 中执行。转换行、稀疏选列与 [f 壳层相位](../../test/jj2lsj/check_f_shell.py)有独立测试。

[jj2lsj_main.f90](../../src/apps/jj2lsj/jj2lsj_main.f90) · [jj2lsj_conversion.f90](../../src/apps/jj2lsj/jj2lsj_conversion.f90) · [jj2lsj_configurations.f90](../../src/apps/jj2lsj/jj2lsj_configurations.f90) · [jj2lsj_unique_labels.f90](../../src/apps/jj2lsj/jj2lsj_unique_labels.f90) · [专项测试](../../test/jj2lsj/check.py)

<a id="plan-0040-14"></a>

## 0040-14 · nucleus 核参数文件

顶层 `conf` 指定当前状态，在 `[nucleus]` 逐项设置核模型、质量、自旋和核矩。点核省略两个 Fermi 参数，有限核要求弥散度与半密度半径为正。

[入口](../../src/apps/nucleus/nucleus_main.f90)只校验并写入本层核数据，调用共享的 NAMELIST 接口。没有独立诊断入口或测试数据分支。输出仍为 `nucleus.nml` 的 `&isodata` 数据，已有文件受写入保护。

[nucleus_main.f90](../../src/apps/nucleus/nucleus_main.f90) · [专项测试](../../test/f2018/check_nucleus_data_input.py)

<a id="plan-0040-15"></a>

## 0040-15 · energy-levels 能级整理

保留位置参数、交互选择和 `--output FILE`。该程序不读取 `relatom.toml`，也没有 `[energy-levels]` 表。

[状态询问和混合文件选择](../../src/apps/energy-levels/energy_input.f90)由该程序独占。其他应用及共享库不再引入这些过程。能级表、排序、间隔、标签和输出文件保护均为正式功能。

[energy_levels_main.f90](../../src/apps/energy-levels/energy_levels_main.f90) · [专项测试](../../test/energy-levels/regression.py)

<a id="plan-0040-16"></a>

## 0040-16 · wavefunction-quality 波函数质量评估

顶层 `conf` 指定文件名主干。在 `[wavefunction-quality]` 中指定 `input_dir` 与新建的 `output_dir`，仅支持 `mode = "inspect"`。

[只读评价](../../src/apps/wavefunction-quality/wavefunction_quality_command.f90)使用正式的径向和混合读取过程。节点、网格、归一化、重叠和混合质量报告均为正式结果。程序不再关闭或改写求解器的全局跟踪状态。只提供 `.wfn` 或 `.mix` 时，另一侧显式建立空快照，缺失侧的表只写表头。

[wavefunction_quality_main.f90](../../src/apps/wavefunction-quality/wavefunction_quality_main.f90) · [radial_grid_identification.f90](../../src/apps/wavefunction-quality/radial_grid_identification.f90) · [radial_snapshot_inspection.f90](../../src/apps/wavefunction-quality/radial_snapshot_inspection.f90) · [mixing_snapshot_inspection.f90](../../src/apps/wavefunction-quality/mixing_snapshot_inspection.f90) · [专项测试](../../test/wavefunction_quality/test_inspect.py)

<a id="plan-0040-17"></a>

## 0040-17 · wfn-merge 轨道合并与回读

`[wfn-merge]` 中，使用 `mode = "select"`、`"inspect"`、`"merge"` 或 `"verify"`。选择操作以 `input` 和 `map` 指定列。多源合并把 `path` 与 `map` 写在同一 `sources` 条目中。

[合并请求](../../src/apps/wfn-merge/wfn_merge_command.f90)由校验后的 TOML 构造。正式程序保留母集保护、两遍正交化、相位检查、原始文件回读、下游读取和 V3 文件身份验证。回读不依赖伪造的 MPI rank 或节点追踪设置。[单文件选择](../../test/wfn_merge/test_select.py)与[多源投影](../../test/wfn_merge/test_projection.py)分别验证列保真和正交化。

[wfn_merge_main.f90](../../src/apps/wfn-merge/wfn_merge_main.f90) · [orbital_readback.f90](../../src/apps/wfn-merge/orbital_readback.f90) · [orbital_handoff.f90](../../src/apps/wfn-merge/orbital_handoff.f90) · [orbital_merge_report.f90](../../src/apps/wfn-merge/orbital_merge_report.f90) · [专项测试](../../test/wfn_merge/test_handoff.py)

## 原始代码定位与验收工具

下表保留原 Plan 0040-1 指向 `3d9fd2e` 的版本固定链接。它们解释迁移前的耦合位置。该版应用层共有 48 处 `stage_clock()` 和 50 处阶段记录调用，均为静态计数。实际耗时见[旧版性能测量](../reviews/evidence-0157-spin-angular-native-sources.md#5-性能和复现条件)。

| 原来所在的位置 | 迁移涉及的职责 |
| --- | --- |
| [串行入口](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/rangular_main.f90#L52)、[MPI 入口](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/rangular_mpi_main.f90#L70)、[串行参数](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/rangular_input.f90#L87)、[MPI 参数](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/rangular_mpi_input.f90#L95)、[公共构建](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/CMakeLists.txt#L11)、[原 MPI 主程序](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/rangular_mpi_main.f90#L72) | 拆开启动参数、正式编排、目录切换和报告初始化。|
| [串行状态和全相互作用问答](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/rangular_main.f90#L58)、[MPI 状态和零阶分区问答](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/rangular_mpi_main.f90#L85)、[串行逐块输入](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/read_calculation_options.f90#L39)、[MPI 头读取](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/read_calculation_options.f90#L25)、[MPI 复用问答](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/angular_parent_input.f90#L16) | 旧串行和 MPI 的肯定回答含义不同。迁移按分区与复用的实际含义逐项映射。|
| [串行配对](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90#L116)、[MPI 配对](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90#L131)、[位置分配](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_scratch.f90#L11)、[串行缓存](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/rangular_reuse.f90#L190)、[MPI LBL](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90#L102) | 保留配对、占位、缓存和 LBL 计算顺序，分开原始记录与观测。|
| [窗口](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_window_writer.f90#L396)、[父层导入](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_window_prefix.f90#L95)、[正式输出](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_output.f90#L161)、[父层资格核验](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/angular_parent_input.f90#L62)、[发布核验](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_output.f90#L227) | 保留父层资格、代次、发布及回读检查。|
| [内存观测](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_lifetime.f90#L27)、[C 观测](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_storage.c#L53)、[排序容量](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_output.f90#L28)、[描述符余量](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_storage_check.f90#L18)、[C 实现](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_storage.c#L17)、[预算模拟路径](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/angular_sort_budget_mpi.f90#L9) | 区分实际工作区、文件系统余量和模拟资源。|
| [串行菜单](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/configure_debug_output.f90#L39)、[MPI 菜单](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/configure_debug_output.f90#L36)、[MPI 包装](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/configure_debug_output_mpi.f90#L25)、[共享调试状态](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/relatom_base/debug_output_settings.f90#L11)、[MCP 缓冲](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/mcp_coefficient_output.f90#L38)、[串行稀疏摘要](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/write_mcp_sparsity_summary.f90#L26)、[MPI 摘要](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/write_mcp_sparsity_summary_mpi.f90#L41)、[对角模式](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/read_calculation_options.f90#L26)、[MPI 设置](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/read_calculation_options.f90#L25)、[从标签反解记录](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_record_trace.f90#L95) | 清理菜单、旧状态、未完成打印和测试专用反解。|
| [系数保存](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/mcp_coefficient_output.f90#L38)、[缓冲扩容](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/angular_coefficient_buffer.f90#L23)、[流写者](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/binary_stream_writer.f90#L30) | 拆开系数写入与跟踪，区分逻辑追加和物理写出。|
| [共享 CSF](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/mpi/mpi_shared_csf_descriptors.f90#L6)、[角文件读者](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/angular_reader.f90#L4)、[窗口读者](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/angular_window_storage.f90#L4)、[内存设置](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/memory_settings.f90#L21)、[MPI 协调](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/mpi/mpi_memory_budget.f90#L45)、[排序预算](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/angular_sort_budget_mpi.f90#L9)、[台账](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/memory_ledger.f90#L37) | 保留共享所有权、分配失败回滚和真实授权。|

| 复核入口 | 检查对象 |
| --- | --- |
| [应用 CMake](../../src/apps/spin-angular/CMakeLists.txt)、[顶层 CMake](../../CMakeLists.txt)、[布局检查](../../test/test_application_layout.py) | 正式目标的源文件与模块归属。|
| [串行 Makefile](../../src/apps/spin-angular/serial/Makefile)、[MPI Makefile](../../src/apps/spin-angular/mpi/Makefile)、[共同依赖](../../src/apps/spin-angular/common/legacy-rangular.mk) | 传统构建的对象清单、依赖顺序与旧模块清理。|
| [CTest 注册](../../test/CMakeLists.txt)、[MPI 描述符](../../test/rangular/test_mpi_descriptors.py)、[复用测试](../../test/rangular/test_reuse.py)、[连续 LBL](../../test/windowed_lbl.py)、[描述符集成](../../test/test_csf_descriptors.py) | 描述符绑定、跨层复用、空进程和失败传播。|
| [排序前检查](../../test/rangular/test_presort_records.py)、[LBL 检查](../../test/rangular/test_presort_lbl.py)、[诊断探针](../../test/rangular/angular_diagnostics_probe.f90) | 从原始发射字段重建标签、稀疏位置、重复项顺序和位模式。|
| [串行版本比较](../../scripts/compare_rangular_versions.py)、[MPI 输入比较](../../scripts/compare_rangular_mpi_inputs.py)、[基线存档](../../scripts/capture_angular_baseline.py) | 固化输入与对照版本，按文件校验计算产物。|
| [阶段分析](../../scripts/analyze_angular_profile.py)、[记录验证](../../scripts/verify_angular_records.py)、[正式文件比较](../../scripts/spin_angular_compare.py) | 核对计时、排序前记录与正式角系数文件。|
| [角文件归一化](../../scripts/compare_rangular_versions.py#L203) · [测试注册](../../test/CMakeLists.txt) | 通过头尾及分片集合校验后，只排除两处运行代次再比较文件。|

历史验收口径保留在[分窗版本的告警清单](../reference/f2018/evidence-0140-gnu16-windowed-angular.md)、[排序前记录](../implemented/design-0037-angular-presort-record-check.md)、[计时字段](../implemented/design-0038-angular-baseline-and-timing.md)和[连续层实例](../reviews/evidence-0132-angular-storage-closeout.md#job-214)。本轮使用的[告警清单](../reference/f2018/evidence-0159-gnu16-application-separation.md)覆盖更新后的目标。返回[文档索引](../README.md)。

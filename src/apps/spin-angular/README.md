# spin-angular：MCDHF 角系数

[公共实现](common/) · [串行实现](serial/) · [MPI 实现](mpi/) · [构建入口](CMakeLists.txt)

`spin-angular` 按对称性块生成 Dirac–Coulomb 哈密顿量的一电子和二电子角系数及稀疏矩阵结构。
MCDHF 在优化轨道时将这些系数与径向积分结合，组装哈密顿量。

[Final 规则](../../lib/relatom_base/angular_screening.f90)先检查有限性，角贡献的中间筛选只跳过精确零。角文件按 `abs(w) > 1e-12` 保留完成的 T/V 权重。MCDHF 和[离线 LBL 准备器](../../../scripts/prepare_lbl_angular.py)逐片检查约定号 2 和出口阈值。MPI 生成器与 MCDHF（含诊断版）单独执行 `--angular-identity` 时，在 MPI 初始化前输出 `ANG-CSFS` 与四个规则字，不读取作业输入。切换到 Final 时在新目录从最早受影响层以 `reuse = false` 重新生成，不沿用旧层或 N2 实验分片。相同的出口值也可能对应不同的内部规则，见 [Plan 0038](../../../docs/plans/plan-0038-ci-isotope-restart.md#n2-final-pending)。

程序读取 `name_desc.parquet` 和 `name_header.toml`，生成 `name.spin-angular`。
同一目录可容纳不同状态。串行只生成本层，保留块内 CSF 对缓存，不接受旧版跨层选项。
即使显式指定描述符，输出仍按配置中的 `conf` 命名。后续使用相同状态名启动 `mcdhf`。

[串行 MCDHF](../mcdhf/README.md) · [MPI 版本](mpi/README.md)

[角系数计算流程](../../../docs/implemented/design-0017-rangular-flow-and-state.md) · [原生 CSF 输入](../../../docs/implemented/design-0001-native-csf-descriptors.md)

串行和 MPI 版的 Makefile 从 `GRASP` 指定的 Suite 构建目录或安装前缀读取模块和归档。用 `FC` 或 `FC_MPI` 指定编译器，用 `LAPACK_LIBS` 指定 LP64 BLAS/LAPACK 链接参数。[Make 构建规则](common/legacy-rangular.mk)

`[Spin-angular coefficients]` 按块报告进度、矩阵密度和排序计数。`[Output]` 列角文件和启用的附加产物，复用源属于输入。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 存储和暂存

串行和 MPI 统一写[按位置分窗的 ANG-CSFS](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#ang-csfs)。
默认每窗最多 $2^{20}$ 个本地稀疏位置，即 1,048,576 个位置。一个位置可有多条贡献。
设置 `[spin-angular]` 中的 `window_power` 可覆盖指数，允许整数 1–23。各 rank 需使用相同设置。
[分窗写者](common/angular_window_writer.f90)按位置递增封窗，窗内按通道和积分标签稳定分组，
保留同位置同标签的发射次序和系数位模式。窗内数据直接写入暂存分片，块尾写字典并回填列末端。
第 2,097,152 个键首次出现时，当窗及后续非空窗使用宽目录。配套 MCDHF 可读取两种目录。

串行入口全量生成。相邻层复用见 [MPI LBL](mpi/README.md#全相互作用-lbl-复用)。
原全局 CSC 文件（`order_kind=1`）须重新生成。MPI 全相互作用模式设置 `reuse = false` 从当前层全算。
旧外排和归并路径已移除，`RELATOM_ANGULAR_SEAL` 不再参与计算。
[默认值与验证范围](../../../docs/reviews/evidence-0131-angular-windowed-csc.md#12-默认值与迁移)

在诊断程序中开启 `--timings` 时，`window_sort_and_write` 的五个分项为 `window_sort`、`window_dictionary`、
`window_preflight`、`window_pack`、`window_append`。最后一项包含触发的流写调用。
`formal_write_calls` 与 `formal_flush_calls` 记录整份分片的 Fortran 调用次数及耗时。
文件头回填、封口、发布和 MPI 等待另列。计时范围及重叠关系见[证据 0131](../../../docs/reviews/evidence-0131-angular-windowed-csc.md#10-作业-177-分片复测)。

[内存策略](../../../docs/implemented/design-0048-adaptive-memory-management.md)默认采用
`RELATOM_MEMORY_POLICY=auto`。设置 `RELATOM_ANGULAR_SORT_MIB` 可限制每进程的排序额度，单位为正整数 MiB。
`fixed`、`report` 在未指定上限时使用 64 MiB。SLURM 作业余量未证实时，`auto` 基线最多 64 MiB/rank。
诊断程序用 `RELATOM_MEMORY_REPORT=summary` 或 `detail` 输出预算，`applied_B` 表示额度。
分窗数组、字典增长和父层导入暂存均需满足额度。额度不足时程序停止并提示减小窗宽或增大可用预算。
更改窗宽后需要按相同窗宽重新生成复用链起始层。

CMake 参数 `GRASP_ANGULAR_SEGMENT` 控制物理段最多容纳的贡献数，默认 65536。
`GRASP_ANGULAR_BATCH` 默认 4096，参与保守内存预估。两者均接受 1–65536。
窗宽单独按位置计数。[发布程序](common/angular_file_output.f90)持有目标的 `.lock`，
写同目录 `.part`，检查长度与代次并逐文件替换。锁文件保留。下次持锁写入时清理遗留暂存文件。

## 计算流程

1. 读 V3 描述符头和配置参数，保留原对称性块及块内 CSF 顺序。按块安装占据、单壳层态与累计耦合编码。[程序入口](serial/rangular_main.f90) · [描述符与选项](serial/rangular_input.f90)
2. 每块按 bra 列遍历从 1 到该列号的 ket 行。对角元总是占用一个稀疏位置，非对角元在首条保留贡献出现时取得位置。T 表示非对角的一电子标量贡献，$V^{(k)}$ 表示多极阶 $k$ 的二电子 Coulomb 贡献。直接单极项由 MCDHF 另行装配。[角系数主循环](common/angular_generation.f90) · [MCDHF 矩阵装配](../mcdhf/serial/assemble_hamiltonian_block.f90)
3. T 用排序后的轨道对 $a,b$ 标记积分。V 先分别排序密度对 $(a,c)$ 和 $(b,d)$，再按两对的标签顺序打包。各通道按打包标签分组。可选的块内缓存按完整的 CSF 对状态匹配，以原顺序恢复系数并映回当前轨道编号。[窗内分组](common/angular_window_core.f90) · [CSF 对复用](serial/angular_pair_cache.f90)

## 正式运行与诊断

串行、MPI 和诊断版均从[单层配置](../../../manual/config.md)读取 `conf` 和 `[spin-angular]`。
默认读取启动目录的 `relatom.toml`，也可用 `-c FILE` 选择配置或用 `--check-config [FILE]` 校验。MPI 由 rank 0 读取并广播。
标准输出的 `[configurations]` 列出配置文件名、状态名和 `zero_first`。MPI 全相互作用时还列出实际的 `reuse`。
在表中使用 `csf_descriptors` 和 `header` 指定文件。串行的 `reuse_cache_mib` 范围为 0–4096，默认关闭。
`zero_first = true` 在两端均读取头文件的分区，`reuse = true` 仅用于 MPI 全相互作用。

正式目标只接受未设置或 `off` 的 `RELATOM_MEMORY_REPORT`。原有 `RELATOM_MEMORY_POLICY=report`
仍可使用。对一条作业链中的不同程序分别设置报告级别。

采集诊断时将可执行文件换为构建目录的 `bin/diagnostics/spin-angular_diag` 或
`bin/diagnostics/spin-angular_mpi_diag`，读取相同配置并支持诊断选项。显式指定
`-DRELATOM_BUILD_ANGULAR_DIAGNOSTICS=ON` 或启用 `BUILD_TESTING` 可构建这两个目标，
串行和 MPI 开关分别生效。诊断程序不会随正式安装发布。两种程序写同名角文件，比较时使用独立目录。

### 源码边界

[构建与计算证据](../../../docs/reviews/evidence-0157-spin-angular-native-sources.md)记录接口、文件、MPI 授权与实际下游对照。

| 操作 | 共用实现 | 正式程序 | 诊断程序 |
| --- | --- | --- | --- |
| 串行入口 | [运行状态](serial/angular_serial_run.f90) | [主程序](serial/rangular_main.f90) | [主程序](../../diagnostics/apps/spin-angular/serial/rangular_diag_main.f90) |
| MPI 入口 | [工作目录与发布](mpi/angular_mpi_run.f90) | [主程序](mpi/rangular_mpi_main.f90) | [主程序](../../diagnostics/apps/spin-angular/mpi/rangular_mpi_diag_main.f90) |
| 配对 | [列遍历](common/angular_generation.f90)、[贡献筛选](common/angular_pairs.f90) | [直接调用](common/angular_pair_operations.f90) | [计时与发射记录](../../diagnostics/apps/spin-angular/common/angular_pair_operations.f90) |
| 分窗 | [排序与打包](common/angular_window_core.f90)、[父层导入](common/angular_prefix_reader.f90) | [写窗](common/angular_window_writer.f90) | [计时与台账](../../diagnostics/apps/spin-angular/common/angular_window_writer.f90) |
| 内存 | [采样](../../lib/core/memory_resources.f90)、[策略](../../lib/core/memory_policy_rules.f90)、[共享域](../../lib/mpi/mpi_memory_domain.f90) | [短接口](runtime/) | [资源报告](../../lib/core/memory_settings.f90)、[MPI 约束报告](../../lib/mpi/mpi_memory_budget.f90) |

[正式运行库](runtime.cmake)和[诊断目标](../../diagnostics/apps/spin-angular/CMakeLists.txt)分别列出普通 Fortran 文件，模块输出目录隔离。
新增观测应放在诊断驱动中，围绕同一项真实操作取样。计算过程不接收观测开关或占位回调。
两端使用同一份窗口容量常量。Open MPI 的平台选项只决定共享窗口传输方式。

8 个基础模块和 82 个角代数模块共用目标文件。13 个[双电子模块](../../lib/spin_angular/CMakeLists.txt)共用源码，
分别使用[生成器的系数接收器](runtime/two_electron_output.f90)和[完整库的接收器](../../lib/spin_angular/two_electron_output.f90)。
CSF 编号用于筛选和准备量子数。正式接收器只保存相互作用种类和当前贡献数。
完整库另外保存配对身份，支持 CI 闭壳层回调和外部 Breit 收集器。
[缓冲区](../../lib/core/angular_coefficient_buffer.f90)恢复缓存时仍用 `retained_terms=0`。
正式 MPI 回复保留四个整数，完整库多返回一项资源范围。两端共用预留、共享计费、缺口拒绝和分发逻辑。

[接口检查](../../../test/rangular/test_producer_interfaces.py)核对实际编译命令和过程签名。
[正式收集器](../../../test/rangular/collector_producer.f90)、[完整收集器](../../../test/rangular/collector_observed.f90)
和[共享预算测试](../../../test/rangular/producer_memory.f90)分别验证两种接口。
GNU Check 和 Audit 将专用运行库、应用支持库和四个程序中的未使用形参视为错误。

## 诊断与基准选项

- 串行诊断程序可将 `--reuse-stats NEW_FILE.csv` 与TOML 中非零的 `reuse_cache_mib` 联用。

- `--timings NEW_FILE.csv` 写出阶段计时；计时文件必须不存在。加 `--timing-detail` 时在阶段文件中另写
  `storage=detail` 的独占配对内核、暂存和缓存复用片段，仅在诊断构建/运行中使用。
- `--presort-records NEW_FILE.csv` 在排序前直接写出配对循环的原始字段（块、CSF 列/行、通道、原始轨道组合、
  对内序号、系数 64 位位模式），供[独立检查器](../../../scripts/verify_angular_records.py)重建标签和位置并
  核对原序、重复键和位模式。文件必须不存在，默认关闭；格式和约定见
  [排序前发射记录说明](../../../docs/implemented/design-0037-angular-presort-record-check.md)。

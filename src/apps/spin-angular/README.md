# spin-angular：MCDHF 角系数

[公共实现](common/) · [串行实现](serial/) · [MPI 实现](mpi/) · [构建入口](CMakeLists.txt)

`spin-angular` 按对称性块生成 Dirac–Coulomb 哈密顿量的一电子和二电子角系数及稀疏矩阵结构。
MCDHF 在优化轨道时将这些系数与径向积分结合，组装哈密顿量。

程序读取 `name_desc.parquet` 和 `name_header.toml`，生成 `name.spin-angular` 并保留 `name.spin-angular.log`。
同一目录可容纳不同状态。串行只生成本层，保留块内 CSF 对缓存，不接受旧版跨层选项。
即使显式指定描述符，输出仍按交互状态名命名。后续使用相同状态名启动 `mcdhf`。

[串行 MCDHF](../mcdhf/README.md) · [MPI 版本](mpi/README.md)

[角系数计算流程](../../../docs/implemented/design-0017-rangular-flow-and-state.md) · [原生 CSF 输入](../../../docs/implemented/design-0001-native-csf-descriptors.md)

串行和 MPI 版的 Makefile 从 `GRASP` 指定的 Suite 构建目录或安装前缀读取模块和归档。用 `FC` 或 `FC_MPI` 指定编译器，用 `LAPACK_LIBS` 指定 LP64 BLAS/LAPACK 链接参数。[Make 构建规则](common/legacy-rangular.mk)

`[Spin-angular coefficients]` 按块报告进度、矩阵密度和排序计数。`[Output]` 列角文件和日志，复用源属于输入。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 存储和暂存

串行和 MPI 统一写[按位置分窗的 ANG-CSFS](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#ang-csfs)。
默认每窗最多 $2^{20}$ 个本地稀疏位置，即 1,048,576 个位置。一个位置可有多条贡献。
设置 `RELATOM_ANGULAR_WINDOW_POWER` 可覆盖指数，允许整数 1–23。各 rank 需使用相同设置。
[分窗写者](common/angular_window_writer.f90)按位置递增封窗，窗内按通道和积分标签稳定分组，
保留同位置同标签的发射次序和系数位模式。窗内数据直接写入暂存分片，块尾写字典并回填列末端。
第 2,097,152 个键首次出现时，当窗及后续非空窗使用宽目录。配套 MCDHF 可读取两种目录。

串行入口全量生成。相邻层复用见 [MPI LBL](mpi/README.md#全相互作用-lbl-复用)。
原全局 CSC 文件（`order_kind=1`）须重新生成。MPI 全相互作用模式选 `n` 从当前层全算。
旧外排和归并路径已移除，`RELATOM_ANGULAR_SEAL` 不再参与计算。
[默认值与验证范围](../../../docs/reviews/evidence-0131-angular-windowed-csc.md#12-默认值与迁移)

开启 `--timings` 时，`window_sort_and_write` 的五个分项为 `window_sort`、`window_dictionary`、
`window_preflight`、`window_pack`、`window_append`。最后一项包含触发的流写调用。
`formal_write_calls` 与 `formal_flush_calls` 记录整份分片的 Fortran 调用次数及耗时。
文件头回填、封口、发布和 MPI 等待另列。计时范围及重叠关系见[证据 0131](../../../docs/reviews/evidence-0131-angular-windowed-csc.md#10-作业-177-分片复测)。

[内存策略](../../../docs/implemented/design-0048-adaptive-memory-management.md)默认采用
`RELATOM_MEMORY_POLICY=auto`。设置 `RELATOM_ANGULAR_SORT_MIB` 可限制每进程的排序额度，单位为正整数 MiB。
`fixed`、`report` 在未指定上限时使用 64 MiB。SLURM 作业余量未证实时，`auto` 基线最多 64 MiB/rank。
`RELATOM_MEMORY_REPORT=summary` 或 `detail` 输出预算，`applied_B` 表示额度。
分窗数组、字典增长和父层导入暂存均需满足额度。额度不足时程序停止并提示减小窗宽或增大可用预算。
更改窗宽后需要按相同窗宽重新生成复用链起始层。

CMake 参数 `GRASP_ANGULAR_SEGMENT` 控制物理段最多容纳的贡献数，默认 65536。
`GRASP_ANGULAR_BATCH` 默认 4096，参与保守内存预估。两者均接受 1–65536。
窗宽单独按位置计数。[发布程序](common/angular_output.f90)持有目标的 `.lock`，
写同目录 `.part`，检查长度与代次并逐文件替换。锁文件保留。下次持锁写入时清理遗留暂存文件。

## 计算流程

1. 读 V3 描述符头和交互设置，保留原对称性块及块内 CSF 顺序。按块安装占据、单壳层态与累计耦合编码。[程序入口](serial/rangular_main.f90) · [描述符与选项](serial/rangular_input.f90)
2. 每块按 bra 列遍历从 1 到该列号的 ket 行。对角元总是占用一个稀疏位置，非对角元在首条保留贡献出现时取得位置。T 表示非对角的一电子标量贡献，$V^{(k)}$ 表示多极阶 $k$ 的二电子 Coulomb 贡献。直接单极项由 MCDHF 另行装配。[角系数主循环](serial/compute_mcp_angular_coefficients.f90) · [MCDHF 矩阵装配](../mcdhf/serial/assemble_hamiltonian_block.f90)
3. T 用排序后的轨道对 $a,b$ 标记积分。V 先分别排序密度对 $(a,c)$ 和 $(b,d)$，再按两对的标签顺序打包。各通道按打包标签分组。可选的块内缓存按完整的 CSF 对状态匹配，以原顺序恢复系数并映回当前轨道编号。[窗内分组](common/angular_window_writer.f90) · [CSF 对复用](serial/rangular_reuse.f90)

## 诊断与基准选项

- `--timings NEW_FILE.csv` 写出阶段计时；计时文件必须不存在。加 `--timing-detail` 时在阶段文件中另写
  `storage=detail` 的独占配对内核、暂存和缓存复用片段，仅在诊断构建/运行中使用。
- `--presort-records NEW_FILE.csv` 在排序前直接写出配对循环的原始字段（块、CSF 列/行、通道、原始轨道组合、
  对内序号、系数 64 位位模式），供[独立检查器](../../../scripts/verify_angular_records.py)重建标签和位置并
  核对原序、重复键和位模式。文件必须不存在，默认关闭；格式和约定见
  [排序前发射记录说明](../../../docs/implemented/design-0037-angular-presort-record-check.md)。

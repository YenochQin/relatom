# spin-angular：MCDHF 角系数

[公共实现](common/) · [串行实现](serial/) · [MPI 实现](mpi/) · [构建入口](CMakeLists.txt)

`spin-angular` 按对称性块生成 Dirac–Coulomb 哈密顿量的一电子和二电子角系数及稀疏矩阵结构。
MCDHF 在优化轨道时将这些系数与径向积分结合，组装哈密顿量。

程序读取 `name_desc.parquet` 和 `name_header.toml`，生成 `name.spin-angular` 并保留 `name.rangular.log`。
同一目录可容纳不同状态。串行只生成本层，保留块内 CSF 对缓存，不接受旧版跨层选项。
即使显式指定描述符，输出仍按交互状态名命名。后续使用相同状态名启动 `mcdhf`。

[串行 MCDHF](../mcdhf/README.md) · [MPI 版本](mpi/README.md)

[角系数计算流程](../../../docs/implemented/design-0017-rangular-flow-and-state.md) · [原生 CSF 输入](../../../docs/implemented/design-0001-native-csf-descriptors.md)

串行和 MPI 版的 Makefile 从 `GRASP` 指定的 Suite 构建目录或安装前缀读取模块和归档。用 `FC` 或 `FC_MPI` 指定编译器，用 `LAPACK_LIBS` 指定 LP64 BLAS/LAPACK 链接参数。[Make 构建规则](common/legacy-rangular.mk)

`[Spin-angular coefficients]` 按块报告进度、矩阵密度和排序计数。`[Output]` 列角文件和日志，复用源属于输入。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 存储和暂存

**可选的紧凑分窗格式。** 生成时设置 `RELATOM_ANGULAR_WINDOW_POWER=20`，每窗最多包含 1,048,576 个本地位置。
各 rank 需使用相同设置。每个窗稳定分组后直接写入暂存分片，排序额度不足时停止并提示减小窗宽。
仅支持全量生成，关闭 LBL 和实验封批策略。用独立输出目录保留原分片，配套 MCDHF 自动识别格式。
[布局、内存边界与回归命令](../../../docs/reviews/evidence-0131-angular-windowed-csc.md#7-实验实现与测试机验收)

以下说明适用于未设置该变量时的默认全局分组路径。

[自旋角系数流](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#ang-csfs)以
`ANG-CSFS` 开头，以 `ANG-DONE` 结束。每块顺序写列末端、行号、位置与系数段，最后写积分组目录。
写者核对稀疏位置所属列，最终贡献只保存位置与系数。重复项和系数原始位保留。
[共享排序](common/angular_group_sort.f90)固定写规范序，按标签稳定分组，
保留同位置的发射次序。自动页池满时优先将最大通道的连续前缀稳定排序写盘，按授权对相邻源区间做稳定多路归并，末轮直接送入分组写者。
串行默认使用 `RELATOM_MEMORY_POLICY=auto`。AS0 的小块按需在内存中排序，保留正式文件供 MCDHF 读取。

[自适应内存管理](../../../docs/implemented/design-0048-adaptive-memory-management.md) 的排序策略支持以下设置。

- `auto` 在 rank 授权内共享固定页，允许超过 64 MiB。外排子批的记录主体默认至多 128 MiB，帧宽可逐批改变。
- `fixed` 默认上限为 64 MiB，仍执行安全检查。`report` 沿用旧的 64 MiB 默认值和原有余量算法。
- `RELATOM_ANGULAR_SORT_MIB` 可指定每进程排序数组上限（正整数 MiB），包括私有帧目录，不含正式组目录、物理段、CSF 或运行库。
  SLURM 作业余量未证实时，`auto` 基线最多 64 MiB/rank。硬约束读取失败时最多使用初始批长。极小授权无法建立页池时也保留连续数组回退。
- `RELATOM_MEMORY_REPORT` 默认关闭，`summary` 或 `detail` 向标准错误输出每块预算。`applied_B` 表示额度，
  实际数组按需分配。计时文件中 `sort_live_bytes` 记录封批前的页池或通道容量，`sort_disk_bound_bytes`
  是本进程输出及临时文件的保守上界。文件系统余量和描述符检查无法保证后续写入成功。

CMake 参数 `GRASP_ANGULAR_BATCH` 控制目标页长、连续数组路径的初始条数及稀疏行缓冲长度，默认 4096。
`GRASP_ANGULAR_SEGMENT` 控制每个物理段的贡献条数，默认 65536。两者均接受 1–65536。
使用新构建目录或更新以往设为 0 的缓存项。生成和求解程序应配套更新。

[写者](common/angular_output.f90)持有目标的 `.lock`，使用同目录 `.part`。
超出容量的通道在同一文件系统外排，归并临时文件打开后即解除目录链接。正式系数段只写一次。
写尾标前检查载荷长度，关闭后核对实际文件长度，原子替换后重开核对代次和元数据。
锁文件保留。发生中断时，下一次写入持锁清理保留的暂存名。

[内存诊断与部署](../../../scripts/README.md#内存诊断与部署)说明如何离线分析标准错误和计时 CSV。
详细报告的 `sort_usage` 区分实际容量、外排批数及压力或分配失败引起的回退。

## 计算流程

1. 读 V3 描述符头和交互设置，保留原对称性块及块内 CSF 顺序。按块安装占据、单壳层态与累计耦合编码。[程序入口](serial/rangular_main.f90) · [描述符与选项](serial/rangular_input.f90)
2. 每块按 bra 列遍历从 1 到该列号的 ket 行。对角元总是占用一个稀疏位置，非对角元在首条保留贡献出现时取得位置。T 表示非对角的一电子标量贡献，$V^{(k)}$ 表示多极阶 $k$ 的二电子 Coulomb 贡献。直接单极项由 MCDHF 另行装配。[角系数主循环](serial/compute_mcp_angular_coefficients.f90) · [MCDHF 矩阵装配](../mcdhf/serial/assemble_hamiltonian_block.f90)
3. T 用排序后的轨道对 $a,b$ 标记积分。V 先分别排序密度对 $(a,c)$ 和 $(b,d)$，再按两对的标签顺序打包。各通道按打包标签分组。可选的块内缓存按完整的 CSF 对状态匹配，以原顺序恢复系数并映回当前轨道编号。[通道排序](common/angular_group_sort.f90) · [CSF 对复用](serial/rangular_reuse.f90)

## 诊断与基准选项

- `--timings NEW_FILE.csv` 写出阶段计时；计时文件必须不存在。加 `--timing-detail` 时在阶段文件中另写
  `storage=detail` 的独占配对内核、暂存和缓存复用片段，仅在诊断构建/运行中使用。
- `--presort-records NEW_FILE.csv` 在排序前直接写出配对循环的原始字段（块、CSF 列/行、通道、原始轨道组合、
  对内序号、系数 64 位位模式），供[独立检查器](../../../scripts/verify_angular_records.py)重建标签和位置并
  核对原序、重复键和位模式。文件必须不存在，默认关闭；格式和约定见
  [排序前发射记录说明](../../../docs/implemented/design-0037-angular-presort-record-check.md)。

# spin-angular_mpi：并行 MCDHF 角系数

`spin-angular_mpi` 将 Dirac–Coulomb 哈密顿量的角系数和稀疏结构计算分配给多个 MPI 进程。
程序读取 `name_desc.parquet` 和配套的 `name_header.toml`。启用零阶优先分区时，
从头文件的 `[block_info].zero_order_counts` 取得各块的零阶 CSF 数。

各 rank 在配置的临时根目录生成 `mpi_RRR.spin-angular` 分片，rank 0 在启动目录写入 `name.rangular.log`。
相对临时根路径从启动目录解析。后续 MPI MCDHF 按相同的基组、进程数和临时目录布局读取分片。

[自旋角系数通道说明](../README.md) · [MPI MCDHF](../../mcdhf/mpi/README.md)

[原生 CSF 输入及零阶优先分区](../../../../docs/implemented/design-0001-native-csf-descriptors.md)

`[Spin-angular coefficients]` 汇总各分片的排序计数。`[Output]` 中 `<scratch>/mpi_<rank>.spin-angular` 代表各进程的角文件。[终端阶段与清单](../../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 存储和暂存

**可选的紧凑分窗格式。** 生成时设置 `RELATOM_ANGULAR_WINDOW_POWER=20`，每窗最多包含 1,048,576 个本地位置。
各 rank 需使用相同设置。每个窗稳定分组后直接写入暂存分片，排序额度不足时停止并提示减小窗宽。
仅支持全量生成，关闭 LBL 和实验封批策略。用独立输出目录保留原分片，配套 MCDHF 自动识别格式。
[布局、内存边界与回归命令](../../../../docs/reviews/evidence-0131-angular-windowed-csc.md#7-实验实现与测试机验收)

以下说明适用于未设置该变量时的默认全局分组路径。

[自旋角系数流](../../../../docs/implemented/design-0034-cache-restart-mcp-names.md#ang-csfs)以
`ANG-CSFS` 开头，以 `ANG-DONE` 结束。每块顺序写列末端、行号、位置与系数段，最后写积分组目录。
写者核对稀疏位置所属列，最终贡献只保存位置与系数。重复项和系数原始位保留。
[共享排序](../common/angular_group_sort.f90)固定写规范序，按标签稳定分组，
保留同位置的发射次序。自动页池满时优先将最大通道的连续前缀稳定排序写盘，按授权对相邻源区间做稳定多路归并，末轮直接送入分组写者。
未设置 `RELATOM_MEMORY_POLICY` 时，MPI 排序默认使用 `auto`，按节点协调后的额度增长。
同一作业的策略、显式上限和报告级别应一致。单 rank MPI 也走共享域协调。
每个域的组长（`owner`，全局 rank）按主机和各级 cgroup 的实际成员分别核算，先扣除预留和必需增量，
再按成员数均分弹性空间。每个进程另受自身地址空间约束。SLURM 配额只供诊断。
无本地列的进程也参加协调。已知必需增量不足时，`auto` 和 `fixed` 在生成前统一失败并报告最大单项缺口。
LBL 父层只接受相同布局的规范序分片。旧父层须用 `n` 重算。

[自适应内存管理](../../../../docs/implemented/design-0048-adaptive-memory-management.md) 的排序策略支持以下设置。

- `auto` 在 rank 授权内共享固定页，允许超过 64 MiB。外排子批的记录主体默认至多 128 MiB，帧宽可逐批改变。
- `fixed` 默认上限为 64 MiB，仍执行安全检查。`report` 沿用旧的 64 MiB 默认值和原有余量算法。
- `RELATOM_ANGULAR_SORT_MIB` 可指定每进程排序数组上限（正整数 MiB），包括私有帧目录，不含正式组目录、物理段、CSF 或运行库。
  SLURM 作业余量未证实时，`auto` 基线最多 64 MiB/rank。硬约束读取失败时最多使用初始批长。极小授权无法建立页池时也保留连续数组回退。
- `RELATOM_MEMORY_REPORT` 默认关闭，`summary` 或 `detail` 向标准错误输出每块预算。`applied_B` 表示额度，
  实际数组按需分配。计时文件中 `sort_live_bytes` 记录封批前的页池或通道容量，`sort_disk_bound_bytes`
  是本进程输出及临时文件的保守上界。文件系统余量和描述符检查无法保证后续写入成功。

MPI 详细报告还包含 RSS、PSS 和 cgroup 压力信息。`resident_csf_B` 是域内一份 CSF 的大小，
不可按 rank 累加。`ready=F` 表示协调未能发放正常额度。`job_max_deficit_B` 只统计已知缺口。

CMake 参数 `GRASP_ANGULAR_BATCH` 控制目标页长、连续数组路径的初始条数及稀疏行缓冲长度，默认 4096。
`GRASP_ANGULAR_SEGMENT` 控制每个物理段的贡献条数，默认 65536。两者均接受 1–65536。
使用新构建目录或更新以往设为 0 的缓存项。生成和求解程序应配套更新。

[写者](../common/angular_output.f90)持有目标的 `.lock`，使用同目录 `.part`。
超出容量的通道在同一文件系统外排，归并临时文件打开后即解除目录链接。正式系数段只写一次。
写尾标前检查载荷长度，关闭后核对实际文件长度，原子替换后重开核对代次和元数据。
锁文件保留。发生中断时，下一次写入持锁清理保留的暂存名。各 rank 在封存和发布之间同步，每个文件独立替换。
混合代次不能联用，须以 `n` 重新生成整套分片。

[内存诊断与部署](../../../../scripts/README.md#内存诊断与部署)说明如何离线分析标准错误和计时 CSV。
详细报告的 `sort_usage` 区分实际容量、外排批数及压力或分配失败引起的回退。

## 诊断与基准选项

`--timings`、`--timing-detail` 和 `--presort-records` 与串行版本含义相同；MPI 计时和发射记录按 rank 追加
`.rankRRR.csv` 后缀并写到各 rank 当前目录（绝对路径可集中到一个目录）。`--presort-records` 在原生 LBL
复用中只记录新增配对循环列，元数据携带 `retained_columns`、`initial_position`；检查器核对新列并单独统计
父层保留记录。详见[排序前记录说明](../../../../docs/implemented/design-0037-angular-presort-record-check.md)
和[基准与计时工具](../../../../docs/implemented/design-0038-angular-baseline-and-timing.md)。

## 全相互作用 LBL 复用

使用 RelAtom CSF 4.3.4 起同一次 `rcsfs csfs-split` 输出的相邻层。每层 header 内含 `[lbl]`。请在当前 header 所在目录保留上一层的原名 Parquet 和 TOML。相邻层使用同一组 MPI 临时目录及相同进程数。普通交互先输入状态名，再对 zero-first 问题回答 `n`。第三个问题是 `Reuse spin-angular coefficients from the previous layer?`。

| 输入 | 操作 |
| --- | --- |
| `n`、空行或旧版两行输入结束 | 全算 |
| `s` | 按全算处理，不另写来源记录 |
| `y` | 从当前 header 读取上一层的文件名和摘要，只读打开上一层的新格式分片，复用后发布本层 |

例如，在同一工作目录依次使用以下两组标准输入。示例假设两个状态名为 `as1`、`as2`。

```text
as1
n
n
```

用相同进程数完成 AS1 的 `mcdhf_mpi` 后，保留临时目录。再运行 `spin-angular_mpi` 并输入

```text
as2
n
y
```

AS3 同样选 `y`。旧版拆分结果需要从原始基组重新拆分，手工追加 `[lbl]` 会破坏 V3 摘要。当前层会替换上一层的分片，须先完成上一层的求解。分片缺失、进程布局不符、摘要错误或输入不符合 header 中的相邻层关系时，程序停止。需要从当前层重新开始时选择 `n`。此功能不能从中断的半个分片继续写入。零阶优先分区跳过复用问题。不支持旧版预制列和跨进程数复用。

[本地校验与合并](angular_parent_input.f90) 使用 [描述符读取库](../../../../rust/src/lbl_header.rs) 在各层共同的轨道表中核对实际 CSF 前缀。每个 rank 保留前缀的列界和稀疏位置，只生成、排序新增列的贡献。按目标轨道编号重编码旧标签后，按序合并积分组，同一标签的贡献全部保留。新对称块走全算。日志中各块、各 rank 的 `reused_pairs` 和 `regular_pair_visits` 分别统计跳过和常规访问的候选对。排序统计仅包括新增贡献。父层结构和贡献仍需读取和复制，候选对比例不等于耗时降低比例。

## 计算流程

1. rank 0 打开原生描述符并验证头文件，向所有 rank 广播块信息。选择零阶优先分区时使用头文件的每块零阶 CSF 数作截止，再逐块广播占据和耦合。[MPI 输入](rangular_mpi_input.f90) · [分区与通道设置](open_mcp_outputs_mpi.f90)
2. 每块的 bra 列从 1 编号。rank `r` 从列 `r+1` 开始，以进程数为步长遍历，逐列计算从 1 到该列号的 ket 行。对角元总是保留，非对角元有有效贡献时才取得本 rank 的稀疏位置。T 和 $V^{(k)}$ 的筛选和标签规则与串行相同。[分布式角系数](compute_mcp_angular_coefficients_mpi.f90) · [串行角系数规则](../README.md#计算流程)
3. 各 rank 分块写入本地稀疏结构和按标签排序的 T/V 积分组，最后补写积分组目录和头部偏移。无列的 rank 也写出有效分片。各 rank 集体完成后，将暂存分片改名为正式路径。 [本地稀疏记录](../common/angular_columns.f90) · [分片写出](../common/angular_output.f90)

# spin-angular_mpi：并行 MCDHF 角系数

`spin-angular_mpi` 将 Dirac–Coulomb 哈密顿量的角系数和稀疏结构计算分配给多个 MPI 进程。
程序读取 `name_desc.parquet` 和配套的 `name_header.toml`。启用零阶优先分区时，
从头文件的 `[block_info].zero_order_counts` 取得各块的零阶 CSF 数。

rank 0 从 `relatom.toml` 的 `conf` 和 `[spin-angular]` 读取参数并广播。
配置入口和文件选项见[输入方式](../README.md#正式运行与诊断)。
[正式入口](rangular_mpi_main.f90)和[诊断入口](../../../diagnostics/apps/spin-angular/mpi/rangular_mpi_diag_main.f90)共用
[启动与发布过程](angular_mpi_run.f90)，两者均在准备、封口、发布和复核后同步。

各 rank 在配置的临时根目录生成 `mpi_RRR.spin-angular` 分片，rank 0 在标准输出中列出本次配置。
相对临时根路径从启动目录解析。后续 MPI MCDHF 按相同的基组、进程数和临时目录布局读取分片。

[自旋角系数通道说明](../README.md) · [MPI MCDHF](../../mcdhf/mpi/README.md)

[原生 CSF 输入及零阶优先分区](../../../../docs/implemented/design-0001-native-csf-descriptors.md)

`[Spin-angular coefficients]` 汇总各分片的排序计数。`[Output]` 中 `<scratch>/mpi_<rank>.spin-angular` 代表各进程的角文件。[终端阶段与清单](../../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 存储和暂存

各 rank 独立写[分窗 ANG-CSFS](../README.md#存储和暂存)，默认每窗最多 $2^{20}$ 个本地稀疏位置。
`[spin-angular]` 的 `window_power` 在 rank 0 读取后广播，允许整数 1–23。全局 CSC 分片不能用于 MCDHF 或父层导入。
[资源协调](angular_sort_budget_mpi.f90)在进入各 rank 长度不同的 CSF 对循环前完成。
`RELATOM_MEMORY_POLICY=auto` 为默认，`RELATOM_ANGULAR_SORT_MIB` 可限制每进程排序额度。
当前窗无法在额度内完成时停止。若需缩小窗宽，全相互作用模式设置 `reuse = false` 重新建立父层。
[详细报告](../../../../scripts/README.md#内存诊断与部署)的 `resident_csf_B` 表示共享域内一份 CSF 的大小，
不能按 rank 相加。各 rank 在封存和发布之间同步，各自替换正式文件。混合代次须整套重新生成。

## 诊断与基准选项

以下选项和 `RELATOM_MEMORY_REPORT=summary/detail` 使用[独立诊断程序](../README.md#正式运行与诊断) `spin-angular_mpi_diag`，使用相同的单层配置与 MPI 布局。

`--timings`、`--timing-detail` 和 `--presort-records` 与串行版本含义相同；MPI 计时和发射记录按 rank 追加
`.rankRRR.csv` 后缀并写到各 rank 当前目录（绝对路径可集中到一个目录）。`--presort-records` 在原生 LBL
复用中只记录新增配对循环列，元数据携带 `retained_columns`、`initial_position`；检查器核对新列并单独统计
父层保留记录。详见[排序前记录说明](../../../../docs/implemented/design-0037-angular-presort-record-check.md)
和[基准与计时工具](../../../../docs/implemented/design-0038-angular-baseline-and-timing.md)。

## 全相互作用 LBL 复用

分窗复用时，父层和子层使用同一 `[spin-angular]` 中的 `window_power`、`GRASP_ANGULAR_SEGMENT`
和 MPI 进程数。若更改布局或窗宽，设置 `reuse = false` 重新生成。父层分片需用到子层生成结束，预留两代文件共存的空间。
[分窗导入](../common/angular_prefix_reader.f90)逐段校验父层。满窗保留位置、slot 和载荷，
在子层块字典中重编码 LAB。本 rank 还有新列时，未满尾窗与新位置一起稳定排序。
`--timings` 的 `window_prefix_copy`、`window_prefix_tail` 记录复制窗和恢复尾窗各自的贡献条数与用时。
块内累计键数跨过 2,097,151 时，从当窗起使用宽目录。新功能的验证范围见
[证据 0131](../../../../docs/reviews/evidence-0131-angular-windowed-csc.md#9-后续改造与验收)。

使用 RelAtom CSF 4.3.4 起同一次 `rcsfs csfs-split` 输出的相邻层。每层 header 内含 `[lbl]`。请在当前 header 所在目录保留上一层的原名 Parquet 和 TOML。相邻层使用同一组 MPI 临时目录及相同进程数。复用要求 `zero_first = false`。

首层设置 `reuse = false`。完成 AS1 的 `mcdhf_mpi` 后保留临时目录，在 AS2 的单层配置中启用复用。

```toml
conf = "as2"
mpi_tmp = "mpi_tmp"
[spin-angular]
reuse = true
```

设置 `reuse = true` 时，上一层分片全部缺失则重新全算。只有部分分片缺失、进程布局不符、摘要错误或相邻层关系不符时停止。
旧版拆分结果需从原始基组重新拆分，手工追加 `[lbl]` 会破坏 V3 摘要。当前层会替换上一层的分片，须先完成上一层求解。
若需重建分片，设置 `reuse = false`。零阶优先分区禁止复用。不支持断点续写、旧版预制列和跨进程数复用。

[本地校验与合并](angular_parent_input.f90) 使用 [描述符读取库](../../../../rust/src/lbl_header.rs) 在各层共同的轨道表中核对实际 CSF 前缀。每个 rank 保留前缀的列界和稀疏位置，只计算新增列。完整父窗的载荷直接复制，必要时将尾窗与新增贡献合并排序。新对称块走全算。日志中各块、各 rank 的 `reused_pairs` 和 `regular_pair_visits` 分别统计跳过和常规访问的候选对。排序统计仅包括新增贡献。父层结构和贡献仍需读取和复制，候选对比例不等于耗时降低比例。

## 计算流程

1. rank 0 打开原生描述符并验证头文件，向所有 rank 广播块信息。选择零阶优先分区时使用头文件的每块零阶 CSF 数作截止，再逐块广播占据和耦合。[MPI 输入](rangular_mpi_input.f90) · [分区与通道设置](open_mcp_outputs_mpi.f90)
2. 每块的 bra 列从 1 编号。rank `r` 从列 `r+1` 开始，以进程数为步长遍历，逐列计算从 1 到该列号的 ket 行。对角元总是保留，非对角元有有效贡献时才取得本 rank 的稀疏位置。T 和 $V^{(k)}$ 的筛选和标签规则与串行相同。[分布式角系数](angular_mpi_block.f90) · [串行角系数规则](../README.md#计算流程)
3. 各 rank 分块写入本地稀疏结构和按标签排序的 T/V 积分组，最后补写积分组目录和头部偏移。无列的 rank 也写出有效分片。各 rank 集体完成后，将暂存分片改名为正式路径。 [本地稀疏记录](../common/angular_column_storage.f90) · [分片写出](../common/angular_file_output.f90)

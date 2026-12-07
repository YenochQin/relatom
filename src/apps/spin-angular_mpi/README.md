# spin-angular_mpi：并行 MCDHF 角系数

`spin-angular_mpi` 将 Dirac–Coulomb 哈密顿量的角系数和稀疏结构计算分配给多个 MPI 进程。
程序读取 `name_desc.parquet` 和配套的 `name_header.toml`。启用零阶优先分区时，
从头文件的 `[block_info].zero_order_counts` 取得各块的零阶 CSF 数。

各 rank 在配置的临时根目录生成 `RRR/mpi_RRR.spin-angular-index` 分片，rank 0 在启动目录写入 `name.rangular.log`。
相对临时根路径从启动目录解析。后续 MPI MCDHF 按相同的基组、进程数和临时目录布局读取分片。

[自旋角系数通道说明](../spin-angular/README.md) · [MPI MCDHF](../mcdhf_mpi/README.md)

[原生 CSF 输入及零阶优先分区](../../../docs/implemented/design-0001-native-csf-descriptors.md)

[格式、预算与诊断选项](../../../docs/implemented/design-0020-rmcdhf-mcp-io.md)

## 计算流程

1. rank 0 打开原生描述符并验证头文件，向所有 rank 广播块信息。选择零阶优先分区时使用头文件的每块零阶 CSF 数作截止，再逐块广播占据和耦合。[MPI 输入](../spin-angular_mpi/rangular_mpi_input.f90) · [分区与通道设置](../spin-angular_mpi/open_mcp_outputs_mpi.f90)
2. 每块的 bra 列从 1 编号。rank `r` 从列 `r+1` 开始，以进程数为步长遍历，逐列计算从 1 到该列号的 ket 行。对角元总是保留，非对角元有有效贡献时才取得本 rank 的稀疏位置。T 和 $V^{(k)}$ 的筛选和标签规则与串行相同。[分布式角系数](compute_mcp_angular_coefficients_mpi.f90) · [串行角系数规则](../spin-angular/README.md#计算流程)
3. 各 rank 分块写入本地稀疏结构和按标签排序的 T/V 积分组，最后补写积分组目录和头部偏移。无列的 rank 也写出有效分片。各 rank 集体完成后，将暂存分片改名为正式路径。 [本地稀疏记录](write_mcp_sparsity.f90) · [分片写出](../../lib/mpi/mpi_indexed_mcp.f90)

## MPI MCP 分片格式

分片使用无格式流，起始标识为 `GMCPIDX1`，完成尾标为 `MCPDONE1`。头包含基组 SHA-256、rank 与进程数以及同一生成批次号。块目录保存各块大小和截止位置、紧凑列界及行号数据的位置。通道目录给出积分组范围，每组目录项记录负载的字节位置、长度、积分标签和贡献数。

每条贡献按 CSF 列、rank 本地稀疏位置和系数的顺序写入，字段分别为 32 位整数、32 位整数和 64 位实数。列号是块内全局编号，稀疏位置只在该 rank、该块内有效。生成时用通道编号 30、31 和 `32+k` 区分临时记录，正式分片把各通道写入同一文件。 [带目录格式详述](../../../docs/implemented/design-0020-rmcdhf-mcp-io.md#带目录格式第-1-版)

## 逐文件计算与数据流程

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`configure_debug_output.f90`](../spin-angular_mpi/configure_debug_output.f90) | 清零角系数诊断标志，随后直接返回。 |
| [`configure_debug_output_mpi.f90`](../spin-angular_mpi/configure_debug_output_mpi.f90) | 由 rank 0 初始化诊断标志，再广播到所有 rank。 |
| [`rangular_mpi_input.f90`](../spin-angular_mpi/rangular_mpi_input.f90) | 解析描述符路径及计时前缀，在 rank 0 打开并核查头文件。先同步输入状态，再广播块标签、计数及各块完整的 CSF 数组。各 rank 分别记录计时。 |
| [`rangular_mpi_main.f90`](../spin-angular_mpi/rangular_mpi_main.f90) | 建立 MPI 和各 rank 工作目录，集体读取基组头和分区设置。每块分配并广播 CSF 数组，再生成各 rank 的自旋角系数文件，rank 0 记录启动目录中的日志。 |
| [`read_calculation_options.f90`](../spin-angular_mpi/read_calculation_options.f90) | 设置全相互作用或一阶限制。启用限制时从描述符 `[block_info].zero_order_counts` 取得各块截止位置并返回验证状态。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`compute_mcp_angular_coefficients_mpi.f90`](../spin-angular_mpi/compute_mcp_angular_coefficients_mpi.f90) | 以 MPI 进程数为步长分配矩阵列，计算本 rank 的一电子和二电子角系数，筛除小项并确定稀疏位置。排序本 rank 的 T/V 贡献并写入对应的自旋角系数通道。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`connect_mcp_files.f90`](../spin-angular_mpi/connect_mcp_files.f90) | 从轨道的最大 `2j` 确定 V 通道数并分配临时通道单元。 |
| [`open_mcp_outputs_mpi.f90`](../spin-angular_mpi/open_mcp_outputs_mpi.f90) | rank 0 读入零阶分区并集体确认成功，向所有 rank 广播限制标志及各块截止位置，再初始化本 rank 的目录分片。 |
| [`open_temporary_mcp_channels.f90`](../spin-angular_mpi/open_temporary_mcp_channels.f90) | 用含 rank 的前缀和通道号生成临时路径。每块打开全部临时通道，在首条记录写入块号。 |
| [`sort_mcp_coefficients.f90`](../spin-angular_mpi/sort_mcp_coefficients.f90) | 从临时文件读取轨道标签、系数、CSF 列和矩阵位置，对标签执行堆排序且同步移动关联字段。将相同积分标签归组后写出贡献数与记录。 |
| [`rangular_input_summary.f90`](../../lib/spin-angular_support/rangular_input_summary.f90) | 用日期时间和块、CSF、轨道计数生成摘要，记录角积分的相互作用限制与相关设置。 |
| [`write_mcp_sparsity.f90`](../spin-angular_mpi/write_mcp_sparsity.f90) | 从本块列号及稀疏位置重建每列的结束偏移，将紧凑列界和行索引写入分片，并调用稀疏统计。 |
| [`write_mcp_sparsity_summary_mpi.f90`](../spin-angular_mpi/write_mcp_sparsity_summary_mpi.f90) | 将各 rank 的非零项计数求和到 rank 0，由其报告总计数和下三角容量。详细模式额外写调试计数及未完成提示。 |

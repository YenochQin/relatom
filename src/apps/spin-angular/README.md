# spin-angular：MCDHF 角系数

`spin-angular` 按对称性块生成 Dirac–Coulomb 哈密顿量的一电子和二电子角系数及稀疏矩阵结构。
MCDHF 在优化轨道时将这些系数与径向积分结合，组装哈密顿量。

程序读取 `name_desc.parquet` 和配套的 `name_header.toml`。`spin-angular.30` 保存矩阵结构，
`spin-angular.31` 保存一电子角系数，`spin-angular.32` 起的通道保存各阶二电子角系数，
`name.rangular.log` 记录运行选项。后续串行 MCDHF 使用同一基组和生成的自旋角系数文件。

[串行 MCDHF](../mcdhf/README.md) · [MPI 版本](../spin-angular_mpi/README.md)

[角系数计算流程](../../../docs/implemented/design-0017-rangular-flow-and-state.md) · [原生 CSF 输入](../../../docs/implemented/design-0001-native-csf-descriptors.md)

串行和 MPI 版的 Makefile 从 `GRASP` 指定的 Suite 构建目录或安装前缀读取模块和归档。用 `FC` 或 `FC_MPI` 指定编译器，用 `LAPACK_LIBS` 指定 LP64 BLAS/LAPACK 链接参数。[Make 构建规则](../../lib/spin-angular_support/legacy-rangular.mk)

## 计算流程

1. 读 V3 描述符头和交互设置，保留原对称性块及块内 CSF 顺序。按块安装占据、单壳层态与累计耦合编码。[程序入口](../spin-angular/rangular_main.f90) · [描述符与选项](../spin-angular/rangular_input.f90)
2. 每块按 bra 列遍历从 1 到该列号的 ket 行。对角元总是占用一个稀疏位置，非对角元在首条保留贡献出现时取得位置。T 表示非对角的一电子标量贡献，$V^{(k)}$ 表示多极阶 $k$ 的二电子 Coulomb 贡献。直接单极项由 MCDHF 另行装配。[角系数主循环](../spin-angular/compute_mcp_angular_coefficients.f90) · [MCDHF 矩阵装配](../mcdhf/assemble_hamiltonian_block.f90)
3. T 用排序后的轨道对 $a,b$ 标记积分。V 先分别排序密度对 $(a,c)$ 和 $(b,d)$，再按两对的标签顺序打包。各通道按打包标签堆排序。可选的块内缓存按完整的 CSF 对状态匹配，以原顺序恢复系数并映回当前轨道编号。[通道排序](../spin-angular/sort_mcp_coefficients.f90) · [CSF 对复用](../spin-angular/rangular_reuse.f90)

## 诊断与基准选项

- `--timings NEW_FILE.csv` 写出阶段计时；计时文件必须不存在。加 `--timing-detail` 时在阶段文件中另写
  `storage=detail` 的独占配对内核、暂存和缓存复用片段，仅在诊断构建/运行中使用。
- `--presort-records NEW_FILE.csv` 在排序前直接写出配对循环的原始字段（块、CSF 列/行、通道、原始轨道组合、
  对内序号、系数 64 位位模式），供[独立检查器](../../../scripts/verify_angular_records.py)重建标签和位置并
  核对原序、重复键和位模式。文件必须不存在，默认关闭；格式和约定见
  [排序前发射记录说明](../../../docs/implemented/design-0037-angular-presort-record-check.md)。

## 串行 MCP 格式

各通道使用 Fortran 顺序无格式记录，写入共同的 `MC2` 基组头和交互设置记录。`.30` 在共同头之前另写闭核数、对称块数、最大多极阶、各块大小和标签。共同头包含基组尺寸、通道号、rank 布局和已验证的 V3 描述符 SHA-256。

每个对称块在 `.30` 中写列的累计结束位置及行号。`.31` 存 T，编号 `32+k` 的通道存 $V^{(k)}$。每组写同一积分标签和贡献数，随后写三元组（CSF 列、块内稀疏位置、系数）。每个系数通道的块以 `0, 0` 结束，包括空通道。MCDHF 按标签读取径向积分，并累加同一矩阵元的贡献。 [通道初始化](connect_mcp_files.f90) · [共同头](../../lib/core/serial_mcp_header.f90) · [顺序写出](sort_mcp_coefficients_in_memory.f90)

## 逐文件计算与数据流程

标记为「保留源码」的文件未直接列入本目录的 CMake 目标源清单。

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`configure_debug_output.f90`](../spin-angular/configure_debug_output.f90) | 清零角系数诊断标志，随后直接返回。 |
| [`rangular_input.f90`](../spin-angular/rangular_input.f90) | 解析显式描述符、头文件、计时和复用选项，拒绝与计算输出冲突的路径。通过原生 reader 校验和安装头信息，再按请求索引把一个块的占据、子壳层态与累计耦合装入数组。 |
| [`rangular_main.f90`](../spin-angular/rangular_main.f90) | 解析描述符路径和交互选项，打开自旋角系数输出。逐对称性块分配占据与耦合数组、读入本块并生成 T/V 通道和稀疏结构，最后关闭输入并写计时。 |
| [`read_calculation_options.f90`](../spin-angular/read_calculation_options.f90) | 默认设置保留全部相互作用。选择一阶限制时，交互读取并记录每块的 `ICCUT`。两侧 CSF 均在截止位置之后时只保留对角元。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`compute_mcp_angular_coefficients.f90`](../spin-angular/compute_mcp_angular_coefficients.f90) | 枚举块的 CSF 对并应用分区和系数截止条件。优先在内存中缓冲系数，通道缓冲区扩容失败时把该通道转存到临时文件。 |
| [`rangular_reuse.f90`](../spin-angular/rangular_reuse.f90) | 把一对 CSF 的有序非空轨道、占据、完整子壳层态和累计耦合编码为查询键。完全匹配时映回当前轨道号并恢复原系数序列。未命中调用常规内核，预算不足时停止插入。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`connect_mcp_files.f90`](../spin-angular/connect_mcp_files.f90) | 从轨道的最大 `2j` 确定 V 通道数。把闭核数、块大小与标签写入结构文件，并在各通道的 `MC2` 公共头写入 rank 布局、基组尺寸、通道号及 V3 描述符 SHA-256。 |
| [`open_mcp_outputs.f90`](../spin-angular/open_mcp_outputs.f90) | 写通道头，读取相互作用选项，将标志和首块截止位置写入各通道后关闭文件。 |
| [`open_temporary_mcp_channels.f90`](../spin-angular/open_temporary_mcp_channels.f90) | 用临时前缀和通道号生成文件路径，在首条记录写入块号。结构通道按块打开，系数通道在相应缓冲区转存时打开。 |
| [`rangular_profile.f90`](../../lib/spin-angular_support/rangular_profile.f90) | 用 `system_clock` 对输入、内存分配、内核、排序等阶段计时，在启用时写阶段、块号、通道、记录数和存储路径类型。 |
| [`sort_mcp_coefficients.f90`](../spin-angular/sort_mcp_coefficients.f90) | 从临时文件读取轨道标签、系数、CSF 列和矩阵位置，对标签执行堆排序且同步移动关联字段。将相同积分标签归组后写出贡献数与记录。 |
| [`sort_mcp_coefficients_in_memory.f90`](../spin-angular/sort_mcp_coefficients_in_memory.f90) | 在已有通道数组中按打包积分标签堆排序，保持列号、稀疏位置与系数的对应关系，随后按组写出自旋角系数贡献。 |
| [`try_allocate_sort_buffers.f90`](../spin-angular/try_allocate_sort_buffers.f90) | 尝试同时分配标签、列号、矩阵位置及系数的排序缓冲。分配失败时释放部分已分配的数组，并通过状态让上层采用磁盘路径。 |
| [`rangular_input_summary.f90`](../../lib/spin-angular_support/rangular_input_summary.f90) | 用日期时间和块、CSF、轨道计数生成摘要，记录角积分的相互作用限制与相关设置。 |
| [`write_mcp_sparsity.f90`](../spin-angular/write_mcp_sparsity.f90) | 从临时记录重建每列的累计结束位置，将列界与行号写入结构通道，再通过回调报告稀疏统计。 |
| [`write_mcp_sparsity_summary.f90`](../spin-angular/write_mcp_sparsity_summary.f90) | 读取本块已有的非零项计数，输出相对下三角容量 $N(N+1)/2$ 的比例信息。打开详细调试时额外重复计数并输出未完成详细诊断的提示。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |

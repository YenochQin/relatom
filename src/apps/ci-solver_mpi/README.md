# ci-solver_mpi：并行相对论组态相互作用

`ci-solver_mpi` 在固定的径向轨道上求解相对论组态相互作用，将哈密顿量组装和稀疏矩阵与向量的乘积
分配给多个 MPI 进程。

新算例读取 `nucleus.nml`、`name_desc.parquet`、`name_header.toml` 和 `name.wfn`。
启用零阶优先分区时从头文件读取 `[block_info].zero_order_counts`。
程序在永久 I/O 目录写出混合系数 `name.cimix` 和摘要 `name.cisum`。rank 0 在自己的工作目录写出日志
`name.ci-solver.log`，各 rank 在各自工作目录写出 `name.rci.rankNNN.restart` 续算文件。

[串行版本与可选修正](../ci-solver/README.md) · [原生 CSF 输入及零阶优先分区](../../../docs/implemented/design-0001-native-csf-descriptors.md)

MPI 构建选用 `mpi_module`，旧 Makefile 通过 `FC_MPI` 编译和链接。[RCI 构建说明](../ci-solver/README.md#构建)

[统一 Davidson 配置](../../lib/davidson_eigensolver/readme.md#生产配置)适用于串行和 MPI。
直接求解与冷初猜的阶数上限均为 2000。默认额外子空间列数为 80，
`RELATOM_DAVIDSON_PROFILE=compact` 将额外列数设为 40。每根基础预算为 200。
最高可选根号为块阶数与 2000 中的较小值。参见 [Zn I 奇宇称 AS2 对照](../../../docs/reviews/evidence-0053-zn-i-as2-ci-rediagonalization.md)。

各 rank 在续算时分别报告读取行数。`[Output]` 用 `<rank>` 表示新写或补写的检查点分片，完整复用时省略该项。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 求解器内存预检

[Plan 0024](../../../docs/plans/plan-0024-adaptive-memory-management.md) 的求解器预检默认只做尺寸校验。
设置 `RELATOM_MEMORY_REPORT=summary` 或 `detail` 可查看以字节计的分阶段估算。
显式设置 `RELATOM_MEMORY_POLICY=auto` 或 `fixed` 时，即使关闭报告，也会在已知安全余量不足时提前停止。
`report` 记录建议并沿用原执行路径。未知余量不触发内存拒绝，尺寸非法或溢出在所有模式下都会失败。
先核算 CSF、装配和重启行缓冲。确定当前块的实际存储方式后，再检查矩阵和求解工作区。
直接求解覆盖最低至最高请求根，Davidson 覆盖第一根至最高请求根。程序保持现有存储分支和重启文件语义。
各 rank 的策略和报告级别须一致。根进程承担完整 Davidson 子空间，工作进程保留结果工作区。
`private_peak_B` 是本进程各阶段新增量的最大值。`shared_B` 在共享域内只计一次。
`deficit_B` 为全作业已知的最大单项缺口，不可跨 rank 相加。

[内存诊断与部署](../../../scripts/README.md#内存诊断与部署)说明如何离线分析标准错误。
`ci_assembly` 与求解分支分别记录，阶段峰值不可相加。

## 计算流程

1. MPI 初始化后，集体打开描述符块和各 rank 的本地 `.rci.rankNNN.restart`。rank 0 读取目标根和物理选项。零阶优先选项从描述符头取各块截止位置。[入口](../ci-solver_mpi/rci_mpi_main.f90) · [分区选项](../ci-solver_mpi/read_ci_options.f90)
2. 各 rank 分担预制的 Slater 与 Breit 积分，再合并径向表。分块加载 CSF 后，各 rank 组装负责的稀疏行，并归约对角和以确定共同的能量位移。[Slater 表归约](../ci-solver_mpi/tabulate_slater_integrals_mpi.f90) · [块组装](../ci-solver_mpi/assemble_hamiltonian_block.f90) · [能量位移](../ci-solver_mpi/assemble_ci_matrix_from_restart.f90)
3. [MPI Davidson](../../lib/mpi/mpi_davidson.f90) 由 rank 0 生成初猜、推进迭代和判定收敛。各 rank 接收同一批列，计算本地乘积并归约。所选能级及本征向量最终由 rank 0 写入共享混合文件。[矩阵乘子程序](../ci-solver_mpi/multiply_sparse_hamiltonian.f90) · [求根及写出](../ci-solver_mpi/solve_hamiltonian_blocks.f90)

阶数不超过 2000 时由 rank 0 直接求解并分发结果。迭代路径沿用稀疏内存、打包稠密内存和磁盘三种存储。磁盘扩展允许多列，内存扩展每次一列。每次从磁盘重算均定位到对应块，校验分片身份、行长、下标和对角项。成功后按请求根序提取系数，依主导分量定相，再按原顺序恢复闭壳层 Breit 位移。失败时退出求解，保留可恢复的矩阵行。

设 `RELATOM_DAVIDSON_CHECKS=1` 开启[批次、基和缓存检查](../../lib/davidson_eigensolver/readme.md#mpi-诊断)。诊断会增加矩阵乘法和读盘量。`Davidson verified` 是对最终向量重新施加平移算子的检查，`2048` 表示达到迭代上限。

## 续算文件定位

在标准输出中搜索 `BEGIN CI block` 和 `END CI block` 可定位每块的起止位置。rank 0 在块开始时列出块号与总块数、
J/宇称、CSF 数及选根数。`assembly complete` 仅表示矩阵组装完成，`END CI block` 在该块的能级和 QED 处理结束后输出。

冷启动或 rank 0 需要补算时，只有 rank 0 报告矩阵组装进度。续算时若 rank 0 已读全当前块，仍有缺行的各个 rank
分别报告当前处理的全局 CSF 编号，例如 `Hamiltonian block 5: CSF 463445/810146 (rank 4)`。
分母是该块的 CSF 总数。所有 rank 完成组装后，rank 0 输出 `assembly complete`。

续算文件采用非格式化 Stream 访问。[扫描器](../../lib/ci-solver_common/rci_restart_records.f90)按本地行顺序检查完整记录，只有文件恰好结束于块头或行的边界时才允许补写。新写块或扫描已有块时，[记录当前块头的 64 位文件位置](../../lib/ci-solver_common/rci_matrix_file_position.f90)。初猜、装载和磁盘乘法用一次 `read(pos=...)` 读取该块头，再按原顺序读到本地块尾。空分片也保留块头，进入下一块时更新位置。

串行与 MPI 共用[矩阵记录检查](../../lib/ci-solver_common/rci_restart_records.f90#L270)和[本地磁盘乘法](../../lib/ci-solver_common/rci_disk_product.f90)。只有恢复扫描可以把缺失的下一条记录视为续写位置。加载已完成块时，记录缺失、长度越界、列号非严格递增、末项非对角、非有限值或非有限闭壳位移都会报错。

已有设置 `RELATOM_MEMORY_REPORT=detail` 还会向标准错误输出 `CI storage`，列出块号、阶数、存储分支、最大本地项数和上限。MPI 由 rank 0 报告分支，上限单位为每个 rank 的元素数。每次磁盘乘法的 `CI disk product` 按进程报告向量数、本地行数、元素数、定位操作及耗时（秒）。`backspaces=0 absolute_seeks=1` 描述每次乘法的 Fortran 定位操作，系统调用次数取决于运行库。`position_header_s` 包含绝对定位与读块头，`read_check_s` 含逐行读取与校验，`local_work_s` 含本地点积、散加和循环开销，`reduction_s` 含归约与等待。逐行计时会引入额外耗时，端到端性能对照应另用默认设置。

冷启动在同目录暂存和回读，关闭并核对长度后替换旧分片。续算只接受完整记录边界。文件以 8 字节 ASCII 签名 `RCI-DIST` 开头，随后为基组摘要、维数、自能截止和运行标识。逻辑量用 int32 的 0/1 表示，全文件无 Fortran 首尾长度标记。块头占 16 字节。每行依次保存项数 k、闭壳 Breit 位移、k 个值和 k 个列号，共 12 + 12k 字节。串行和 MPI 文件不能互换，单进程 MPI 仍使用 `RCI-DIST`。旧版分片不可续算，请保留原件并在新目录冷算。重新构建包含新头摘要逻辑的 Rust 静态库后再启用跨轮复用，准备器也须同步更新。[格式与版本](../../../docs/implemented/design-0034-cache-restart-mcp-names.md)

## 逐文件计算与数据流程

以 Suite `72eaa7b0` 为基线，按当前工作树中的应用源码和 CMake 清单核对。

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`configure_ci_debug_output.f90`](../../lib/ci-solver_common/configure_ci_debug_output.f90) | 为 CI 初始化诊断标志，包括角向输出和调试路径的开关。主流程以这些标志控制后续记录。 |
| [`connect_ci_restart_file.f90`](../ci-solver_mpi/connect_ci_restart_file.f90) | 按 rank 打开分片。续算时核对 `RCI-DIST` 签名、基组摘要、共同运行标识和自能截止。 |
| [`rci_mpi_main.f90`](../ci-solver_mpi/rci_mpi_main.f90) | 初始化各 rank 的永久输入和临时目录，广播设置、打开分块描述符及本地续算流。并行生成径向积分表后进入分块求解，由 rank 0 写共享报告。 |
| [`read_ci_mixing_coefficients_mpi.f90`](../ci-solver_mpi/read_ci_mixing_coefficients_mpi.f90) | rank 0 交互取得目标根编号，广播根数、最大根号及选择列表。各 rank 由相同块维数计算本征向量布局，rank 0 写混合头。 |
| [`read_ci_options.f90`](../ci-solver_mpi/read_ci_options.f90) | rank 0 读取非默认速度以及各物理修正选项并广播。若启用零阶优先分区，从描述符头取得每块截止。读取核和径向数据后写本地续算设置。 |
| [`read_ci_restart.f90`](../ci-solver_mpi/read_ci_restart.f90) | 恢复核模型、物理修正、径向网格与轨道记录，对照当前基组的电子、轨道和分块计数，并重建径向差分权重。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`accumulate_closed_shell_breit.f90`](../../lib/ci-solver_common/accumulate_closed_shell_breit.f90) | 对闭壳层轨道对枚举由角选择允许的张量／径向阶，通过共享 Breit 权重公式形成直接和交换系数，再以带符号的类型码登记闭核贡献。 |
| [`assemble_ci_matrix.f90`](../ci-solver_mpi/assemble_ci_matrix.f90) | 先检查块大小、变分截止和 rank 布局，扫描已写入的矩阵行并恢复对角和、非零计数与闭核 Breit 位移。从第一条缺行开始继续调用矩阵组装器。 |
| [`assemble_ci_matrix_from_restart.f90`](../ci-solver_mpi/assemble_ci_matrix_from_restart.f90) | 在新矩阵路径把积分计数归约给 rank 0，对每 rank 存储项数取最大值。对角能量求和后除以全块 CSF 数，加上广播的闭核 Breit 位移作为块能量偏移。 |
| [`assemble_hamiltonian_block.f90`](../ci-solver_mpi/assemble_hamiltonian_block.f90) | 遍历负责的下三角 CSF 行。把 Dirac–Coulomb 角系数与一体、Slater 径向积分相乘，按选项叠加 Breit、质量位移、真空极化和轨道自能，并筛选小非对角元。逐行写稀疏值、列号及闭核能量偏移。 |
| [`collect_breit_angular_coefficient.f90`](../../lib/ci-solver_common/collect_breit_angular_coefficient.f90) | 应用 Breit 系数阈值后按需扩容，将左、右轨道四元组、径向阶、积分类型和系数存入矩阵组装缓冲区。 |
| [`diagonalize_hamiltonian_block.f90`](../ci-solver_mpi/diagonalize_hamiltonian_block.f90) | 读取块的对角和稀疏记录并减去平均能量。根据矩阵大小与存储，选择 LAPACK `DSPEVX` 的打包直接求解，或以主子空间初猜和矩阵乘回调驱动 Davidson 迭代，再保存所选根。 |
| [`ci_restart_rows.f90`](ci_restart_rows.f90) | 统一校验块头和磁盘记录，读错时由 MPI 作业整体退出。 |
| [`initialize_dense_eigenvectors.f90`](../ci-solver_mpi/initialize_dense_eigenvectors.f90) | 从已打包矩阵提取小主子矩阵，调用 `DSPEVX` 求低端根，按原 CSF 下标回填为全维 Davidson 初猜列。 |
| [`initialize_sparse_eigenvectors.f90`](../ci-solver_mpi/initialize_sparse_eigenvectors.f90) | 从稀疏行中收集限定子空间内的条目，组装并求解打包主子矩阵，然后把本征向量嵌回大块工作区。 |
| [`multiply_restart_hamiltonian.f90`](../ci-solver_mpi/multiply_restart_hamiltonian.f90) | 逐批从 `.rci.rankNNN.restart` 读取稀疏元素并对输入试向量执行点积与散加，恢复对称矩阵的两侧贡献，按求解模式处理对角项。 |
| [`multiply_sparse_hamiltonian.f90`](../ci-solver_mpi/multiply_sparse_hamiltonian.f90) | 在本 rank 的稀疏列上执行对称散加与点积并处理本地对角元，随后对全部试向量的乘积作 MPI 求和。 |
| [`satisfies_breit_group1_triangle.f90`](../../lib/ci-solver_common/satisfies_breit_group1_triangle.f90) | 依据四个轨道的 $l,j$ 检验第 1 组横向积分允许的三角及宇称组合，作为制表筛选。 |
| [`satisfies_breit_group2_triangle.f90`](../../lib/ci-solver_common/satisfies_breit_group2_triangle.f90) | 对第二组横向 Breit 算符使用对应的 $l,j$ 和径向阶三角选择，过滤禁止预制的轨道组合。 |
| [`satisfies_coulomb_triangle.f90`](../../lib/ci-solver_common/satisfies_coulomb_triangle.f90) | 对构成 Slater 项的两个轨道对执行角动量三角和宇称条件检查，决定是否枚举该多极阶。 |
| [`solve_hamiltonian_blocks.f90`](../ci-solver_mpi/solve_hamiltonian_blocks.f90) | 各 rank 集体取当前 CSF 块，生成各自的矩阵行并汇总块能量，进入分布式矩阵乘或打包直接对角化路径。rank 0 写混合、能级及选配自能结果。 |

### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`breit_radial_integral.f90`](../../lib/ci-solver_common/breit_radial_integral.f90) | 按 Breit 类型确定两侧选用的大、小分量、交换轨道顺序和阶次，调用对应的横向径向求积构成四轨道积分。 |
| [`breit_radial_integral_1.f90`](../../lib/ci-solver_common/breit_radial_integral_1.f90) | 按轨道四元组打包键，在 `first_breit_integral_group_offsets` 给出的阶次区间做二分查找，返回预制的第 1 类积分。 |
| [`breit_radial_integral_2.f90`](../../lib/ci-solver_common/breit_radial_integral_2.f90) | 在第 2 类 Breit 表的指定多极阶区间二分查找轨道四元组，检查索引匹配后返回已制表积分。 |
| [`breit_radial_integral_3.f90`](../../lib/ci-solver_common/breit_radial_integral_3.f90) | 以径向阶和四个轨道打包第 3 类键。命中读取第 3 类表，缺项调用对应 Breit 内核并按序插入。 |
| [`breit_radial_integral_4.f90`](../../lib/ci-solver_common/breit_radial_integral_4.f90) | 查找包含径向阶的第 4 类轨道键，未命中时计算第 4 类径向积分并保存到有序缓存。 |
| [`breit_radial_integral_5.f90`](../../lib/ci-solver_common/breit_radial_integral_5.f90) | 对第 5 类实现独立的有序查找与按需计算。插入记录时同步移动索引和值。 |
| [`breit_radial_integral_6.f90`](../../lib/ci-solver_common/breit_radial_integral_6.f90) | 打包第 6 类径向阶和轨道键，二分查表，缺项计算后在第 6 类的索引与数值数组中有序保存。 |
| [`build_breit_bessel_kernels.f90`](../../lib/ci-solver_common/build_breit_bessel_kernels.f90) | 对频率缩放后的径向参数，按量级用级数或递推生成球 Bessel／Neumann 核，并保存供横向积分复用的缩放值。 |
| [`build_fourth_order_vacuum_polarization.f90`](../../lib/ci-solver_common/build_fourth_order_vacuum_polarization.f90) | 计算点核四阶势，对需处理的有限核部分用 Fullerton–Rinker $L_n$ 核和核电荷密度做径向积分，将四阶势累加到二阶势。 |
| [`build_nuclear_charge_distribution.f90`](../../lib/ci-solver_common/build_nuclear_charge_distribution.f90) | 由半密度半径和扩散参数形成 Fermi 核密度，用交替指数级数求归一化并在径向网格上制表。 |
| [`build_second_order_vacuum_polarization.f90`](../../lib/ci-solver_common/build_second_order_vacuum_polarization.f90) | 用 Fullerton–Rinker $K_n$ 核构造点核表达式。对有限核用径向求积卷积核密度，返回二阶势表。 |
| [`build_vacuum_polarization.f90`](../../lib/ci-solver_common/build_vacuum_polarization.f90) | 将核电荷密度乘 $r\,dr/dt$ 后用于有限核积分，二阶与四阶势的和保存在径向工作区 B。 |
| [`calculate_vacuum_polarization_integral.f90`](../../lib/ci-solver_common/calculate_vacuum_polarization_integral.f90) | 对规范化的一体轨道对查真空极化积分缓存。缺项时调用径向势积分，再按序保存键与值。 |
| [`calculate_vinti_integral.f90`](../../lib/ci-solver_common/calculate_vinti_integral.f90) | 将 Vinti 轨道对映射到保留方向的键，二分查有序表，首次访问时计算并缓存对应的 SMS 径向积分。 |
| [`coulomb_radial_integral.f90`](../../lib/ci-solver_common/coulomb_radial_integral.f90) | 用 Hartree 内积分与两对轨道的径向乘积求 Breit 所需的 Coulomb 型积分。频率选择 0 用静态核，1 和 2 用各自轨道对的 Bessel／Neumann 核。 |
| [`evaluate_breit_hartree_z.f90`](../../lib/ci-solver_common/evaluate_breit_hartree_z.f90) | 逐区间积分带 $(s/r)^k$ 权重的径向源，累积从原点至当前点的 Hartree $Z$ 函数，写回供外积分使用的径向工作数组。 |
| [`fullerton_rinker_k_function.f90`](../../lib/ci-solver_common/fullerton_rinker_k_function.f90) | 按输入 $x$ 的区间选择小参数解析表达或较大参数的逼近，返回二阶真空极化求积需要的 $K_n(x)$。 |
| [`fullerton_rinker_l_function.f90`](../../lib/ci-solver_common/fullerton_rinker_l_function.f90) | 在不同 $x$ 区间使用 Fullerton–Rinker 的解析级数或衰减逼近，返回四阶势需要的 $L_n(x)$。 |
| [`hydrogenic_self_energy_factor.f90`](../../lib/ci-solver_common/hydrogenic_self_energy_factor.f90) | 低主量子数用 Mohr 表。较高 $n$ 的指定 $\kappa$ 借用 $n=2$ 的 Mohr 项，其他轨道进入 Klarsfeld–Maquet 近似。 |
| [`kinetic_energy_integral.f90`](../../lib/ci-solver_common/kinetic_energy_integral.f90) | 查找当前轨道对的质量位移动能积分。未命中时求当前径向轨道的动能矩阵元并插入有序表。 |
| [`klarsfeld_maquet_self_energy_factor.f90`](../../lib/ci-solver_common/klarsfeld_maquet_self_energy_factor.f90) | 由 $n,\kappa$ 查 Bethe 对数并求 $Z\alpha$ 下的近似展开项，组合成氢样自能因子。 |
| [`lookup_breit_radial_integral.f90`](../../lib/ci-solver_common/lookup_breit_radial_integral.f90) | 按积分类型与多极阶准备对应的 Bessel／Neumann 核，以轨道对和相邻阶次生成核缓存键，再将径向分量组合传给横向积分内核。 |
| [`lookup_slater_integral.f90`](../../lib/ci-solver_common/lookup_slater_integral.f90) | 将两轨道对归一到规范次序，用多极阶偏移限定二分区间，从预制 Slater 表中读取对应径向积分。 |
| [`mohr_self_energy_factor.f90`](../../lib/ci-solver_common/mohr_self_energy_factor.f90) | 按 $n$ 和 $\kappa$ 选取 Mohr 表的序列，以核电荷为自变量作 Aitken 插值得到无量纲因子。 |
| [`one_electron_integral.f90`](../../lib/ci-solver_common/one_electron_integral.f90) | 把一体轨道对归一化并打包为有序键，命中返回缓存。缺项时计算 Dirac–Coulomb 一体积分并插入，必要时扩充表容量。 |
| [`prepare_correction_integral_tables.f90`](../../lib/ci-solver_common/prepare_correction_integral_tables.f90) | 初始化各类积分的计数与首次查找标志，由核质量得到反质量因子。启用真空极化时先制备核密度和相应势数组。 |
| [`radial_density_ratio.f90`](../../lib/ci-solver_common/radial_density_ratio.f90) | 为同一 $n,\kappa$ 计算氢样参考轨道，在选定近核积分范围内分别累计数值及氢样轨道的 $P^2+Q^2$，返回两积分之比供自能缩放。 |
| [`tabulate_breit_integrals_1.f90`](../../lib/ci-solver_common/tabulate_breit_integrals_1.f90) | 在第一类 Breit 角选择下按多极阶枚举轨道组合，建立各阶偏移并填入打包键和第 1 类径向积分值。 |
| [`tabulate_breit_integrals_1_mpi.f90`](../ci-solver_mpi/tabulate_breit_integrals_1_mpi.f90) | 分担第 1 类 Breit 积分表计算，MPI 全归约合并分派的打包键与实数结果。 |
| [`tabulate_breit_integrals_2.f90`](../../lib/ci-solver_common/tabulate_breit_integrals_2.f90) | 针对第二类 Breit 角选择生成各阶的轨道四元组，调用径向内核并保存到第二组积分值和索引表。 |
| [`tabulate_breit_integrals_2_mpi.f90`](../ci-solver_mpi/tabulate_breit_integrals_2_mpi.f90) | 分担第 2 类 Breit 积分表计算，MPI 全归约合并分派的打包键与实数结果。 |
| [`tabulate_self_energy_integrals.f90`](../ci-solver_mpi/tabulate_self_energy_integrals.f90) | 由 rank 0 选择主量子数截止并广播，各 rank 调用[共用自能制表](../../lib/ci-solver_common/self_energy_integral_tabulation.f90)。超过上限的轨道自能项置零。 |
| [`tabulate_slater_integrals.f90`](../../lib/ci-solver_common/tabulate_slater_integrals.f90) | 按多极阶枚举轨道四元组，用三角与对称条件筛选。先确定每阶的表范围，再以规范打包键保存 Coulomb 径向积分。 |
| [`tabulate_slater_integrals_mpi.f90`](../ci-solver_mpi/tabulate_slater_integrals_mpi.f90) | 调用 Slater 制表例程计算分派的积分值，用 MPI 整数和实数求和合并键及数值数组。 |
| [`transverse_radial_integral.f90`](../../lib/ci-solver_common/transverse_radial_integral.f90) | 对指定的轨道乘积应用频率相关的径向核与 Hartree 内积分，再在有限的重叠网格上完成外积分。内部按参数选择允许的近似路径。 |
| [`vacuum_polarization_integral.f90`](../../lib/ci-solver_common/vacuum_polarization_integral.f90) | 将两轨道的大、小分量乘积与二阶、四阶势相乘并在共同有效径向区间求积，得到一体真空极化矩阵元。 |
| [`vinti_radial_integral.f90`](../../lib/core/vinti_radial_integral.f90) | 由 `core` 提供。差分求径向导数，按两轨道 $\kappa$ 对应的轨道角动量构造 $1/r$ 项，将大、小分量合成 Vinti 被积函数并求积。 |

### 性质与后处理

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`build_qed_self_energy.f90`](../../lib/ci-solver_common/build_qed_self_energy.f90) | 对某个本征态按 CSF 占据乘 $c_i^2$ 得到各轨道的广义占据。同时用实际核电荷及近核密度比构造供态自能估计的轨道修正。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`open_mixing_output_mpi.f90`](../ci-solver_mpi/open_mixing_output_mpi.f90) | 由 rank 0 打开 CI 混合文件。各 rank 共同进入能级选择广播，文件头仅由输出 rank 写入。 |
| [`open_summary_file.f90`](../ci-solver_mpi/open_summary_file.f90) | 打开状态的 `.cisum` 文件并设置共享摘要单元，供选项、矩阵规模和能级结果写出。 |
| [`read_ci_level_selection.f90`](../../lib/ci-solver_common/read_ci_level_selection.f90) | 扫描已求出的每个态的 CSF 系数，用有序插入保留绝对值最大的至多五项，然后将带符号系数与块内 CSF 索引写入总结。 |
| [`rci_restart_records.f90`](../../lib/ci-solver_common/rci_restart_records.f90) | 校验续算身份和物理设置，从各 rank 的首行开始跨步扫描稀疏记录。每条记录的列号严格递增，对角元为最后一项。 |
| [`rci_matrix_reuse.f90`](../../lib/ci-solver_common/rci_matrix_reuse.f90) | 校验已完成源计算的冻结轨道和运行凭证，从匹配的 CSF 对提取已有稀疏矩阵元。 |
| [`write_input_summary.f90`](../ci-solver_mpi/write_input_summary.f90) | 写入 CSF 分块、零阶／一阶截断、核模型、径向网格及启用的哈密顿量修正，记录各块的目标根与轨道参数。 |
| [`rci_level_energies.f90`](../../lib/ci-solver_common/rci_level_energies.f90) | 从块偏移与本征值计算各级总能量，按输出模式追加相邻能级间隔和相对块最低根的能量，并换算单位。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`ci_restart_units.f90`](../../lib/ci-solver_common/ci_restart_units.f90) | 保存当前打开的矩阵续算逻辑单元，供组装、稀疏乘法和对角化按同一文件定位。 |
| [`reduce_sparse_matrix_product.f90`](../../lib/ci-solver_common/reduce_sparse_matrix_product.f90) | 计算一段非对角项的点积 `dot_product(da,db)`，并原地更新另一侧向量 `dc += dconst*da`，累加对称矩阵乘的本地非对角贡献。 |

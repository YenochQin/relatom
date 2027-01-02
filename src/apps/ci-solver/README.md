# ci-solver：相对论组态相互作用

`ci-solver` 默认读取启动目录的 [relatom.toml](../../../manual/config.md)，`-c FILE` 选择其他配置。本页额外的计时、跟踪和逐项核验使用[独立诊断入口](../../diagnostics/README.md) `ci-solver_diag`。

[公共实现](common/) · [串行实现](serial/) · [MPI 实现](mpi/) · [构建入口](CMakeLists.txt)

`ci-solver` 在固定的径向轨道上按对称性块组装相对论哈密顿量，求出选定能级的能量和混合系数。
可选修正包括横向 Breit 相互作用、质量位移、真空极化及自能估计。

程序读取 `nucleus.nml`、`name_desc.parquet`、`name_header.toml` 和轨道优化得到的 `name.wfn`，
写出 `name.cimix`、`name.cisum` 和续算文件 `name.rci.restart`。
标准输出的 `[configurations]` 列出配置文件名及[单层配置](../../../manual/config.md)中的 `conf` 和当前分支可选的 CI 参数。MPI 仅由 rank 0 输出。
`name.cimix` 可用于生成能级表，也可作为原子性质程序的 CI 输入。

在标准输出中搜索 `BEGIN CI block` 和 `END CI block` 可定位每个对称性块。起始行列出块号与总块数、
J/宇称、CSF 数及选根数，结束行在该块的能级和 QED 处理结束后输出。

[能级表程序](../energy-levels/README.md) · [MPI 版本](mpi/README.md)

[统一 Davidson 配置](../../lib/davidson_eigensolver/readme.md#生产配置)适用于串行和 MPI。
直接求解与冷初猜的阶数上限均为 2000。默认额外子空间列数为 80，
`davidson_profile = "compact"` 将额外列数设为 40。每根基础预算为 200。
最高可选根号为块阶数与 2000 中的较小值。参见 [Zn I 奇宇称 AS2 对照](../../../docs/reviews/evidence-0053-zn-i-as2-ci-rediagonalization.md)。

`[configurations]` 汇总已选根，`[Configuration interaction]` 按块报告矩阵和求解状态。完整读取旧检查点时，`[Output]` 不重复列出该检查点。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 构建

[Breit 径向正逆幂缓存](common/breit_radial_powers.f90)按阶交错存放整数幂与其倒数。新建构建的 CMake 变量 `RELATOM_BREIT_POWER_BYTES` 默认每进程 131,072 B。已有构建保留缓存值。只为缺失的第 1、2 组预表按需分配，转入收缩时释放。逆幂命中时直接读列。设为 0 只关闭存储，仍按同一规则现场取倒数。见[实施和验收记录](../../../docs/plans/plan-0043-radial-kernels-and-reciprocals.md#breit-inverse-integration)。

CI 矩阵规则标志已由 3 改为 7。重新构建时须同步使用新版 Rust 静态库和配套 Python 工具。旧检查点、来源矩阵及共同子矩阵需冷启动重建，不得改标。

[有界 Bessel 核缓存](common/breit_kernel_cache.f90)用于独立预表实验。CMake 变量 `RELATOM_BREIT_BESSEL_BYTES` 默认 0。非零时从每进程上限中先扣除同时驻留的正逆幂表及管理开销，余量按完整核分配。不能据此增加正逆幂表额度。两组预表全命中时跳过，内存不足时所有 rank 共同退回原四槽。小容量下可能因频繁覆盖而变慢，见[阶段 7.3 验收](../../../docs/plans/plan-0043-radial-kernels-and-reciprocals.md#stage-7-3)。

常规构建使用 Suite 的 CMake。使用旧 Makefile 时，`GRASP` 指向已有 Suite 静态库的构建目录或安装前缀。编译器 `FC` 和 `FC_MPI` 须与预编译的 Fortran 模块兼容，`LAPACK_LIBS` 指定相同的 LP64 BLAS/LAPACK 链接参数。Makefile 按构建目录的 `modules/` 或安装前缀的 `lib/` 查找模块。库的 `.mod` 更新会重新编译应用和收集器对象。

两种构建方式都先链接 RCI 专用的 Breit 收集器，再链接共享静态库。[串行构建清单](serial/CMakeLists.txt) · [Makefile 共用规则](common/legacy-rci.mk)

## Final 角筛选与旧数据

串行和 MPI 共用 [Final 筛选规则](../../lib/relatom_base/angular_screening.f90)。先检查有限性，中间乘数及求和项只跳过精确的正负零。小量可能被后续因子放大，或参与相消。完成角权重后，发射端、闭壳 MCP、Breit 收集器和 CI 收缩入口按无量纲的 `abs(w) > 1e-12` 保留，等值舍弃。非对角矩阵元收缩后独立按 `abs(H) > 1e-12` Hartree 保留，对角恒留。量子数、分母及递推保护沿用原判断。

**切换构建时用新目录冷启动。** [Plan 0038 N3](../../../docs/plans/plan-0038-ci-isotope-restart.md#n3-identity) 已迁移文件身份。旧 restart、共同子矩阵以及实验组文件不能据已有头部证明使用了 Final。请从原始 CSF、核输入、WFN 和修正配置重建矩阵，关闭 `restart`，不提供 `reuse_matrix`。后续性质计算也需隔离旧角缓存。不能只凭矩阵截断值判断兼容性。

## 求解器内存预检

[自适应内存管理](../../../docs/implemented/design-0048-adaptive-memory-management.md) 的求解器预检默认只做尺寸校验。
在 `ci-solver_diag` 中设置 `RELATOM_MEMORY_REPORT=summary` 或 `detail` 可查看以字节计的分阶段估算。
显式设置 `RELATOM_MEMORY_POLICY=auto` 或 `fixed` 时，即使关闭报告，也会在已知安全余量不足时提前停止。
`report` 记录建议并沿用原执行路径。未知余量不触发内存拒绝，尺寸非法或溢出在所有模式下都会失败。
先核算 CSF、装配和重启行缓冲。确定当前块的实际存储方式后，再检查矩阵和求解工作区。
直接求解覆盖最低至最高请求根，Davidson 覆盖第一根至最高请求根。程序保持现有存储分支和重启文件语义。

[内存诊断与部署](../../../scripts/README.md#内存诊断与部署)说明如何离线分析标准错误。
`ci_assembly` 与求解分支分别记录，阶段峰值不可相加。

## 计算流程

1. 装入固定径向轨道与描述符基组。根据用户选择建立 Dirac–Coulomb 积分表与可选的 Breit、质量位移、真空极化和自能数据。[程序入口](serial/rci_main.f90) · [计算选项](serial/read_ci_options.f90)
2. 对每个对称性块，逐个 CSF 对把角系数乘到相应的一体、二体径向积分上，再累加启用的修正，按阈值保存下三角条目。已有有效的 `.rci.restart` 可以用于恢复已完成的行。[矩阵组装](serial/assemble_hamiltonian_block.f90) · [续算位置恢复](serial/assemble_ci_matrix.f90)
3. 以块平均能量为位移，按矩阵规模和存储选择 `DSPEVX` 或 Davidson 路径。写出选择的根、对称性、块偏移及本征向量。绝对能量由报告中的位移与对应本征值相加。[对角化](serial/diagonalize_hamiltonian_block.f90) · [分块求解与输出](serial/solve_hamiltonian_blocks.f90)

## 续算文件定位

续算文件采用非格式化 Stream 访问。[扫描器](common/rci_restart_records.f90)按本地行顺序检查完整记录，只有文件恰好结束于块头或行的边界时才允许补写。新写块或扫描已有块时，[记录当前块头的 64 位文件位置](common/rci_matrix_file_position.f90)。初猜、装载和磁盘乘法用一次 `read(pos=...)` 读取该块头，再按原顺序读到本地块尾。空分片也保留块头，进入下一块时更新位置。

串行与 MPI 共用[矩阵记录检查](common/rci_restart_records.f90#L272)和[本地磁盘乘法](common/rci_disk_product.f90)。只有恢复扫描可以把缺失的下一条记录视为续写位置。加载已完成块时，记录缺失、长度越界、列号非严格递增、末项非对角、非有限值或非有限闭壳位移都会报错。

已有在 `ci-solver_diag` 中设置 `RELATOM_MEMORY_REPORT=detail` 还会向标准错误输出 `CI storage`，列出块号、阶数、存储分支、最大本地项数和上限。串行上限单位为存储字数，不能直接与元素数比较。每次磁盘乘法的 `CI disk product` 按进程报告向量数、本地行数、元素数、定位操作及耗时（秒）。`backspaces=0 absolute_seeks=1` 描述每次乘法的 Fortran 定位操作，系统调用次数取决于运行库。`position_header_s` 包含绝对定位与读块头，`read_check_s` 含逐行读取与校验，`local_work_s` 含本地点积、散加和循环开销，`reduction_s` 含归约与等待。逐行计时会引入额外耗时，端到端性能对照应另用默认设置。

冷启动在同目录暂存和回读，关闭并核对长度后替换旧分片。续算只接受完整记录边界。文件以 8 字节 ASCII 签名 `RCI-SER3` 开头，随后为基组摘要、维数、自能截止、运行标识和 48 B 的 Final 角与矩阵规则身份。逻辑量用 int32 的 0/1 表示，全文件无 Fortran 首尾长度标记。块头占 16 字节。每行依次保存项数 k、闭壳 Breit 位移、k 个值和 k 个列号，共 12 + 12k 字节。串行和 MPI 文件不能互换，单进程 MPI 仍使用 `RCI-MPI3`。旧版分片不可续算，请保留原件并在新目录冷算。重新构建包含新头摘要逻辑的 Rust 静态库后再启用跨轮复用，准备器也须同步更新。[格式与版本](../../../docs/implemented/design-0034-cache-restart-mcp-names.md)

## 逐文件计算与数据流程

以 Suite `72eaa7b0` 为基线，按当前工作树中的应用源码和 CMake 清单核对。

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`ci_profile.f90`](../../diagnostics/apps/ci-solver/common/ci_profile.f90) | 独立诊断程序记录矩阵存储、续算和磁盘乘法信息。 |
| [`connect_ci_restart_file.f90`](serial/connect_ci_restart_file.f90) | 冷启动时创建 `.rci.restart`。续算时校验 `RCI-SER3` 签名、数值身份与基组摘要，并恢复保存的自能截止。 |
| [`load_csf_basis_data.f90`](serial/load_csf_basis_data.f90) | 调用 `open_csf_blocks` 安装描述符头及块标签，准备按对称性块装入 CSF。矩阵求解循环访问各块。 |
| [`rci_main.f90`](serial/rci_main.f90) | 读取运行模式与状态，打开基组、续算、混合及摘要文件，制备 Slater 与可选 Breit 积分表，再按对称性块求本征对。 |
| [`read_ci_mixing_coefficients.f90`](serial/read_ci_mixing_coefficients.f90) | 按块读取目标根编号，计算每块请求根数、最大根号、根到块的映射和向量总大小，供混合流写入器建立块目录。 |
| [`read_ci_options.f90`](serial/read_ci_options.f90) | 读取核质量和电荷以及配置指定的零阶分区、Breit、质量位移、真空极化和自能选项。生成网格与核势并读取径向波函数，再把计算设置写入续算文件头。 |
| [`read_ci_restart.f90`](serial/read_ci_restart.f90) | 恢复核模型、物理修正、径向网格与轨道记录，对照当前基组的电子、轨道和分块计数，并重建径向差分权重。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`accumulate_closed_shell_breit.f90`](common/accumulate_closed_shell_breit.f90) | 对闭壳层轨道对枚举由角选择允许的张量／径向阶，通过共享 Breit 权重公式形成直接和交换系数，再以带符号的类型码登记闭核贡献。 |
| [`assemble_ci_matrix.f90`](serial/assemble_ci_matrix.f90) | 先检查块大小、变分截止和 rank 布局，扫描已写入的矩阵行并恢复对角和、非零计数与闭核 Breit 位移。从第一条缺行开始继续调用矩阵组装器。 |
| [`assemble_ci_matrix_from_restart.f90`](serial/assemble_ci_matrix_from_restart.f90) | 根据已组装或恢复的统计值求块平均能量和下三角密度。平均值为对角和除以 CSF 数再加闭核 Breit 位移，新算例还输出各积分统计。 |
| [`assemble_hamiltonian_block.f90`](serial/assemble_hamiltonian_block.f90) | 分配本地行并写出稀疏值、列号和闭壳位移。调用[公共行装配](common/ci_hamiltonian_rows.f90)按原序收缩 T、V、Breit。仅命中完整对角时跳过该行的自能。 |
| [`collect_breit_angular_coefficient.f90`](common/collect_breit_angular_coefficient.f90) | 应用 Breit 系数阈值后按需扩容，将左、右轨道四元组、径向阶、积分类型和系数存入矩阵组装缓冲区。 |
| [`diagonalize_hamiltonian_block.f90`](serial/diagonalize_hamiltonian_block.f90) | 读取块的对角和稀疏记录并减去平均能量。根据矩阵大小与存储，选择 LAPACK `DSPEVX` 的打包直接求解，或以主子空间初猜和矩阵乘回调驱动 Davidson 迭代，再保存所选根。 |
| [`initialize_dense_eigenvectors.f90`](serial/initialize_dense_eigenvectors.f90) | 从已打包矩阵提取小主子矩阵，调用 `DSPEVX` 求低端根，按原 CSF 下标回填为全维 Davidson 初猜列。 |
| [`initialize_sparse_eigenvectors.f90`](serial/initialize_sparse_eigenvectors.f90) | 从稀疏行中收集限定子空间内的条目，组装并求解打包主子矩阵，然后把本征向量嵌回大块工作区。 |
| [`multiply_restart_hamiltonian.f90`](serial/multiply_restart_hamiltonian.f90) | 逐批从 `.rci.restart` 读取稀疏元素并对输入试向量执行点积与散加，恢复对称矩阵的两侧贡献，按求解模式处理对角项。 |
| [`multiply_sparse_hamiltonian.f90`](serial/multiply_sparse_hamiltonian.f90) | 按列尾偏移遍历内存稀疏结构，在一侧点积的同时将另一侧贡献散加到向量，并加入独立的对角元。 |
| [`satisfies_breit_group1_triangle.f90`](common/satisfies_breit_group1_triangle.f90) | 依据四个轨道的 $l,j$ 检验第 1 组横向积分允许的三角及宇称组合，作为制表筛选。 |
| [`satisfies_breit_group2_triangle.f90`](common/satisfies_breit_group2_triangle.f90) | 对第二组横向 Breit 算符使用对应的 $l,j$ 和径向阶三角选择，过滤禁止预制的轨道组合。 |
| [`satisfies_coulomb_triangle.f90`](common/satisfies_coulomb_triangle.f90) | 对构成 Slater 项的两个轨道对执行角动量三角和宇称条件检查，决定是否枚举该多极阶。 |
| [`solve_hamiltonian_blocks.f90`](serial/solve_hamiltonian_blocks.f90) | 遍历各块，加载 CSF、设置目标根并分配工作区。根据可用续算记录恢复或组装下三角矩阵，求所选本征对，将块平均能量、根和向量写入混合文件，并输出可选自能结果。 |

### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`breit_radial_integral.f90`](common/breit_radial_integral.f90) | 按 Breit 类型确定两侧选用的大、小分量、交换轨道顺序和阶次，调用对应的横向径向求积构成四轨道积分。 |
| [`breit_radial_integral_1.f90`](common/breit_radial_integral_1.f90) | 按轨道四元组打包键，在 `first_breit_integral_group_offsets` 给出的阶次区间做二分查找，返回预制的第 1 类积分。 |
| [`breit_radial_integral_2.f90`](common/breit_radial_integral_2.f90) | 在第 2 类 Breit 表的指定多极阶区间二分查找轨道四元组，检查索引匹配后返回已制表积分。 |
| [`breit_radial_integral_3.f90`](common/breit_radial_integral_3.f90) | 以径向阶和四个轨道打包第 3 类键。命中读取第 3 类表，缺项调用对应 Breit 内核并按序插入。 |
| [`breit_radial_integral_4.f90`](common/breit_radial_integral_4.f90) | 查找包含径向阶的第 4 类轨道键，未命中时计算第 4 类径向积分并保存到有序缓存。 |
| [`breit_radial_integral_5.f90`](common/breit_radial_integral_5.f90) | 对第 5 类实现独立的有序查找与按需计算。插入记录时同步移动索引和值。 |
| [`breit_radial_integral_6.f90`](common/breit_radial_integral_6.f90) | 打包第 6 类径向阶和轨道键，二分查表，缺项计算后在第 6 类的索引与数值数组中有序保存。 |
| [`build_breit_bessel_kernels.f90`](common/build_breit_bessel_kernels.f90) | 对频率缩放后的径向参数，按量级用级数或递推生成球 Bessel／Neumann 核，并保存供横向积分复用的缩放值。 |
| [`build_fourth_order_vacuum_polarization.f90`](common/build_fourth_order_vacuum_polarization.f90) | 计算点核四阶势，对需处理的有限核部分用 Fullerton–Rinker $L_n$ 核和核电荷密度做径向积分，将四阶势累加到二阶势。 |
| [`build_nuclear_charge_distribution.f90`](common/build_nuclear_charge_distribution.f90) | 由半密度半径和扩散参数形成 Fermi 核密度，用交替指数级数求归一化并在径向网格上制表。 |
| [`build_second_order_vacuum_polarization.f90`](common/build_second_order_vacuum_polarization.f90) | 用 Fullerton–Rinker $K_n$ 核构造点核表达式。对有限核用径向求积卷积核密度，返回二阶势表。 |
| [`build_vacuum_polarization.f90`](common/build_vacuum_polarization.f90) | 将核电荷密度乘 $r\,dr/dt$ 后用于有限核积分，二阶与四阶势的和保存在径向工作区 B。 |
| [`calculate_vacuum_polarization_integral.f90`](common/calculate_vacuum_polarization_integral.f90) | 对规范化的一体轨道对查真空极化积分缓存。缺项时调用径向势积分，再按序保存键与值。 |
| [`calculate_vinti_integral.f90`](common/calculate_vinti_integral.f90) | 将 Vinti 轨道对映射到保留方向的键，二分查有序表，首次访问时计算并缓存对应的 SMS 径向积分。 |
| [`coulomb_radial_integral.f90`](common/coulomb_radial_integral.f90) | 用 Hartree 内积分与两对轨道的径向乘积求 Breit 所需的 Coulomb 型积分。频率选择 0 用静态核，1 和 2 用各自轨道对的 Bessel／Neumann 核。 |
| [`evaluate_breit_hartree_z.f90`](common/evaluate_breit_hartree_z.f90) | 逐区间积分带 $(s/r)^k$ 权重的径向源，累积从原点至当前点的 Hartree $Z$ 函数，写回供外积分使用的径向工作数组。 |
| [`fullerton_rinker_k_function.f90`](common/fullerton_rinker_k_function.f90) | 按输入 $x$ 的区间选择小参数解析表达或较大参数的逼近，返回二阶真空极化求积需要的 $K_n(x)$。 |
| [`fullerton_rinker_l_function.f90`](common/fullerton_rinker_l_function.f90) | 在不同 $x$ 区间使用 Fullerton–Rinker 的解析级数或衰减逼近，返回四阶势需要的 $L_n(x)$。 |
| [`hydrogenic_self_energy_factor.f90`](common/hydrogenic_self_energy_factor.f90) | 低主量子数用 Mohr 表。较高 $n$ 的指定 $\kappa$ 借用 $n=2$ 的 Mohr 项，其他轨道进入 Klarsfeld–Maquet 近似。 |
| [`kinetic_energy_integral.f90`](common/kinetic_energy_integral.f90) | 查找当前轨道对的质量位移动能积分。未命中时求当前径向轨道的动能矩阵元并插入有序表。 |
| [`klarsfeld_maquet_self_energy_factor.f90`](common/klarsfeld_maquet_self_energy_factor.f90) | 由 $n,\kappa$ 查 Bethe 对数并求 $Z\alpha$ 下的近似展开项，组合成氢样自能因子。 |
| [`lookup_breit_radial_integral.f90`](common/lookup_breit_radial_integral.f90) | 按积分类型与多极阶准备对应的 Bessel／Neumann 核，以轨道对和相邻阶次生成核缓存键，再将径向分量组合传给横向积分内核。 |
| [`lookup_slater_integral.f90`](common/lookup_slater_integral.f90) | 将两轨道对归一到规范次序，用多极阶偏移限定二分区间，从预制 Slater 表中读取对应径向积分。 |
| [`mohr_self_energy_factor.f90`](common/mohr_self_energy_factor.f90) | 按 $n$ 和 $\kappa$ 选取 Mohr 表的序列，以核电荷为自变量作 Aitken 插值得到无量纲因子。 |
| [`one_electron_integral.f90`](common/one_electron_integral.f90) | 把一体轨道对归一化并打包为有序键，命中返回缓存。缺项时计算 Dirac–Coulomb 一体积分并插入，必要时扩充表容量。 |
| [`prepare_correction_integral_tables.f90`](common/prepare_correction_integral_tables.f90) | 在制表前清空按需表和统计。制表后清理临时 Bessel 状态并按目标核构造 VP，各块共用本轮积分表。 |
| [`radial_density_ratio.f90`](common/radial_density_ratio.f90) | 为同一 $n,\kappa$ 计算氢样参考轨道，在选定近核积分范围内分别累计数值及氢样轨道的 $P^2+Q^2$，返回两积分之比供自能缩放。 |
| [`tabulate_breit_integrals_1.f90`](common/tabulate_breit_integrals_1.f90) | 在第一类 Breit 角选择下按多极阶枚举轨道组合，建立各阶偏移并填入打包键和第 1 类径向积分值。 |
| [`tabulate_breit_integrals_2.f90`](common/tabulate_breit_integrals_2.f90) | 针对第二类 Breit 角选择生成各阶的轨道四元组，调用径向内核并保存到第二组积分值和索引表。 |
| [`tabulate_self_energy_integrals.f90`](serial/tabulate_self_energy_integrals.f90) | 选择主量子数截止并调用[共用自能制表](common/self_energy_integral_tabulation.f90)。截止内使用近核密度比乘氢样自能因子及 $Z^4/(\pi n^3c^3)$，超过上限的轨道自能项置零。 |
| [`tabulate_slater_integrals.f90`](common/tabulate_slater_integrals.f90) | 按多极阶枚举轨道四元组，用三角与对称条件筛选。先确定每阶的表范围，再以规范打包键保存 Coulomb 径向积分。 |
| [`transverse_radial_integral.f90`](common/transverse_radial_integral.f90) | 对指定的轨道乘积应用频率相关的径向核与 Hartree 内积分，再在有限的重叠网格上完成外积分。内部按参数选择允许的近似路径。 |
| [`vacuum_polarization_integral.f90`](common/vacuum_polarization_integral.f90) | 将两轨道的大、小分量乘积与二阶、四阶势相乘并在共同有效径向区间求积，得到一体真空极化矩阵元。 |
| [`vinti_radial_integral.f90`](../../lib/core/vinti_radial_integral.f90) | 由 `core` 提供。差分求径向导数，按两轨道 $\kappa$ 对应的轨道角动量构造 $1/r$ 项，将大、小分量合成 Vinti 被积函数并求积。 |

### 性质与后处理

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`build_qed_self_energy.f90`](common/build_qed_self_energy.f90) | 对某个本征态按 CSF 占据乘 $c_i^2$ 得到各轨道的广义占据。同时用实际核电荷及近核密度比构造供态自能估计的轨道修正。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`open_mixing_output.f90`](serial/open_mixing_output.f90) | 打开该状态的 CI 混合文件，进入目标根选择以及 `CSF--MIX` 头和维数记录的写出。 |
| [`open_summary_file.f90`](serial/open_summary_file.f90) | 打开状态的 `.cisum` 文件并设置共享摘要单元，供选项、矩阵规模和能级结果写出。 |
| [`read_ci_level_selection.f90`](common/read_ci_level_selection.f90) | 扫描已求出的每个态的 CSF 系数，用有序插入保留绝对值最大的至多五项，然后将带符号系数与块内 CSF 索引写入总结。 |
| [`rci_restart_records.f90`](common/rci_restart_records.f90) | 校验续算身份和物理设置，从各 rank 的首行开始跨步扫描稀疏记录。每条记录的列号严格递增，对角元为最后一项。 |
| [`rci_matrix_reuse.f90`](common/rci_matrix_reuse.f90) | 校验已完成源计算的冻结轨道和运行凭证，从匹配的 CSF 对提取已有稀疏矩阵元。 |
| [`write_input_summary.f90`](serial/write_input_summary.f90) | 写入 CSF 分块、零阶／一阶截断、核模型、径向网格及启用的哈密顿量修正，记录各块的目标根与轨道参数。 |
| [`rci_level_energies.f90`](common/rci_level_energies.f90) | 从块偏移与本征值计算各级总能量，按输出模式追加相邻能级间隔和相对块最低根的能量，并换算单位。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`ci_restart_units.f90`](common/ci_restart_units.f90) | 保存当前打开的矩阵续算逻辑单元，供组装、稀疏乘法和对角化按同一文件定位。 |
| [`reduce_sparse_matrix_product.f90`](common/reduce_sparse_matrix_product.f90) | 计算一段非对角项的点积 `dot_product(da,db)`，并原地更新另一侧向量 `dc += dconst*da`，累加对称矩阵乘的本地非对角贡献。 |

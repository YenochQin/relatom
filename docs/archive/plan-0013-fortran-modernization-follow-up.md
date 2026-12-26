# Plan 0013 · Fortran 接口、数组与共享状态迁移

**四步已实施，2026-12-05 结项。** 2026-12-04 从 `3.4dev1` 的 `e7c6d5c` 开始核查。前三步补齐
21 个独立接口体的显式类型约束，迁移三个径向插值入口，并将 Davidson 正交化的两处更新改为数组切片。
第四步核定所有权，将当前态、初态和末态径向波函数全部迁入 `radial_orbital_set`。四项评审问题已修复。Check 和 Release 的全量验收各通过 150/150 项。

## 八项核查基线

统计范围为 `src/apps` 的 238 个和 `src/lib` 的 416 个 Fortran 文件，含串行、MPI 和现行 OpenMP 源码。按逻辑语句处理续行，并排除注释和字符串。历史基线 `d1260ba` 是 Suite 导入普通 GRASP 程序后的提交，其中还包含后来退役的目标。此前的构建、接口与数值迁移见[已归档的 Plan 0004](../archive/plan-0004-f2018-follow-up-validation.md) 和 [F2018 兼容性说明](../implemented/design-0004-f2018-compatibility.md)。

| 核查项 | 已核实的迁移与现状 | 后续处理 |
| --- | --- | --- |
| `COMMON` → 模块 | 当前 0 条。上游径向网格已经使用 `grid_C` 模块。历史基线余下的 6 条位于 CSFG 源码和工具，随 `4c17db6` 退役。 | 延用现行共享模块。模块内相关数据的封装见第四步。[径向网格状态](../../src/lib/relatom_base/radial_grid_state.f90) |
| `GOTO` → 结构化控制流 | 历史基线有 1,871 条跳转，当前为 0。库和应用的两组风格检查均已通过。 | 继续运行已有的标签、跳转和带标签 I/O 检查。[检查实现](../../test/f2018/check_fortran_source_style.py) |
| Cray Pointer → 标准存储 | 两个基线均未检出 Cray 的 `pointer (地址, 对象)` 声明。`fe0f098` 移除了旧分配包装，使用原生分配和 `move_alloc`。 | MPI 共享窗口由 MPI 管理，其 Fortran 数组视图继续使用标准指针及 `c_f_pointer`。[数组扩容](../../src/lib/relatom_base/atomic_calculation_state.f90) · [窗口及视图](../../src/lib/mpi/mpi_shared_csf_descriptors.f90) |
| `DOUBLE PRECISION` → `real(real64)` | 历史基线有 42 条 `DOUBLE PRECISION` 语句，也广泛使用 `real(double)`。当前两种写法均为 0，399 个文件使用 `real(real64)`。`974f0e8` 可追溯 FICAL 的声明替换。 | 精度随接口约定。LAPACK 的 `SLAMCH` 返回 `real32`，`DLAMCH` 返回 `real64`。[外部接口](../../src/lib/relatom_base/blas_lapack_interfaces.f90) |
| 隐式声明 → `implicit none` | 654 个文件的顶层程序单元均有 `implicit none (type, external)`。基线的 38 个独立接口体中有 21 个缺少本地声明。 | 21 处已补齐，新增接口纳入按作用域的检查。 |
| 手动长度 → 假定形状和 `size()` | 波函数记录读取已经从 `radii(:)` 推导长度。基线的三个插值入口从调用方接收同一组数组及其长度。 | 三个插值入口现从 `size(source_radial_grid)` 取长度。文件记录长度、MPI 消息计数、有效点数和工作区容量各有独立含义。[已有的假定形状接口](../../src/lib/core/radial_wavefunction_format.f90) |
| 分散变量 → 派生类型 | 基线已有 38 个派生类型。`shared_csf_pool` 集中管理窗口、数组视图与生命周期。三套径向波函数各用一组模块变量。 | 第四步核定所有权后，当前、初态、末态各迁入一个 `radial_orbital_set` 实例。[径向波函数声明](../../src/lib/relatom_base/radial_wavefunctions.f90) |
| 手写循环 → 数组运算或 `do concurrent` | `d704dd4` 引入数组切片、`dot_product` 和 `transpose`，现行源码有 0 处 `do concurrent`。 | Davidson 正交化的两处分量循环已改为数组切片，继续按列顺序更新。[数组内积实例](../../src/apps/biorthtransform/common/factor_lower_upper.f90) |

## 第一步 · 补齐 21 个接口体的显式声明

普通接口体有自己的隐式类型映射，外层模块已经写过 `implicit none` 仍需逐个检查接口体。按下表在各体的 `import` 后、形参声明前加入 `implicit none (type, external)`。

| 文件 | 数量 | 接口 |
| --- | ---: | --- |
| [csf_descriptor_c_bindings.f90](../../src/lib/core/csf_descriptor_c_bindings.f90) | 12 | 全部 `rust_descriptor_*` C 绑定 |
| [state_file_services.f90](../../src/lib/core/state_file_services.f90) | 6 | `verify_block_rows` 回调，以及 `file_sha256`、`rci_header_sha256`、`hash_block_rows`、`lock_state_files`、`unlock_state_files` |
| [mpi_indexed_mcp.f90](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/mpi/mpi_indexed_mcp.f90) | 1 | `rename_shard` |
| [transition_angular_generation.f90](../../src/apps/transition/common/transition_angular_generation.f90) | 1 | `sum_angular_sort_counts` |
| [transition_level_pairs.f90](../../src/apps/transition/common/transition_level_pairs.f90) | 1 | `sum_amplitudes` |

核查时已将这 21 个接口体抽到临时夹具，加入声明后均通过 GNU Fortran 16.2.1 的 F2018 语法检查，现有形参和函数结果均有显式类型。正式修改只需补声明，逐项对照 `bind(C)` 名称、kind、`value`、形状和回调签名。

**验收。** 在现有源码检查中复用逻辑语句解析，逐个检查 `interface` 与 `abstract interface` 中实际声明的过程体。用“模块有声明、一个接口体缺声明”的夹具验证能定位到对应过程，同时接受合法的宿主继承和只有 `module procedure` 列表的泛型接口。基线 38 个接口体应全部覆盖，新增接口按相同规则检查。运行两组源码风格检查，再用 `native_descriptor_integration`、`state_workflow_serial`、`state_workflow_mpi`、`mcdhf_mcp_paths`、`radiative_transitions_serial` 和 `radiative_transitions_mpi` 覆盖实际调用路径。[源码检查](../../test/f2018/check_fortran_source_style.py) · [CTest 注册](../../test/CMakeLists.txt)

### 第一步实施与验收记录

- 在 `e7c6d5c` 的工作树中补齐 21 处声明。对照 Git 差异，五个 Fortran 文件均只新增计划中的声明。新检查器对该提交的源码准确报告 21 处，在候选工作树覆盖 38 个接口体，应用和共享库的全部 654 个源码均通过。[作用域回归](../../test/f2018/test_fortran_source_style.py)
- GNU Fortran 16.2.1、Open MPI 5.0.11 的 `f2018-check` 构建通过，启用了串行、MPI 和 `jj2lsj` OpenMP。计划中的三项源码 CTest 和六项应用 CTest 通过。另通过双基组描述符的串行与 MPI 流程、CI 重启的串行与 1、2、4 ranks 用例，以及两项来源校验。
- 补充的 `cross_basis_interrupted_retry` 在默认 Open MPI 共享内存设置下未生成预期的 808 字节截断分片。设置 `OMPI_MCA_shmem=sysv` 后，串行和 MPI 的角系数、CI 中断及重试均通过。[此前的同类记录](plan-0009-fortran-variable-naming.md)

## 第二步 · 让径向插值从三个输入数组取得长度

| 待改过程 | 须一并核对的生产调用方 |
| --- | --- |
| [interpolate_radial_orbital](../../src/lib/core/radial_orbital_interpolation.f90) | [已保存轨道估计](../../src/apps/wfn-estimator/estimate_from_saved_orbitals.f90)、[串行波函数读取](../../src/lib/core/radial_wavefunction_records.f90)、[MPI 波函数读取](../../src/lib/mpi/mpi_radial_wavefunction_reader.f90) |
| [interpolate_initial_orbital](../../src/apps/biorthtransform/common/interpolate_initial_orbital.f90) | [双正交初态读取](../../src/apps/biorthtransform/common/biorthogonal_initial_wavefunction_input.f90) |
| [interpolate_final_orbital](../../src/apps/biorthtransform/common/interpolate_final_orbital.f90) | [双正交末态读取](../../src/apps/biorthtransform/common/biorthogonal_final_wavefunction_input.f90) |

1. 五处调用均按文件中该轨道的点数分配大分量、小分量和源网格。在新接口中把三个输入形参改为 `(:)`，从 `size(source_radial_grid)` 取得有效长度，首次索引前检查三者等长及现行入口要求的最小点数。向容量较大的工作数组传参时，由调用方传入有效切片。
2. 文件头的点数仍用于读入、分配及 MPI 广播。目标网格使用 `radial_point_count`，各轨道使用自己的末端索引。默认 `max_radial_points` 为 590，网格工作区另含 10 点，将 `size(radial_grid)` 当作有效点数会读到额外工作点。[容量定义](../../src/lib/relatom_base/cal_constants.f90)
3. 这三个模块随库安装。`(*)` 改为 `(:)` 会改变传参方式，删去长度参数也会改变源码调用。迁移前盘点外部消费者。需要维持现有接口时，保留旧签名并将有效切片转交新实现，五处仓内调用使用新接口。若作为公开接口变更交付，同步说明新签名及重新编译要求。[模块安装规则](../../CMakeLists.txt)

**验收。** 用同一输入比较基线和候选的逐轨道大、小分量、原点系数、最后有效点，以及插值后、归一化前的范数平方。至少覆盖同网格、需要插值的不同网格、两轨道点数不同，以及初末态轨道顺序不同的情况。用长度不匹配的调用确认在访问数组前得到诊断，MPI 路径沿用既有的错误传播。普通插值按源长度限制最多 13 个节点，双正交版本另有选点逻辑，短网格先记录各自基线行为。复用已有夹具，仅补足它们未触及的分支。[双正交原点夹具](../../test/f2018/biorthogonal_origin_exponents.f90) · [双正交状态夹具](../../test/test_biorthogonal_states.py)

### 第二步实施与验收记录

- 基线为 `e7c6d5c` 加上第一步的工作树。三个过程改用假定形状数组，五处生产调用删去源长度实参。仓内调用盘点只找到这五处。外部 Fortran 调用使用新版签名并重新编译链接。[接口说明](../implemented/design-0004-f2018-compatibility.md#径向插值接口)
- 三个过程在首次索引前检查等长及至少两点。单点记录在生产串行和双进程 MPI 入口均有明确诊断，MPI 经现有输入错误处理终止。基线的两处双正交插值在两点源网格、小分量全零时继续请求第三个节点并触发浮点异常。两处现按源长度限制选点，最多 13 点，该两点夹具现通过。
- 使用 GNU Fortran 16.2.1 的 `f2018-check` 构建通过 17 项定向 CTest，覆盖串行、MPI、双正交以及波函数估计。三个插值入口的同网格与不同网格共六个样例，以及普通两点样例，归一化前范数平方、末端索引和归一化后的两分量与基线逐字节相同。另核对了点数不同、文件记录顺序相反时的原点系数和末端索引。[插值夹具](../../test/f2018/radial_orbital_interpolation_contracts.f90) · [双正交波函数读入夹具](../../test/f2018/biorthogonal_origin_exponents.f90)
- 应用对照中，保存轨道估计的 13 份波函数、串行和双进程 MPI 各 7 份 MCDHF 或双正交产物均逐字节相同。双正交对照涵盖正序、反序轨道，并通过既有重叠、旋量和矩阵元容差。

## 第三步 · 验证 Davidson 的两处逐元素更新

在 `orthonormalize_davidson_vectors` 中，两处 `component_offset` 循环都从参考列读取分量，在目标列的对应位置减去投影。分别核对一基偏移、区间长度和源列与目标列的非重叠关系，再用等长数组切片表达这两次更新。两轮改进 Gram–Schmidt、参考列的次序、归一化以及小残差替换分支都有跨步依赖，继续顺序执行。只有在逐迭代读写独立且比切片更清楚时才选用 `do concurrent`。[正交化实现](../../src/lib/davidson_eigensolver/davidson_orthonormalization.f90)

**验收。** 在相同编译器、优化选项和 BLAS 下运行 `f2018_davidson_contracts`、`f2018_davidson_early`、`f2018_davidson_cluster`。按现有夹具容差核对本征值、逐根残差、正交性和近简并子空间，记录重启、提前停止及迭代次数差异。若有性能主张，另在同一矩阵和线程数下计时，并检查编译器是否引入数组临时量。[Davidson 夹具](../../test/f2018/davidson_contracts.F90)

### 第三步实施与验收记录

- 在 `e7c6d5c` 加上前两步的工作树上，将两处更新改为连续数组切片。第一处的参考列来自已有基，目标列来自新增基。第二处的参考列是当前归一化的新增列，目标列始终位于其后。每次更新的两个区间长度均为 `vector_length`，彼此不重叠。私有过程接收这两个切片并执行投影扣除。GNU Fortran 16.2.1 在 `-O2` 下通过 `-Werror=array-temporaries` 检查，优化后的代码包含向量化更新。[正交化实现](../../src/lib/davidson_eigensolver/davidson_orthonormalization.f90)
- GNU Fortran 16.2.1、单线程 OpenBLAS 的 Check 和 Release 构建中，三项 CTest 在修改前后均通过。用同一份临时诊断夹具输出本征值、各根的残差二范数、Gram 矩阵与单位阵的最大元素差、迭代和矩阵–向量乘次数。两个配置各自的前后诊断输出均逐字节相同。近简并双根的投影矩阵最大元素差为 `2.610e-13`，冷启动确实重启，热启动在首次检查结束。

| Release 算例 | 本征值 | 逐根残差二范数 | 最大正交误差 | 迭代次数 | 矩阵–向量乘次数 |
| --- | --- | --- | ---: | ---: | ---: |
| `contracts` | 0.198062264195162 | 1.838e-16 | 0 | 5 | 6 |
| `early` | 1.000000000000000 | 1.570e-16 | 2.220e-16 | 1 | 2 |
| `cluster` 冷启动 | 0.152240934977428，0.152241034977426 | 6.559e-13，6.558e-13 | 9.992e-16 | 36 | 72 |
| `cluster` 热启动 | 0.152240934977426，0.152241034977426 | 6.558e-13，6.559e-13 | 1.332e-15 | 1 | 3 |

Check 配置下，冷启动两根的残差分别为 `6.560e-13`、`6.557e-13`，热启动分别为
`6.558e-13`、`6.560e-13`。两次求解的最大正交误差分别为 `1.110e-15`、`1.443e-15`。
迭代和矩阵–向量乘次数与表中的 Release 结果一致。

## 第四步 · 核定径向波函数的所有权，再决定封装范围

1. 从 `radial_wavefunctions` 的当前、初态、末态三套字段出发，逐套列出大分量、小分量、原点系数和末端索引的分配方、写入方、只读消费者及释放方。优先核对初末态同时存活、读入失败、CI 重启和重复载入时的所有权。重点入口见[双正交初态读取](../../src/apps/biorthtransform/common/biorthogonal_initial_wavefunction_input.f90)、[跃迁矩阵元](../../src/apps/transition/common/single_particle_transition_element.f90) 和 [CI 重启记录](../../src/apps/ci-solver/common/rci_restart_records.f90)。
2. 若一组字段具有共同生命周期，先在一个完整调用链试用“一个轨道集一个实例”的派生类型，将原点系数和末端索引与该集的大、小分量一同传递。将网格点保留为第一维、轨道保留为第二维。确认由实例独占的存储可用 `allocatable`，实际存在的别名须标明目标和有效期。逐批迁移读写双方，使每份数据始终只有一个权威副本。
3. 本步的首项交付是所有权清单和带依据的设计决定。如果封装需要改变已安装模块的公共字段，先列出受影响的应用与外部接口，再确定迁移批次。若现有分组更适合消费者，在清单中注明具体路径和保留理由。

**试点验收。** 用初态和末态具有不同轨道数、末端索引和原点系数的夹具检查两组数据各自的写出和读回。对照串行与 MPI 的双正交结果、跃迁矩阵元及跃迁率。若迁移扩展到当前态，再加入波函数估计、MCDHF 与 CI 重启回归。在 Check 构建中覆盖重复读入、释放与失败返回。[双基组流程](../../test/test_descriptor_pipeline.py) · [跃迁回归](../../test/test_radiative_transitions.py) · [CI 重启回归](../../test/test_rci_restart.py)

### 所有权清单与迁移范围

基线为 `5bb4b6a5`。这里的初态和末态各指一个用于双正交或跃迁计算的轨道集。
波函数估计程序写出的「初始波函数」使用的是表中的当前态。MPI 程序各 rank 持有自己的径向数组。

| 轨道集 | 分配和写入 | 读取和释放 |
| --- | --- | --- |
| 当前态 | [波函数估计](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90)、[串行读入](../../src/lib/core/radial_wavefunction_records.f90)、[MPI 读入](../../src/lib/mpi/mpi_radial_wavefunction_reader.f90)及[串行和 MPI 的 CI 重启恢复](../../src/apps/ci-solver/common/rci_restart_records.f90)分别分配分量。读入或插值填入四个字段。MCDHF 的[阻尼更新](../../src/apps/mcdhf/common/damp_orbital_update.f90)和[同 `kappa` 正交化](../../src/apps/mcdhf/common/orthogonalize_same_kappa_orbitals.f90)、RDENSITY 的[自然轨道](../../src/apps/radial-density/common/density_calculation.f90)会原地更新这组数据。 | [波函数写出](../../src/lib/core/radial_wavefunction_format.f90)、CI 重启写出、径向积分、QED、超精细结构和同位素位移读取数据。波函数估计写出后释放分量，CI 在串行和 MPI 的 `solve_hamiltonian_blocks` 中释放。MCDHF 和其他性质程序使用至进程结束。 |
| 初态 | [双正交读入](../../src/apps/biorthtransform/common/biorthogonal_initial_wavefunction_input.f90)按 `(n, kappa)` 匹配并在共同网格上插值，按 `kappa` 分组保存。另一个入口是[跃迁读入](../../src/apps/transition/common/transition_initial_wavefunction_input.f90)，它直接复制输入网格上的分量。串行和 MPI 双正交主程序将分量传给 `transform_orbital_sets` 原地旋转。 | [初态自积分](../../src/apps/biorthtransform/common/initial_state_radial_integral.f90)、[跨态重叠](../../src/lib/core/weighted_radial_overlap.f90)、[波函数写出](../../src/apps/biorthtransform/common/write_transformed_radial_wavefunctions.f90)和[跃迁矩阵元](../../src/apps/transition/common/single_particle_transition_element.f90)读取。基线应用使用至进程结束，原点夹具在再次读入前显式释放。 |
| 末态 | [双正交读入](../../src/apps/biorthtransform/common/biorthogonal_final_wavefunction_input.f90)和[跃迁读入](../../src/apps/transition/common/transition_final_wavefunction_input.f90)各自分配全套分量，旋转使用末态自己的分量。载入末态时初态仍然存活。 | [末态自积分](../../src/apps/biorthtransform/common/final_state_radial_integral.f90)和相同的跨态重叠、波函数写出及跃迁矩阵元读取末态。释放时点与初态相同。 |

三套轨道全部迁移到 `radial_orbital_set`。每套的四个字段有共同的生命周期，仓内未发现指针赋值或
跨过程保存的别名。每个实例保存两块按「网格点、轨道」排列的可分配数组，以及各轨道的原点系数和末端索引。
轨道维度按实际数量分配，网格容量仍为 `max_radial_points`。分配入口先释放同一实例的旧存储，分配失败时
返回状态并清理此次分配。当前态由估计器、串行和 MPI 波函数读入或 CI 重启分配。CI 和估计器在原有释放
时点释放整个实例。双正交在写出径向波函数后释放两态，跃迁在完成径向积分后释放。
双正交重新读入时，调用方先按现有流程提供相应的 CSF 基组和 `kappa` 分组。
三态读入均用末端索引核对每个目标轨道。缺轨道时释放该实例。当前态读入向调用方返回既有失败状态，
双正交和跃迁读入在重叠计算前报错。双正交基线仅设置了一个局部错误码，缺轨道时仍继续计算。

`radial_wavefunctions.mod` 随共享库安装。受影响的应用包括 `biorthtransform`、`transition`、
`mcdhf`、`ci-solver`、`rdensity`、`hyperfine`、`isotope` 的串行和 MPI 版本，以及串行的
`transition_phase` 和 `wfn-estimator`。外部 Fortran 调用若直接引用旧字段，须使用新版公共接口重新编译链接。
RAD--WFN 的记录布局、CI 重启记录的字段顺序和 MPI 广播计数沿用原约定。
[安装模块的字段迁移说明](../implemented/design-0004-f2018-compatibility.md#径向波函数存储)

### 第四步首次验收记录

- 本机以 GNU Fortran 16.2.0、Open MPI 5.0.11 的 mmap 后端、FlexiBLAS 的单线程 OpenBLAS 后端运行
  串行、MPI 和 OpenMP 构建。Check 的 150 项 CTest 中 149 项通过，含更新来源清单后复验通过的两项
  MCDHF 来源检查。基线和候选的 `cross_basis_interrupted_retry` 均在串行角系数阶段缺少预期的
  802 字节截断文件。Release 的 40 项定向 CTest 全部通过。
- 同一夹具以不同的轨道数、末端索引和原点系数读入初末态，重复读入后写出，再用跃迁入口逐字段检查。
  另核对当前态读入失败释放后可重试，其他轨道集仍可使用。串行和 MPI 均拒绝缺轨道的双正交输入。
  使用 Release 安装前缀中的 `.mod` 和静态库编译并运行外部调用方。
  [径向轨道夹具](../../test/f2018/biorthogonal_origin_exponents.f90) ·
  [双正交应用回归](../../test/test_biorthogonal_states.py)
- 在 Check 和 Release 各自对照 `5bb4b6a5`。每种构建中，四种双正交夹具的 16 份径向波函数、
  16 份混合文件和 8 份重叠、旋量及矩阵元误差记录均逐字节相同。串行、MPI 与带相位跃迁
  的 43 份 CSV，以及波函数估计、MCDHF 和 CI 重启夹具的波函数与混合文件均逐字节相同。
  三个径向插值入口的常规和短网格输出也逐字节相同。
- MCDHF 的 28 条上游路径对应 18 个实际 Suite 源文件。迁移记录接续原有的数组存储快照，
  保持历史哈希和来源校验的前后关系。[来源快照](../reference/rmcdhf_radial_orbital_sets_snapshot.json)
- 候选版的串行和双进程 MPI CI 求解器在 Check 与 Release 下均可继续读取 `5bb4b6a5` 写出的旧重启文件。
  两个本征根的能量和系数通过原有容差，旧重启记录逐字节保留。新旧版本独立生成的重启记录也逐条相同，
  MPI 每次冷启动生成的 16 字节运行标识按其各自的值核对。
- 仓库的 GNU 16 告警预算在基线、候选两处均因源码覆盖范围变化拒绝。对两份本机 Check 的实际诊断
  按源文件、告警选项和消息比较，总数由 518 降至 514，新增数为零。

### 评审修复与复验（2026-12-05）

1. **双正交旋转。** 读入时将原点系数与径向分量一起归一化，串行和 MPI 旋转完整轨道集。每个旋转列使用同一组系数更新原点，按有非零贡献的输入列取最远末端。回归将同一条 2s 轨道分别截到 300 点和补零到全网格，独立从近原点的两个样本外推原点系数，并检验 CI 反旋转保持单电子态的原点值。在 Check 和 Release 各自的构建中，两种输入及两种执行方式写出的波函数逐字节相同。初末态 2s 都写出 589 点，第 300 点以外的大分量绝对值最大分别为 0.04813314 和 0.21264199。原点外推与写出值的绝对差分别为 4.27×10⁻¹⁴ 以内和 2.27×10⁻¹⁴ 以内。首次验收的逐字节基线结论仅适用于当时的实现。[串行与 MPI 应用回归](../../test/test_biorthogonal_states.py)
2. **径向插值。** 三个入口检查样本长度、有限性、网格单调性及目标网格覆盖范围，积分后检查范数平方再归一化。两点源网格覆盖足够多的目标点时仍可插值。回归覆盖仅支持两个目标点、全零轨道、非有限样本和重复网格点。串行和 MPI 的 MCDHF 读入及双正交入口也验证了错误传播。[插值契约](../../test/f2018/check_radial_orbital_interpolation.py) · [状态工作流](../../test/test_state_workflow.py)
3. **GNU 16 告警预算。** 按现有目标重新采集 Check 和 Audit 的八种串行、MPI 与 OpenMP 组合。回归逐配置验证径向插值契约源文件和编译目标存在，并保留原有的源文件、目标、编译次数和逐条诊断检查。[预算回归](../../test/f2018/test_matrix_warnings.py) · [逐文件清单](../reference/f2018/evidence-0019-gnu16-warning-baseline.md)
4. **源码风格检查。** 对省略前导 `&` 的续行保留词界，对显式前导 `&` 保留拆词语义。分别检查启用和关闭 OpenMP 的逻辑语句，测试同时覆盖缺声明的接口和整体受 OpenMP 条件控制的合法接口。[作用域回归](../../test/f2018/test_fortran_source_style.py)

告警采集覆盖 712 个源文件、10,152 次编译。启用串行、MPI 和 OpenMP 时，Check 实测 514 条，Audit 实测 589 条。按源文件、告警选项和消息核对，Check 与修复前本机结果相比没有新增诊断。四个启用 MPI 的 Audit 配置继续保留 Linux 16.2.1 在相同源码、目标和位置报告过的那一条 `column_ends` 诊断。本次复验在 macOS arm64 上执行。
[GNU 16 告警预算及来源](../../test/f2018/README.md)

**Check 验收。** GNU Fortran 16.2.0，`f2018-check`。逐条告警预算通过，150/150 项 CTest 通过，跳过 0 项，CTest 耗时 305.96 秒。

**Release 验收。** 相同工具链和功能配置，`f2018-release`。150/150 项 CTest 通过，跳过 0 项，CTest 耗时 294.39 秒。

两种配置均使用 Open MPI 5.0.11 和 FlexiBLAS 的 NETLIB 后端。此前失败的中断重试保留了实际截断位置与重试产物对照。串行角系数在 802 字节处截断，macOS 上由 MPI rank 1 在 676 字节处截断自己的分片，rank 0 完成共享窗口分配。两种配置的六组正常插值输出分别与 `5bb4b6a5` 逐字节一致，串行和 MPI 都可从该基线的 CI 文件恢复，原重启分片保持逐字节一致。

下表记录本机截短／补零回归写出的波函数 SHA-256。每行对应的四份文件（两种输入，各自运行串行和双进程 MPI）具有相同哈希。

| 构建 | 轨道集 | 波函数 SHA-256 |
| --- | --- | --- |
| Check | 初态 | `f5a92a7d5b4a3379b714a2bb7f365c41297620fcb8ac31433f61372af3d06598` |
| Check | 末态 | `766f8106fbaf4339b5446ceb4c422c81fc00f79ac47535e8c0fe96fb27cca685` |
| Release | 初态 | `5a5845267a7e8b48e79480f8d2ecf7e95f4221b9a75f7fff6b650db1041b6052` |
| Release | 末态 | `a8611421fcee17ff11e74186b6df77c6f98d837b21da0c627e982bbef41c329e` |

复跑下方验收命令后，可在各构建目录的 `audit/acceptance/` 查看 JUnit 报告 `ctest.xml` 和验收摘要 `summary.json`。

## 实施后的验证与结项

从 Suite 根目录运行以下全量验收。两个构建都启用串行、MPI 和 OpenMP。验收驱动检查配置、编译命令和注册清单，构建全部目标并运行全部 CTest。Check 另核对逐条编译告警预算。使用与本机 GNU Fortran 16 匹配的 MPI 编译器。在本次 macOS 运行中，FlexiBLAS 选择 `NETLIB`，Open MPI 选择 `mmap`，TCP 使用回环接口 `lo0`。Linux 上可沿用已验证的编译器、BLAS 和 MPI 配置。[构建策略](../implemented/design-0002-fortran-build-profiles.md) · [F2018 验收说明](../../test/f2018/README.md)

```fish
set -gx FC (command -v gfortran-16; or command -v gfortran)
set -gx OMPI_FC $FC
set -gx TMPDIR (path resolve ../temp/tests)/p13t
mkdir -p "$TMPDIR"
set tools_bin (path resolve ../relatom-workflows)/.venv/bin
set check_dir ../temp/tests/plan-0013-check
set release_dir ../temp/tests/plan-0013-release
set deps "-DPython3_EXECUTABLE=$tools_bin/python" "-DRCSFS_TEST_CLI=$tools_bin/rcsfs"
./configure.sh --debug --profile f2018-check --build-dir "$check_dir" $deps
and "$tools_bin/python" test/f2018/check.py "$check_dir"
./configure.sh --profile f2018-release --build-dir "$release_dir" $deps
and "$tools_bin/python" test/f2018/check.py "$release_dir"
```

本地验收使用小型夹具。生产模型的物理收敛和服务器性能按各自的计划验证。

# 将应用间共用的 Fortran 模块和过程迁入共享库

2026-11-29，步骤 1–5 已实施并通过本地串行及 MPI 回归。源码基线为 Suite `4d2f62bd` 加各步骤开始前的工作树。先解开 CSF 描述符路径解析对 RMCDHF 的依赖，再迁移 Vinti 径向积分。随后按调用方归并应用副本和库内的家族专用模块。现有应用继续提供相同的可执行文件、交互输入、文件格式和数值结果。

**范围。** 普通 `rmcdhf` 和 `rmcdhf_mpi` 参加迁移。RMCDHF 的验收覆盖这两个程序。

## 迁移基线

在其余 18 个应用目录中共有 565 个 `.f90` 文件，其中 563 个列入应用 CMake 清单。串行双正交目录的 `one_electron_occupation_allowed.f90` 和 `rangular/numeric_constants.f90` 未列入构建，均未计入候选。按物理文件计数，同一文件供多个目标编译只计一次。跨目录逐字节相同的有 113 组。将续行还原为语句、忽略普通注释和排版、统一标识符大小写后有 **126 组、267 个文件**。比较保留字符串、常量、编译指令、`USE` 和语句顺序。126 组中有 124 组 Fortran 模块、2 组外部子程序。下表按共同持有该实现的目录计数，每组出现一次。

| 使用相同实现的目录 | 组数 | 首选迁移内容 |
| --- | ---: | --- |
| `isotope`、`rci`、`rci_mpi` | 1 | Vinti 径向积分，三个文件逐字节相同，作为路径解耦后的首个数值迁移 |
| `biorthtransform`、`biorthtransform_mpi` | 21 | 矩阵与向量操作、初末态径向积分和轨道插值 |
| `rtransition`、`rtransition_phase`、`rtransition_mpi` | 14 | 单粒子跃迁矩阵元、右侧 CSF 查询、数组与混合系数处理 |
| `rtransition`、`rtransition_phase` | 18 | 初末态加载、基组合并、角系数读写及部分报告 |
| `rtransition`、`rtransition_mpi` | 1 | 两者相同的输入摘要 |
| `rci`、`rci_mpi` | 38 | Breit、QED 和库仑积分、筛选、CI 状态与写出。Vinti 已单列 |
| `rmcdhf`、`rmcdhf_mpi` | 31 | SCF 径向传播、角系数、轨道正交化、权重及输出 |
| `rangular`、`rangular_mpi` | 2 | 打开摘要文件与写输入摘要 |

附录列出全部 126 组的源文件名。语句相同只能确定源码重复。同名模块在不同目标中可能解析到不同实现，迁移批次还须核对实际绑定的过程、模块状态和 I/O 单元。局部重复见实施步骤 5。下文的库内归属调整另行验收，不计入这 126 组。

## 子库与编译产物的命名

Suite 的源码根目录为单数 `src/lib/`。新程序有独立的功能或状态需要由库维护时，可以在此新建子库。已有库的职责合适时直接扩展它。新库在顶层注册 `add_subdirectory("src/lib/<名称>")`，并在子目录的 `CMakeLists.txt` 中显式声明同名静态库目标。名称选用小写功能名，并与程序目标区分，例如程序 `rci` 使用库 `rci_common`。

| 源目录 | CMake 链接目标 | Unix 静态库文件 |
| --- | --- | --- |
| `src/lib/core/`（现有） | `core` | `libcore.a` |
| `src/lib/mpi/`（现有例外） | `grasp_mpi` | `libgrasp_mpi.a` |
| `src/lib/rci_common/`（已新增） | `rci_common` | `librci_common.a` |

对新增 Fortran 子库，构建产物为 `<build>/lib/lib<名称>.a`，安装为 `<prefix>/lib/lib<名称>.a`。模块按目标分别写入 `<build>/modules/<名称>/` 和 `<prefix>/lib/<名称>/`，调用方用 CMake 目标名链接，用模块自己的名称写 Fortran `USE`。例如新库声明 `add_library(rci_common STATIC …)`，命令行链接名为 `-lrci_common`。归档名由目标及其输出属性决定。本计划沿用现有七个库的公开目标名与归档名，包括 MPI 调用方使用的 `grasp_mpi`。[顶层构建与安装规则](../../CMakeLists.txt) · [MPI 链接命名](../implemented/design-0010-mpi-library-naming.md)

## 现有库审查与迁移归属

本次静态审查覆盖七个生产库。六个 Fortran 库共编译 308 个源文件，另一个库是 Rust 描述符读取器 `csf_descriptor`。库间的 Fortran `USE` 方向与 CMake 链接层次一致。`davidson_eigensolver` 继续管理迭代求解，`spin_angular` 管理自旋角与重耦合，`breit_angular_support` 管理 Breit 系数及可由 RCI 替换的默认收集器。以下归属按生产代码的直接消费者判定，涉及已安装模块时还须核对外部调用契约。[现有库注册](../../CMakeLists.txt) · [Breit 收集器链接约定](../../src/lib/breit_angular_support/CMakeLists.txt)

| 功能与当前实现 | 目标位置 | 迁移边界 |
| --- | --- | --- |
| CSF 路径与公共径向计算 | 现有 `core` | `descriptor_path` 归入 `calculation_state_files`。Vinti 积分复用已有径向微分和求积。向量填充优先核对 `initialize_real_vector` 在单位步长下的契约。 |
| 双正交角缓存与状态 | `biorthogonal_common` | `biorthogonal_angular_cache` 与两版共用的例程都在该库。专用状态 `biorthogonal_orbital_order`、`biorthogonal_orbital_rotations`、`biorthogonal_subshell_mapping`、`mcp_coefficient_storage` 也随库编译。保留缓存的基组身份、壳层分组及 rank 信息。 |
| 跃迁角缓存与报告状态 | `transition_common`、`transition_serial` | 三版共用的计算、`transition_angular_cache`、`transition_output_cutoff`、`transition_lsj_labels` 及 LSJ 标签读取和报告写入在 `transition_common`。普通串行与 MPI 使用其中的 `transition_input_summary`。仅普通串行与 phase 共用的例程位于 `transition_serial`。phase 由自己的入口和报告例程输出带符号矩阵元。 |
| 双正交结果交接 | 现有 `core/biorthogonal_state_files` | 双正交程序发布轨道、混合文件和 manifest，跃迁程序读取并校验。两族共同使用这套格式，均向下依赖 `core`。[交接契约](../../src/lib/core/biorthogonal_state_files.f90) |
| RCI 重启、积分缓存与求解状态 | `rci_common` | 串行和 MPI 共用 `lookup_slater_integral`、`rci_restart_records`、`ci_restart_units` 和下表中的 RCI 专用状态。网格补丁脚本对库中的重启读入路径应用 ACCY 设置。[重启记录](../../src/apps/ci-solver/common/rci_restart_records.f90) · [补丁登记](../../scripts/patch_grasp_grid.py) |
| 普通 SCF 过程与共享状态 | `rmcdhf_common`、现有 `grasp_shared` | 该库承接普通串行/MPI 的 31 组候选。`scf_damping_factors`、`orbital_lagrange_multipliers`、`scf_orbital_order` 等状态继续由 `grasp_shared` 提供同一实例。普通 MPI 的 MCP 收缩与读盘逻辑仍归其调用方。 |
| RANGULAR 摘要与 MCP 生成状态 | `rangular_support` | 两版共用摘要、`rangular_profile`、`locate_mcp_restart_position`、`mcp_generation_options` 和 `angular_coefficient_channels`。 |
| 同位素角缓存 | 现有 `src/apps/isotope/` | `open_isotope_shift_angular_cache` 已由两个目标从一份源码编译，继续由 isotope 维护一体、二体算符缓存。迁入 `core` 的是 Vinti 计算，isotope 的局部积分数组与 RCI 的查询表各自保留。[同位素缓存](../../src/apps/isotope/common/open_isotope_shift_angular_cache.f90) |
| 跨应用基础状态与 MPI 分片 | 现有 `grasp_shared`、`grasp_mpi` | 共享基组、径向网格、波函数、容量和 BLAS/LAPACK 接口留在基础层。`mpi_indexed_mcp` 由生成和读取分片的程序共用，批次号广播、身份校验、完成屏障留在 MPI 层。若以后有串行读者，可单独提取记录布局与标签解码，保留现有 MPI 接口。[MPI 分片实现](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/mpi/mpi_indexed_mcp.f90) |

下表的 16 个状态模块原位于 `grasp_shared`，生产调用方只有 `rci` 与 `rci_mpi`。它们已随 RCI 消费过程迁往 `rci_common`，每个可执行文件只保留一份可变状态。

| RCI 用途 | 当前模块 |
| --- | --- |
| 重启位置、预运行和前一组本征向量 | `rci_matrix_file_position`、`rci_prerun_settings`、`scf_previous_eigenvectors` |
| Breit 与库仑积分 | `breit_bessel_cache_keys`、`breit_core_occupations`、`breit_integral_tables`、`breit_rank_offsets`、`coulomb_integral_table`、`coulomb_rank_offsets`、`distributed_slater_integrals` |
| 单电子、核与 QED 修正 | `hydrogenic_radial_components`、`kinetic_energy_integral_table`、`nuclear_charge_distribution`、`qed_orbital_cutoffs`、`vacuum_polarization_integral_table`、`vinti_integral_table` |

**文件锁与校验。** Rust 的 `state_file_ffi.rs` 向双正交交接模块提供文件 SHA-256、共享锁、排他锁及解锁。Fortran 的 C 绑定集中在 `core/state_file_services`，Rust 通过 `state-file-ffi` 独立控制这三个入口。Suite 构建显式启用 `state-file-ffi` 和 `descriptor-ffi`，继续通过 `libcsf_descriptor.a` 交付 `grasp_file_sha256`、`grasp_lock_state_files`、`grasp_unlock_state_files`。Cargo 默认构建也启用这两个功能。将来独立交付文件服务时再设子库。[Rust 入口和功能开关](../../rust/src/lib.rs) · [文件服务实现](../../rust/src/state_file_ffi.rs)

各库只依赖下层库。若候选过程还调用应用私有实现，先移入其已确认共用的依赖，或让调用方传入具体数据或已有过程接口。RCI 的 `build_nuclear_charge_distribution` 已核对两版的双精度内建函数调用，并与调用它的 `prepare_correction_integral_tables` 一同迁库。[现有库与依赖配置](../../CMakeLists.txt) · [共享库命名与接口](../implemented/design-0006-shared-library-naming.md)

用 `setup_fortran_modules` 为新库分配独立的模块目录，用 `target_link_libraries_Fortran` 向消费目标提供所需的 `.mod`。像 `open_summary_file_interface`、`write_input_summary_interface` 这样的名字在多个家族中含义不同，移入库时使用家族限定的模块名，并同步修改相应调用方。每个最终目标的模块搜索路径上，同名模块只允许一个提供者。每批同步修改库和应用的 CMake 清单、现行 Makefile 与 `BUILDCONF.sh`、直接编译这些文件的测试，以及应用 README。完成切换后删除该批已迁移的应用副本。[应用测试构建清单](../../test/CMakeLists.txt) · [F2018 测试构建清单](../../test/f2018/CMakeLists.txt)

## 实施顺序

1. **先解开描述符路径依赖。已完成。** 将 `descriptor_path(state_name)` 的实现移到 `core/calculation_state_files`。带尾随空格的实参先 `trim`，显式的 `.parquet` 路径直接返回，普通态名交给已有的 `descriptor_input_path` 生成 `<态名>_desc.parquet`。让 `csf_full_basis_reader`、`rci_csf_block_reader` 和 `rmcdhf_csf_input` 都从路径模块导入该函数。`rmcdhf_csf_input` 同名转导这个过程，兼容现有源码的 `USE`。完整基组读取器与 RCI 分块读取器应能在不提供 `rmcdhf_csf_input.mod` 的情况下编译。核对两种输入形式后再开始步骤 2。留在 `core` 的 `load_rmcdhf_descriptors` 和 `rmcdhf_csf_symmetry` 继续服务串行和 MPI 入口。[保留的 RMCDHF 导出](../../src/lib/core/rmcdhf_csf_input.f90) · [路径实现](../../src/lib/core/calculation_state_files.f90) · [完整基组读取器](../../src/lib/core/csf_full_basis_reader.f90) · [RCI 分块读取器](../../src/lib/core/rci_csf_block_reader.f90)
2. **迁移 Vinti 径向积分。已完成。** 将一份 `vinti_radial_integral` 移入 `core`，保留 `vinti_radial_integral_interface` 接口，沿用其调用签名、径向工作数组、积分上界与求积次序。迁移前，`isotope` 和 `isotope_mpi` 编译同一份文件，另有 `rci`、`rci_mpi` 各自编译的副本。四个目标一起切换到库实现，删除三份应用副本并更新引用。用具有非零比质量位移贡献的输入对照迁移前后结果。[公共实现](../../src/lib/core/vinti_radial_integral.f90)
3. **双正交、跃迁和 RANGULAR。已完成。** 迁移 56 组整文件候选，并按归属表移动角缓存与专用状态。双正交库共享 `invert_dense_submatrix`，MPI 应用在矩阵奇异时调用原有的 `abort_input_mpi`。跃迁串行与 phase 共用 `transition_serial`，网格脚本统一更新两者的 `read_transition_options`。RANGULAR 的 `locate_mcp_restart_position` 使用已有串行版的 `POINTER, INTENT(IN)` 形参，该例程只写入指针目标的计数元素。
4. **RCI 与普通 RMCDHF。已完成。** RCI 迁入 38 组整文件候选、8 个仅有双精度内建函数拼写差异的依赖、重启记录及 16 个专用状态模块。`rci` 和 `rci_mpi` 显式链接同一份 `rci_breit_collector` 对象，只保留绝对值严格大于 `angular_tolerance` 的系数。Breit 支持库继续提供默认入口。`write_ci_eigenvectors` 作为外部诊断过程保存在 `librci_common.a`。普通 RMCDHF 的 31 组候选进入 `rmcdhf_common`，串行和 MPI 各自保有 SCF 驱动和 MCP 读取路径。[RCI 库](../../src/apps/ci-solver/common/CMakeLists.txt) · [普通 SCF 库](../../src/apps/mcdhf/common/CMakeLists.txt) · [迁移来源校验](../reference/rmcdhf_shared_procedures_snapshot.json)
5. **提取跨家族的共同计算和文件服务。已完成。** 各应用复用下表中的 `core` 过程和状态文件 C 绑定。下表列出的是局部重复，整文件候选仍为 126 组。

| 调用方 | 共用实现 | 应用继续负责的行为 |
| --- | --- | --- |
| `isotope`、`rdensity`、`hyperfine`、`gj` 及其 MPI 版 | `property_radial_grid` 读取光速和一阶微扰选项，初始化点核/有限核和自定义网格，并在交互输入之后由 H 计算 ACCY。网格补丁统一登记此文件。 | 各入口读取原有核参数与波函数。isotope、hyperfine 和 gj 仍在两者之间计算核库仑势。[网格契约](../implemented/design-0003-shared-grid-parameters.md) · [共用实现](../../src/lib/core/property_radial_grid.f90) |
| 双正交 `calculate_orbital_overlap_matrix` 与跃迁 `calculate_biorthogonal_overlap` | `weighted_radial_overlap` 使用两轨道有效网格上界的较小值构造被积函数，清零首元素并执行原有求积。 | 双正交在每对轨道求积前清零整个工作数组。各入口保留 κ 筛选、输出格式与 MPI 输出条件。[共用实现](../../src/lib/core/weighted_radial_overlap.f90) |
| `hyperfine`、`isotope`、`rdensity`、`jj2lsj` 的 `read_mixing_blocks`，以及复用 hyperfine 读取器的 `gj` | `mixing_file_format` 装配活跃块的 J/宇称、能量与系数，累计加权块能量。 | 各读取器保留原有基组身份、J/宇称、重复根、向量归一化、索引宽度及中止处理。[共用实现](../../src/lib/core/mixing_file_format.f90) |
| `isotope` 与 `rdensity` 的 `configure_debug_output` | `property_debug_output` 复用调试标志初始化、文件选择及打开失败后的重试流程。 | 各入口传入程序名、默认文件名和输出单元。[共用实现](../../src/lib/core/property_debug_output.f90) |
| 双正交写入与跃迁读取 | `state_file_services` 提供文件 SHA-256 与共享读锁、排他写锁及释放。 | `biorthogonal_state_files` 管理 manifest、输入与输出校验及锁的持有范围。[C 绑定](../../src/lib/core/state_file_services.f90) |

`gj` 和 `gj_mpi` 已直接引用 `hyperfine` 的五个文件。若上述性质输入迁移触及这些文件，四个消费目标（含 `hyperfine`、`hyperfine_mpi`）须一起更新。`rdensity` 已从同一组源文件构建两个目标，其串行和 MPI 并行接口按目标选择。上述已有复用均未计入重复副本。[GJ 构建清单](../../src/apps/gj/CMakeLists.txt) · [RDENSITY 构建清单](../../src/apps/radial-density/CMakeLists.txt)

## 验收与完成条件

2026-11-29，步骤 1–2 以 Suite `4d2f62bd` 为对照，用 GNU Fortran 16.2.0 的 Release 构建验证。迁移前后各通过 13 项 CTest，其中串行 5 项、MPI 8 项，覆盖 V3 输入、普通 RMCDHF 描述符加载、RDENSITY、RCI 重启及 Breit、同位素位移。完整基组和 RCI 分块读取器在模块搜索目录中没有 `rmcdhf_csf_input.mod` 时通过编译检查，同时验证旧 RMCDHF 模块仍可转导 `descriptor_path`。

另用启用比质量位移的 Ni I 输入对照。串行及双进程 MPI 各自比较迁移前后，九个能级的电子因子记录完全一致，RCI 生成的 `.cimix` 逐字节一致。重新配置旧构建目录时清除了应用模块目录里的 Vinti `.mod`。安装检查确认 `libcore.a` 及 `lib/core/vinti_radial_integral_interface.mod` 均可用。

2026-11-29，步骤 3 在步骤 1–2 完成后的工作树上实施。GNU Fortran 16.2.0 的 Release 构建通过了仅串行、仅 MPI 应用及串行与 MPI 同时启用三种配置。迁移后 22 项 CTest 全部通过。迁移前对应范围 23 项通过，原两份带状矩阵求逆精度测试在迁移后使用同一个库实现和测试入口。

迁移前后，串行、phase 及双进程 MPI 在两个 E1/M1 用例生成的跃迁报告与双正交 `.wfn`、`.mix` 逐字节一致，phase 仍反映本征向量符号翻转。RANGULAR 串行和双进程 MPI 的 MCP 稀疏结构、记录标签和系数对照误差为零。增量验证确认旧目录的 `.mod` 会清理。安装后的 `libbiorthogonal_common.a` 可由独立 Fortran 调用程序链接。

2026-11-29，步骤 4 用 GNU Fortran 16.2.0 Release 构建通过仅串行、仅 MPI 应用及混合三种配置。迁移前后各 41 项 CTest 通过。候选覆盖 RCI 的 1、2、4-rank 重启，Breit 筛选阈值及两侧浮点值，QED 边界，普通 RMCDHF 权重、串行 MCP 与 MPI 索引分片。两版 RCI 用包含 Breit、质量位移和 QED 的同一输入生成逐字节一致的重启文件和 `.cimix`，候选也成功从迁移前的重启文件恢复同一结果。普通 RMCDHF 的串行和双进程 MPI 各跑两轮 EOL，逐轮能量、`.mix` 和 `.wfn` 一致，MPI 的逐 rank MCP 数据跟踪也逐字节一致。

2026-11-29，步骤 5 使用 GNU Fortran 16.2.0 Release 构建验证，覆盖仅串行、仅 MPI 应用和混合配置。迁移前后各通过 25 项 CTest，其中串行 15 项、MPI 10 项。另通过 Rust CTest。双基组 MPI 测试使用较短的工作区路径，以满足现有 MPI 工作路径长度限制。

点核、有限核和自定义网格的输入提示、ACCY 和径向数组前后字节一致。调试开关、默认文件名及打开失败后重试的输出一致。连续求积覆盖不同的轨道网格上界和积分工作区尾部。普通串行、phase、双进程 MPI 的 E1/M1 报告和交接 `.wfn`、`.mix` 字节一致，phase 保留本征向量翻转引起的符号变化。串行与双进程 MPI 保留重复 ASF 根、非有限系数与未归一化向量的原有错误诊断。

两个 Rust 功能分别构建时各自导出对应的 C 符号。Suite 归档的 15 个 `grasp_*` 与 `rcsfs_*` 导出前后一致。外部 C 调用验证固定长度 SHA-256、共享和排他锁、释放后再次加锁。跃迁回归也验证了篡改交接文件后的摘要拒绝。安装检查覆盖 `libcore.a`、新增 `.mod` 和 `libcsf_descriptor.a`。

逐项核查附录的 126 组候选均已使用库实现。对同一范围的 18 个应用目录复扫，未检出剩余的跨目录整文件重复。Breit 支持库继续提供默认系数收集器，RCI 使用具有筛选阈值的实现，相关回归见步骤 4。

复核后，将普通串行和 MPI 的 `solve_radial_orbital` 合入 `rmcdhf_common`。两版原实现只有一处重复的容量常量导入差异，公共实现沿用串行源码，两版各自的 MCP 读取路径仍由应用驱动负责。Apple 平台通过 `csf_descriptor` 链接 CoreFoundation。备用容量测试在独立编译清单中加入了输入错误处理模块。macOS 上使用 GNU Fortran 16.2.0 干净构建，通过 125 项 CTest 及 7 项按范围筛选的补充检查。普通串行和双进程 MPI 各跑两轮 EOL，迁移前后能量、`.mix`、`.wfn` 和 MPI 逐 rank MCP 跟踪一致。

在工作区 `temp/tests/` 中分别保留修改前和候选构建，用相同的 GNU Fortran 16、编译选项、输入和 MPI 进程数做同一变体的前后对照。覆盖仅串行、启用 MPI 且关闭可选串行应用、串行与 MPI 同时启用三种配置。测试中显式编译生产源码、注入同名测试替身或启用诊断编译标志的目标应沿用各自的测试语义。尤其核对 `descriptor_weights_*`、`descriptor_merge_*`、`f2018_rk_count` 和 `f2018_bndinv_precision` 的链接库。

复核后的波函数读取与角系数排序按家族归并到 `biorthogonal_common` 和 `transition_common`。跃迁串行及 phase 保留初末态加载提示，MPI 保留原有的轨道列表和错误诊断。MPI 调用方传入进程数及 rank，双正交空首 κ 组沿用短记录头。仅串行、仅 MPI 及混合构建通过，混合构建通过 16 项相关 CTest。普通串行、phase 和 1、2 进程 MPI 的角缓存与输出文件前后字节一致，候选程序成功复用迁移前的角缓存。

收尾复核后，双正交和跃迁的五份 Makefile 改用 Suite 实际的归档名与模块目录。RCI 共用的 Make 规则在库的 `.mod` 更新时重新编译对象，只有归档更新时重新链接。双正交初末态有限核的径向原点指数按 `|κ|` 初始化，点核公式保持原样。七份 Makefile 的生成对照和干净构建通过，混合配置的 126 项 CTest 及 7 项补充检查全部通过。CMake 与 Make 的 Breit 修正结果、重启文件和 MPI 角缓存前后字节一致，旧缓存和重启记录可继续读取。

后续将两版 RCI 的 Slater 查询归入 `rci_common`，将三版跃迁的初末态 LSJ 标签读取归入 `transition_common`。RCI 多极阶参数统一为只读，轨道索引的规范化及查询失败诊断保持原样。两套 MPI 应用继续链接 `grasp_mpi`。GNU Fortran 16.2.0 Release 混合构建通过 34 项相关 CTest，七份旧 Makefile 的生成对照和干净构建均通过。迁移前后的 RCI `.cimix`、重启文件、三版跃迁的 LSJ 报告及同进程数的角缓存逐字节一致。旧重启和角缓存可继续读取，LSJ 文件缺失和为空时沿用原处理，phase 版仍输出带符号矩阵元。

初末态 LSJ 入口现调用同一解析例程。每条级记录在写入数组前检查索引，正常结束时检查标签级数与混合文件一致，级数过多或过少都会报告文件名、预期级数和已读级数。RCI 与跃迁的旧 Makefile 检出应用目录中的退役模块后，会清理指定的 `.mod` 并重编译应用对象。五个受影响的 Make 目标使用迁移前的模块验证了并行清理顺序和编译失败后的重试。混合配置通过 126 项 CTest 及 7 项按范围筛选的补充检查。

LSJ 跃迁概率写入统一由 `transition_common` 提供，保留各版的诊断文本和原有行尾空格，phase 主报告继续输出带符号矩阵元。RCI 的自能积分计算由 `rci_common` 提供，MPI 入口仍由 rank 0 选定主量子数截止后广播。两套 MPI 应用继续链接 `grasp_mpi`。本轮 35 项相关 CTest 和七份旧 Makefile 的干净构建全部通过。以三个自能截止值对照串行和 1、2、4 进程 MPI 结果，迁移前后的 `.cimix` 和重启文件逐字节一致，旧文件可继续用于重启。

LSJ 写入恢复原有八参数接口，MPI 诊断使用单独入口，两个入口共用报告计算和格式。分别安装两个跃迁子库的任一个时都会清理前缀中的退役 LSJ 模块。串行和 phase 的 Make 依赖跟踪旧模块所在目录，删除旧 `.mod` 即可触发受影响对象的重编译。两种安装顺序均通过升级验证，原接口编译的对象可直接链接新库。升级后完整回归通过 126 项 CTest 及 7 项补充检查。

旧 Makefile 现记录串行和 phase 的跃迁计算对象在编译时选中的 LSJ 模块路径。所选路径变化会触发重编译，成功链接后才清除待链接记录。GNU Make 3.81 上，分别安装两个跃迁子库的四个同秒用例均触发重编译和链接，即使归档及当前 `.mod` 的时间戳保持原样。就地升级验证后，完整串行和 MPI 回归通过 126 项 CTest 及 7 项补充检查。

2026-11-29，在 Suite `0c0ea2bc` 的工作树上完成构建和升级复核。启用串行应用时，从任一跃迁子库目录安装会成套更新两个归档和模块。用真实旧前缀分别升级后，串行和 phase 的链接映射均确认初态标签、末态标签和 LSJ 报告过程来自 `transition_common`。同时间戳的旧归档及模块也会替换。仅 MPI 构建可在独立前缀安装。若前缀中的串行归档仍含旧 LSJ 过程，安装程序会提示用启用串行应用的构建升级。[安装回归](../../test/test_transition_install.py)

三版 LSJ 报告统一调用 `transition_lsj_probability`，各调用方显式传入诊断提示。新模块的链接符号要求用新接口编译调用对象。旧 Makefile 比对所用 LSJ 模块的路径和内容，以及已链接的跃迁归档内容。模块接口变化时重新编译，归档变化时重新链接，两种判定都覆盖同秒安装。GNU Make 3.81 下三版分别通过两个安装入口的就地升级验证，随后完整串行和 MPI 回归通过 142 项 CTest。

RANGULAR 和普通 RMCDHF 的四个 Make 目标均使用 Suite 模块目录及归档名。四组 `BUILDCONF.sh` 重新生成的清单与仓库文件逐字节一致，干净构建及串行、MPI 状态文件工作流通过。双正交和跃迁的 MPI Make 目标在并行编译前移除旧排序接口。GNU Fortran 16.2.0 的 Release 串行与 MPI 混合构建通过全部 152 项 CTest，包含 6 项旧 Make 构建回归及 1 项跃迁库安装回归。[Make 回归](../../test/test_legacy_make.py)

| 批次 | 现有回归入口 | 对照重点 |
| --- | --- | --- |
| 描述符路径 | `descriptor_input_rmcdhf`、`descriptor_input_rmcdhf_mpi`，配合路径函数对照 | `case` 得到 `case_desc.parquet`，`subdir/input.parquet` 原样保留，覆盖尾随空格。两种读取器均只从 `calculation_state_files` 导入路径过程。 |
| Vinti、RCI | `isotope_shifts_serial/mpi`、`rci_mpi_breit`、`rci_restart_serial`、`rci_restart_mpi_1/2/4` | 比质量位移、Breit 系数筛选、能级与混合系数、基准重启文件读回、单实例的缓存与重启状态 |
| 双正交与跃迁 | `biorthogonal_states_serial/mpi`、`radiative_transitions_serial/phase/mpi`、`descriptor_merge_*` | 轨道顺序错误、初末态维数不同、输出波函数与混合系数、弱线与相位翻转 |
| RANGULAR | `rangular_pair_coefficients`、`rangular_mpi_descriptors` | 相同 CSF 对的 MCP 标签、系数次序与数值，摘要路径及格式 |
| 普通 RMCDHF | `descriptor_weights_rmcdhf`、`descriptor_weights_rmcdhf_mpi` 及普通两版 SCF 小算例 | AL/EOL 权重、逐轮能量与停止原因、最终 `.mix`、`.wfn` 和摘要 |
| 网格、混合块与性质输入 | `grasp_grid_patcher`、`rdensity_serial_regression`、`rdensity_mpi_*`、`hyperfine_constants_serial/mpi`、`lande_factors_serial/mpi`、`jj2lsj_parallel_regression` | 默认和自定义网格、不同块布局、损坏输入、性质结果及 MPI 错误传播 |

安装验收在临时前缀检查新库的归档名、模块目录和实际链接目标，用一个最小外部 Fortran 调用程序导入已迁移模块并链接。对既有模块换库，记录新的模块搜索目录和链接依赖，验证增量安装时旧 `.mod` 不会遮蔽新模块。缓存按基准验证命中、失效、重算后输出及串行/MPI 各自的键。双正交交接另验锁和摘要，RCI 另跑 `grasp_grid_patcher` 的补丁与恢复测试。

同一构建条件下，对确定性二进制及文本数据段做逐字节比较。对于带时间或运行路径的输出，分开比较结构与数值字段。重新配置已有构建目录时，也要检查旧 `.mod` 和静态库成员是否干扰链接。跨 rank 对照沿用对应测试已有的容差。保留带符号矩阵元的符号。每批记录迁入库的过程与状态、实际消费者、测试结果和剩余副本。完成时复扫相同的 18 个目录，逐组交代 126 项是已共享、复用既有库过程，还是因具体的 ABI 或行为差异保留。对后者记录差异及覆盖用例。[CTest 入口](../../test/CMakeLists.txt) · [RMCDHF 对照工具](../../test/rmcdhf/README.md)

## 附录 · 整文件候选清单

以下为迁移前的源文件清单，名称省略 `.f90`。每节的目录组合对应上表的一行。迁入后的库模块名按其职责确定。

### `isotope`、`rci`、`rci_mpi`（1 组）

`vinti_radial_integral`。

### `biorthtransform`、`biorthtransform_mpi`（21 组）

`build_subshell_transformation_matrix`、`combine_upper_lower_factors`、`combine_vectors`、`copy_state_csf_data`、`copy_vector`、
`factor_lower_upper`、`fill_vector`、`final_state_radial_integral`、`find_integer_extremum`、`initial_state_radial_integral`、
`interpolate_final_orbital`、`interpolate_initial_orbital`、`invert_banded_matrix`、`multiply_submatrices`、`print_matrix_symmetry`、
`scale_vector`、`sum_integer_vector`、`transpose_matrix`、`vector_inner_product`、`write_matrix`、
`write_transformed_radial_wavefunctions`。

### `rtransition`、`rtransition_mpi`、`rtransition_phase`（14 组）

`build_transition_bessel_functions`、`check_transition_mixing_coefficients`、`map_merged_orbitals`、`read_transition_mixing_coefficients`、`resize_transition_coefficient_arrays`、
`resize_transition_integral_arrays`、`resize_transition_label_arrays`、`resize_transition_matrix_arrays`、`right_csf_intermediate_coupling`、`right_csf_parity`、
`right_csf_subshell_occupation`、`right_csf_subshell_quantum_number`、`right_csf_two_j_plus_one`、`single_particle_transition_element`。

### `rtransition`、`rtransition_phase`（18 组）

`calculate_biorthogonal_overlap`、`load_final_lsj_labels`、`load_final_transition_basis`、`load_initial_lsj_labels`、`load_initial_transition_basis`、
`merge_transition_basis_records`、`merge_transition_csf_bases`、`open_transition_angular_cache`、`read_final_radial_wavefunctions`、`read_initial_radial_wavefunctions`、
`read_multipole_options`、`read_transition_angular_coefficients`、`read_transition_options`、`sort_transition_angular_coefficients`、`write_lsj_transition_probability`、
`write_transition_angular_coefficients`、`write_transition_csf_weights`、`write_transition_level_energies`。

### `rtransition`、`rtransition_mpi`（1 组）

`write_input_summary`。

### `rci`、`rci_mpi`（38 组）

`accumulate_closed_shell_breit`、`breit_radial_integral`、`breit_radial_integral_1`、`breit_radial_integral_2`、`breit_radial_integral_3`、
`breit_radial_integral_4`、`breit_radial_integral_5`、`breit_radial_integral_6`、`build_qed_self_energy`、`build_vacuum_polarization`、
`calculate_vacuum_polarization_integral`、`calculate_vinti_integral`、`ci_restart_units`、`collect_breit_angular_coefficient`、`configure_ci_debug_output`、
`coulomb_radial_integral`、`evaluate_breit_hartree_z`、`find_breit_integral_index`、`hydrogenic_radial_overlap`、`hydrogenic_self_energy_factor`、
`kinetic_energy_integral`、`lookup_breit_radial_integral`、`mohr_self_energy_factor`、`one_electron_integral`、`prepare_correction_integral_tables`、
`radial_density_ratio`、`read_ci_level_selection`、`reduce_sparse_matrix_product`、`satisfies_breit_group1_triangle`、`satisfies_breit_group2_triangle`、
`satisfies_coulomb_triangle`、`tabulate_breit_integrals_1`、`tabulate_breit_integrals_2`、`tabulate_slater_integrals`、`vacuum_polarization_integral`、
`write_ci_eigenvectors`、`write_hamiltonian_records`、`write_level_energies`。

### `rmcdhf`、`rmcdhf_mpi`（31 组）

`apply_lagrange_constraints`、`apply_off_diagonal_integrals`、`basis_csf_parity`、`basis_csf_two_j_plus_one`、`build_radial_inhomogeneous_terms`、
`build_variation_source_term`、`calculate_deferred_corrections`、`clear_radial_inhomogeneous_terms`、`csf_density_matrix_element`、`damp_orbital_update`、
`direct_angular_coefficient`、`energy_outside_bounds`、`estimate_orbital_energy`、`evaluate_radial_self_consistency`、`exchange_angular_coefficient`、
`find_least_consistent_orbital`、`finish_summary`、`integrate_radial_inward`、`integrate_radial_outward`、`open_summary_file`、
`orthogonalize_same_kappa_orbitals`、`orthogonalize_to_more_consistent_orbitals`、`print_radial_wavefunction`、`print_scf_results`、`read_al_level_weights`、
`solve_radial_eigenvalue`、`update_trial_orbital_energy`、`write_csf_weights`、`write_input_summary`、`write_scf_energies`、
`write_scf_radial_wavefunctions`。

### `rangular`、`rangular_mpi`（2 组）

`open_summary_file`、`write_input_summary`。

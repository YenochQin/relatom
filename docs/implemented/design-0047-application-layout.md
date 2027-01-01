# RelAtom 应用目录与 Fortran 模块迁移

[Plan 0037](../archive/plan-0037-grasp-shared-module-ownership.md#closeout) 以 RelAtom `3e9094ca637f3d4544af9533936c8957f0932a12` 和当时的工作树为基线。已有的命令名、输入、输出格式和 MPI 划分保持不变。直接编译源码或链接静态库的用户需要更新路径并重新编译。

## 正式程序和诊断工具

- [单层配置](../../manual/config.md)中的 `conf` 和相应程序表是计算参数的唯一来源。默认读取启动目录的 `relatom.toml`，也可用 `-c FILE` 指定另一份文件。`energy-levels` 沿用原有接口，其[交互读取模块](../../src/apps/energy-levels/energy_input.f90)只属于该程序。
- [诊断构建](../../src/diagnostics/CMakeLists.txt)显式选择普通源文件，对应目标使用 `_diag` 或 `_observed` 后缀。诊断模块、测试模块与正式模块的编译目录彼此隔离。`cmake --install` 只安装正式接口和工具。
- [实施归档](../archive/plan-0040-application-separation-completed.md#按程序查阅)按程序列出数值边界和回归入口。[阶段证据](../reviews/evidence-0158-application-separation.md)区分源码覆盖、二进制检查和算例验证。[Plan 0040](../archive/plan-0040-application-separation.md) 收录联合验收清单。

## 找到实现

同一功能的入口归入同一个应用根目录。下表的链接指向负责注册入口的构建清单。串行代码在 `serial/`，MPI 专用过程在 `mpi/`，两者共用的实现放在 `common/`。目录名与编译目标名分别管理。

| 应用 | 串行与并行目标 | 公共实现 |
| --- | --- | --- |
| [mcdhf](../../src/apps/mcdhf/CMakeLists.txt) | `mcdhf`、`mcdhf_mpi` | [rmcdhf_common](../../src/apps/mcdhf/common/CMakeLists.txt) 维护 SCF、径向试解和诊断 |
| [ci-solver](../../src/apps/ci-solver/CMakeLists.txt) | `ci-solver`、`ci-solver_mpi` | [rci_common](../../src/apps/ci-solver/common/CMakeLists.txt) 和优先于默认实现的 `rci_breit_collector` 对象 |
| [spin-angular](../../src/apps/spin-angular/CMakeLists.txt) | `spin-angular`、`spin-angular_mpi` | [rangular_support](../../src/apps/spin-angular/common/CMakeLists.txt) 维护生成、排序和写出。[正式运行库](../../src/apps/spin-angular/runtime.cmake)和[独立诊断程序](../../src/diagnostics/apps/spin-angular/CMakeLists.txt)使用[共用角代数](../../src/lib/spin_angular/CMakeLists.txt) |
| [biorthtransform](../../src/apps/biorthtransform/CMakeLists.txt) | `biorthtransform`、`biorthtransform_mpi` | [biorthogonal_common](../../src/apps/biorthtransform/common/CMakeLists.txt) 维护双正交变换、J 选择和对应报告 |
| [transition](../../src/apps/transition/CMakeLists.txt) | `transition`、`transition_phase`、`transition_mpi` | [transition_common](../../src/apps/transition/common/CMakeLists.txt) 提供通用实现。两个串行入口共用 [transition_serial](../../src/apps/transition/serial/CMakeLists.txt) |
| [hyperfine](../../src/apps/hyperfine/CMakeLists.txt) 与 [gj](../../src/apps/gj/CMakeLists.txt) | `hyperfine`、`hyperfine_mpi`、`gj`、`gj_mpi` | gJ 直接复用 HFS 的输入、混合、单电子、径向积分和调试共五个文件 |
| [isotope](../../src/apps/isotope/CMakeLists.txt) | `isotope`、`isotope_mpi` | 共编性质计算源码。独立的 `isotope-line-shift` 仍在根目录 |
| [radial-density](../../src/apps/radial-density/CMakeLists.txt) | `radial-density`、`radial-density_mpi` | 共编主程序和计算源码，各自只选择一个 `density_parallel` |

新增源码时先选择持有其状态的目标，再将文件加入该目标的显式清单。没有独立公共库的程序可把 `common/` 中的源文件分别编进两个目标。不要把两组同名实现或各自的私有 `.mod` 同时放进一个目标。应用内的 `mpi/` 调用通用的 [mpi_module](../../src/lib/mpi/CMakeLists.txt)。关闭串行入口时，MPI 和独立测试所需的公共目标仍可用。单入口应用不需要空的变体目录。

旧 Make 入口在对应的 `serial/` 或 `mpi/`，初猜工具仍在应用根目录。跃迁的标准入口使用 [Makefile](../../src/apps/transition/serial/Makefile)，相位入口在同一目录用 `make -f Makefile.phase`，各自记录模块和归档依赖。编译命令及链接记录按 CMake 目标查询，不从可执行文件名推导源码路径。

## 外部调用方升级

基础库由 `grasp_shared` 改名为 [relatom_base](../../src/lib/relatom_base/CMakeLists.txt)。Unix 归档为 `librelatom_base.a`。构建目录的模块路径是 `<build>/modules/<目标>/`，安装目录是 `<prefix>/lib/<目标>/`。按 `use` 的实际提供方增加模块搜索路径，并按使用方在前、提供方在后的顺序链接。库名与应用源码目录名可能不同。

在独立目录中使用与 Suite 相同的编译器、整数接口和库配置重新编译调用方。以下示例在工作区根目录运行，`prefix` 指向实际安装前缀，`work` 是已准备好的测试目录，`consumer.f90` 可采用[安装回归](../../test/test_base_install.py)中的独立调用例。

```fish
set lib "$prefix/lib"
$FC -I"$lib/relatom_base" -I"$lib/core" -I"$lib/rmcdhf_common" \
    "$work/consumer.f90" -L"$lib" -lrmcdhf_common -lcore -lrelatom_base -o "$work/consumer"
"$work/consumer"
```

此例仅测试轨道分配、匹配判断和停止判据。调用其他数值过程时仍需其依赖的 LP64 BLAS/LAPACK、读库或 MPI。建议在空构建目录中完整编译，安装到新前缀。启用串行应用时，安装跃迁库前还需构建 `transition` 和 `transition_phase`。旧版本的文件归属见[显式退役清单](../../cmake/RetiredFortranModules.cmake)。

### 从共享库迁出的完整模块

| 提供目标 | 导入模块 |
| --- | --- |
| `spin_angular` | `angular_recoupling_backup`、`high_j_subshell_term_data`、`subshell_term_multiplicities`、`jj_reduced_coefficients`、`jj_reduced_coefficients_9`、`jj_reduced_coefficients_11`、`jj_tensor_coupling_tables` |
| `core` | `radial_derivative_stencil`、`radial_stepping_coefficients`、`radial_quadrature_weights`、`radial_node_count_settings`、`log_factorial_cache` |
| `rmcdhf_common` | `correlation_orbital_flags`、`expected_orbital_nodes`、`orbital_inversion_flags`、`scf_orbital_order`、`scf_orthogonality_control`、`scf_stopping`、`scf_policy`、`fixed_orbital_flags`、`scf_iteration_state`、`scf_damping_factors`、`block_mean_energies`、`symmetry_block_offsets`、`orbital_lagrange_multipliers`。原 Core 的 `orbital_multiplier` 也在此目标 |
| `biorthogonal_common` | `biorthogonal_subshell_layout`、`biorthogonal_transition_selection` |
| `rci_common` | `breit_frequency_scale` |
| `transition_common` | `transition_matrix_workspace`、`transition_off_diagonal_flags` |
| `jj2lsj_conversion` | [ls_jj_subshell_terms](../../src/apps/jj2lsj/ls_jj_subshell_terms.f90) 的派生类型和常量。该目标供构建树内的 `jj2lsj_omp` 和测试链接。安装前缀含 `.mod`，不提供 `libjj2lsj_conversion.a`。 |
| [wfn-estimator](../../src/apps/wfn-estimator/CMakeLists.txt) | `hydrogenic_screening`、`initial_orbital_selection` 和 `initial_orbital_source` 属于初猜工具的私有源码。单独测试时显式编译相应文件 |

原 `libwavefunction_quality.a` 已退役。[wavefunction-quality](../../src/apps/wavefunction-quality/CMakeLists.txt) 直接编译 `quality_report_format`、`radial_grid_identification`、`radial_snapshot_inspection` 和 `mixing_snapshot_inspection`。检查文件请调用该工具。直接使用四个内部模块的外部程序需要编译这些源码及其依赖。[radial_equation_defects](../../src/diagnostics/apps/mcdhf/common/radial_equation_defects.f90) 的调用方则链接 `rmcdhf_common`。

### 已拆分的接口

| 原数据或调用 | 现行提供方与边界 |
| --- | --- |
| `bessel_function_workspace` | RCI 的 [breit_bessel_workspace](../../src/apps/ci-solver/common/breit_bessel_workspace.f90) 持有光子波数和两组核函数。跃迁的 [transition_bessel_workspace](../../src/apps/transition/common/transition_bessel_workspace.f90) 持有球 Bessel 数组及两个分量乘积。容量直接从 `grasp_parameters` 取得 |
| `hamiltonian_correction_flags`、`csf_block_cutoffs` | 一级开关和通用截断在基础库 `first_order_csf_cutoffs`。RCI 独有的五个修正开关仍由 `hamiltonian_correction_flags` 提供，分块数组归 `rci_csf_cutoffs`，按当前块显式传递标量。生成器的 `active_csf_cutoffs` 留在 `rangular_support` 的 `csf_block_cutoffs` |
| `transition_basis_blocks` | 初末态身份及块数据归跃迁。公共计数 `basis_block_count`（原 `transition_block_count`）及 `cumulative_csf_counts` 归 [csf_basis_blocks](../../src/lib/relatom_base/csf_basis_blocks.f90)。jj2lsj 的三个块数组改为 [jj2lsj_basis_blocks](../../src/apps/jj2lsj/jj2lsj_basis_blocks.f90) 的 `mixing_*_by_block`。RCI 的只写实数映射已移除，保留选根总数检查 |
| `transition_block_indices` | 真正使用的整数 `level_block_indices` 在 [eol_level_blocks](../../src/apps/mcdhf/common/eol_level_blocks.f90)。EOL 选择负责分配与释放 |
| 径向试解和势 | Core 中的 `radial_equation_coefficients` 保存大、小分量方程系数，`radial_potential` 保存 Y 势。MCDHF 的 `radial_dirac_workspace` 保存试解、源项和延迟修正数组，`scf_radial_potentials` 保存交换源 |
| 径向检查与差分 | Core 的 `radial_status` 维护匹配和错误接口，`radial_difference_coefficients` 提供积分表及原点边界。MCDHF 的 `scf_occupations` 提供 `check_occupations`，`calculate_deferred_corrections_interface` 提供 `deferred_correction` |
| 原点解与 MPI 合并 | [非齐次入口](../../src/apps/mcdhf/common/build_radial_inhomogeneous_terms.f90)显式提供伙伴数量、标签、系数和交换源。零项可使用未分配表。齐次与变分分支保持原调用。[gather_origin_partners](../../src/lib/mpi/mpi_origin_partners.f90) 由调用方传入标签、数值、有效长度和容量。按 rank 和首次出现顺序合并，扩容过程归 Core 的 `potential_coefficient_storage` |
| 闭壳层和 MCP 元数据 | `closed_core_subshells` 改为由入口传入预期闭壳层数，与描述符读取值独立校验。原 `rmcdhf_mcp_options` 的两个开关改为 [angular_solver_input](../../src/lib/core/angular_solver_input.f90) 的同名无参查询函数。最大多极阶数直接读 `angular_input%file%header%max_multipole_rank` |
| 专用字段 | SCF 迭代参数和权重归 `scf_iteration_state`。合并轨道的两套反向索引由 `map_merged_orbitals_interface` 维护。角日志、超精细输出和同位素缓存单元分别归 `mcp_generation_options`、`open_summary_file_interface` 和 `open_isotope_shift_angular_cache_interface` |

移除了只写的 `active_symmetry_block`、未消费的 `mcp_input_units`、`mixing_input_unit`、五项 `mixing_file_*_count`、三项旧 SMS 核参数及 `hfsi/hfsd/hfsq`。实际核自旋和核矩仍由 `isotope_properties` 提供。仓内和已知工作区调用方的检查不能覆盖未接入的外部程序。

## 验证入口

- [源码归属](../../test/test_application_layout.py)按编译数据库核对变体、共用文件、额外入口和组件开关。[MCDHF 专项](../../test/rmcdhf/check_source_layout.py)另查同名实现及上游快照。
- [安装回归](../../test/test_base_install.py)把旧接口置于一次性前缀，在升级后检查提供者和无关文件，再编译、链接及运行调用例。
- [网格回归](../../test/test_patch_grasp_grid.py)与[替代容量](../../test/standard_grasp/alternate_capacity.py)检查入口登记、转导和跨库工作区尺寸。只在独立源码副本改网格。

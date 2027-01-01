# RelAtom 基础库与 GRASP 共享库命名

原 `libmod` 曾改名为 `grasp_shared`。Plan 0037 将其公共部分迁入 `relatom_base`，专用模块随实际调用程序分配。完整对照见[程序目录与 Fortran 接口迁移](design-0047-application-layout.md)。

## grasp_shared 变量命名

`grasp_shared` 的变量核定及调用方迁移记录在 [Plan 0009](../archive/plan-0009-fortran-variable-naming.md#grasp_shared-批次)。
编译 Suite 外的 Fortran 调用方时，按[命名清单](../reference/grasp_shared_variable_names_snapshot.json)更新以下接口的引用，并使用现行模块文件。
计算标题、旧调试选项、SMS 核参量、库编译参数和跃迁缓存的 19 处旧字段在同一清单的
`legacy_fields_followup` 中列出。按关键字调用 `resize_transition_matrix_arrays` 时使用现行的缓存形参名。

| 接口 | 现行命名 |
| --- | --- |
| 双正交 J 筛选 | `restrict_j_symmetries_flag`、`selected_initial_j_count`、`selected_final_j_count` 及对应的 `selected_*_two_j_plus_one` 数组。 |
| 共享调试 | `closed_shell_breit_debug_flag`、`angular_debug_flags`、`general_debug_flags`。 |
| jj 子壳层查表 | `term_counts_by_row`、`term_offsets_by_row`、`term_quantum_triples`、`term_table_row_count`。 |
| LS–jj 系数 | `subshell_term_ls%term_index` 和 `ls_jj_me` 中按 LS 项及低、高 $j$ 伙伴区分的量子数域，系数表示使用 `coefficient_prefactor`、`ratio_numerator`、`ratio_denominator`。 |

## 模块和文件迁移

原命名批次基于 2026-11-20 的 Suite 工作树 `2d4c721`。下表现名包含 Plan 0037 的变更。

| 项目 | 原名 | 现名 |
| --- | --- | --- |
| 源码目录 | `src/lib/libmod/` | [`src/lib/relatom_base/`](../../src/lib/relatom_base/) |
| CMake 目标 | `mod` | `relatom_base` |
| 静态库 | `libmod.a` | `librelatom_base.a` |
| 链接参数 | `-lmod` | `-lrelatom_base` |
| 构建模块目录 | `<build>/modules/mod/` | `<build>/modules/relatom_base/` |
| 安装模块目录 | `<prefix>/lib/mod/` | `<prefix>/lib/relatom_base/` |

每个 `.f90` 文件定义一个同名模块。文件名和模块名使用小写 snake_case，按数据或功能命名。
`*_state` 表示计算过程维护的状态，`*_workspace` 表示可反复使用的工作区，`*_table` 表示按索引访问的数据。
保留 CSF、SCF、RCI、QED 和 jj/LSJ 等领域缩写。当前面向用户的角系数数据名称为“自旋角系数”。

安装路径中的 `<prefix>` 指 CMake 配置时设置的 `CMAKE_INSTALL_PREFIX`。

库名和模块名是链接接口的一部分。外部 Fortran 调用方需要按下表更新 `USE`，
使用新的 `.mod` 文件重新编译，并链接 `librelatom_base.a`。专用模块还需链接对应的提供库，应用私有模块见上方接口迁移表。
`grasp_parameters` 转导 `cal_constants` 中的六个语义容量常量。
`npar_C.f90` 中的两个独立模块各自迁移到同名文件。
历史版本另有一份未编入应用的内存分析实现，现已移除。

下表中指向 `biorthogonal_common`、`transition_common` 或 `rangular_support` 的模块随各自应用库安装。外部 Fortran 调用方使用其模块目录并链接相应静态库。[应用迁库计划](../archive/plan-0007-shared-application-procedures.md)

以下是原命名批次的历史验证。GNU Fortran 15.3 构建通过。Release 启用串行、MPI 和 jj2lsj OpenMP，110 项 CTest 全部通过。
串行 Check 的 70 项测试全部通过，Rust 描述符读库测试在 Release 中执行。
安装验证核对了 109 份 `.mod`，并使用安装产物编译、链接和运行了一个独立的 Fortran 调用程序。

## 文件与模块对照

| 原文件 | 原模块 | 新模块和源文件 | 职责 |
| --- | --- | --- | --- |
| `AME_C.f90` | `ame_c` | `angular_matrix_element_workspace` 已从 `grasp_shared` 的构建和安装中移除。[外部调用方迁移](../archive/plan-0012-grasp-shared-legacy-fields.md#外部调用方迁移) | Angular matrix element indices and work arrays |
| `bcore_C.f90` | `bcore_c` | [`breit_core_occupations`](../../src/apps/ci-solver/common/breit_core_occupations.f90) | Core occupations used for Breit contributions |
| `bess_C.f90` | `bess_c` | [breit_bessel_workspace](../../src/apps/ci-solver/common/breit_bessel_workspace.f90) 与 [transition_bessel_workspace](../../src/apps/transition/common/transition_bessel_workspace.f90) | 按 RCI 和跃迁分别保存工作数组 |
| `bilst_C.f90` | `bilst_c` | [`breit_integral_tables`](../../src/apps/ci-solver/common/breit_integral_tables.f90) | Indices and values for the six Breit integral types |
| `biorb_C.f90` | `biorb_c` | [`biorthogonal_orbital_sets`](../../src/lib/relatom_base/biorthogonal_orbital_sets.f90) | Initial and final orbital and basis metadata |
| `blim_C.f90` | `blim_c` | [`rci_prerun_settings`](../../src/apps/ci-solver/common/rci_prerun_settings.f90) | CSF limits and coefficient thresholds for the RCI prerun |
| `blk_C.f90` | `blk_c` | [csf_basis_blocks](../../src/lib/relatom_base/csf_basis_blocks.f90)、[transition_basis_blocks](../../src/apps/transition/common/transition_basis_blocks.f90) 和 [jj2lsj_basis_blocks](../../src/apps/jj2lsj/jj2lsj_basis_blocks.f90) | 公共、跃迁和 jj2lsj 分块 |
| `blkidx_C.f90` | `blkidx_c` | [eol_level_blocks](../../src/apps/mcdhf/common/eol_level_blocks.f90) | EOL 根到对称块的整数映射 |
| `buffer_C.f90` | `buffer_c` | [`angular_coefficient_buffer_state`](../../src/lib/relatom_base/angular_coefficient_buffer_state.f90) | Angular coefficient buffer capacity, labels, and values |
| `cffmat_C.f90` | `cffmat_c` | `final_orbital_rotation_matrix`（已从应用库移除） | Final-state orbital rotation coefficients |
| `ciimat_C.f90` | `ciimat_c` | `initial_orbital_rotation_matrix`（已从应用库移除） | Initial-state orbital rotation coefficients |
| `cimat_C.f90` | `cimat_c` | [`biorthogonal_orbital_rotations`](../../src/apps/biorthtransform/common/biorthogonal_orbital_rotations.f90) | Initial and final orbital rotation coefficients |
| `cnc_C.f90` | `cnc_c` | [`radial_difference_coefficients`](../../src/lib/core/radial_difference_coefficients.f90) | Radial finite-difference coefficients |
| `coeils_C.f90` | `coeils_c` | [`coulomb_integral_table`](../../src/apps/ci-solver/common/coulomb_integral_table.f90) | Indices, values, and offsets for Coulomb integrals |
| `cons_C.f90` | `cons_c` | [`numeric_constants`](../../src/lib/relatom_base/numeric_constants.f90) | Shared numerical constants and tolerances |
| `core_C.f90` | `core_c` | 已改为[描述符显式参数](../../src/lib/core/rmcdhf_csf_input.f90) | 独立核对角文件和描述符的闭壳层数 |
| `corre_C.f90` | `corre_c` | [`correlation_orbital_flags`](../../src/apps/mcdhf/common/correlation_orbital_flags.f90) | Flags identifying correlation orbitals |
| `coun_C.f90` | `coun_c` | [`radial_node_count_settings`](../../src/lib/core/radial_node_count_settings.f90) | Threshold and diagnostic context for radial node counting |
| `couple_C.f90` | `couple_c` | `angular_coupling_workspace`（已从应用库移除） | Triads and angular momenta for recoupling |
| `cteilsrk_C.f90` | `cteilsrk_c` | [`distributed_slater_integrals`](../../src/apps/ci-solver/common/distributed_slater_integrals.f90) | Distributed Slater integral cache and local entry count |
| `cuto_C.f90` | `cuto_c` | [`transition_output_cutoff`](../../src/apps/transition/common/transition_output_cutoff.f90) | Cutoff for printing transition data |
| `damp_C.f90` | `damp_c` | [`scf_damping_factors`](../../src/apps/mcdhf/common/scf_damping_factors.f90) | Orbital and mixing coefficient damping factors |
| `debug_C.f90` | `debug_c` | [`debug_output_settings`](https://github.com/YenochQin/relatom/blob/c306c0e82b8536b8b4f53a37a2520791bad4fbcd/src/diagnostics/lib/relatom_base/debug_output_settings.f90) | Debug output switches and cutoff |
| `decide_C.f90` | `decide_c` | [`hamiltonian_correction_flags`](../../src/apps/ci-solver/common/hamiltonian_correction_flags.f90) | Switches for Breit, QED, and mass-shift terms |
| `def_C.f90` | `def_c` | [`atomic_calculation_state`](../../src/lib/relatom_base/atomic_calculation_state.f90) | Atomic system, unit conversions, and calculation parameters |
| `default_C.f90` | `default_c` | [`calculation_input_defaults`](../../src/lib/relatom_base/calculation_input_defaults.f90) | Calculation defaults and dump/input flags |
| `dumx_C.f90` | `dumx_c` | [`angular_recoupling_backup`](../../src/lib/spin_angular/angular_recoupling_backup.f90) | Saved peel-orbital indices and bra/ket coupling weights |
| `eigv_C.f90` | `eigv_c` | [`eigenstate_expansions`](../../src/lib/relatom_base/eigenstate_expansions.f90) | Energy shifts, eigenvalues, and CSF mixing coefficients |
| `eigvec1_C.f90` | `eigvec1_c` | [`scf_previous_eigenvectors`](../../src/apps/ci-solver/common/scf_previous_eigenvectors.f90) | Previous eigenvectors used by SCF |
| `facts_C.f90` | `facts_c` | [`log_factorial_cache`](../../src/lib/core/log_factorial_cache.f90) | Shared log-factorial table |
| `fixd_C.f90` | `fixd_c` | [`fixed_orbital_flags`](../../src/apps/mcdhf/common/fixed_orbital_flags.f90) | Count and flags of fixed orbitals |
| `foparm_C.f90` | `foparm_c` | [`first_order_csf_cutoffs`](../../src/lib/relatom_base/first_order_csf_cutoffs.f90) | CSF cutoffs for first-order restrictions |
| `fposition_C.f90` | `fposition_c` | [`rci_matrix_file_position`](../../src/apps/ci-solver/common/rci_matrix_file_position.f90) | Position in the RCI matrix file |
| `grid_C.f90` | `grid_c` | [`radial_grid_state`](../../src/lib/relatom_base/radial_grid_state.f90) | Radial coordinates, derivatives, scale, steps, and point count |
| `hblock_C.f90` | `hblock_c` | [`hamiltonian_symmetry_blocks`](../../src/lib/relatom_base/hamiltonian_symmetry_blocks.f90) | CSF and eigenvector counts by symmetry block |
| `hmat_C.f90` | `hmat_c` | [`sparse_hamiltonian_storage`](../../src/lib/relatom_base/sparse_hamiltonian_storage.f90) | Sparse Hamiltonian entries, indices, and matrix counters |
| `horb_C.f90` | `horb_c` | [`hydrogenic_radial_components`](../../src/apps/ci-solver/common/hydrogenic_radial_components.f90) | Hydrogenic large and small radial components for QED |
| `hydpar_C.f90` | `hydpar_c` | [`hydrogenic_screening`](../../src/apps/wfn-estimator/hydrogenic_screening.f90) | Orbital screening parameters for hydrogenic estimates |
| `iccu_C.f90` | `iccu_c` | [csf_block_cutoffs](../../src/apps/spin-angular/common/csf_block_cutoffs.f90) 与 [rci_csf_cutoffs](../../src/apps/ci-solver/common/rci_csf_cutoffs.f90) | 角系数生成和 RCI 分别持有块截断 |
| `input_io.f90` | `input_io` | [`input_error_handling`](../../src/lib/relatom_base/input_error_handling.f90) | Input error reporting and termination callback |
| `int_C.f90` | `int_c` | [radial_equation_coefficients](../../src/lib/core/radial_equation_coefficients.f90) 与 [radial_dirac_workspace](../../src/apps/mcdhf/common/radial_dirac_workspace.f90) | 齐次方程系数与 SCF 试解 |
| `invt_C.f90` | `invt_c` | [`orbital_inversion_flags`](../../src/apps/mcdhf/common/orbital_inversion_flags.f90) | Per-orbital flags for inversion of the radial solution |
| `iounit_C.f90` | `iounit_c` | Retired. Import `input_unit`, `output_unit` and `error_unit` from `iso_fortran_env`. | Standard input, output, and error unit numbers |
| `jj2lsj_C.f90` | `jj2lsj_c` | [`ls_jj_subshell_terms`](../../src/apps/jj2lsj/ls_jj_subshell_terms.f90) | LS subshell terms and LS–jj transformation data types |
| `jj2lsjbio_C.f90` | `jj2lsjbio_c` | [`transition_lsj_labels`（退役前）](https://github.com/YenochQin/relatom/blob/79b6ff19ef2d0a1277aad9942a9047a5564b059a/src/lib/transition_common/transition_lsj_labels.f90) | LSJ level labels, energies, and indices for transitions |
| `jlabl_C.f90` | `jlabl_c` | [`angular_symmetry_labels`](../../src/lib/relatom_base/angular_symmetry_labels.f90) | Text labels for angular momentum and parity |
| `jqjc_C.f90` | `jqjc_c` | [`biorthogonal_transition_selection`](../../src/apps/biorthtransform/common/biorthogonal_transition_selection.f90) | Initial and final angular symmetry selections |
| `keilst_C.f90` | `keilst_c` | [`kinetic_energy_integral_table`](../../src/apps/ci-solver/common/kinetic_energy_integral_table.f90) | Indices, values, and offsets for kinetic-energy integrals |
| `kkstart_C.f90` | `kkstart_c` | [`coulomb_rank_offsets`](../../src/apps/ci-solver/common/coulomb_rank_offsets.f90) | Start offsets by Coulomb multipole rank |
| `kkstartbreit_C.f90` | `kkstartbreit_c` | [`breit_rank_offsets`](../../src/apps/ci-solver/common/breit_rank_offsets.f90) | Start offsets by rank for the two Breit groups |
| `l1_C.f90` | `l1_c` | `csf_pair_subshell_couplings`（已从应用库移除） | Bra/ket subshell and total coupling quantum numbers |
| `l2_C.f90` | `l2_c` | `angular_coupling_triads`（已从应用库移除） | Stored recoupling triads |
| `lagr_C.f90` | `lagr_c` | [`orbital_lagrange_multipliers`](../../src/apps/mcdhf/common/orbital_lagrange_multipliers.f90) | Lagrange multipliers and their orbital indices |
| `left_C.f90` | `left_c` | [`initial_orbital_selection`](../../src/apps/wfn-estimator/initial_orbital_selection.f90) | Selection flags for constructing initial orbitals |
| `lib92p_C.f90` | `lib92p_c` | `legacy_plant_settings`（已从应用库移除） | Legacy NPLANT and LPLANT settings |
| `lic13_C.f90` | `lic13_c` | [`radial_derivative_stencil`](../../src/lib/core/radial_derivative_stencil.f90) | Matrix of coefficients for the radial derivative stencil |
| `linear_algebra_interfaces.f90` | `suite_linear_algebra` | [`blas_lapack_interfaces`](../../src/lib/relatom_base/blas_lapack_interfaces.f90) | Explicit interfaces for external BLAS and LAPACK routines |
| `m_C.f90` | `m_c` | [`csf_pair_angular_state`](../../src/lib/relatom_base/csf_pair_angular_state.f90) | Bra/ket occupations and couplings plus peel/core orbital lists |
| `mcp_C.f90` | `mcp_c` | [`mcp_generation_options`](../../src/apps/spin-angular/common/mcp_generation_options.f90) | Maximum Coulomb multipole rank and spin-angular generation options |
| `mcpa_C.f90` | `mcpa_c` | [angular_solver_input](../../src/lib/core/angular_solver_input.f90) | 从角文件头读取最大多极阶数 |
| `mcpb_C.f90` | `mcpb_c` | [angular_solver_input](../../src/lib/core/angular_solver_input.f90) | 从角文件头查询对角及一级限制 |
| `mcpdata_C.f90` | `mcpdata_c` | [`mcp_coefficient_storage`](../../src/apps/biorthtransform/common/mcp_coefficient_storage.f90) | spin-angular coefficients, CSF pairs, and integral indices |
| `memory_man.f90` | `memory_man` | 已移除 | 应用直接分配和释放数组，由各数据模块负责扩容 |
| `mtjj2_C.f90` | `mtjj2_c` | [`high_j_subshell_term_data`](../../src/lib/spin_angular/high_j_subshell_term_data.f90) | Subshell term data for twice-j values 9 and 11 |
| `mtjj_C.f90` | `mtjj_c` | [`subshell_term_multiplicities`](../../src/lib/spin_angular/subshell_term_multiplicities.f90) | Multiplicity data for jj-coupled subshell terms |
| `ncc_C.f90` | `ncc_c` | [`radial_quadrature_weights`](../../src/lib/core/radial_quadrature_weights.f90) | Weights used by radial quadrature and related stencils |
| `ncdist_C.f90` | `ncdist_c` | [`nuclear_charge_distribution`](../../src/apps/ci-solver/common/nuclear_charge_distribution.f90) | Radial nuclear charge distribution array |
| `node_C.f90` | `node_c` | [`expected_orbital_nodes`](../../src/apps/mcdhf/common/expected_orbital_nodes.f90) | Expected radial node count per orbital |
| `npar_C.f90` | `npar_c` | [`nuclear_model_parameters_state`](../../src/lib/relatom_base/nuclear_model_parameters_state.f90) | Parameters of the nuclear charge model |
| `npar_C.f90` | `nsmdat_c` | [`isotope_properties`](../../src/lib/relatom_base/isotope_properties.f90) | Nuclear spin, moments, and isotope property factors |
| `npot_C.f90` | `npot_c` | [`nuclear_potential_state`](../../src/lib/relatom_base/nuclear_potential_state.f90) | Nuclear Coulomb potential array and Fermi radius index |
| `offd_C.f90` | `offd_c` | [`transition_multipoles`](../../src/apps/transition/common/transition_multipoles.f90) | Off-diagonal transition calculation switches |
| `orb_C.f90` | `orb_c` | [`orbital_csf_basis`](../../src/lib/relatom_base/orbital_csf_basis.f90) | Orbital quantum numbers, energies, and CSF occupations |
| `orba_C.f90` | `orba_c` | [`scf_orbital_order`](../../src/apps/mcdhf/common/scf_orbital_order.f90) | Orbital processing order during SCF |
| `orbord_C.f90` | `orbord_c` | [`biorthogonal_orbital_order`](../../src/apps/biorthtransform/common/biorthogonal_orbital_order.f90) | Initial and final orbital ordering flags |
| `orthct_C.f90` | `orthct_c` | [`scf_orthogonality_control`](../../src/apps/mcdhf/common/scf_orthogonality_control.f90) | SCF orthogonality enforcement flag |
| `osc_C.f90` | `osc_c` | [`transition_matrix_workspace`](../../src/apps/transition/common/transition_matrix_workspace.f90) | Angular, radial, and matrix arrays for transition calculations |
| `ovl_C.f90` | `ovl_c` | `orbital_overlap_control`（已从应用库移除） | Orbital overlap control flag |
| `parameter_def_M.f90` | `parameter_def` | [`grasp_parameters`](../../src/lib/relatom_base/grasp_parameters.f90) | Public re-export of the six centrally defined capacity parameters |
| `peav_C.f90` | `peav_c` | [`block_mean_energies`](../../src/apps/mcdhf/common/block_mean_energies.f90) | Mean energy array by symmetry block |
| `pos_C.f90` | `pos_c` | [`symmetry_block_offsets`](../../src/apps/mcdhf/common/symmetry_block_offsets.f90) | Offsets into CSF, eigenvalue, and mixing coefficient arrays |
| `pote_C.f90` | `pote_c` | [radial_potential](../../src/lib/core/radial_potential.f90) 与 [scf_radial_potentials](../../src/apps/mcdhf/common/scf_radial_potentials.f90) | 公共 Y 势及 SCF 交换源 |
| `prnt_C.f90` | `prnt_c` | [`selected_level_indices`](../../src/lib/relatom_base/selected_level_indices.f90) | Selected eigenvectors and indices for the active and paired bases |
| `qedcut_C.f90` | `qedcut_c` | [`qed_orbital_cutoffs`](../../src/apps/ci-solver/common/qed_orbital_cutoffs.f90) | Orbital cutoffs used for QED corrections |
| `rang_Int_C.f90` | `rang_int_c` | `csf_match_workspace`（已从应用库移除） | CSF match results and shell and coupling strings |
| `ribojj11_C.f90` | `ribojj11_c` | [`jj_reduced_coefficients_11`](../../src/lib/spin_angular/jj_reduced_coefficients_11.f90) | Reduced-coefficient tables for twice-j equal to 11 |
| `ribojj9_C.f90` | `ribojj9_c` | [`jj_reduced_coefficients_9`](../../src/lib/spin_angular/jj_reduced_coefficients_9.f90) | Reduced-coefficient tables for twice-j equal to 9 |
| `ribojj_C.f90` | `ribojj_c` | [`jj_reduced_coefficients`](../../src/lib/spin_angular/jj_reduced_coefficients.f90) | Reduced-coefficient tables for jj-coupled subshells |
| `sacoef_C.f90` | `sacoef_c` | [`angular_coefficient_channels`](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/spin-angular_support/angular_coefficient_channels.f90) | Angular coefficients and CSF and orbital labels by channel |
| `sbc_C.f90` | `sbc_c` | [`radial_stepping_coefficients`](../../src/lib/core/radial_stepping_coefficients.f90) | Coefficients for radial integration steps |
| `sbdat1_C.f90` | `sbdat1_c` | [`biorthogonal_subshell_mapping`](../../src/apps/biorthtransform/common/biorthogonal_subshell_mapping.f90) | Subshell lookup arrays for the biorthogonal transformation |
| `sbdat_C.f90` | `sbdat_c` | [`biorthogonal_subshell_layout`](../../src/apps/biorthtransform/common/biorthogonal_subshell_layout.f90) | Initial and final subshell indices grouped by symmetry |
| `scf_C.f90` | `scf_c` | [`scf_iteration_state`](../../src/apps/mcdhf/common/scf_iteration_state.f90) | SCF solver controls and coefficient work arrays |
| `stat_C.f90` | `stat_c` | [`csf_coupling_data`](../../src/lib/relatom_base/csf_coupling_data.f90) | Stored subshell and total CSF coupling codes |
| `stor_C.f90` | `stor_c` | [`breit_bessel_cache_keys`](../../src/apps/ci-solver/common/breit_bessel_cache_keys.f90) | Orbital-pair keys for cached Breit Bessel arrays |
| `storage_bytes.f90` | `suite_storage` | `array_storage_size`（已从应用库移除） | Reports array storage in bytes |
| `suite_parameters_M.f90` | `suite_parameters` | [`cal_constants`](../../src/lib/relatom_base/cal_constants.f90) | Shared array capacities, orbital packing radix, and CSF encoding constants |
| `syma_C.f90` | `syma_c` | [`level_symmetry_metadata`](../../src/lib/relatom_base/level_symmetry_metadata.f90) | Total angular momentum and parity of selected levels |
| `tatb_C.f90` | `tatb_c` | [`radial_quadrature_workspace`](../../src/lib/relatom_base/radial_quadrature_workspace.f90) | Radial integration work arrays and their active extent |
| `terms_C.f90` | `terms_c` | `subshell_term_table`（已从应用库移除） | Allowed jj-coupled terms indexed by subshell and occupation |
| `titl_C.f90` | `titl_c` | `calculation_header`（已从应用库移除） | Calculation title and timestamp strings |
| `trk_C.f90` | `trk_c` | [`jj_tensor_coupling_tables`](../../src/lib/spin_angular/jj_tensor_coupling_tables.f90) | Tensor coupling lookup tables for jj angular algebra |
| `vinlst_C.f90` | `vinlst_c` | [`vinti_integral_table`](../../src/apps/ci-solver/common/vinti_integral_table.f90) | Indices and values of Vinti integrals for the specific mass shift |
| `vpilst_C.f90` | `vpilst_c` | [`vacuum_polarization_integral_table`](../../src/apps/ci-solver/common/vacuum_polarization_integral_table.f90) | Indices and values of vacuum-polarization radial integrals |
| `wave_C.f90` | `wave_c` | [`radial_wavefunctions`](../../src/lib/relatom_base/radial_wavefunctions.f90) | Dirac orbital components and radial extent for active and paired bases |
| `wchblk_C.f90` | `wchblk_c` | 已退役 | 块号由对角化过程的形参传递 |
| `wfac_C.f90` | `wfac_c` | [`breit_frequency_scale`](../../src/apps/ci-solver/common/breit_frequency_scale.f90) | Scale factor for the Breit interaction frequency |
| `whfrom_C.f90` | `whfrom_c` | [`initial_orbital_source`](../../src/apps/wfn-estimator/initial_orbital_source.f90) | Source of each initial radial orbital |

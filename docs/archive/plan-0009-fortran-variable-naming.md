# 普通 Fortran 变量语义重命名

**2026-12-05 命名核定与修复已结项。** 以 Suite `fe0e2f3a` 加本次评审修复为结项版本。macOS arm64 使用 Netlib 后端，Check 和 Release 各通过 152/152 项。Linux x86_64 使用 OpenBLAS，Open MPI 共享内存后端设为 `sysv` 后，Check 和 Release 全量回归也各通过 152/152 项。[Linux 复验结果](#linux-生产环境复验) · [历史逐作用域清单](../reference/plan_0009_compiled_scopes.tsv)

2026-12-26 将 `plan_0009_compiled_scopes` 移出日常 CTest。保留结项时点的统计。后续索引在 `7a53c5b` 覆盖 655 份源码、1,684 个作用域，已按原版本复验。见[归档脚本及复现方法](../../test/archive/README.md)。 · [名称、语义及退役记录](../reference/plan_0009_reconciliation.json)

## 结项核定

核定范围取自两份构建各自的 `compile_commands.json`。启用串行应用、MPI 和 jj2lsj OpenMP，关闭 CSFG。24 个应用目标和它们的库共编译 654 份不同的生产 Fortran 源码。同一份源码可由多个目标编译，共有 713 个源码与目标组合。[Suite 构建入口](../../CMakeLists.txt)

| 核定项 | 结项记录 |
| --- | --- |
| 1,618 个作用域 | 629 个模块、23 个主程序、739 个子程序、162 个函数、39 个派生类型、12 个接口块、7 个 `BLOCK` 和 7 个 `ASSOCIATE`。保留无局部声明的作用域，并按完整宿主路径区分同名内部过程。 |
| 11,970 个作用域内实体 | 3,395 项有改名、拆分或引入记录，8,575 项核定保留。独立 Fortran 解析器复核了 11,919 项声明的位置，清单另列 51 个 `USE` 局部别名。 |
| 与 19 份批次快照核对 | 补登 `csf_progress.f90`、`radial_integral_cache.f90`，逐一记录 58 个历史文件的退役提交，以及 3 个内部过程迁移后的宿主。在 232 个作用域补写 735 项定义，并补录 58 个过程或类型的源码引用。 |

TSV 每行给出源码、编译目标、作用域全名、类型、导入该模块的生产源码、改名等核定结果，以及每个标识符的声明行与本作用域或宿主关联下的词法引用行。模块导入关系按该目标的模块搜索路径解析，区分不同可执行文件中的同名模块。派生类型成员在其类型定义下登记。查某个实体时，先按源码和作用域定位，再读对应批次的定义与本次补充说明。文中各历史批次的文件数和哈希保留其核定时点的值。[归档的清单校验程序](../../test/archive/plan_0009_inventory.py) · [语义补充与迁移记录](../reference/plan_0009_reconciliation.json)

### 六项评审修复

| 项目 | 已核定的行为 |
| --- | --- |
| MPI 进度报告器迁移 | 外部调用方使用安装后的模块重新编译，按 `-lmpi_module -lcore` 的顺序链接。rank 0 传入 `distributed=.true.` 后输出保留 `(rank 0)`。独立调用方的编译、链接和输出已纳入 CTest。[迁移示例](../implemented/design-0010-mpi-library-naming.md) |
| 逐作用域清单 | 两份构建均从真实编译命令生成同一份清单。校验器遇到新增且未经核定的声明时会报告源码、作用域和名称。文件退出构建时也必须与退役清单一致。[编译清单](../reference/plan_0009_compiled_scopes.tsv) |
| Breit 径向乘积 | `ac_radial_product` 和 `bd_radial_product` 随各自的轨道对传入 Coulomb 型和横向积分。两者起始分别为 `P_a Q_c` 和 `P_b Q_d`，第三类积分按分支加上交换项。`ac_last_grid_index` 和 `bd_last_grid_index` 标明两对轨道的网格终点。[积分构造](../../src/apps/ci-solver/common/breit_radial_integral.f90) |
| Breit 核与波数 | 缓存 `breit_phi_minus_one` 和 `breit_psi_minus_one` 保存归一化无量纲核 Φₖ(kr)−1 和 Ψₖ(kr)−1。`breit_photon_wave_numbers` 保存经频率比例缩放的轨道能量差绝对值除以光速，单位为 bohr⁻¹。[核生成与公式](../../src/apps/ci-solver/common/build_breit_bessel_kernels.f90) |
| 闭壳层 Breit 权重 | 将 9 个缩写改为其实际物理量，涵盖占据数乘积、Wigner 3-j 符号值、简并度平方、ν(ν+1)、直接项权重和带相位的交换项系数。过程内的 40 项声明均有单独定义。[闭壳层系数](../../src/apps/ci-solver/common/accumulate_closed_shell_breit.f90) |
| CI 内存阈值 | 串行关键字 `in_memory_storage_word_limit` 比较估算存储字数 N + ⌈N/2⌉ + CSF 数 + 1，N 为已存矩阵元数。MPI 关键字 `per_rank_matrix_element_limit` 比较各 rank 已存矩阵元数的最大值。两个调用方均已迁移。[串行判断](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90) · [MPI 判断](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90) |

将 10 份修改过的 Fortran 源码按名称映射与基线逐条比对，1,890 条逻辑语句的运算顺序、常量和字符字面量一致。本次 GNU 16 警告基线只更新这 10 份源码的摘要。Check 实测的 514 条诊断均在既有预算内。[警告预算](../reference/f2018/gfortran16-warning-baseline.json)

### Check 和 Release 验收

在同一台 macOS arm64 主机使用 GNU Fortran 16.2.0、Open MPI 5.0.11 和 FlexiBLAS 的 Netlib 后端，Check **152/152**、Release **152/152**。验收包含当时的清单和安装后 MPI 进度报告器这两项新回归。首次 Check 使用本机默认后端（FlexiBLAS 配置为 `APPLE`）时，稀疏 MPI CI 的 1、2、4 rank 用例触发 `SIGILL`。相同的 Check 二进制保留浮点陷阱，切换 Netlib 后三项用例、中断重试及全套回归均通过。Release 在默认后端的首轮全套也通过。首次失败的回溯只有地址，具体触发例程和原因仍待定位。[CTest 注册](../../test/CMakeLists.txt) · [F2018 验收范围](../../test/f2018/required.json)

以下保留结项版本的本机命令，适用于当时的源码树和两个构建目录。Open MPI 的回环接口为 `lo0`。只复核清单可按[历史复现步骤](../../test/archive/README.md#replay)运行。

```fish
for build_dir in ../temp/tests/p9fix/check ../temp/tests/p9fix/release
    ctest --test-dir "$build_dir" -R '^plan_0009_compiled_scopes$' --no-tests=error --output-on-failure; or break
    env FLEXIBLAS=NETLIB OMPI_MCA_btl_tcp_if_include=lo0 ctest --test-dir "$build_dir" --output-on-failure; or break
end
```

### Linux 生产环境复验

2026-12-05 在 Linux x86_64（CachyOS）测试源码包 `8e8c059146be5ffe2fa7c6573e2725d54e0e4aa6`。两套构建使用 GNU Fortran 16.2.1、Open MPI 5.0.11、CMake 4.5.1 和 OpenBLAS LP64。Check 保留 `-ffpe-trap=invalid,zero,overflow`。原始配置、JUnit 和测试日志保存在回传的 `check-logs/` 与 `release-logs/`。[F2018 验收流程](../../test/f2018/README.md#acceptance-profiles-and-mandatory-runner)

| 配置 | 首轮全量 CTest | `sysv` 定向 CTest | `sysv` 全量 CTest | 告警预算 |
| --- | --- | --- | --- | --- |
| Check | 151/152，失败 1 项，跳过 0 项 | 1/1，76.83 秒 | 152/152，636.25 秒 | 514 条诊断均在预算内，其中 156 条标为 `correctness-review` |
| Release | 151/152，失败 1 项，跳过 0 项 | 1/1，40.09 秒 | 152/152，548.38 秒 | 生产配置未采集告警预算 |

两套配置的 1、2、4 进程稀疏 MPI CI 用例均通过。Check 单独执行的三项稀疏用例也全部通过。逐作用域清单和安装后 MPI 进度报告器在两套配置中均通过。

首轮唯一失败项均为 `cross_basis_interrupted_retry`。串行 LBL 阶段通过，MPI LBL 阶段因缺少预期的 808 字节截断分片而触发断言。用原有构建设置 `OMPI_MCA_shmem=sysv` 对照后，两套均完成该用例的串行与 MPI LBL、CI 中断与重试检查。回传的 `cross-basis-sysv.log` 记录了两次通过。首轮中断进程的完整日志仍缺失，提前退出的具体机制待核实。[测试驱动](../../test/test_cross_basis_retry.py) · [历史对照](plan-0013-fortran-modernization-follow-up.md#第一步实施与验收记录)

**Linux 全量回归已通过。** 两套均复用原有构建，在 `OMPI_MCA_shmem=sysv` 下各跑完 152 项，失败和跳过均为 0。`cross_basis_interrupted_retry` 在全量回归中再次通过，Check 用时 76.24 秒，Release 用时 39.64 秒。复验依据为两份回传的 `ctest-sysv.log`，其中每条通过记录均已与首轮 `ctest.xml` 中的用例名单核对。回传目录中的 JUnit 文件对应首轮。

从 Linux 测试包根目录可复用现有构建，按以下命令复现全量回归并保存日志。

```fish
for profile in check release
    env OMPI_MCA_shmem=sysv TMPDIR=(path resolve work/$profile-tmp) \
        ctest --test-dir work/$profile --parallel 4 --no-tests=error --output-on-failure \
        --output-log work/$profile-logs/ctest-sysv.log \
        --output-junit work/$profile-logs/ctest-sysv.xml
end
```

以下保留各批次在其源码版本上的核定与回归记录。两个随角矩阵元工作区退役的字段 `inumb_int1` 和 `inumb_int2` 的历史语义仍待考。[旧字段核查](../archive/plan-0012-grasp-shared-legacy-fields.md)

## 原计划及已完成范围

原计划 `docs/plans/variable_renaming_followup_2026-11-16.md` 的最后版本可在 Git 提交 `79f15cb^` 中查看。
该版本仍将状态记为“第一批完成，全库未完成”。`79f15cb` 整理文档时移除了该文件和索引入口。
同一历史版本中的 `docs/plans/non_csfg_variable_inventory_2026-11-16.md` 保留逐作用域清单。

首批处理了 529 项明确候选，其中 528 项重命名，`pi` 核定保留。原始清单另有 19,579 个作用域实体待核实。
这是第一批结束时的历史数量。后续的重命名、退役、合并和新增已在本次[结项核定](#结项核定)中对齐。
`a2ce6c6` 的提交标题写了 “finish naming audit”，该批的说明和差异记录了应用入口、部分共享符号和构建引用的修改，
该提交尚未记录全库逐项核定结果。[第一批映射](../reference/non_csfg_variable_renames_2026-11-16.json) · [已实施的命名批次](../implemented/design-0005-program-naming.md)

## 现行应用与历史名称

以下 24 个应用目标由 19 个源码目录提供。“历史名称”用于查找原清单和提交。现行 CMake 目标与可执行文件同名，源码目录可以包含多个目标。

| 历史名称 | 现行 CMake 目标和可执行文件 | 源码目录 |
| --- | --- | --- |
| 上游 `rnucleus` 的核参数生成职责 | `nucleus` | [`nucleus`](../../src/apps/nucleus/CMakeLists.txt) |
| `rwfnestimate90`、`rwfnestimate`、`wfn-estimate` | `wfn-estimator` | [`wfn-estimator`](../../src/apps/wfn-estimator/CMakeLists.txt) |
| `rangular90`、`rangular90_mpi`，后为 `rangular`、`rangular_mpi` | `spin-angular`、`spin-angular_mpi` | [串行](../../src/apps/spin-angular/CMakeLists.txt) · [MPI](../../src/apps/spin-angular/mpi/CMakeLists.txt) |
| `rmcdhf`、`rmcdhf_mpi` | `mcdhf`、`mcdhf_mpi` | [串行](../../src/apps/mcdhf/CMakeLists.txt) · [MPI](../../src/apps/mcdhf/mpi/CMakeLists.txt) |
| `rci90`、`rci90_mpi`，后为 `rci`、`rci_mpi` 及 `csfs-interact`、`csfs-interact_mpi` | `ci-solver`、`ci-solver_mpi` | [串行](../../src/apps/ci-solver/CMakeLists.txt) · [MPI](../../src/apps/ci-solver/mpi/CMakeLists.txt) |
| `rbiotransform90`、`rbiotransform90_mpi`，后为 `rbiotransform`、`rbiotransform_mpi` | `biorthtransform`、`biorthtransform_mpi` | [串行](../../src/apps/biorthtransform/CMakeLists.txt) · [MPI](../../src/apps/biorthtransform/mpi/CMakeLists.txt) |
| `rtransition`、`rtransition_phase`、`rtransition_mpi` 及其带 `90` 的早期名称 | `transition`、`transition_phase`、`transition_mpi` | [串行](../../src/apps/transition/CMakeLists.txt) · [phase](../../src/apps/transition/serial/CMakeLists.txt) · [MPI](../../src/apps/transition/mpi/CMakeLists.txt) |
| `gj90`、`gj90_mpi` | `gj`、`gj_mpi` | [`gj`](../../src/apps/gj/CMakeLists.txt) |
| `rhfs90`，后为 `rhfs`、`rhfs_mpi` | `hyperfine`、`hyperfine_mpi` | [`hyperfine`](../../src/apps/hyperfine/CMakeLists.txt) |
| `ris4`、`ris4_mpi` | `isotope`、`isotope_mpi` | [`isotope`](../../src/apps/isotope/CMakeLists.txt) |
| `fical` | `isotope-line-shift` | [`isotope`](../../src/apps/isotope/CMakeLists.txt) |
| `rdensity`，MPI 版为后续新增 | `rdensity`、`rdensity_mpi` | [`rdensity`](../../src/apps/radial-density/CMakeLists.txt) |
| `jj2lsj90`、`jj2lsj` | `jj2lsj_omp` | [`jj2lsj`](../../src/apps/jj2lsj/CMakeLists.txt) |
| `rlevels` | `energy-levels` | [`energy-levels`](../../src/apps/energy-levels/CMakeLists.txt) |

- `nucleus`、`energy-levels`、`isotope-line-shift` 和 `jj2lsj_omp` 独立于普通串行和 MPI 构建开关。`GRASP_JJ2LSJ_OPENMP=OFF` 时，`jj2lsj_omp` 仍以同名目标提供串行计算路径。
- `GRASP_BUILD_SERIAL_APPS=ON` 启用表中其余 11 个串行目标，包括 `wfn-estimator` 和 `transition_phase`。配置出 `mpi_module` 时启用其余 9 个 MPI 目标。应用局部修改按受影响的目标验证，共享代码修改按实际链接的所有受影响目标验证。
- `nucleus` 生成现行核输入 `nucleus.nml`。涉及核输入的变量清单按现行 NAMELIST 字段和读取器对齐。[核输入生成器](../../src/apps/nucleus/README.md)
- 现行 RMCDHF 目标为 `mcdhf` 和 `mcdhf_mpi`。历史 `rmcdhf_orbopt*`、strict/diag 变体、`rangular_omp` 和 CSFG 专用目标均已退役。相关历史条目标记为退役。[RMCDHF 退役范围](../implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md) · [应用迁移记录](../implemented/design-0005-program-naming.md)

### 应用核定进度

| 进度 | 应用目标 |
| --- | --- |
| 已完成直接编译源码的逐作用域核定（24 项） | `nucleus`、`wfn-estimator`、`spin-angular`、`spin-angular_mpi`、`mcdhf`、`mcdhf_mpi`、`ci-solver`、`ci-solver_mpi`、`biorthtransform`、`biorthtransform_mpi`、`transition`、`transition_phase`、`transition_mpi`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`isotope-line-shift`、`rdensity`、`rdensity_mpi`、`jj2lsj_omp`、`energy-levels` |

进度以各目标的逐作用域清单和验证记录为准。已有的局部重命名随相关目标复核，共享库按定义作用域另行跟踪。

## 共享库及后续批次

原清单中的基础库按现行目录对齐，再核对每个过程的实际归属。

| 历史源码目录 | 现行主要源码目录 | 现行 CMake 链接目标 |
| --- | --- | --- |
| `libmod` | [`src/lib/grasp_shared`](../../src/lib/relatom_base/CMakeLists.txt) | `grasp_shared` |
| `lib9290` | [`src/lib/core`](../../src/lib/core/CMakeLists.txt) | `core` |
| `libdvd90` | [`src/lib/davidson_eigensolver`](../../src/lib/davidson_eigensolver/CMakeLists.txt) | `davidson_eigensolver` |
| `libmcp90` | [`src/lib/breit_angular_support`](../../src/lib/breit_angular_support/CMakeLists.txt) | `breit_angular_support` |
| `librang90` | [`src/lib/spin_angular`](../../src/lib/spin_angular/CMakeLists.txt) | `spin_angular` |
| `mpi90` | [`src/lib/mpi`](../../src/lib/mpi/CMakeLists.txt) | `mpi_module` |

角矩阵元工作区随 `fe0f0984` 退出 `grasp_shared` 的构建和安装。[下游使用范围](../archive/plan-0012-grasp-shared-legacy-fields.md#下游使用范围)

历史应用副本迁入共享库后，按现行定义作用域登记一次，再列出各变体的消费关系。
角系数、CI、MCDHF 的共享目录分别为 [`spin-angular_support`](../../src/apps/spin-angular/common/CMakeLists.txt)、
[`ci-solver_common`](../../src/apps/ci-solver/common/CMakeLists.txt) 和 [`mcdhf_common`](../../src/apps/mcdhf/common/CMakeLists.txt)，
链接目标仍分别为 `rangular_support`、`rci_common` 和 `rmcdhf_common`。
双正交与跃迁分别核对 [`biorthogonal_common`](../../src/apps/biorthtransform/common/CMakeLists.txt)、
[`transition_common`](../../src/apps/transition/common/CMakeLists.txt) 和 [`transition_serial`](../../src/apps/transition/serial/CMakeLists.txt)。
生产 CSF 输入按现行 V3 描述符和 Fortran 调用端核对，Rust 端保留现行 FFI 契约。[共用过程迁库记录](../archive/plan-0007-shared-application-procedures.md) · [现行 CSF 输入](../implemented/design-0001-native-csf-descriptors.md)

原计划列出的四份 RMCDHF `setcof.f90` 对应现行的
[`mcdhf` 轨道势组装](../../src/apps/mcdhf/serial/assemble_orbital_potential_coefficients.f90) 和
[`mcdhf_mpi` 轨道势组装](../../src/apps/mcdhf/mpi/assemble_orbital_potential_coefficients.f90)，两份实现已随应用批次核定。
留存但未列入现行 CMake 构建的普通源码另行标注其使用状态。

## grasp_shared 批次

2026-12-04 以 Suite `c147c194` 及当时的工作树为改名前基线。按 CMake 清单核对 85 份 Fortran 源码，
在 130 个含声明的作用域登记 786 个实体。重命名 58 个，保留 728 个。首轮按旧名保留 21 个缺少
活跃数值读写或明确语义证据的字段，后续结论见[旧字段复核](#旧字段复核)。备用内存分析源码按构建状态登记。
[定义作用域和调用方清单](../reference/grasp_shared_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [双正交 J 筛选](../../src/apps/biorthtransform/common/biorthogonal_transition_selection.f90) · [κ 分组](../../src/apps/biorthtransform/common/biorthogonal_subshell_layout.f90) | 区分初、末态的选择数、`2J+1` 数组和筛选标志，明确未配对 κ 块的轨道及 CI 旋转矩阵。 |
| [LS–jj 项与系数](../../src/apps/jj2lsj/ls_jj_subshell_terms.f90) · [jj 子壳层项（退役前）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/grasp_shared/subshell_term_table.f90) | 区分 LS 项和低、高 $j$ 伙伴的双倍量子数，明确整数倍率、分子和分母，以及每行项数、偏移和量子数三元组。 |
| [调试选项](../../src/lib/relatom_base/debug_output_settings.f90) · [径向节点诊断](../../src/lib/core/radial_node_count_settings.f90) | 区分闭壳层 Breit、角系数和通用日志选项，明确节点诊断的轨道序号及 rank。 |
| [数组重分配（退役前）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/grasp_shared/array_memory_management.f90) · [CSF 匹配（退役前）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/grasp_shared/csf_match_workspace.f90) | 明确扩缩时各维保留的元素数。根据上游参考 CSF 匹配流程核定保留数据的实际角色。 |

同步修订 36 份调用方和测试源码。描述符文本 oracle 通过 `USE` 别名连接现行符号，测试实现沿用其参考变量名。
7 份受保护的 MCDHF 源文件变更接入来源链，来源检查和篡改负例均通过。
[MCDHF 来源记录](../reference/rmcdhf_shared_variable_imports_snapshot.json)

核对了库源码的 1,469 条 Fortran 逻辑语句及调用方的受影响引用。GNU Fortran 16.2.1 的 Check、Audit
在同一串行、MPI 和 OpenMP 配置下各对照了 54 次受影响源码编译，分别复核 94 条和 98 条既有诊断。
基线迁移 97 个诊断身份，并核对了 4 条改名前就已偏移的告警位置。未登记在旧告警矩阵中的
`transition_angular_generation.f90` 前后定向编译均通过，未报告告警。
[诊断基线](../reference/f2018/gfortran16-warning-baseline.json)

启用串行、MPI 和 OpenMP 后，Check 和 Release 在改名前后各通过全部 154 项 CTest。
两种配置各完成 18 组同配置对照，涵盖串行和 4 线程 LS–jj 带符号系数、串行及 2 进程双正交
全 J 与限定 J 计算，以及串行及 2 进程的初猜、角系数、MCDHF、CI 状态工作流。
两种配置共对照 228 份适用文件，系数、轨道、混合流、标签和双正交系数缓存逐字节一致。

### 旧字段复核

2026-12-04 逐项比对 Suite、工作区的 GRASP2018 参考源码，以及 CPC 发布的 GRASP、GRASP92 和 GRASP2K 源码包。
**19 个字段可以追溯到历史用途，`inumb_int1`、`inumb_int2` 的确切含义仍缺少赋值或消费证据。**
复核时这 21 个字段均无计算数据流。跃迁的 8 个数组用于分配、扩容和释放，`ibug4` 至
`ibug6` 另见于三个测试 oracle 的导入列表。下表按历史名列出结论。
[跃迁工作区分配](../../src/apps/transition/common/resize_transition_matrix_arrays.f90)
· [现行跃迁振幅收缩](../../src/apps/transition/common/transition_csf_contraction.f90)

| 字段 | 证据支持的含义或编码 |
| --- | --- |
| [`inumb_int1`、`inumb_int2`（退役前声明）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/grasp_shared/angular_matrix_element_workspace.f90#L11-L13) | GRASP2018 的 `AME_C.f90` 将这两个整数与 `INT1/AINT1`、`INT2/AINT2` 同列声明，两组数组各容纳 2,000 项。与第一、第二组条目数对应只是推测，初值、计数对象和更新规则均缺少证据。 |
| [`ihed`、`itime`、`idate`（退役前）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/grasp_shared/calculation_header.f90) | GRASP（1989）的 `/TITL/` 依次保存计算标题（72 字符）、执行时间（8 字符）和执行日期（8 字符）。`CALEN` 按平台生成时间和日期，时间通常为 `hh:mm:ss`。退役前三个整数声明的数值编码仍无证据。 |
| [`ibug4`、`ibug5`、`ibug6`](../../src/lib/relatom_base/debug_output_settings.f90) | 1989 版依次控制 `VIJOUT` 的 MCT 组态量子数、`TMSOUT` 的允许 jj 耦合项表、`TNSRJJ` 的重耦合诊断，均以 `1` 启用。GRASP92／GRASP2K 的 `TNSRJJ` 对第 4、6 项使用非零判据。 |
| [`smsi`、`smsd`、`smsq`](../../src/lib/relatom_base/isotope_properties.f90) | GRASP2K 的 SMS `STRSUM` 把三个名称放在 `/NSMDAT/` 的前三槽。按 `LODISO` 写入顺序，分别对应 `SQN` 核自旋（以 $\hbar$ 为单位）、`DMOMNM` 核磁偶极矩（核磁子）和 `QMOMB` 核电四极矩（barn）。`STRSUM` 只声明这三个别名。2013 版的 Fortran 模块将三者单列为变量，Suite 延续了这种声明。 |
| [`nplant`（退役前）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/grasp_shared/legacy_plant_settings.f90) | `LODPLT` 写入供 `CHKPLT` 比对的四个库编译参数。`(1)` 是轨道标签打包基数 `KEYORB`，`(2)` 是径向采样点容量 `NP`，`(3)` 是轨道容量 `NW`，`(4)` 是每组打包占据数或角量子数所需的整数存储单元数 `NWP`。GRASP92 按 `ceil(NW/4)` 或 `ceil(NW/8)` 核对末槽。 |
| [`lplant`（退役前）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/grasp_shared/legacy_plant_settings.f90) | 库编译时的 `DB` 精度选项。`.TRUE.` 表示双精度，`.FALSE.` 表示单精度。`CHKPLT` 将它与应用的编译设置比对。 |
| [`jja`、`jjb`](../../src/apps/transition/common/transition_matrix_workspace.f90) | GRASP92 `CSFM` 在 `JA < JB` 时把两个一基轨道编号依次放进缓存。处理反向轨道对时用 `JA == JJB` 且 `JB == JJA` 查找。 |
| `hb1`、`hb2` | Babushkin 规范的约化单电子跃迁矩阵元，分别对应 `SPME(JA,JB)` 和 `SPME(JB,JA)`。 |
| `hc1`、`hc2` | Coulomb 规范的约化单电子跃迁矩阵元，轨道对顺序同上。 |
| `hm1`、`hm2` | 磁多极约化单电子跃迁矩阵元，轨道对顺序同上。 |

- GRASP（1989）发布包 `abjn_v1_0.gz` 中的 `CALEN`、`DATAIN`、`TMSOUT` 和手册的 `/TITL/`、`/DEBUG/` 小节记录了字段格式和调试开关。[CPC 发布包](https://elsevier.digitalcommonsdata.com/datasets/38vdyyfmy2/1)
- GRASP92 的 `lib92/raw/lodplt.raw`、`lib92/raw/pack.raw` 与 `rci92/raw/chkplt.raw` 给出参数槽位和打包方式。`oscl92/raw/csfm.raw` 第 55–93 行和 `spme.raw` 给出跃迁缓存赋值及反向查找。两个规范的对应关系以 `SPME` 的输出赋值为准。[CPC 发布包](https://elsevier.digitalcommonsdata.com/datasets/ggjs6pgvf9/1)
- GRASP2K 的 `src/appl/v2/sms2/strsum.f`、`src/lib/lib92/lodiso.f` 和 `src/appl/v1/geniso/geniso.f` 给出 `/NSMDAT/` 位置、读取次序和输入单位。2013 版 `src/appl/v2/jj2lsj/common.f90` 第 587–593 行记录了单列声明的做法。`src/appl/v3/bioscl3/csfm.f` 已在收缩循环直接调用 `SPME`。[2007 发布包](https://elsevier.digitalcommonsdata.com/datasets/mrd4bnjymf/1) · [2013 发布包](https://elsevier.digitalcommonsdata.com/datasets/2sf4t5tkvm/1)
- 工作区 GRASP2018 的 `src/lib/libmod/AME_C.f90`、`titl_C.f90`、`npar_C.f90` 与 `osc_C.f90` 对应本批核定时的遗留声明。[CompAS 的 `AME_C` 源码](https://github.com/compas/grasp/blob/9006157730a82ac839f2b4ff4e938bcba63a539e/src/lib/libmod/AME_C.f90#L5-L7)

### 已核实旧字段改名

2026-12-04 以 Suite `3a6db53` 和当时的工作树为基线，在 `grasp_shared` 的 5 个模块重命名了 19 个
历史用途已核实的字段。跃迁工作区按一基轨道对及正反方向命名，标题字段保留整数类型，旧 SMS 核参量使用
`legacy_sms_` 前缀，库编译参数沿用四槽编码。角矩阵元工作区的两个整数当时保留原名，后来随模块退役。[字段证据](../archive/plan-0012-grasp-shared-legacy-fields.md#字段证据)
[逐项改名及文件清单](../reference/grasp_shared_variable_names_snapshot.json)

同步更新 3 份跃迁源码和 3 份描述符测试源码。跃迁分配器参数的类型、顺序和分配诊断字面量保持一致。
外部调用方若以关键字调用 `resize_transition_matrix_arrays`，相关关键字采用新的缓存名称。
描述符测试通过 `USE` 别名接入新调试字段。反向对照 1,463 条 Fortran 逻辑语句，
核对了位置实参、数组形状、操作次序和输出字符串。

GNU Fortran 16.2.1 的 Check、Release 和 Audit 均完成构建，Check 和 Release 各通过 21 项定向 CTest。
两种配置各对照普通串行、相位串行及双进程 MPI 跃迁，414 份 CSV 和角系数缓存逐字节一致。
Check 和 Audit 各对照 11 份受影响源码，41 条既有告警均可对应。已同步原有记录中的 9 个源码摘要。
`transition_angular_generation.f90` 和 `transition_strengths.f90` 在现有告警矩阵之外，前后定向编译均无告警。
[告警基线](../reference/f2018/gfortran16-warning-baseline.json)

## core 批次

2026-12-04 以 Suite `c147c194` 及完成 `grasp_shared` 批次时的工作树为基线。
核定 CMake 登记的 77 份 Fortran 源码，在 203 个含声明的作用域登记 1,544 个实体。
重命名 181 个、保留 1,363 个，另为复用的插值列下标、径向缩放量及输入状态等拆出 16 个变量。
改动涉及 `core` 的 23 份源码和 5 份直接调用方源码。
[定义作用域和调用方清单](../reference/core_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [混合流](../../src/lib/core/mixing_file_format.f90) · [波函数流](../../src/lib/core/radial_wavefunction_format.f90) | 区分对称块目录、当前块、系数的字节偏移与 Fortran 流位置，以及轨道元数据和径向网格及 P/Q 列。 |
| [双正交交接](../../src/lib/core/biorthogonal_state_files.f90) · [程序输入](../../src/lib/core/calculation_state_files.f90) | 区分原始文件和跃迁读取文件、保存的校验摘要与当前摘要，以及输入记录读取和状态名校验的返回码。 |
| [径向插值](../../src/lib/core/radial_orbital_interpolation.f90) · [原点方程](../../src/lib/core/radial_origin_solution.f90) · [库仑初猜](../../src/lib/core/dirac_coulomb_radial_orbital.f90) | 分开候选网格节点与插值表列、直接势系数与径向下标，并区分归一化、阶乘累乘、半径缩放和收敛判断。 |
| [Vinti 积分](../../src/lib/core/vinti_radial_integral.f90) · [核数据读取](../../src/lib/core/nucleus_data_input.f90) | 明确大、小分量的 κ 差值、导数积分及逆半径修正项，标明核输入中的缺失字段标记。 |

核对 5,475 条 Fortran 逻辑语句，包括声明、操作顺序、C 绑定和 `&isodata` 字段。
GNU Fortran 16.2.1 的 Check 和 Audit 各对照 30 次受影响源码编译，分别复核 16 条及 19 条既有诊断。
同步了旧告警基线已登记的 24 份源码与 17 个诊断身份。旧矩阵尚未登记核数据格式与读取、跃迁强度及串行跃迁驱动，
四份源码均已做本批前后编译对照。
[告警基线](../reference/f2018/gfortran16-warning-baseline.json)

核对当前 769 份 Fortran 编译输入与前批已验证的 Check 构建摘要一致，沿用该批启用串行、MPI 和 OpenMP 的 Check 和 Release 基线。
改名前基线与改名后的 Check 和 Release 均通过全部 154 项 CTest。
两种配置各完成 20 组同布局对照，覆盖 LS–jj 系数、全 J 和限定 J 双正交、MCDHF/CI 状态工作流与同位素位移。
276 份系数、轨道、混合流、标签、角系数缓存及位移报告逐字节一致。

## davidson_eigensolver 批次

2026-12-04 以 Suite `c147c194` 及完成 `core` 批次时的工作树为基线。核定 CMake 登记的
11 份 Fortran 源码，在 14 个含声明的作用域登记 278 个实体。重命名 49 个，保留 229 个，
另从复用的索引、计数、标志和状态码中拆出 7 个变量。
[形参、局部变量及调用方清单](../reference/davidson_eigensolver_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [迭代](../../src/lib/davidson_eigensolver/davidson_iteration.f90) · [收敛筛选](../../src/lib/davidson_eigensolver/davidson_convergence.f90) | 区分收敛筛选的计数、送交残差检查的候选数和跨回调保存的新增基列数。分别记录筛选和残差检查的结果。 |
| [求解入口](../../src/lib/davidson_eigensolver/davidson_eigensolver.f90) · [反向通信](../../src/lib/davidson_eigensolver/davidson_solver_control.f90) | 区分实际目标数和谱端覆盖数，以及试探基、算子乘积、预条件及待处理本征对索引在工作区中的位置。 |
| [稀疏初猜（退役前）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/davidson_eigensolver/davidson_sparse_initial_estimates.f90) · [投影追加](../../src/lib/davidson_eigensolver/davidson_projected_matrix.f90) | 区分全空间列、估计子块列、稀疏条目下标和返回向量偏移，明确打包投影的当前行。 |

`solve_davidson_eigenpairs` 和矩阵–向量回调的关键字、参数顺序及工作区布局沿用现行约定。
仓库内辅助过程调用使用位置参数，串行与 MPI 的 CI、MCDHF 调用源码无需修改。
核对改名前的 823 条 Fortran 逻辑语句。新增可执行语句为三处阶段间计数赋值。
GNU Fortran 16.2.1 的 Check 和 Audit 各对照 11 份库源码的编译，均复核 8 条既有告警。同步告警基线的
11 个源码摘要和 8 个诊断身份。[告警基线](../reference/f2018/gfortran16-warning-baseline.json)

核对改名前的 769 份 Fortran 编译输入与前批已验证的 Check 构建摘要一致，沿用该批启用串行、MPI 和 OpenMP 的 Check 和 Release 基线。
改名前基线与改名后的 Check 和 Release 均通过全部 154 项 CTest。
Check 和 Release 各对照低谱端、高谱端、非连续高端目标、提前收敛、近简并冷启动及复用向量和迭代上限退出。
同配置下，返回的本征值、向量、本征值变化量、残差、状态及迭代与矩阵–向量乘计数逐位一致。
两种配置各对照串行和 2 进程 MPI 的初猜、角系数、MCDHF 和 CI 状态工作流，
共 76 份波函数、混合流和标签文件逐字节一致。

## breit_angular_support、spin_angular 和 mpi_module 批次

2026-12-04 以 Suite `c147c194` 及完成 Davidson 批次时的工作树为基线。对照历史迁移表、现行 CMake 清单、
定义和调用方，逐作用域核定 115 份 Fortran 源码的 2,315 个原有声明项。重命名 62 个，保留 2,253 个，拆出 5 个状态变量。
[现行逐作用域清单](../reference/breit_spin_mpi_variable_names_snapshot.json)

| 库 | 源码数 | 原有声明项 | 重命名 | 本批核定内容 |
| --- | ---: | ---: | ---: | --- |
| `breit_angular_support` | 3 | 62 | 3 | 区分实数张量秩、下一阶秩和分母中的 $K(K+1)$。默认收集器及 CI 链接时覆盖的收集接口沿用原关键字。 |
| `spin_angular` | 89 | 1,823 | 2 | 对齐历史表与现行耦合分支，明确对角子壳层占据类别为 −1（空）、0（部分占据）和 +1（满）。 |
| `mpi_module` | 23 | 430 | 57 | 核对分片流的字节位置、局部列与对称块列、分组计数及行摘要。分别命名 MPI、分配、文件 I/O 和发布状态。 |

CMake 链接目标由 `grasp_mpi` 改为 `mpi_module`，安装产物为 `lib/libmpi_module.a` 与
`lib/mpi_module/` 下的 23 份模块。源码位于 `src/lib/mpi`。现有 Fortran 模块、过程和公开关键字沿用原名，
Check 和 Release 中 23 份编译器模块接口前后逐份一致。已同步 MPI 应用、传统 Makefile、测试及 F2018 目标清单。
3 份 MCDHF MPI 构建文件变更已接入来源校验链。[MPI 构建迁移](../implemented/design-0010-mpi-library-naming.md)
· [MCDHF 来源记录](../reference/rmcdhf_mpi_module_target_snapshot.json)

新前缀安装的独立 Fortran 程序通过双进程归约验证。关闭 MPI 的 Check 配置单独核对串行目标与验收清单。
两种配置的完整 CTest 各通过 154 项。最后两处自旋角向局部量改名的目标文件去除调试信息后逐字节一致，
最终构建的定向回归各通过 18 项。命名批次的串行与双进程 `spin-angular`、MCDHF、CI 状态工作流，
以及双进程 Coulomb 和 Breit CI 夹具，对照的 80 份计算输出文件逐字节一致。Check、Audit 对照了各 27 份源码，
分别复核 4 条和 8 条既有告警。[告警基线](../reference/f2018/gfortran16-warning-baseline.json)

验证期间并行开发加入了 `mpi_shared_csf_descriptors.f90` 并修改三个 MPI 描述符读入文件。
本批逐作用域清单和前后文件对照使用这些变更进入前的源码。合并工作树的独立前缀生成了 `libmpi_module.a`
和 24 份模块，其中原有 23 份接口与改名前一致。后续 MPI 变更见[应用共享库与 MPI 增量批次](#应用共享库与-mpi-增量批次)。

## 应用共享库与 MPI 增量批次

以 Suite `2ad32df` 及当时的工作树为基线，核对六个应用共享库目录的 173 份现行 Fortran 源码。
随批复核 MPI 库此前快照形成后新增或变化的 7 份源码。共覆盖 245 个有声明的作用域和 2,244 个原有实体，
重命名 590 个，另拆出 36 个变量，改动落在 93 份源码中。
[逐作用域清单](../reference/common_libraries_variable_names_snapshot.json)

| 库 | 源码数 | 重命名 | 主要核定内容 |
| --- | ---: | ---: | --- |
| `rangular_support` | 7 | 6 | LBL 列记录计数、当前稀疏行、通道与摘要文件的打开模式。 |
| `rci_common` 与 `rci_breit_collector` | 66 | 249 | Breit 频率缓存、Slater 积分表、点核与有限核真空极化变量、CI 输出级次和块内序号。 |
| `rmcdhf_common` | 33 | 100 | 乘子轨道对、径向积分与试探响应、κ 组正交化次序及摘要径向矩。 |
| `biorthogonal_common` | 30 | 81 | 原基组轨道与 κ 分组后轨道、文件网格列、矩阵打印以及 MCP 堆排序位置。 |
| `transition_common` | 25 | 125 | 原始系数位置、排序位置、树节点及积分序号，初末态轨道和 CSF 下标。 |
| `transition_serial` | 12 | 17 | 多极输入标记与多极数组序号、初态 CSF 和轨道编号、初末态重叠。 |
| `mpi_module` 增量 | 7 | 12 | 共享内存域的 rank、窗口字节数及返回码，分别登记三类 CSF 广播的尺寸槽顺序。 |

按作用域反向对照了 9,603 条 Fortran 逻辑语句。库内和测试调用涉及的已改形参均使用位置实参。
使用关键字调用共享过程的外部 Fortran 源码按清单更新对应名称。16 份 MCDHF 共享源码的改动以
31 个历史路径接入现行来源链，来源校验与篡改负例通过。
[MCDHF 来源快照](../reference/rmcdhf_common_variable_names_snapshot.json)

GNU Fortran 16.2.1 的 Check、Release 和 Audit 均完成构建。Check 和 Audit 各复核了 95 次受影响编译，
分别有 17 条和 18 条既有告警。已同步 85 个已登记源码摘要和 8 个发生变化的诊断身份。
旧告警矩阵缺少的 8 份受影响源码均做了同工具链前后编译对照。
[告警基线](../reference/f2018/gfortran16-warning-baseline.json)

Check 和 Release 的普通串行、相位串行与双进程 MPI 跃迁共对照 414 份 CSV 和角系数缓存。
串行及双进程 MPI 的初猜、角系数、MCDHF 和 CI 工作流比对了 76 份波函数、混合流及标签文件。
另对照 4 份双进程 Coulomb／Breit 的 CI 混合流。494 份文件均逐字节一致。

本机默认 MPI 配置下，Check 和 Release 完整 CTest 均通过 153／154 项。
`cross_basis_interrupted_retry` 在改名前后均复现 MPI 进程提前触发文件大小限制。
本机切换到 `OMPI_MCA_shmem=sysv` 后，两种构建的该用例均通过，Release 的改名前后中断重试也给出一致结果。

## nucleus 批次

2026-12-04 以 `c147c194` 为改名前基线，核定 `nucleus` 直接编译的 1 份 Fortran 源码。
`nucleus_main` 和内部函数 `ask_for_number` 共声明 9 个本地实体，重命名 6 个，核定保留 3 个。
程序入口明确区分核参数记录、NAMELIST 逻辑单元及最近一次文件操作的状态和诊断，内部函数区分输入文本和解析后的值。
`&isodata` 的字段及单位以共享模块和核输入文档为准。
[逐作用域命名清单](../reference/nucleus_variable_names_snapshot.json) · [程序源码](../../src/apps/nucleus/nucleus_main.f90) · [核参数字段](../../src/apps/nucleus/README.md)

按作用域反向映射后，52 条 Fortran 逻辑语句一致，包含声明属性、位置实参、语句顺序和格式字面量。
GNU Fortran 16.2.1 的 Check 构建前后均未产生该源码的编译诊断。
Check 和 Release 各完成 18 组改名前后对照，覆盖点核、Fermi 有限核、缺失及非法输入、核参数校验和已有文件保护。
两种配置的退出状态、标准输出、关闭运行时回溯后的标准错误以及适用的 `nucleus.nml` 逐字节一致。
两种配置均通过 `f2018_nucleus_data_input` 和 `f2018_nucleus_data_input_mpi`。用两个 MPI 进程分别读取改名前后生成的 Ni
有限核文件，按进程核对后的核参数一致。

## wfn-estimator 批次

`045f36c` 在径向递推例程中将四个分量采样权重 `b1` 至 `b4` 改名。
文档整理提交 `79f15cb` 的源码仍保留 `tbh`、`pjm1`、`c1` 等局部变量。
2026-12-03 已按分量、变换坐标导数、径向网格偏移及矩阵求解角色改名 71 个标识符。
同配置下，点核、有限核及 Ni/Zn 高角动量夹具生成的四份初猜波函数逐字节一致。7 项定向 CTest 通过。
[当年的抽查记录](../reviews/evidence-0016-fortran-source-and-readme-review.md) · [现行径向递推](../../src/apps/wfn-estimator/integrate_homogeneous_radial_segment.f90)

在上述径向递推批次基础上，2026-12-03 逐作用域复核了该应用构建所用的全部 18 份 Fortran 源码。
265 个声明实体中，本批重命名 118 个，核定保留 147 个。名称映射、保留依据和源码摘要按 23 个作用域登记。
[逐作用域命名清单](../reference/wfn_estimator_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [齐次径向方程求解](../../src/apps/wfn-estimator/solve_homogeneous_radial_equation.f90) | 分别命名主量子数、目标节点数、匹配点两侧的分量、束缚能上下界和径向范数平方。 |
| [径向尾部积分](../../src/apps/wfn-estimator/integrate_radial_tail.f90) | 区分向内积分起点、相对静能的轨道能量、衰减常数、级数阶数和大小分量求和。 |
| [初猜分派](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90) · [氢样初猜](../../src/apps/wfn-estimator/estimate_hydrogenic_orbitals.f90) | 区分方法编号、选中的子壳层、轨道索引和复估屏蔽常数的选择。 |
| [TOML 头文件读取](../../src/apps/wfn-estimator/wfn_estimator_input.f90) | 用途对应到头文件路径、C 接口返回的三项计数、轨道量子数表和解析状态。 |

按同配置前后对照，逐作用域核对了类型、形状、属性、初值、语句及运算顺序。GNU Fortran 16.2.1 的 Check 和 Release 各通过
8 项定向 CTest。每种配置对照 12 个算例，覆盖点核、有限核、Thomas–Fermi、屏蔽氢样、自定义核电荷、保存轨道导入、
Ni/Zn 高角动量、调试和摘要输出，以及复估屏蔽常数。24 份初猜波函数及生成的摘要和调试文件逐字节一致，控制台只排除了计时字段后对照一致。

后续按现行保留目标逐文件对照其他应用和共享库，仍需核定这些实体后才能全库结项。

## spin-angular 与 spin-angular_mpi 批次

2026-12-03 已核定两个应用目标直接编译的全部 26 份 Fortran 源码，共 52 个作用域。
原有 493 个声明实体中，重命名 200 个、核定保留 293 个。六处复用的索引或偏移拆为独立名称，分别表达各自所指的数组和记录。
串行目录中未列入当前构建的 `numeric_constants.f90` 单独登记。共享库中的声明随其定义模块核定。
[逐作用域命名清单](../reference/spin_angular_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行角系数生成](../../src/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90) · [MPI 角系数生成](../../src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90) | 区分 bra 列、ket 行、稀疏矩阵位置、积分标签、贡献索引和各多极秩的角系数计数。 |
| [串行内存排序](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/apps/spin-angular/sort_mcp_coefficients_in_memory.f90) · [MPI 分片排序](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/apps/spin-angular_mpi/sort_mcp_coefficients.f90) | 区分排序记录位置、同一径向积分的分组边界、轨道标签和诊断报告使用的多极秩。 |
| [串行角系数缓存](../../src/apps/spin-angular/serial/rangular_reuse.f90) | 区分哈希桶、缓存项、键字偏移、贡献偏移、轨道映射和命中统计。 |
| [串行临时文件](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/apps/spin-angular/open_temporary_mcp_channels.f90) · [MPI 稀疏结构](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/apps/spin-angular_mpi/write_mcp_sparsity.f90) | 区分 MCP 通道号、输出前缀、对称块编号和稀疏项索引。 |

GNU Fortran 16.2.1 的 Check 和 Release 各通过 9 项定向 CTest。两种配置分别完成 11 组改名前后对照，覆盖串行和 MPI 1、2、4 ranks、
全相互作用、一阶限制、串行缓存与 LBL 复用。串行 MCP 及缓存统计文件逐字节一致。MPI 分片先通过结构和批次一致性校验，
仅将文件头与完成标记中由运行时钟生成的批次号归一化，其余字节一致。

## mcdhf 与 mcdhf_mpi 批次

2026-12-03 已核定两个应用目标直接编译的 48 份 Fortran 源码，共 76 个作用域。
原有 899 个声明实体中，重命名 396 个，核定保留 503 个。另拆出 10 个索引或编号，用于分开旧变量在不同循环中的用途。
共享库中的声明按定义模块另行核定。[逐作用域清单与来源快照](../reference/rmcdhf_app_local_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行轨道势组装](../../src/apps/mcdhf/serial/assemble_orbital_potential_coefficients.f90) · [MPI 轨道势组装](../../src/apps/mcdhf/mpi/assemble_orbital_potential_coefficients.f90) | 区分当前轨道在积分标签中的出现次数、单电子伙伴轨道索引、打包势标签及按密度收缩后的系数。 |
| [串行 Hamiltonian 组装](../../src/apps/mcdhf/serial/assemble_hamiltonian_block.f90) · [MPI Hamiltonian 组装](../../src/apps/mcdhf/mpi/assemble_hamiltonian_block.f90) | 区分 CSF 轨道占据数、积分多极秩、直接和交换径向积分、稀疏矩阵位置。 |
| [串行 Lagrange 乘子](../../src/apps/mcdhf/serial/calculate_lagrange_multipliers.f90) · [MPI Lagrange 乘子](../../src/apps/mcdhf/mpi/calculate_lagrange_multipliers_mpi.f90) | 区分轨道更新顺序、轨道对索引、径向势分量及 MPI 归约后的乘子值。 |
| [MPI MCP 读取](../../src/apps/mcdhf/mpi/rmcdhf_mcp_io.f90) · [MPI 密度收缩](../../src/apps/mcdhf/mpi/mcp_density_contractions.f90) | 区分目录缓存索引、文件偏移、稀疏列位置、分批读取计数和收缩工作区容量。 |

逐作用域核对了声明属性、接口、初始化和运算语句。GNU Fortran 16.2.1 的 Check 和 Release 各通过 10 项定向 CTest，
覆盖串行 MCP 身份检查、MPI 收缩和乘子回归、选根权重及来源快照校验。Check 与 Audit 中的 47 个现有告警身份已按现行名称和位置核对。
改名前后用同一套初猜、MCP 和交互输入固定运行两轮 SCF。两种构建各比较 6 组运行，覆盖串行、MPI 1/2/4 ranks，
以及 2 ranks 下单条记录和最大读取批量。12 组 `.mix`、`.wfn` 和适用的 MPI 逐位验证记录全部逐字节一致。

## ci-solver 与 ci-solver_mpi 批次

2026-12-04 以 `00661c0b` 为改名前基线，核定了两个应用目标直接编译的 41 份 Fortran 源码，共 46 个含声明的作用域。
原有 605 个声明实体中，重命名 285 个，核定保留 320 个。另为复用的索引和输入选项引入 18 个名称。
早期批次已命名的变量按现行含义核对。共享库中的声明随其定义模块核定。
[逐作用域命名清单](../reference/ci_solver_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行 Hamiltonian 组装](../../src/apps/ci-solver/serial/assemble_hamiltonian_block.f90) · [MPI Hamiltonian 组装](../../src/apps/ci-solver/mpi/assemble_hamiltonian_block.f90) | 区分 bra/ket CSF、角系数、闭壳层 Breit 轨道、矩阵元累加值和续算记录内的稀疏项。 |
| [串行本征求解](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90) · [MPI 本征求解](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90) | 区分局部矩阵行、所选能级、主导 CSF、LAPACK 返回状态、矩阵存储量及 Davidson 工作区位置。 |
| [串行续算定位](../../src/apps/ci-solver/serial/assemble_ci_matrix.f90) · [MPI 续算定位](../../src/apps/ci-solver/mpi/assemble_ci_matrix.f90) · [MPI 续算汇总](../../src/apps/ci-solver/mpi/assemble_ci_matrix_from_restart.f90) | 区分续算记录数、前序块各 rank 的行数、跨 rank 统计与对角能量和。 |

逐作用域反向映射了 3,388 条 Fortran 逻辑语句，核对了声明属性、位置实参、计算顺序、I/O 记录与输出字面量。
GNU Fortran 16.2.0 的 Check 和 Audit 分别复核了 28 和 29 个已有告警，更新了 CI 源码的告警身份。
使用 OpenBLAS 后端，Check 和 Release 各通过 23 项定向 CTest。两种配置各做 13 组改名前后对照，覆盖串行与 MPI 1、2、4 ranks、从头计算、续算、
QED 自能和 Breit 相互作用。混合系数、摘要与计算日志逐字节一致。串行续算文件逐字节一致，MPI 续算分片
通过逐次运行的标识一致性检查，其余记录内容相同。控制台对照归一化了计时和工作目录字段，并按行比对 MPI 输出。

## biorthtransform 与 biorthtransform_mpi 批次

2026-12-04 以 `00661c0b` 中的双正交应用源码为基线，核定了两个目标直接编译的 32 份 Fortran 源码，共 32 个含声明的作用域。
原有 503 个声明实体中，重命名 196 个，核定保留 307 个。拆分复用的索引、路径长度和交互选项时另引入 25 个名称。
串行目录的 `one_electron_occupation_allowed.f90` 未列入现行 CMake 目标，已在清单登记。共享库中的声明随其定义模块核定。
[逐作用域命名清单](../reference/biorthtransform_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行 κ 分组](../../src/apps/biorthtransform/serial/prepare_biorthogonal_subshells.f90) · [MPI κ 分组](../../src/apps/biorthtransform/mpi/prepare_biorthogonal_subshells.f90) | 区分排序位置、全轨道表索引、κ 组和组内轨道位置，并标明轨道顺序检查比较的是主量子数。 |
| [串行角系数写入](../../src/apps/biorthtransform/serial/write_biorthogonal_mcp.f90) · [MPI 角系数读取](../../src/apps/biorthtransform/mpi/read_biorthogonal_mcp.f90) | 区分初末态编号、CSF 对、组内轨道对标签、角系数记录和缓存的 κ 组计数。 |
| [串行轨道变换](../../src/apps/biorthtransform/serial/transform_orbital_sets.f90) · [MPI CI 反变换](../../src/apps/biorthtransform/mpi/transform_ci_coefficients.f90) | 将 κ 分组与总角动量对称块区分开，标明轨道旋转矩阵的位置和 MPI 归约前的局部系数。 |

逐作用域反向映射后，2,687 条逻辑语句一致。GNU Fortran 16.2.0 使用 OpenBLAS 后端，改名前后的 Check 和 Release
各通过 15 项定向 CTest。Check 和 Audit 分别核对了 32 个本机编译告警。另将 GNU Fortran 16.2.1 基线中
本机未复现的四个旋转偏移告警映射到现行语句，沿用已有告警预算。

Check 和 Release 各完成 32 组改名前后对照，覆盖串行、MPI 1、2、4 ranks、正序和逆序轨道、初态或末态多出轨道、
缓存复用、限定总角动量、CI 输入和临时缓存。变换后的径向波函数、混合系数、配对清单及适用的角系数缓存逐字节一致。
控制台按进程和输出流对照，归一化了时间、工作目录和行尾空格。

## transition、transition_phase 与 transition_mpi 批次

2026-12-04 以 `00661c0b` 和工作树已有的应用注释改动为基线，核定了三个目标直接编译的 10 份 Fortran 源码。
常规和相位串行入口调用同一共享驱动，两个入口均无本地声明。MPI 的 9 个含声明的作用域中，48 个原有声明实体
有 36 个重命名、12 个核定保留，并为原本复用的索引、字符和选项拆出 8 个变量。共享驱动和公共过程随定义库另行核定。
[逐作用域命名清单](../reference/transition_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [MPI 多极输入](../../src/apps/transition/mpi/read_multipole_options.f90) · [计算设置](../../src/apps/transition/mpi/read_transition_options.f90) | 区分输入列、标记起止、E/M 类型、多极秩字符、M1/E2 的不同 J 限制以及光速和径向网格选项。 |
| [初态描述符](../../src/apps/transition/mpi/load_initial_transition_basis.f90) · [末态描述符](../../src/apps/transition/mpi/load_final_transition_basis.f90) · [基组合并](../../src/apps/transition/mpi/merge_transition_basis_records.f90) | 区分 CSF、子壳层槽位、轨道索引、闭壳层计数、路径前缀和合并状态。 |
| [MPI 入口和振幅归约](../../src/apps/transition/mpi/rtransition_mpi_main.f90) | 区分初末态名和配对文件、各进程局部振幅以及归约后的主分量和 Babushkin 分量。 |

逐作用域反向映射后，466 条 Fortran 逻辑语句一致。GNU Fortran 16.2.0 使用 OpenBLAS，改名前后的 Check 和 Release
各通过 14 项定向 CTest。两个配置各完成 50 组前后对照，覆盖常规串行、相位串行和 MPI 1、2、4 ranks，包含初末态
交换、缓存复用、小振幅、CI 输入、高阶多极、不同 J 限制、网格设置和错误的多极输入重试。跃迁 CSV 和适用的角系数
缓存逐字节一致。标准输出和错误输出按进程对照，归一化了计时、工作目录和行尾空格。
本机 Check 和 Audit 各复现一条既有的 `mpi_logical` 未使用告警，前后诊断相同。

## gj 与 gj_mpi 批次

2026-12-04 以 `00661c0b` 为改名前基线，核定了两个目标直接编译的 10 份 Fortran 源码，共 10 个作用域。
原有 136 个声明实体中，重命名 68 个，核定保留 68 个。另拆出 8 个原先复用的轨道索引、输入状态和选项。
其中 5 份源码由 `gj`、`gj_mpi`、`hyperfine` 和 `hyperfine_mpi` 共用，按定义文件登记一次。
[逐作用域命名清单](../reference/gj_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行收缩](../../src/apps/gj/serial/compute_gj_only.f90) · [MPI 收缩](../../src/apps/gj/mpi/compute_gj_only_mpi.f90) · [报告](../../src/apps/gj/common/write_lande_g_factors.f90) | 区分建表和对角贡献的轨道索引、CSF 的 `2J+1`、混合系数位置、归一化前的约化矩阵元和最终无量纲的 Landé 因子。 |
| [串行入口](../../src/apps/gj/serial/gj.f90) · [MPI 入口](../../src/apps/gj/mpi/gj_mpi.f90) | 区分默认设置选择、CI 混合文件选择、MPI 命令行解析状态及交互式态名读入状态。 |
| [共用混合系数读取](../../src/apps/hyperfine/common/read_mixing_blocks.f90) · [单电子角因子](../../src/apps/hyperfine/common/hyperfine_one_electron_element.f90) · [径向积分](../../src/apps/hyperfine/common/hyperfine_radial_integral.f90) | 区分块内根编号和全局能级位置、普通与反常磁矩的角因子，以及径向积分涉及的两个轨道索引。 |

逐作用域反向映射后，641 条 Fortran 逻辑语句一致。GNU Fortran 16.2.0 的 Check 和 Audit 分别核对了 8 和 12 条已有告警，
已按现行名称和位置更新告警身份。

使用 OpenBLAS 后端，改名前后的 Check 和 Release 各通过 9 项定向 CTest。两种配置各做 23 组 Landé 因子和
9 组超精细结构的前后对照，覆盖串行、MPI 1、2、4 ranks、MCDHF 和 CI 输入、根重排与筛选，以及 MPI 命令行和串行调试输出。
Landé 因子报告、超精细报告及适用的调试文件逐字节一致。控制台按进程对照，归一化了计时、工作目录和行尾空格。
两种配置下，四个 Landé 夹具在改名前后与各 MPI 进程数分别作串行数值比较，48 组均满足现有回归公差。

## hyperfine 与 hyperfine_mpi 批次

2026-12-04 以 `00661c0b` 和 GJ 批次的共用源码为改名前基线。两个目标直接编译的 13 份 Fortran 源码中，
5 份沿用 GJ 批次的核定结果，其余 8 份在本批逐作用域核定。7 个含声明的作用域中，203 个原有声明实体有
80 个重命名、123 个核定保留，另为原先复用的索引、选项和输入状态拆出 6 个变量。
`write_input_summary` 使用导入的状态，例程内无本地声明。
[本批逐作用域命名清单](../reference/hyperfine_variable_names_snapshot.json) · [GJ 共用源码清单](../reference/gj_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行矩阵元](../../src/apps/hyperfine/serial/calculate_hyperfine_matrix_elements.f90) · [MPI 矩阵元](../../src/apps/hyperfine/mpi/calculate_hyperfine_matrix_elements_mpi.f90) | 区分建表、对角贡献和占据数筛选的轨道索引，明确 CSF 的 `2J+1`、能级混合系数偏移、普通与反常磁矩贡献、MPI 归约长度及以 Hartree 表示的 F 分辨矩阵元。 |
| [核因子](../../src/apps/hyperfine/common/hyperfine_nuclear_factors.f90) · [报告路径](../../src/apps/hyperfine/common/open_summary_file.f90) · [能级格式化（退役前）](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/apps/hyperfine/write_hyperfine_energies.f90) | 区分 MHz 换算因子、约化核矩、对角与非对角报告路径，以及 Hartree、波数和 eV 的输出值。 |
| [串行入口](../../src/apps/hyperfine/serial/hyperfine_main.f90) · [MPI 入口](../../src/apps/hyperfine/mpi/hyperfine_mpi_main.f90) | 区分默认设置与 CI 混合文件选择、命令行解析与交互态名读入状态，以及用于 MPI 最大值归约的计时缓冲区。 |

逐作用域反向映射后，883 条 Fortran 逻辑语句一致。GNU Fortran 16.2.0 的 Check 和 Audit 分别核对了 16 和 18 条已有告警，
告警身份已按现行名称和位置更新。

使用 OpenBLAS 后端，改名前后的 Check 和 Release 各通过 5 项定向 CTest。两种配置各做 31 组前后对照，覆盖串行和
MPI 1、2、4 进程、核自旋 0、1/2、1、Ni 的 MCDHF 和 CI 输入、CI 根重排及单根相位反转、MPI 命令行和串行调试。
对角与非对角报告及适用的调试文件逐字节一致。控制台按进程对照，归一化了时间戳、计时、运行目录和行尾空格。
每种配置另做 48 组同版本串行与 MPI 的 A、B 和 F 分辨矩阵元对照，均满足现有回归公差。
当前程序流程未调用的 `write_hyperfine_energies` 通过独立驱动验证，两目标在模式 0 至 3 下的两份报告均逐字节一致。

## isotope 与 isotope_mpi 批次

2026-12-04 以 `00661c0b` 和当时的工作树为改名前基线，核定两个目标直接编译的 33 份 Fortran 源码，
其中 22 份共用源码按定义文件登记一次。`isotope-line-shift` 对应同目录的独立目标。
37 个含声明的作用域共有 683 个原有声明实体，重命名 285 个、核定保留 398 个，另为原先复用的索引、状态、
选项和拟合中间变量拆出 13 个变量。`configure_debug_output` 无本地声明。
[逐作用域命名清单](../reference/isotope_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [串行入口](../../src/apps/isotope/serial/isotope_main.f90) · [MPI 入口](../../src/apps/isotope/mpi/isotope_mpi_main.f90) · [混合系数读取](../../src/apps/isotope/common/read_mixing_blocks.f90) | 区分默认设置、CI 混合文件选择、输入状态、对称块内的计数和全局混合向量偏移。 |
| [角系数缓存](../../src/apps/isotope/common/open_isotope_shift_angular_cache.f90) · [场移收缩](../../src/apps/isotope/mpi/calculate_field_shift_factors_mpi.f90) · [比质量移收缩](../../src/apps/isotope/mpi/calculate_specific_mass_shift_mpi.f90) | 区分缓存尾部的格式标记、基组标识和算符类型，明确 CSF 行列、占据数筛选、对角轨道和相对论反冲项。 |
| [密度拟合](../../src/apps/isotope/common/fit_electron_density.f90) · [正常质量移径向积分](../../src/apps/isotope/common/normal_mass_shift_radial_integral.f90) · [MPI 计算与报告](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90) | 区分拟合半径、矩阵、残差和有效场移系数，明确径向导数与角向项、轨道积分表索引和缓存广播标志。 |

逐作用域反向映射后，2735 条 Fortran 逻辑语句一致。GNU Fortran 16.2.0 的 Check 和 Audit 分别核对了
91 和 119 条既有告警，告警预算按现行名称和位置更新。

使用 OpenBLAS 后端，改名前后的 Check 和 Release 各通过 9 项定向 CTest。每种配置另完成 44 组成功的前后对照，
涵盖串行和 MPI 1、2、4 进程、氢样接触密度、Ni 的 MCDHF 和 Breit CI 输入、CI 根重排和相位反转、高阶场移、
角系数缓存生成及复用、MPI 命令行和串行调试。报告、缓存与适用的调试文件逐字节一致。控制台按进程对照，
归一化了时间戳、计时、运行目录和行尾空格，以及运行时数组临时量诊断中的源码行号和形参名。
每种配置另做 66 组同版本串行与 MPI 数值对照，均满足现有回归公差。

只有旧 `.ris4` 文件名的缓存可在串行流程中复用。MPI 在 1、2、4 进程下均能识别这类缓存，
随后按新 `.isotope` 文件名重新打开并返回状态 2，改名前后均复现。当前流程未调用的能级格式化例程通过独立驱动
验证了模式 0 至 3 的输出。旧输入摘要例程中已存在的未初始化截断值记录在命名清单。

## isotope-line-shift 批次

2026-12-04 以 `c147c194` 为改名前基线。原 `fical` 读取两个电子态的 `isotope` 报告与核数据，
提取谱线的正常质量位移、比质量位移和场位移因子，报告上下能级之差对应的电子因子及重、轻同位素间的谱线位移。
CMake 目标和安装后的可执行文件名采用 `isotope-line-shift`，报告沿用 `.fi` 和 `.cifi`。
[程序入口](../../src/apps/isotope/isotope_line_shift_main.f90) · [运行及文件契约](../../src/apps/isotope/README.md#isotope-line-shift)

1 份直接编译的 Fortran 源码含 11 个作用域，共核定 257 个原有声明实体，重命名 233 个，核定保留 24 个。
从原变量拆出径向矩下标、极角网格下标和已换算的谱线场位移 3 个变量。
按作用域反向映射，909 条 Fortran 逻辑语句除程序标识外一致，包含声明属性、调用实参、公式和报告格式。
[逐作用域命名清单](../reference/isotope_line_shift_variable_names_snapshot.json)

GNU Fortran 16.2.1 的 Check、Audit 分别核对了 1 条、8 条既有告警。基线同步了目标、源文件和诊断身份，并移除了
改名前已不再出现的一条实数相等比较告警。
[诊断基线](../reference/f2018/evidence-0019-gnu16-warning-baseline.md)

Check 和 Release 的 3 项定向 CTest 均在改名前后通过。两种配置各完成 53 组前后对照，涵盖单位转换、接触密度、
同态与两态配对、默认设置、CI 与 MCDHF 输入、点核与形变 Fermi 核，以及拒绝损坏报告的路径。
每种配置中 39 组成功、14 组按预期拒绝，报告逐字节一致。控制台对照归一化了程序名称和计时，关闭了运行时回溯。
确认关闭串行应用和 MPI 构建开关时仍注册该目标，Release 安装生成 `bin/isotope-line-shift`。

## rdensity 与 rdensity_mpi 批次

2026-12-04 以 `c147c194` 的应用源码为基线，核定了两个目标直接编译的 8 份 Fortran 源码，6 份共用源码按定义文件登记一次。
20 个含声明的作用域共有 140 个原有声明实体，重命名 81 个、核定保留 59 个。另为初始 CSF 对称性查表和交互式 CI 混合文件选择拆出 2 个变量。
记录了 6 个无声明的过程，并登记自然轨道源码的回归测试调用方。
[逐作用域命名清单](../reference/rdensity_variable_names_snapshot.json)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [密度组装与自然轨道](../../src/apps/radial-density/common/density_calculation.f90) | 区分 rank 所有的 CSF 列、能级混合向量偏移、每级一体密度矩阵、径向量 `r²ρ(r)`、按 `2J+1` 加权的 κ 块及自然轨道的占据数和径向旋转。 |
| [自然轨道求解](../../src/apps/radial-density/common/natural_orbitals.f90) | 区分 κ 块大小、LAPACK 原列和最终轨道槽位。保留 LAPACK `DSYEV` 的标准接口命名。 |
| [输入与混合系数](../../src/apps/radial-density/common/radial_density_main.f90) · [混合块读取](../../src/apps/radial-density/common/read_mixing_blocks.f90) | 分开程序输入状态与轨道排序读入状态，明确块内 `2J+1`、宇称、前序块偏移及按 CSF 数加权的能量平移。 |
| [串行接口](../../src/apps/radial-density/serial/density_parallel_serial.f90) · [MPI 接口](../../src/apps/radial-density/mpi/density_parallel_mpi.f90) | 统一基组输入、设置广播和每级密度归约的形参，明确 MPI 的元素计数和返回码。 |

按作用域反向映射后，592 条 Fortran 逻辑语句一致，包含声明属性、调用实参、计算顺序及输出字面量。
GNU Fortran 16.2.1 的 Check 和 Audit 各核对 15 次应用源码编译，覆盖串行、MPI 及自然轨道测试目标。
两种配置各复现串行接口的 6 条原有未用形参告警，基线已按核定后的名称和位置更新。
[诊断基线](../reference/f2018/evidence-0019-gnu16-warning-baseline.md)

GNU Fortran 16.2.1 和 OpenBLAS 下，改名前后的 Check 和 Release 各通过 5 项定向 CTest，覆盖自然轨道本征求解、
串行流程及 MPI 1、2、4 进程。两种配置各完成 33 组同布局前后对照，覆盖单电子统计加权、轨道主量子数有间隔、
简并子空间、Ni I 九能级、MCDHF 与 CI 混合输入、交互排序和串行调试。每种配置的 25 组成功算例中，密度报告、
自然轨道流及适用的调试文件逐字节一致。控制台按进程对照，归一化运行时间和运行时诊断的源码行号。
另外 8 组均按预期拒绝混合块对称性不匹配或密度报告已存在的输入，前后退出状态一致。

## jj2lsj_omp 与 jj2lsj_conversion 批次

2026-12-04 以 `c147c194` 的应用源码为基线，核定 `jj2lsj_omp` 的 1 份入口源码与
`jj2lsj_conversion` 的 10 份库源码。54 个含声明的作用域共有 625 个原有声明实体，重命名 382 个，
核定保留 243 个，另为复用的下标、计数和权重和拆出 14 个变量。p、d、f 壳系数表按壳层、占据数及分段顺序核定保留。
`jj2lsj_thread_kernels` 复用的源码按 `core` 和 `spin_angular` 的定义作用域跟踪。
[逐作用域命名清单](../reference/jj2lsj_variable_names_snapshot.json) · [编译目标](../../src/apps/jj2lsj/CMakeLists.txt)

| 位置 | 已处理的命名内容 |
| --- | --- |
| [转换与重耦合](../../src/apps/jj2lsj/jj2lsj_conversion.f90) | 区分块内 jj CSF、LS 行及批内行位置，标明占据数、双倍角动量以及前一壳层和当前壳层的累积耦合。按现行变量名同步 OpenMP 的共享及私有变量清单。 |
| [组分排序](../../src/apps/jj2lsj/jj2lsj_postprocessing.f90) · [计时](../../src/apps/jj2lsj/jj2lsj_profile.f90) | 区分带符号的振幅、平方权重、输出排列、归并区间和各阶段计时。排序测试随 `ls_ranking` 类型的成员名更新。 |
| [混合块读取](../../src/apps/jj2lsj/read_mixing_blocks.f90) · [紧凑标签](../../src/apps/jj2lsj/pack_ls_subshell_label.f90) | 区分前序块的能级、CSF 与混合向量偏移，以及壳层容量、实际占据数和标签写入位置。 |

逐作用域核对 3,078 条 Fortran 逻辑语句与 8 条 OpenMP 指令或条件语句，验证类型、形状、字面量和计算顺序。
GNU Fortran 16.2.1 下，OpenMP 开启的 Check、Audit 分别复核 28、34 条既有诊断，OpenMP 关闭的 Check
复核 29 条。逐项核对前后告警名称及位置后同步诊断基线。
[诊断基线](../reference/f2018/evidence-0019-gnu16-warning-baseline.md)

Check 和 Release 分别开启及关闭 OpenMP，四种配置在改名前后各通过 7 项定向 CTest。
同配置的 144 组对照覆盖 1、2、4 线程、串行后端、提前截断、能级选择、MCDHF／CI 报告、唯一标签和转换缓存写入／回读。
132 组成功算例生成的标签、CSF 列表、展开和适用的缓存逐字节一致。计时 CSV 的阶段、索引及计数一致，耗时字段单独归一化。
12 组错对称性或损坏缓存输入的退出状态和诊断一致。

## energy-levels 批次

2026-12-04 以 `c147c194` 为改名前基线。原 `rlevels` 合并一个或多个 MCDHF／CI 混合文件中的能级，
按总能量稳定排序，输出总能量、相对最低能级的激发能和相邻间隔，并附加匹配的 LSJ 标签。
CMake 目标、安装组件和可执行文件统一为 `energy-levels`。Tools 的常规、CI 及 ML 作业使用这个命令，
现有 `rlevels` 步骤标识继续用于配置、日志和续算。
[程序入口](../../src/apps/energy-levels/energy_levels_main.f90) · [运行说明](../implemented/design-0025-rlevels.md)

直接编译的 1 份 Fortran 源码含 9 个作用域，共核定 82 个原有实体，其中含 2 个关联名。重命名 62 个，
核定保留 20 个。拆出混合块读取状态，明确了 Hartree 能量、cm⁻¹ 差值、混合流根号及 LSJ 文件的块内序号。
[逐作用域命名清单](../reference/energy_levels_variable_names_snapshot.json)

反向核对了 240 条 Fortran 逻辑语句。GNU Fortran 16.2.1 的 Check 和 Audit 未产生该文件的编译告警，
基线已同步目标、源码路径及摘要。Check 和 Release 在改名前后均通过能级表定向 CTest。
两种配置各完成 28 组对照，覆盖 Ni I 九能级、多文件及简并排序、高 J、标签匹配、交互输入和损坏文件。
标准输出逐字节一致。标准错误中程序名、计时及数组临时量诊断的源码位置做了归一化，退出状态一致。
安装组件验证生成 `bin/energy-levels`，Tools 用安装后的程序产生并读回了 Ni I 的 9 行能级数据。
Tools 针对常规作业、CI 作业、ML 脚本、预采样和续算步骤的 544 项测试通过。

## 完成条件

1. 按当前保留源码重建清单，以文件、作用域和标识符区分实体。对齐已迁移、合并、退役及新增条目。
2. 为每个保留实体记录数值含义、单位或编码、调用方及核定结论。名称准确的实体可以保留，含义未核实的保留实体继续列为待办。已退役的两个角矩阵元字段按历史条目登记。
3. 分批记录改名前后对应关系。核对声明属性、接口及关键字实参、引用、运算顺序和输出契约。按现行 GNU Fortran 16 构建策略选择 Check 和 Release，固定工具链、构建参数、输入及 MPI 进程数进行前后对照。按现行目标和受影响的回归记录覆盖范围。[构建策略](../implemented/design-0002-fortran-build-profiles.md) · [F2018 验收清单](../../test/f2018/required.json)
4. 本计划覆盖的实体均有“已重命名”或“核定保留”的结论，且相关验证完成后，才结项。源码风格检查覆盖缩进和语句标签，数值回归覆盖结果一致性。语义命名的覆盖率由逐项清单核定。
[源码风格检查](../../test/f2018/check_fortran_source_style.py)

回归按当前 CTest 注册名称选择，例如 `wfn-estimator_*`、`state_workflow_*` 和 `ci-solver_restart_*`。
部分测试目录仍保留历史程序名，例如 `test/rwfnestimate` 注册的是 `wfn-estimator_*`。
[初猜测试注册](../../test/rwfnestimate/CMakeLists.txt) · [状态工作流与 CI 续算注册](../../test/CMakeLists.txt)

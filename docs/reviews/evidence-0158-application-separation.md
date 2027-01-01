# 证据 0158 · 计算与诊断分离、单层输入的阶段验收

**结项结论**　2027-01-01，三组本地回归共 927 项次、工作流 1,201 项、14 组同布局对照通过。已核对诊断目录迁移和正式安装边界。详见 [S7 恢复验收](#s7-恢复验收)。跨布局有既有位差，物理精度及多节点性能不在结论范围内。

**暂停时的结论**　已完成源码分离、构建和若干同布局数值对照。暂停前没有一份针对最终提交且全部通过的完整 CTest 记录。当时的告警基线测试仍引用旧路径，已在 [S7 恢复验收](#s7-恢复验收)中修正。逐程序改动见[实施归档](../archive/plan-0040-application-separation-completed.md)，验收清单见 [Plan 0040](../archive/plan-0040-application-separation.md)。

## 版本与口径

- 记录覆盖 2026-12-31 至 2027-01-01 的本地工作树。RelAtom 从 `3d9fd2e` 开始改造，暂停后提交为 `21573c3`。配套的 RelAtom Workflows 为 `75255e3`，工作区为 `b791e81`。验证期间分批改过代码和夹具，下面按原批次列数，不把不同批次拼成一次全通过。
- 本轮数值参考程序来自分离前、已接入单层配置的工作树快照 `live8`，构建名为 `ref8`。它与最初未改动的 `3d9fd2e` 有区别。候选分别来自正式安装目录和独立诊断构建。早期自旋角系数对照保留在[证据 0155](evidence-0155-spin-angular-separation.md)、[0156](evidence-0156-spin-angular-interfaces.md)和[0157](evidence-0157-spin-angular-native-sources.md)。
- 运行平台为 Linux 单节点，GNU Fortran 16.2.1、Open MPI 5.0.11。数值对照分别用串行和双进程 MPI，每进程一个线程。只在相同布局内比较文件。每次从同一组输入副本启动，标准输入关闭。正式版用默认文件，诊断版以 `-c` 选择含空格的文件名。
- 下文的日志名和批次名对应本地测试记录。私有数据、构建目录和原始产物不入库。本次整理只读取已有记录，没有重新启动计算。

## 构建与安装

| 检查 | 已取得的结果 | 证据入口 |
| --- | --- | --- |
| 源文件归属 | 按 `compile_commands.json` 中的源码路径去重，完整构建的 `src/` 中有 1,023 个 Fortran 源文件。正式构建使用 845 个，其余 178 个仅用于诊断。 | [构建图检查](../../test/test_application_layout.py)、[自旋角接口检查](../../test/rangular/test_producer_interfaces.py) |
| 程序与安装 | 分别从仅构建正式程序和同时构建测试、诊断程序的两套 Release 构建树安装，734 个文件逐字节相同。26 个正式程序均在其中，21 个诊断程序、诊断库和测试模块未安装。已检查正式文件中选定的调试、台账和计时符号。 | `verify-boundaries.log`、[安装升级测试](../../test/test_base_install.py) |
| 单层输入 | 25 个计算入口的覆盖清单含 16 个非 MPI 入口与 9 个 MPI 入口。覆盖默认查找、显式覆盖、失效路径、旧选项、标准输入和只校验模式。`energy-levels` 有独立回归。 | [启动契约](../../test/test_toml_entry.py)、[文件测试](../../test/test_config_files.py)、[能级回归](../../test/energy-levels/regression.py) |
| 构建和调用方 | 传统 Make 测试 12/12、Rust 库测试 18/18。工作流脚本与配置测试 1,038 项、描述符及真实程序衔接测试 30 项通过。随后新增的 6 项生成器选项测试单独通过。 | `legacy01.log`、`rust-final.log`、`workflow-final.test`、`native-workflows1.test` |

安装比对与工作流大批次测试均早于最后一次 jj2lsj 单能级分支调整。上述结果保留各自的版本范围。

## 编译告警

[矩阵驱动](../../test/f2018/matrix.py)的 `--stage build` 交叉组合 Check/Audit、串行应用开关、MPI 开关和 jj2lsj OpenMP 开关。`matrix-complete.log` 的 16 组均为 `built_not_tested`。本次归档核对了[机器可读基线](../reference/f2018/gfortran16-application-separation.json)中的源文件摘要、各组合计数和模块路径。基线记录的 `source_revision` 是采集时的 HEAD，工作树以 `source_files` 的逐文件摘要识别。

| 统计口径 | [旧基线](../reference/f2018/gfortran16-windowed-angular.json) | [本轮基线](../reference/f2018/evidence-0159-gnu16-application-separation.md) |
| --- | ---: | ---: |
| 16 组按编译次数累计的告警 | 5,892 | 5,180 |
| 串行、MPI、OpenMP 全开，Check | 430 | 363 |
| 串行、MPI、OpenMP 全开，Audit | 517 | 439 |

本轮共 1,153 个编译输入、25,588 次 Fortran 编译。1,152 个仓库文件的摘要与 `21573c3` 相符，另一个输入是各构建目录生成的 `angular_staging_config.f90`，16 组摘要均与清单相符。各组合的总计数都低于对应旧基线。各组合 `src/` 下的未使用形参、变量和参数告警均为零。测试替身仍有未使用形参，数值转换、实数比较和下标等其他告警仍须按[逐文件清单](../reference/f2018/evidence-0159-gnu16-application-separation.md)解读。两个基线的源文件和目标集合不同，累计告警差值不等于独立缺陷数。

## 数值对照

目标是检查入口和诊断分离对同一计算的影响。保留输入摘要、完整混合文件和波函数文件的散列，并独立解码根能量、混合系数及径向 P/Q。ANG-CSFS 校验头尾和分片集合后，仅[排除两个运行代次字段](../../scripts/compare_rangular_versions.py#L203)。逐轮能量按输出精度核对，最终根按存储值核对。

| 算例 | 固定条件 | 同布局的基准、正式和诊断结果 |
| --- | --- | --- |
| Ge I 偶 AS0 | 三块 2、1、2 个 CSF，5 个根，12 个轨道，等权，变分全部轨道，最多 1,000 轮 | 第 61 轮 `both`。310 条能量记录、角文件归一化摘要、最终根、MIX 和 WFN 一致。 |
| Zn I 奇 AS1 | 三块 619、1,662、2,215 个 CSF，8 个根，19 个轨道，标准权重，最多 1,000 轮 | 第 17 轮 `both`。144 条能量记录及上述各项一致。 |
| Ni I | 五块 1,042 个 CSF，9 个能级，16 个轨道。分别读取已有 MCDHF 混合态和固定轨道 CI 混合态。CI 开启 Breit，频率比例 `1e-6`。 | CI 根与混合文件一致。两种来源的同位素因子、超精细、Landé 因子、密度和自然轨道按文件或读回字段一致。冷启动和缓存复用得到相同因子，两份角缓存分别按文件校验。串行另核对 LSJ 标签产物。 |
| [E1/M1 跃迁夹具](../../test/test_radiative_transitions.py) | 强线、弱线、翻转末态相位三组，沿用各自的幅度判据 | 每组的初末态 WFN、MIX 和普通跃迁表逐字节一致。串行另比带符号矩阵元表，结果一致。 |

前两批记录在 `validated-serial` 和 `physical-mpi` 的各算例子目录，分别包含 Ge、Zn、Ni MCDHF、Ni CI。两批跃迁记录在 `validated-transitions-serial` 和 `transfer-mpi`，各含三种夹具。合计 14 组同布局对照，逐组复查 `results.json` 中的 `baseline`、`production` 和 `observed`，三者记录的字段完全相同。MPI 对照、部分串行对照和安装检查早于后续告警清理或线程分支改动。Ni 使用已有 MCDHF 结果，没有重新优化 Ni 轨道。上述对照不证明跨布局逐位相同、其他体系的物理精度或服务器规模性能。

## 逐程序专项记录

下表从 `check-suite03.xml` 按原计划编号选取 46 个用例，名称可直接检索。该批次中，表内只有 `radiative_transitions_mpi` 失败，后续复测见[回归进度](#回归进度)。这些用例只能证明各自覆盖的行为，未覆盖的物理量和配置不据此判定。

| 程序与实施记录 | CTest 用例举例 | 核对内容 |
| --- | --- | --- |
| [0040-1 · spin-angular](../archive/plan-0040-application-separation-completed.md#plan-0040-1) | `spin-angular_separation`、`spin-angular_mpi_separation`、`spin-angular_presort_lbl`、`spin-angular_reuse` | 正式与诊断入口、排序前记录、分窗复用和父层身份 |
| [0040-2 · mcdhf](../archive/plan-0040-application-separation-completed.md#plan-0040-2) | `f2018_scf_stopping_serial`、`f2018_scf_stopping_mpi`、`mcdhf_mcp_paths`、`f2018_davidson_limit_identity` | 角文件读取、SCF 停止轮次和原因、Davidson 达到迭代上限时的返回值 |
| [0040-3 · ci-solver](../archive/plan-0040-application-separation-completed.md#plan-0040-3) | `ci-solver_mpi_breit`、`ci-solver_restart_mpi_2`、`ci-solver_matrix_reuse`、`cross_basis_interrupted_retry` | Breit 项、分片重启、跨基组复用、损坏包回退和部分写入后重试 |
| [0040-4 · wfn-estimator](../archive/plan-0040-application-separation-completed.md#plan-0040-4) | `wfn-estimator_header_input`、`wfn-estimator_default_grid`、`wfn-estimator_Ni_high_l`、`wfn-estimator_Zn_high_l` | 默认与显式头文件、网格、父轨道投影及高角动量初猜 |
| [0040-5 · biorthtransform](../archive/plan-0040-application-separation-completed.md#plan-0040-5) | `biorthogonal_closed_group`、`biorthogonal_states_serial`、`biorthogonal_states_mpi` | 全非活动组、双基组配对、两态的轨道和混合文件 |
| [0040-6 · transition](../archive/plan-0040-application-separation-completed.md#plan-0040-6) | `radiative_transitions_serial`、`radiative_transitions_mpi`、`transition_cache_mpi`、`transition_publication_mpi` | E1/M1 能量、波长、跃迁率、振子强度、线强、角缓存和报告发布 |
| [0040-7 · transition_phase](../archive/plan-0040-application-separation-completed.md#plan-0040-7) | `radiative_transitions_phase` | 带符号列、翻转末态相位以及矩阵元平方与线强的关系 |
| [0040-8 · isotope](../archive/plan-0040-application-separation-completed.md#plan-0040-8) | `isotope_shifts_serial`、`isotope_shifts_mpi`、`isotope_cache_reuse_serial` | NMS、SMS、接触密度、场位移拟合及两种角缓存的读回 |
| [0040-9 · isotope-line-shift](../archive/plan-0040-application-separation-completed.md#plan-0040-9) | `isotope_line_shift_mixed_mass_shift_units` | GHz、MHz、meV 换算、相对论质量项、拟合、态及同位素顺序、截断报告和非法核参数 |
| [0040-10 · hyperfine](../archive/plan-0040-application-separation-completed.md#plan-0040-10) | `hyperfine_constants_serial`、`hyperfine_constants_mpi` | 核矩依赖、对角常数、非对角矩阵元和相位变化 |
| [0040-11 · gj](../archive/plan-0040-application-separation-completed.md#plan-0040-11) | `lande_factors_serial`、`lande_factors_mpi` | LS 极限、重排根、零角动量、态身份和错误输入 |
| [0040-12 · radial-density](../archive/plan-0040-application-separation-completed.md#plan-0040-12) | `radial_density_natural_orbitals`、`radial_density_serial_regression`、`radial_density_mpi_2` | 解析密度、电子数、简并本征空间、自然轨道与占据数排序 |
| [0040-13 · jj2lsj_omp](../archive/plan-0040-application-separation-completed.md#plan-0040-13) | `jj2lsj_parallel_regression`、`jj2lsj_f_shell`、`jj2lsj_stable_ranking` | 完整列与稀疏列、正负零、重复和逆序选根、多线程排序、f⁶ 与 f⁸ 相位和归一性 |
| [0040-14 · nucleus](../archive/plan-0040-application-separation-completed.md#plan-0040-14) | `f2018_nucleus_data_input`、`f2018_nucleus_data_input_mpi` | 点核与有限核、含空格的路径、已有文件保护、非法核参数、下游读取与广播 |
| [0040-15 · energy-levels](../archive/plan-0040-application-separation-completed.md#plan-0040-15) | `energy_levels_file_output` | 单文件、多文件、终端应答、9 个能级的排序和间隔、导出冲突 |
| [0040-16 · wavefunction-quality](../archive/plan-0040-application-separation-completed.md#plan-0040-16) | `wavefunction_quality_inspect` | 只读输入、缺失侧、节点、网格、归一化、混合质量、输出目录和退出状态 |
| [0040-17 · wfn-merge](../archive/plan-0040-application-separation-completed.md#plan-0040-17) | `wfn_merge_select`、`wfn_merge_projection`、`wfn_merge_handoff`、`wfn_merge_readback_mpi_2` | 选列顺序与原始位、投影残差、归一化、输入保护、交接哈希和下游回读 |

## 回归进度

前三轮完整执行的 CTest 批次依次为 `check-suite01` 的 312/348、`check-suite02` 的 345/349、`check-suite03` 的 348/349。期间增加了 [Davidson 迭代上限逐位对照](../../test/f2018/check_davidson_limit.py)。第三轮仅 `radiative_transitions_mpi` 失败。MPI 选择向量改成连续存储后，`transition-mpi-final` 单项复测 1/1 通过。jj2lsj 串行与 f 壳层两项复测、角系数排序前记录复测也各自通过。这些数字不能相加作为完整验收。

下表按暂停时日志中已返回结果的测试计数。未返回结果的项目包括中断时正在运行的项目。

| 批次 | 注册 | 已返回 | 通过 | 失败 | 未返回 |
| --- | ---: | ---: | ---: | ---: | ---: |
| `check-complete` | 349 | 244 | 244 | 0 | 105 |
| `release-suite-final` | 349 | 286 | 286 | 0 | 63 |
| `verify-release` 的仓库验收驱动 | 349 | 267 | 267 | 0 | 82 |
| `check-s1-m0-c0-o0` 串行、无 MPI、无 OpenMP | 229 | 219 | 218 | 1 | 10 |

最后一行失败项为 `f2018_matrix_warnings_driver`。同一个 [Python 测试](../../test/f2018/test_matrix_warnings.py#L59)针对 16 组预算分别断言旧路径 `src/lib/core/memory_ledger.f90` 存在。实际清单中这个路径出现 0 次，[诊断目录的内存台账](../../src/diagnostics/lib/core/memory_ledger.f90)出现在 16 组中。该问题按一项 CTest 失败登记。早期批次读取过不同版本的告警基线，不能据其通过状态关闭这一项。

## S7 恢复验收

### 候选与输入

工作区 `298dfc5`、RelAtom `4504895`、Workflows `75255e3`。相对暂停点 `21573c3`，RelAtom 的已提交变更仅整理文档。本次候选还包含工作树中的自旋角诊断目录迁移、相应的 CMake、测试及告警清单更新，以及[告警基线测试](../../test/f2018/test_matrix_warnings.py#L36)修正。Workflows 修正跃迁测试输入，并加强仅恢复训练时的文件保护断言。程序、库和数值输入在三组回归之间保持一致。

| 复核对象 | SHA-256 |
| --- | --- |
| RelAtom 候选中除 `docs/` 外的文件清单（1,569 项） | `1e85932e37fdf37474b5b3efe9450b96c7ba6ef9eb69adf16832e19d51c9c685` |
| [告警测试](../../test/f2018/test_matrix_warnings.py) | `24b15334d4841729d47ba43f1e52f0b7adfe148e8dee01065b943b5b1590060a` |
| [告警清单](../reference/f2018/gfortran16-application-separation.json) | `6a40a890f50adff9996faddad8d3f6143b95d10a77417616aa0e070d834982eb` |
| Workflows `tests/test_read_transition_data.py` | `0d122a6874ae23afd77a9494d51cfc00284854988863827f5f2201fcdc5a6205` |
| Workflows `tests/test_generate_run_script_environment.py` | `e2b9de068a73251a7aa2452b1c190173f4802ab8293d6a7be4430fe1849ff844` |
| 候选 Rust 读库 | `11fc56e6d1daf36f81853a57328c984010d48d6173712e20a9067d8f895776a9` |
| 数值参考 `ref8` 的 Rust 读库 | `99ba8b71b94c03de0e192e7a3d40cc6ab8ddfb5168cc1e58b5e44a35e6b648b1` |
| Ge I 偶 AS0 描述符 | `6f0c8a1a2e828a2250228cbe2a30c006092b79700201f1ca46c80e866c010e67` |
| Zn I 奇 AS1 描述符 | `12a9c89a8c5bcb54b6059fc8dc862d049b6790223563e428e85156a6cf0cb2d7` |
| Ni I 描述符 | `aaf7170de83f586eedd94d2ac3e9d1cc4ecb3c1d1022dbe5ca2e3d69b106896b` |

清单取自各构建的 `audit/acceptance/summary.json`，保留 `source.files` 下路径不以 `docs/` 开头的键值，按 Python `json.dumps(files, sort_keys=True).encode()` 取摘要，包含新目录中尚未提交的源码。工具链为 Linux 单节点、GNU Fortran 和 MPI 包装器 16.2.1、Open MPI 5.0.11、OpenBLAS LP64 0.3.34、CMake 4.5.2、Python 3.15.2、rcsfs 4.3.4。候选直接链接预编译读库。编译器、数学库、读库、描述符生成器及夹具摘要保存在本轮本地清单。

### 告警基线修正

修正前复现 16 个子用例失败，均指向旧台账路径。修正后 `f2018_matrix_warnings_driver` 单项 1/1，以下十个 Python 用例全部通过。原预算、正式程序和诊断实现均未因本次修正而调整。

| `MatrixWarningTests` 用例（省略 `test_`） | 结果 |
| --- | --- |
| `cartesian_matrix_and_explicit_switches` | 通过，24 个配置标识和开关 |
| `reviewed_baseline_covers_every_diagnostic_configuration` | 通过，Check 8/8、Audit 8/8 |
| `parser_never_silently_discards_output` | 通过，异常输出被拒绝 |
| `sarif_retains_warnings_and_locations` | 通过，保留告警和位置 |
| `known_risk_is_not_certified_as_resolved` | 通过，预算内风险继续标记 |
| `new_warning_cannot_be_offset_by_a_removed_one` | 通过，新增和增量均被拒绝 |
| `missing_coverage_and_version_change_are_rejected` | 通过，缺少文件、目标、编译或配置被拒绝 |
| `gnu16_patch_releases_still_enforce_the_same_budget` | 通过，16.2 补丁版沿用预算 |
| `warning_categories_keep_correctness_separate` | 通过，正确性告警单列 |
| `records_must_cover_current_commands_sources_and_objects` | 通过，缺失和过期记录被拒绝 |

两种配置均遍历串行、MPI、OpenMP 三个布尔开关的全部组合。每组包含诊断台账、12 个角诊断共用 Fortran 文件，按串行和 MPI 开关分别增加 3 个文件。18 个文件摘要与源码一致。`angular_heap.c` 只归属 `rangular_diagnostics`。临时篡改清单的八个反例全部被拒绝，覆盖旧台账、缺台账、旧角诊断目录、缺共用文件、串行组误收 MPI、缺串行文件、摘要过期和总表残留旧路径。16 组核对的是清单，本轮实际重编译的 Check 配置见下文。

### 同版本完整回归

三组均由[验收驱动](../../test/f2018/check.py)重新配置、构建、执行并读取 JUnit。退出状态均为 0，注册集合与执行集合完全一致，失败、跳过、未运行各 0。两组全功能构建注册名一致，均包含[逐程序专项记录](#逐程序专项记录)全部 46 项。纯串行配置包含其中 28 项，另有串行专用注册名。

| 配置 | 编译命令 | 通过 / 注册 | 告警总数 | 其中待正确性复核 |
| --- | ---: | ---: | ---: | ---: |
| GNU Check，串行、MPI、OpenMP | 2,038 | 349/349 | 363 | 171 |
| Release，串行、MPI、OpenMP | 2,038 | 349/349 | 未采集 | 未采集 |
| GNU Check，仅串行 | 1,548 | 229/229 | 285 | 126 |

两组 Check 分别取得 2,023、1,534 条 Fortran 编译记录，1,153、947 个编译输入的摘要与基线逐一匹配。告警预算均通过，既有正确性告警仍待分别审查。Release 使用生产编译选项。未运行 F2018 全部 24 组的 `validate`。

此前的 `radiative_transitions_mpi`、`f2018_matrix_warnings_driver` 在各自适用的完整批次通过。另覆盖 CI 重启和矩阵复用、Davidson 真实残差和迭代上限、SCF 逐轮与回放、双正交组、jj2lsj 选根与单能级、传统 Make 构建和安装升级。角系数以[分离回归](../../test/rangular/test_separation.py)、[排序前记录](../../test/rangular/test_presort_records.py)、[连续层复用](../../test/rangular/test_lbl_angular.py)和[分窗检查](../../test/windowed_lbl.py)核对零阶限制、重复贡献、父层整窗及尾窗、新增列、空 rank、损坏和缺失分片、部分发布失败与重试、rank 后缀展开冲突。

### 构建与发布边界

- 在串行、仅 MPI 和两者同时启用三种布局中，逐一切换 `BUILD_TESTING`、`RELATOM_BUILD_DIAGNOSTICS` 和 `RELATOM_BUILD_ANGULAR_DIAGNOSTICS`。24 次配置的目标、模块搜索路径及测试注册符合开关。全关时没有诊断程序，仅角诊断时分别为 1、1、2 个，启用全部诊断或测试时分别为 12、10、21 个。测试只随 `BUILD_TESTING` 注册，分别为 229、252、349 项。这里的 24 次配置与 F2018 三种编译配置的全矩阵验收范围不同。
- 不带 `test/`、`src/diagnostics/` 和 Git 元数据的独立源码副本完成 Release 构建和安装。与完整构建的 734 条路径一致，26 个正式程序均安装。43 个文件有字节差异，其中 40 个含不同源码根路径，另 3 个模块解压后仅版本常量从 `4504895` 变为 `unknown`，符合[版本生成规则](../../src/lib/version/revision.cmake)。另在同一源码根独立构建正式版，再增量切换仅角诊断、仅通用诊断、同时启用和全部关闭。各次独立安装的 734 个文件均与含测试的 Release 安装逐字节相同。
- 对 Check 的 983 个正式对象检查 `nm` 符号及 `objdump -r` 重定位，未发现所查 30 个诊断模块引用。检查了 26 个正式程序和 21 个诊断程序的模块及选定选项字符串。Ge 串行算例用 inotify 观察工作目录，两套正式安装在 `RELATOM_MEMORY_REPORT=off` 下打开配置、描述符及头、锁、暂存和正式角文件。设为 `summary` 或 `detail` 时只打开配置，返回 1 并提示诊断入口。诊断版三种模式均成功。观察范围限于算例目录。
- [源码归属](../../test/rangular/test_producer_interfaces.py)和[应用布局](../../test/test_application_layout.py)通过。1、2、4 进程的 MPI 预算与角内存探针及串行、MPI 求解器内存测试、台账和预算合计 13/13。正式和诊断绑定使用相同的模拟资源快照，保留实际共享窗分配与释放检查。
- 复用[证据 0157](evidence-0157-spin-angular-native-sources.md#4-固定输入的数值对照)的 130、19 CSF 夹具。配对缓存 8 MiB，排序上限 64 MiB。仅角诊断、仅通用诊断、同时开启和完整 Release 下，8,411 条排序前记录和缓存 CSV 与旧记录逐字节一致，命中数分别为 7,422 和 41。去掉耗时或时钟后 62 条阶段记录、206 条分配事件逐项相同，结束时无未释放或待决项。

### 最终候选数值对照

暂停前后正式与诊断二进制摘要有变化，因此重新执行全部 14 组，每组分别运行 `ref8`、同源独立安装的正式版和 Release 诊断版。基准使用原有读库，候选两路使用同一份新读库。沿用[原算例设置](#数值对照)，逐份校验输入文件和描述符绑定，标准输入关闭。Ge、Zn 最多 1,000 轮。串行与双进程 MPI 各自对照，每进程一线程。

| 算例 | 同布局三路结果 |
| --- | --- |
| Ge I 偶 AS0 | 三路第 61 轮 `both`，310 条打印能量、5 根、9 个混合系数、12 条轨道的 P/Q 以及 MIX、WFN 一致。 |
| Zn I 奇 AS1 | 三路第 17 轮 `both`，144 条打印能量、8 根、12,316 个混合系数、19 条轨道的 P/Q 以及 MIX、WFN 一致。 |
| Ni I 已有 MCDHF 和固定轨道 CI | 两种输入各 9 根。CI 开启 Breit，频率比例 `1e-6`。各自根、向量、同位素因子、两类缓存、超精细常数、Landé 因子、径向密度和自然轨道一致。冷读与缓存复用得到相同电子因子。串行另核对 LSJ 输出。沿用已有轨道。 |
| 强线、弱线和末态相位翻转 | 各组三路的初末态双正交 WFN 和 MIX、普通跃迁表逐字节一致，串行另核对带符号表。双进程对照首次因临时脚本与 Python 标准库 `inspect` 重名而在导入时退出，改名后从空目录复跑三组均通过。 |

[角文件解码](../../scripts/spin_angular_compare.py)核对分片集合、头尾和尺寸后，同布局[只排除两处代次](../../scripts/compare_rangular_versions.py#L203)，Ge 和 Zn 各自得到相同摘要。跨布局按块和全局 CSF 列重建每列的通道、标签、行号和系数位模式，保留列内顺序。Ge 5 列 6 条、Zn 4,496 列 1,770,820 条全部一致。

下表为串行与双进程间的位差数和最大绝对差。根能量用 Eh，P/Q 分开统计。三路的差异数和最大值相同。首次位差在 Ge、Zn 的第一个混合系数，Ni CI 也从第一个混合系数开始。Ni 的已有 MCDHF 输入和两种计算的轨道均相同。相同布局比较没有出现这些差异。

| 算例 | 根能量 | 混合系数 | P | Q |
| --- | --- | --- | --- | --- |
| Ge | 5/5，9.095e−13 | 5/9，1.731e−12 | 4,423/4,737，1.776e−15 | 4,400/4,737，1.665e−16 |
| Zn | 0/8 | 12,316/12,316，6.109e−11 | 2,887/7,764，3.521e−13 | 2,887/7,764，2.195e−14 |
| Ni CI | 0/9 | 1,909/1,917，2.831e−15 | 0/6,317 | 0/6,317 |

### 工作流联测

第一次脚本和配置检查 970/970。另一次联测 229/231，Ni 同态 M1/E2 的 MCDHF 和长名称 CI 用例仍向正式程序发送交互答案，因缺少 `relatom.toml` 退出。改为[共用跃迁表](../../manual/config.md)并关闭标准输入，单文件 4/4，整组 1,201/1,201。保留普通表和带符号表各 39 行、分支比、寿命和打包断言。随后补充仅恢复训练的配置保护检查，分别验证生成脚本和仓库脚本保持已有 `relatom.toml` 内容及修改时间。补充断言后重跑相同 25 个测试文件，1,201/1,201 通过，无跳过。两个修改文件通过 Ruff 检查、格式检查和 ty 检查。

覆盖逐层配置、跨目录 `-c`、CI 重启、常规和 ML 交接。窗宽指数 1、23 原值传递，0、24、布尔值和字符串被拒绝。逐层读回 MCDHF 与 CI 的 Davidson 选项、势索引、密度模式、同位素索引与预算。调度器使用本地替身，没有提交作业。

### 复现回归

从 RelAtom 子仓库根目录运行。预先将 `RUST_READER_LIB` 设为已验证的读库绝对路径。使用已有的 Workflows 环境，每组单独生成构建树和临时目录。MPI 需能在本机建立通信。先检查[必测清单](../../test/f2018/required.json)，[验收驱动](../../test/f2018/check.py)在构建后执行完整 CTest 并核对 JUnit。

```fish
set -lx PATH (realpath ../relatom-workflows/.venv/bin) $PATH
set -lx RCSFS_TEST_CLI (command -v rcsfs)
set -lx FC (command -v gfortran)
set -lx OMPI_FC "$FC"
set -lx LC_ALL C
set -lx OPENBLAS_NUM_THREADS 1
set -lx OMP_NUM_THREADS 1
mkdir -p ../temp/tests
set root (mktemp -d "$PWD/../temp/tests/p40.XXXXXXXX")
set -lx TMPDIR "$root"
set -lx CARGO_TARGET_DIR "$root/target"
python test/f2018/test_matrix_warnings.py -v
for name in check release serial
    set -lx TMPDIR "$root/$name-tmp"
    mkdir -p "$TMPDIR"
    set mode Debug
    set profile f2018-check
    set capture ON
    set parallel ON
    set -lx CTEST_PARALLEL_LEVEL 5
    if test "$name" = release
        set mode Release
        set profile f2018-release
        set capture OFF
    else if test "$name" = serial
        set parallel OFF
        set CTEST_PARALLEL_LEVEL 3
    end
    cmake -S "$PWD" -B "$root/$name" -DBUILD_TESTING=ON \
        -DCMAKE_Fortran_COMPILER="$FC" -DPython3_EXECUTABLE=(command -v python) \
        -DRCSFS_TEST_CLI="$RCSFS_TEST_CLI" -DRUST_READER_LIB="$RUST_READER_LIB" \
        -DGRASP_FORTRAN_PROFILE="$profile" -DCMAKE_BUILD_TYPE="$mode" \
        -DGRASP_CAPTURE_WARNINGS="$capture" -DGRASP_BUILD_SERIAL_APPS=ON \
        -DGRASP_ENABLE_MPI="$parallel" -DGRASP_JJ2LSJ_OPENMP="$parallel"
    or break
    python test/f2018/check.py "$root/$name" --jobs 3
    or break
end
```

每组检查 `audit/acceptance/` 内的 `registered-tests.json`、`build.log`、`ctest.log`、`ctest.xml` 和 `summary.json`。Check 另保留 `audit/warnings.json`。独立数值对照依赖留存的 `live8`、`ref8` 和私有 Ge、Zn 输入，未随仓库分发。上述命令只复现三组仓库回归。

### 性能与范围

三组 CTest 和工作流结束后，按[证据 0157 的顺序](evidence-0157-spin-angular-native-sources.md#5-性能和复现条件)在 CPU 7 单线程运行 Zn I 奇 AS1 串行角生成器。将 `live8` 的生成器重新链接到候选的读库，三种程序均用同一份 `-c relatom.toml`，默认窗口。前六轮遍历三路全部排列，后六轮倒序重复，每轮再运行一次详细诊断。父进程记录墙钟和 `wait4`，全部计时结束后解码。48 份归一化角文件的 SHA-256 均为 `c5ffbf7aa16b5fa4bb56ca9d7d7f1e688fee76dafd730735da5a1597fadd774c`。

| 路径 | 墙钟中位数及范围，秒 | 用户 CPU 中位数，秒 | 峰值 RSS 中位数，KiB | 输入 / 输出块中位数 |
| --- | ---: | ---: | ---: | ---: |
| live8 同读库 | 1.5332 [1.5255, 1.6017] | 1.4908 | 66,580 | 0 / 43,360 |
| 正式 | 1.5246 [1.5143, 1.6082] | 1.4817 | 69,514 | 0 / 43,360 |
| 诊断关闭额外输出 | 1.5688 [1.5575, 1.6558] | 1.5240 | 66,648 | 0 / 43,360 |
| 诊断开启详细计时和内存报告 | 2.0259 [2.0091, 2.5802] | 1.9697 | 66,262 | 0 / 43,640 |

正式版墙钟中位数低约 0.56%，范围重叠，无法据此确认加速。峰值 RSS 中位数高 2,934 KiB。块计数来自操作系统，不能推断实际磁盘吞吐量。上述测量没有 MPI 通信。另在双进程 Zn 诊断对照中，两 rank 的输入及 CSF 读取和广播合计各 11.35、11.41 ms，正式文件准备、封口、发布和复核等待合计各 8.27、179.51 μs。该次记录包含读取和并发测试负载，仅说明通信阶段覆盖范围。未验证其他编译器、服务器规模、多节点或模型物理精度。

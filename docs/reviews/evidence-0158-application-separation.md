# 证据 0158 · 计算与诊断分离、单层输入的阶段验收

**结论**　已完成源码分离、构建和若干同布局数值对照。暂停前没有一份针对最终提交且全部通过的完整 CTest 记录。仍有一项告警基线测试引用旧文件路径。逐程序改动见[实施归档](../archive/plan-0040-application-separation-completed.md)，后续验收见 [Plan 0040](../plans/plan-0040-application-separation.md)。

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

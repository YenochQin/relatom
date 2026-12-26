# Plan 0014 · RelAtom 标准输出与诊断流

**2026-12-13 结项归档。** [MPI 输出调整与验收](#mpi-输出调整与验收)见 `527e4bb`。
34 项定向回归分批通过，串行、双进程和四进程的 18 份结果与各自基准逐字节一致。

2026-12-08 制订，计划源码基准为 RelAtom `ef4033f4`。2026-12-11 实施，改动前对照为 `c035186`。
输出分流与能级导出见 `cf96d73`，输入文件保护和 MPI 工作目录修复见 `bb33304`，结项复验版本为 `681cb0a`。

首轮按消息用途选择输出流，保留各程序原有的输出 rank。追加调整前的记录见 [MPI 多进程终端输出排查](#mpi-多进程终端输出排查)。

## 输出规则

按消息在当前代码中的用途选择 Fortran 输出单元。逐一核查 RelAtom 全部 Fortran 应用和共享库，
覆盖串行、OpenMP 和 MPI 入口。凡是应写到 `stdout` 的输出，统一显式使用 `output_unit`。
上游 GRASP 的原有写法用于溯源，具体输出流由消息用途决定。

| 消息用途 | 输出单元 |
| --- | --- |
| 正常交互提问、菜单、对称块表、输入要求、主动请求的帮助 | `output_unit` |
| 启动信息、输入摘要、阶段进度、正常结果、计时、正常结束信息 | `output_unit` |
| 输入无效、I/O 失败、计算异常和告警等诊断 | `error_unit` |
| 明确写入科学数据文件或程序日志文件的记录 | 对应文件的单元 |

## 首轮实施

1. 从 [CMake 目标](../../CMakeLists.txt)核对应用和构建变体，检查 `src/` 内所有终端输出。
   追踪 `error_unit`、旧单元名、硬编码单元号、默认输出以及通过参数传到共享过程的单元号，
   包括计时、提示、调试和 MPI 输出路径。结合调用方和实际触发条件逐处判定。
2. 将应写 `stdout` 的输出改用 `output_unit`。同一段正常消息的说明、表格、续行和空行一起迁移。
   同一输入路径既有问题又有无效应答诊断时，按各自用途选择单元。复用现有刷新机制，
   确保读入前刷新提示所在的流。保留输入顺序、退出状态及 MPI 的输出 rank、广播和中止语义。
3. [`read_block_level_selection`](../../src/lib/core/block_level_selection.f90) 的对称块表、每块的
   ASF 选择说明及空行使用 `output_unit`。输入校验失败继续由 `fail_input_io` 写 `error_unit`。
   同样核查其他交互入口，以及通过 `log_unit` 写到 `stderr` 的正常启动和结束计时。
4. 核对脚本和解析器如何消费两个流。对 [`energy-levels`](../../src/apps/energy-levels/energy_levels_main.f90)
   这类将 `stdout` 重定向为结构化结果的接口，明确数据导出入口，并同步更新相关调用方。
   验证交互和完整日志中的正常信息走 `stdout`，同时验证导出的数据格式和内容可由既有解析器读取。

## 首轮验收

- 复核全部输出点和各构建变体，确认每一处保留的 `error_unit` 终端写出都有对应的诊断用途，
  并检查共享过程在不同调用位置接收的单元。
- 分别捕获 `stdout` 和 `stderr`，验证正常运行、输入失败及告警路径。用管道模拟交互，
  确认阻塞读取前可收到完整提示。核对 MPI 输出来自预期的 rank，并验证多 rank 错误退出。
- 复用 [CTest 用例](../../test/CMakeLists.txt)。用 `state_workflow_serial` 和 `state_workflow_mpi`
  检查 ASF 选择与结果，用 `energy_levels_file_output` 及实际解析入口核对能级导出。
  按受影响程序补齐覆盖，使用工作区 `temp/tests/` 下的构建和夹具目录。
- 验证分流捕获和合并日志两种调用方式。对照输出文件、所选能级及已有数值断言，
  确认输出流调整后计算结果与原基准一致。

## 实施记录（2026-12-11，`cf96d73`）

以启用串行应用、OpenMP 和 MPI 的 CMake 编译清单覆盖全部 652 个 Fortran 源文件和 24 个 Fortran 可执行目标。
核查了默认写出、显式终端单元、共享过程接收的单元及专用文件单元。

- 交互入口共用的状态名、是非问答、ASF 和轨道选择写至标准输出，使用现有的读前刷新。串行、MPI 和 OpenMP 入口沿用各自的问答和进度路径。
  [状态文件](../../src/lib/core/calculation_state_files.f90) · [问答](../../src/lib/core/yes_no_input.f90) · [ASF 选择](../../src/lib/core/block_level_selection.f90)
- 启动、阶段和计时通过原有报告过程输出。MPI 保留 rank 0 报告和原有 worker 输出规则，输入错误及工作目录故障在中止前刷新诊断。
  [计时](../../src/lib/core/run_timer.f90) · [MPI 启动](../../src/lib/mpi/mpi_utilities.f90) · [MPI 工作目录](../../src/lib/mpi/mpi_work_paths.f90)
- 能级表通过 `energy-levels --output FILE` 导出。Workflows 的 MCDHF、CI 和 ML 调用显式导出，保留程序消息和能级表组成的合并日志。
  [能级表契约](../implemented/design-0025-rlevels.md)
- 串行 CI 汇总对照发现，后估自能校正的附表读取了上游遗留的未初始化模式值。串行与 MPI 统一选择仅列绝对能量的模式，主本征能量表继续列出两种能级间隔。
  [能量表](../../src/apps/ci-solver/common/rci_level_energies.f90) · [状态工作流](../../test/test_state_workflow.py)

使用 GNU Fortran 16.2.1 验证。串行和双进程 MPI 状态夹具各有 28 份轨道、混合、汇总和标签文件与基准逐字节一致。
管道交互在回答前收到完整的对称块表和第二块提示，无效回答从标准错误报告并非零退出。
Ni I 的 9 个能级及 CI 夹具分别通过 `.level` 和 `.cilevel` 导出，和原表逐字节一致，
并由实际 CSV 转换器读取。CI 夹具也通过 ML 的 `Pos` 与混合矩阵行对齐检查。

## MPI 工作目录修复（`bb33304`）

上文的双进程结果早于 [MPI 工作目录修复](../../src/lib/mpi/mpi_work_paths.f90)。
无 `disks` 文件时，若 `MPI_TMP` 和 `USER` 均未设置（`error061`）
或 `MPI_TMP` 超过 128 个字符（`error062`），程序现在会刷新标准错误并以错误码 1 调用 `MPI_ABORT`。
直接以单进程启动 `spin-angular_mpi`、`mcdhf_mpi` 和 `ci-solver_mpi`，两种情况均在 `stderr`
收到相应诊断，退出码均为 1。

本地 macOS 环境中，Open MPI 启动器在运行 RelAtom 前报告
`bind() failed for port 0: Operation not permitted (1)`。单独运行 `mpiexec -n 2 /usr/bin/true`
也以 213 退出。启动器的非零退出码不能用来确认多进程异常处理生效。

## 结项复验（2026-12-12，`681cb0a`）

在 Linux 上使用 GNU Fortran 16.2.1、Open MPI 5.0.11 和 rcsfs 4.3.3，启用串行应用、OpenMP 和 MPI。
编译清单覆盖 654 个生产 Fortran 源文件和 24 个 Fortran 可执行目标。分两组执行的 9 项定向 CTest 均通过。

- [f2018_cpath_io_mpi](../../test/f2018/check_cpath_io.py) 验证双进程下 `error061` 和 `error062` 只写入 `stderr`，
  作业非零退出且不打印正常结束信息。双进程共享目录和四进程分目录的摘要及计时均只输出一次。
- [state_workflow_mpi](../../test/test_state_workflow.py) 验证双进程状态工作流和所选能级。
  管道在回答第二块前收到对称块表和 ASF 提示，空回答触发非零退出，诊断写入 `stderr`。
- [f2018_worker_output](../../test/f2018/check_worker_output.py) 验证双进程下 worker 输出的隐藏、显示和重定向失败时的非致命告警。
- 另 6 项为 `state_workflow_serial`、`energy_levels_file_output`、`terminal_output_layout`、
  `jj2lsj_parallel_regression`、`f2018_application_source_style` 和 `f2018_library_source_style`。

[Plan 0015](plan-0015-program-stdout-adjustments.md) 调整了能级表的表头、分隔线和列宽。
本次按字段核对旧表，未重复初次实施时的全部文件逐字节对照。Workflows `620a33e` 的 261 项定向测试通过。
实际 CSV 转换器读取了 Ni I 的 9 个能级和乱序 CI 夹具的 3 个能级，ML 将 CI 表中的 `Pos` 依次映射到混合矩阵行 `[2, 1, 0]`。

从 RelAtom 仓库根目录复跑上述 3 项 MPI 测试时，按实际构建位置调整 `build_dir`，确保本地通信可用且至少有 4 个进程槽位。

```fish
set build_dir ../temp/tests/suite-gf16
env TMPDIR="$PWD/../temp/tests" RCSFS_TEST_CLI="$PWD/../relatom-workflows/.venv/bin/rcsfs" \
    ctest --test-dir "$build_dir" --output-on-failure --no-tests=error \
    -R '^(f2018_cpath_io_mpi|state_workflow_mpi|f2018_worker_output)$'
```

## MPI 多进程终端输出排查

以下为 2026-12-12 调整前的排查记录，基准为 `4d2bfad` 加上 [Plan 0015](plan-0015-program-stdout-adjustments.md) 已实施的追加修改。
沿用首轮分流规则，分别核对标准输出和标准错误中每条消息应由哪些 rank 写出。
排查覆盖当前构建的九个 MPI 入口、共享写出过程和相关回归。行号对应这次工作区快照。
按同一程序、状态、对称块、轨道和求解尝试区分事件。同一轨道在一次 SCF 中可能更新多次。

### 哪些输出会到达终端

- [MPI 启动过程](../../src/lib/mpi/mpi_utilities.f90) 第 72–109 行的
  `initialize_mpi_runtime_with_status` 保留所有进程的标准输出。使用它的五个程序是
  `spin-angular_mpi`、`mcdhf_mpi`、`ci-solver_mpi`、`biorthtransform_mpi` 和 `transition_mpi`。
  [主机与目录汇总](../../src/lib/mpi/mpi_run_logging.f90) 第 25–28 行由全体进程参加收集，只有 rank 0 打印。
- [gj_mpi](../../src/apps/gj/mpi/gj_mpi.f90)、[hyperfine_mpi](../../src/apps/hyperfine/mpi/hyperfine_mpi_main.f90)、
  [isotope_mpi](../../src/apps/isotope/mpi/isotope_mpi_main.f90) 和 [radial-density_mpi](../../src/apps/radial-density/mpi/density_parallel_mpi.f90)
  调用 `start_mpi_application` 并传入 `quiet_workers=.true.`。第 56–65 行把 worker 的 `output_unit`
  转到 `/dev/null`。正常情况下共享读入过程中的波函数提示和混合表只在 rank 0 可见。
  `error_unit` 仍可见，重定向失败也会由对应 worker 报警。

### 同一事件可能重复的标准输出

前三项有双进程标记输出作为证据。其余项已核对调用方和写出条件，未在本轮重新运行计算。

| 程序 | 写出位置与文本 | 触发条件与后续处理 |
| --- | --- | --- |
| `mcdhf_mpi` | [solve_radial_orbital.f90](../../src/apps/mcdhf/common/solve_radial_orbital.f90) 第 123 行，`Returned hydrogenic function for … with effective charge …` | [improve_orbital_mpi](../../src/apps/mcdhf/mpi/improve_orbital_mpi.f90) 第 163–164 行在各 rank 求解。直接返回类氢轨道时，各 rank 都会写出。建议仅限制这条提示的写出，保留所有 rank 的轨道求值、`Match = 0` 和返回。 |
| `spin-angular_mpi` | [rangular_mpi_input.f90](../../src/apps/spin-angular/mpi/rangular_mpi_input.f90) 第 101–112 行，`--help` | [主程序](../../src/apps/spin-angular/mpi/rangular_mpi_main.f90) 第 67 行先解析选项，第 72 行才初始化 MPI。双进程各打印一套七行帮助。 |
| `ci-solver_mpi` | [rci_matrix_reuse.f90](../../src/apps/ci-solver/common/rci_matrix_reuse.f90) 第 65–67 行，`Options: [--save-matrix-source] [--reuse-matrix DIR]` | [主程序](../../src/apps/ci-solver/mpi/rci_mpi_main.f90) 第 71–72 行也先解析选项。双进程各打印一次。两处帮助都不能直接使用尚未初始化的 `mpi_rank`。需保留无输入文件、无工作目录配置时的帮助和退出行为。 |
| `biorthtransform_mpi` | [prepare_biorthogonal_subshells.f90](../../src/apps/biorthtransform/mpi/prepare_biorthogonal_subshells.f90) 第 243–247 行，`Normal orbital ordering` 或 `Reverse orbital ordering` | [主程序](../../src/apps/biorthtransform/mpi/biorthtransform_mpi_main.f90) 第 172 行各 rank 都调用。每次排序判断保留一条结果。 |
| `biorthtransform_mpi` | [初态波函数](../../src/apps/biorthtransform/common/biorthogonal_initial_wavefunction_input.f90) 第 55、152 行和[末态波函数](../../src/apps/biorthtransform/common/biorthogonal_final_wavefunction_input.f90) 第 53、151 行，`Reading radial wavefunctions …`、`Finished reading radial wavefunctions …` | 主程序第 176–177 行全体读入。四条进度信息没有 rank 条件。初态、末态的开始和结束分别保留一次，兼顾串行调用。 |
| `biorthtransform_mpi` | [read_state_mixing_coefficients.f90](../../src/apps/biorthtransform/mpi/read_state_mixing_coefficients.f90) 第 42、59 行，`Reading mixing coefficients`、`Finished reading mixing coefficients.` | 主程序第 221、229 行分别处理初末态。[读端](../../src/apps/biorthtransform/mpi/read_biorthogonal_mcp.f90) 第 132–135 行逐块调用。按状态和块保留每对提示，不能把全部块合并成一次。 |

在已有的两轮 SCF 重置回归中，双进程的 `Returned hydrogenic function` 共 10 行，rank 0 和 rank 1
各 5 行，轨道表中有 5 条 `Match = 0` 记录。对应的 `reset to lower_trial_energy_bound` 属于另一事件，第 109 行已受
`report_energy_reset` 控制，10 条均来自 rank 0。只在部分重置后发生类氢回退。

### 各 rank 有独立数据的输出

下面的计数、分片和缓存可能因 rank 而异。若希望终端只由 rank 0 写出，需先汇总，或在明细中保留 rank。

| 程序 | 位置 | 需要保留的信息 |
| --- | --- | --- |
| `ci-solver_mpi` | [assemble_ci_matrix.f90](../../src/apps/ci-solver/mpi/assemble_ci_matrix.f90) 第 63–72 行 | `… (total …) rows read from restart file` 是本进程的恢复行数和分配行数，当前未标 rank。[重启回归](../../test/test_rci_restart.py) 第 149 行要求每 rank 一条。 |
| `ci-solver_mpi` | [diagonalize_hamiltonian_block.f90](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90) 第 291–298 行 | 稀疏内存模式下 `Rank … stored_matrix_element_count` 专由非零 rank 写出，与 rank 0 的存储模式报告互补。 |
| `spin-angular_mpi`、`ci-solver_mpi` | [LBL](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/spin-angular_support/lbl_angular_reuse.f90) 第 163–168 行、[RCI](../../src/apps/ci-solver/common/rci_matrix_reuse.f90) 第 296–302 行调用[共享计数输出](../../src/lib/core/terminal_output.f90) | `reused_pairs`、`regular_pair_visits` 和 `computed_pairs` 已含块号和 rank。[计数解析器](../../test/reuse_output.py)需要各 rank 的贡献。 |
| `biorthtransform_mpi`、`transition_mpi` | [双正交缓存](../../src/apps/biorthtransform/common/biorthogonal_angular_cache.f90) 第 73、77 行和[跃迁缓存](../../src/apps/transition/common/transition_angular_cache.f90) 第 70、74 行 | 命中向标准输出写 `Angular data read from file`，失效向标准错误写 `Rebuilding incompatible or incomplete …`。同名文件可能位于不同 rank 目录。[双正交测试](../../test/test_biorthogonal_states.py) 第 329 行和[跃迁测试](../../test/test_radiative_transitions.py) 第 371 行在各自样例中要求命中次数为 `2 * ranks`。 |

### 条件性诊断和调试输出

以下为源码筛查结果。分支可能只有部分 rank 触发，尚未逐条复现。优先保留能定位异常的参数、rank 和文件名。

| 范围 | 标准错误或调试写出位置 | 触发场景 |
| --- | --- | --- |
| MCDHF 径向求解 | [solve_radial_orbital.f90](../../src/apps/mcdhf/common/solve_radial_orbital.f90) 第 136、148–155、158–170 行 | `limited to 2*c^2`、节点计数时能量上下界异常、求解失败详情。外层失败摘要有 rank 0 判断，内层诊断没有。保留方法、迭代、能量、匹配点、实际与期望节点数。 |
| MCDHF 匹配及回退 | [匹配点](../../src/lib/core/radial_dirac_coefficients.f90) 第 53 行、[向内积分](../../src/apps/mcdhf/common/integrate_radial_inward.f90) 第 79–82 行、[类氢轨道](../../src/lib/core/dirac_coulomb_radial_orbital.f90) 第 43–68、167 行 | 未找到匹配点、制表范围不足、量子数或电荷异常、径向网格不足。 |
| MCDHF 和 CI 的 Davidson 路径 | [求解器](../../src/lib/davidson_eigensolver/davidson_eigensolver.f90) 第 77 行、[控制过程](../../src/lib/davidson_eigensolver/davidson_solver_control.f90) 第 119–124 行 | 缺少初始估计、初始向量过多或不足。核对各 rank 的输入和错误状态一致后再决定是否合并。 |
| CI 求解失败 | [CI 对角化](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90) 第 490–494 行 | Davidson 返回非零状态后写出错误码并停止。与前面的 rank 0 迭代统计分开判断。 |
| 双正交和跃迁的点核输入 | 双正交初态第 78–82 行、末态第 75–79 行，见上方波函数读入链接。跃迁[初态](../../src/apps/transition/common/transition_initial_wavefunction_input.f90)和[末态](../../src/apps/transition/common/transition_final_wavefunction_input.f90)第 57–61 行 | `Imaginary gamma parameter` 诊断包含具体轨道和核电荷。关闭常规读入进度不会关闭这些错误。 |
| 四个属性程序 | [径向记录](../../src/lib/core/radial_wavefunction_records.f90) 第 40 行、[径向输入](../../src/lib/core/radial_wavefunction_input.f90) 第 26–27 行、[混合表](../../src/lib/core/terminal_output.f90) 第 65–81 行 | 各进程执行读入时，`Reading radial wavefunctions` 和混合表受 worker 标准输出重定向影响，缺失轨道的标准错误仍可能重复。另保留 [径向密度错误](../../src/apps/radial-density/mpi/density_parallel_mpi.f90) 第 80 行的 rank 信息。 |
| LBL 和 RCI 复用 | [LBL](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/spin-angular_support/lbl_angular_reuse.f90) 第 38、79、133、157 行、[RCI](../../src/apps/ci-solver/common/rci_matrix_reuse.f90) 第 94、110、183、277 行 | 区分全局设置不支持复用、块回退与单列或单行损坏。后者可能只在一个 worker 出现。 |
| MPI 初始化、工作目录和异常退出 | [工作目录](../../src/lib/mpi/mpi_work_paths.f90) 第 101、105、114–116 行、[MPI 运行时](../../src/lib/mpi/mpi_runtime.f90) 第 47、66 行、[输入失败](../../src/lib/relatom_base/input_error_handling.f90) 第 57–68 行 | `error161`、`error183` 由失败进程报告，`error201` 先逐 rank 写状态再由 rank 0 汇总。保留 worker 独有的失败，不能跳过通信、屏障或终止流程。 |
| 双正交和跃迁调试 | [轨道变换](../../src/apps/biorthtransform/mpi/transform_orbital_sets.f90)、[CI 变换](../../src/apps/biorthtransform/mpi/transform_ci_coefficients.f90)、[跃迁贡献](../../src/apps/transition/common/transition_csf_contraction.f90) 第 61–67、101–121 行 | 追踪级别或调试标志打开后可能打印矩阵和局部贡献，不能计作默认重复提示。跃迁常规进度已由 [report_here](../../src/apps/transition/common/transition_strengths.f90) 或[显式关闭读入提示](../../src/apps/transition/mpi/read_transition_options.f90)控制。 |

### 追加验收要求

1. 优先核对类氢回退和双正交常规提示。用串行、双进程和四进程的带 rank 标记日志分别统计标准输出和标准错误。
   对照相同输入和进程数的修改前后记录，逐次保留真实事件，不能按整段日志的相同文本去重。
2. 对 [MCDHF 重置用例](../../test/test_rmcdhf_mcp_paths.py) 核对每次类氢回退与 `Match = 0` 的对应关系，
   对照波函数和混合文件。双正交用多块初末态核对读取次数。只限制打印，不限制所有 rank 必须执行的读入和计算。
3. 另测两个程序的 `--help`、共享和独立临时目录、部分缓存失效、非零 rank 单独失败，以及
   [worker 输出重定向](../../test/f2018/check_worker_output.py)。本清单不枚举所有分配失败、编译器运行时或 MPI 启动器自身的报错。

## MPI 输出调整与验收

2026-12-13，以 `f96151a` 为修改前对照。对全体 rank 执行的同一次求解或读入，只限制常规消息的写出。
单个 rank 的缓存、分片、复用计数和异常仍由该进程报告。未合并上文列出的条件性诊断和调试输出。

- [径向求解](../../src/apps/mcdhf/common/solve_radial_orbital.f90)沿用调用方传入的 `report_energy_reset`。
  每次能量重置仍在标准错误报告。如果这次重置直接返回类氢轨道，标准输出再报告一次回退。
  所有进程仍求值、设置 `matching_grid_index = 0` 并返回。见 [MCDHF 源码快照](../reference/rmcdhf_mpi_output_snapshot.json)。
- [双正交变换](../../src/apps/biorthtransform/mpi/biorthtransform_mpi_main.f90)只由 rank 0 报告排序、初末态径向读入和逐块混合系数读入。
  共享径向读入过程默认保留串行提示。`report_progress` 不影响错误处理。
- [MPI 帮助入口](../../src/lib/mpi/mpi_utilities.f90)仅在选项解析器识别到 `--help` 时初始化 MPI、由 rank 0 打印并集体结束 MPI。
  不启动计算计时，不读 `disks` 或计算输入，不创建工作目录。串行 CI 共用同一条帮助文本。
- [CI 续算](../../src/apps/ci-solver/mpi/assemble_ci_matrix.f90)为每个进程的恢复行数和分配行数添加 rank，汇总文件格式保持不变。
  [双正交](../../src/apps/biorthtransform/common/biorthogonal_angular_cache.f90)与[跃迁](../../src/apps/transition/common/transition_angular_cache.f90)在多进程时为缓存命中和失效添加 rank。命中走标准输出，重建告警走标准错误。

### 同输入、同进程数对照

Linux，GNU Fortran 16.2.1，Open MPI 5.0.11，rcsfs 4.3.4。启用串行程序、OpenMP 和 MPI，
分别捕获两条流，MPI 使用 `mpiexec --output tag` 标记来源。下表为每次运行的消息条数，箭头左侧为修改前，右侧为修改后。

| 事件 | 串行 | 双进程 | 四进程 |
| --- | ---: | ---: | ---: |
| 1s 重置诊断 | 2 → 2 | 10 → 10 | 10 → 10 |
| 类氢回退提示 | 1 → 1 | 10 → 5 | 20 → 5 |
| 双正交排序 | 1 → 1 | 2 → 1 | 4 → 1 |
| 初末态径向读入开始、结束各计 | 2 → 2 | 4 → 2 | 8 → 2 |
| 混合系数读入开始、结束各计 | 3 → 3 | 6 → 3 | 12 → 3 |

[两轮 SCF 重置夹具](../../test/test_rmcdhf_mcp_paths.py)用 Z=28 的起始轨道和 Z=6 的核势，
每次类氢回退都对应下一条 1s 更新的 `Match = 0`。[双正交夹具](../../test/test_radiative_transitions.py)使用初态两块和末态一块。
表中修改后的 MPI 消息都来自 rank 0。每组 MCDHF 的 `.wfn`、`.mix` 和双正交初末态的四份对应文件均与各自基准逐字节一致，
共 18 份。该对照只验证输出调整对这些夹具的影响，不用于判断 SCF 收敛或物理精度。

### 分片与异常路径

- 双进程和四进程的 `spin-angular_mpi --help` 和 `ci-solver_mpi --help` 均只输出一套帮助，分别为七行和一行。
  四进程取消 `MPI_TMP` 和 `USER` 后仍正常退出，文本与原 rank 0 一致。
- 四进程分别使用独立目录，初末态各两块，每次变换保留四对混合系数提示。再次运行命中八份缓存。
  截断 rank 3 的初态缓存后保留七次命中，仅 rank 3 报告一次重建，四份变换结果逐字节不变。
- 仅 rank 1 的临时根目录被普通文件占用时，标准错误收到该进程的 `error161` 和 rank 0 的 `error201` 汇总。
  作业非零退出，无正常完成消息。编译器在双正交夹具结束时发出的浮点下溢及非正规数提示在对照版本中也存在。

### 定向复跑

34 项定向 CTest 分批通过。集中运行通过 33 项，串行和 MPI 角系数源文件的行号变动使
[`plan_0009_compiled_scopes`](../../test/archive/plan_0009_inventory.py) 的索引过期，更新后该项单独复跑通过。
复验包含 [CI 完整与部分续算](../../test/test_rci_restart.py)、[双正交缓存](../../test/test_biorthogonal_states.py)、
[帮助及 rank 1 子目录错误](../../test/rangular/test_mpi_descriptors.py)、共享与独立临时目录和 worker 重定向。
目录测试并发运行时曾达到 60 秒时限，改用本机共享内存通信后单独和集中运行均在原时限内通过。

从 RelAtom 根目录执行。以下命令选取其中 14 项核心用例，需要启用串行和 MPI 目标并配置 `RCSFS_TEST_CLI`。
本机 Open MPI 5 使用共享内存通信，跨节点运行时需按实际环境选择通信后端。

```fish
set build_dir ../temp/tests/suite-gf16
set cases 'serial_mcp_identity|mcdhf_mcp_paths|spin-angular_mpi_descriptors|ci-solver_restart_.*'
set cases "$cases|biorthogonal_states_.*|radiative_transitions_.*|f2018_cpath_io_mpi|f2018_worker_output"
env TMPDIR="$PWD/../temp/tests" OMPI_MCA_pml=ob1 OMPI_MCA_btl=self,sm \
    ctest --test-dir "$build_dir" --output-on-failure --no-tests=error -R "^($cases)\$"
```

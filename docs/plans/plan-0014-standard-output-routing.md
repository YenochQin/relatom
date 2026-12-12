# Plan 0014 · RelAtom 标准输出与诊断流

2026-12-08 制订，计划源码基准为 RelAtom `ef4033f4`。2026-12-11 实施，改动前对照为 `c035186`。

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

## 实施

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

## 验收

- 复核全部输出点和各构建变体，确认每一处保留的 `error_unit` 终端写出都有对应的诊断用途，
  并检查共享过程在不同调用位置接收的单元。
- 分别捕获 `stdout` 和 `stderr`，验证正常运行、输入失败及告警路径。用管道模拟交互，
  确认阻塞读取前可收到完整提示。核对 MPI 输出来自预期的 rank，并验证多 rank 错误退出。
- 复用 [CTest 用例](../../test/CMakeLists.txt)。用 `state_workflow_serial` 和 `state_workflow_mpi`
  检查 ASF 选择与结果，用 `energy_levels_file_output` 及实际解析入口核对能级导出。
  按受影响程序补齐覆盖，使用工作区 `temp/tests/` 下的构建和夹具目录。
- 验证分流捕获和合并日志两种调用方式。对照输出文件、所选能级及已有数值断言，
  确认输出流调整后计算结果与原基准一致。

## 实施记录

以启用串行应用、OpenMP 和 MPI 的 CMake 编译清单覆盖全部 652 个 Fortran 源文件和 24 个 Fortran 可执行目标。
核查了默认写出、显式终端单元、共享过程接收的单元及专用文件单元。

- 交互入口共用的状态名、是非问答、ASF 和轨道选择写至标准输出，使用现有的读前刷新。串行、MPI 和 OpenMP 入口沿用各自的问答和进度路径。
  [状态文件](../../src/lib/core/calculation_state_files.f90) · [问答](../../src/lib/core/yes_no_input.f90) · [ASF 选择](../../src/lib/core/block_level_selection.f90)
- 启动、阶段和计时通过原有报告过程输出。MPI 保留 rank 0 报告和原有 worker 输出规则，输入错误及工作目录故障在中止前刷新诊断。
  [计时](../../src/lib/core/run_timer.f90) · [MPI 启动](../../src/lib/mpi/mpi_utilities.f90) · [MPI 工作目录](../../src/lib/mpi/mpi_work_paths.f90)
- 能级表通过 `energy-levels --output FILE` 导出。Workflows 的 MCDHF、CI 和 ML 调用显式导出，保留程序消息和能级表组成的合并日志。
  [能级表契约](../implemented/design-0025-rlevels.md)
- 串行 CI 汇总对照发现，后估自能校正的附表读取了上游遗留的未初始化模式值。串行与 MPI 统一选择仅列绝对能量的模式，主本征能量表继续列出两种能级间隔。
  [能量表](../../src/lib/ci-solver_common/rci_level_energies.f90) · [状态工作流](../../test/test_state_workflow.py)

使用 GNU Fortran 16.2.1 验证。串行和双进程 MPI 状态夹具各有 28 份轨道、混合、汇总和标签文件与基准逐字节一致。
管道交互在回答前收到完整的对称块表和第二块提示，无效回答从标准错误报告并非零退出。
Ni I 的 9 个能级及 CI 夹具分别通过 `.level` 和 `.cilevel` 导出，和原表逐字节一致，
并由实际 CSV 转换器读取。CI 夹具也通过 ML 的 `Pos` 与混合矩阵行对齐检查。

## MPI 多进程复验（2026-12-12，待完成）

本次复验基于 `cf96d73d` 及工作区的 [MPI 工作目录修复](../../src/lib/mpi/mpi_work_paths.f90)。
上文的双进程结果早于这次修复。无 `disks` 文件时，若 `MPI_TMP` 和 `USER` 均未设置（`error061`）
或 `MPI_TMP` 超过 128 个字符（`error062`），程序现在会刷新标准错误并以错误码 1 调用 `MPI_ABORT`。
直接以单进程启动 `spin-angular_mpi`、`mcdhf_mpi` 和 `ci-solver_mpi`，两种情况均在 `stderr`
收到相应诊断，退出码均为 1。

本地 macOS 环境中，Open MPI 启动器在运行 RelAtom 前报告
`bind() failed for port 0: Operation not permitted (1)`。单独运行 `mpiexec -n 2 /usr/bin/true`
也以 213 退出。启动器的非零退出码不能用来确认多进程异常处理生效。

在允许 MPI 本地通信、至少有 4 个可用进程槽位的 Linux 计算节点上，用包含上述修复、启用串行应用和 MPI
的测试构建复验。从 RelAtom 仓库根目录执行，按实际构建位置调整 `build_dir`。

```fish
set build_dir ../temp/tests/suite-gf16
env TMPDIR="$PWD/../temp/tests" ctest --test-dir "$build_dir" --output-on-failure --no-tests=error \
    -R '^(f2018_cpath_io_mpi|state_workflow_mpi)$'
```

确认以下两项均被执行并通过，再补记源码版本、MPI 版本和结果。

- [f2018_cpath_io_mpi](../../test/f2018/check_cpath_io.py) 核对双进程异常退出时的诊断只写入 `stderr`，
  作业非零退出且不打印正常结束信息。正常路径核对双进程共享目录和四进程分目录的摘要及计时只输出一次。
- [state_workflow_mpi](../../test/test_state_workflow.py) 核对双进程状态工作流能正常完成，ASF 选择与结果检查通过。

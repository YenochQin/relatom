# Plan 0014 · RelAtom 标准输出与诊断流

2026-12-08，待实施。源码基准为 RelAtom `ef4033f4`。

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

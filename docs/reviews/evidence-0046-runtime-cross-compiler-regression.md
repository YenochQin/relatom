# 证据 0046 · 三套工具链的 Release 回归与 I/O 修复

2026-12-16，关联 [Plan 0021 A–C](../plans/plan-0021-runtime-correctness-and-scaling.md)。
最终三个 Release 环境各通过 69/69 项，共 207 项次，无跳过或未启动项。
本记录整理已有结果。版本号指向各轮测试所用工作树对应的提交。

后续 [Plan 0021 D1–D4 回归](evidence-0047-davidson-root-selection-and-damping.md)沿用本文的 69 个名称，
另增 7 项并扩展既有阻尼夹具。下文保留 A–C 阶段的原始统计。

## 环境与结果演变

在 Linux x86-64 上分别构建 `f2018-release`，数学库均为 LP64，OpenMP 和数学库均用单线程。
MPI 使用单机 1、2、4 个进程，Intel MPI 使用共享内存。各列按 CTest 名称比较。

| 工具链 | MPI 与数学库 | 合并后 `c07fe0d` | 混合流修复 `abed381` | 初猜报告修复 `7937ec7` |
| --- | --- | ---: | ---: | ---: |
| GNU Fortran 16.2.1 | Open MPI 5.0.11、OpenBLAS | 69/69 | 69/69 | 69/69 |
| Intel ifx 2026.0.0 | Intel MPI 2021.18、oneMKL sequential | 67/69 | 67/69 | 69/69 |
| AOCC 6.0.0，aof 21.1.8 | 针对 aof 构建的 Open MPI 5.0.11、AOCL 6.0.1 ST | 68/69 | 69/69 | 69/69 |

三轮 MPI 组均通过 30/30。首轮的 MPI 混合流用例只检查乱序，第二轮起才覆盖实际写入失败。
首轮 AOCC 的串行 `f2018_mixing_output` 超时，ifx 的 `wfn-estimator_default_grid` 和
`wfn-estimator_header_input` 未通过。表中采用构建完成后的整组结果。AOCC 中途一次有 10 项
尚未生成，已在构建结束后重跑。受限环境下 MPI 启动器无法创建套接字的探针不计入应用结果。

历史 GNU 16.2.0、FlexiBLAS NETLIB 的 A/B 53 项与 A–C 62 项分别见
[证据 0044](evidence-0044-solver-dimensions.md)和[证据 0045](evidence-0045-breit-angular-limits.md)。
历史记录没有完整的逐项清单。本轮从现行注册项重建并扩展，未在最终源码上重跑 Check、Audit。
编译器、运行时、MPI 和数学库随工具链一起改变。数值差异须按具体例程和输入解释。

## B · 混合流退出死锁

[写入器](../../src/lib/core/mixing_file_format.f90)先写 `GRMIXTMP`，
完成各块、关闭并核对实际长度后才改写为 `CSF--MIX`。
[两块夹具](../../test/f2018/mixing_output_contracts.F90)正常写出 272 字节。
[文件上限](../../test/f2018/mixing_file_limit.c)只施加在写入进程，忽略 `SIGXFSZ`，
将 `RLIMIT_FSIZE` 设为 256 字节，分别在首次写入和完整首轮之后触发。

| 工具链 | 底层写入遇到 EFBIG 后首次被应用捕获的位置 | 修复后保留的原始状态 |
| --- | --- | --- |
| GNU | 断开文件后实际长度与预期不符 | 查询成功，`iostat=0`，长度不足 |
| oneAPI | 写混合系数 | `iostat=38` |
| AOCC | 最后一块刷新缓冲区 | `iostat=27` |

AOCC 旧串行入口打印错误后 20 秒仍未退出。GDB 显示只有一个线程。
`ERROR STOP` 进入 `ExternalFileUnit::CloseAll`，持有 `unitMapLock` 时再次刷新未写出的数据。
第二次写入仍失败，`Terminator::CrashFooter` 调用 `FlushOutputOnCrash`，
同一线程在 `pthread_mutex_lock` 等待自己持有的锁。独立 Fortran 程序也能复现，
改用 `/dev/full` 得到 ENOSPC 后同样挂起。显式关闭后，两种独立对照均能退出。

`abed381` 在错误终止或 MPI 回调之前显式断开活动混合流，清除单元号，
单独报告关闭错误，保留原始诊断。该处理规避了本机 aof 运行时的死锁。
[回归驱动](../../test/f2018/check_mixing_output.py)保留每个场景 20 秒的限制。
双进程用例从一个场景扩到四个，整组超时从 30 秒调整为 90 秒。

- 三套串行、双进程及另测的四进程首次写入和重写失败均返回 1，保留 256 字节的 `GRMIXTMP`。
  工作进程在屏障等待时，rank 0 检查文件已断开，再调用生产 `abort_input_mpi`。
  旧 AOCC 四进程对照也能经 `MPI_Abort` 结束作业，但当时文件仍连接，不能据此声称旧 MPI 已复现串行死锁。
- 原串行测试脚本和原驱动目标文件重新链接修复库后也通过。三套正常对照文件在修复前后逐字节相同，
  SHA-256 为 `ad844a8884a9052dac911e4b82ffe3908fb5b71e4808f9daea3a81826a579590`。

## A · 初猜输出与下游识别

[默认网格](../../test/rwfnestimate/default_grid.py)和[头文件输入](../../test/rwfnestimate/header_input.py)
的失败涉及三个不同的文本约束。独立格式探针和原始程序输出给出以下差异。

| 触发条件 | ifx 的原始行为 | `7937ec7` 的处理 |
| --- | --- | --- |
| 自动宽度 `ES0.7E3` 输出 28，极小原点系数和极大光速也走类似格式 | 输出 `2.8000000+001`，Fortran 可读回，Python 的 `float` 拒绝 | 使用正字段宽度，保留小数位及三位指数。有效核电荷和偏移显式检查 `E` |
| 最终报告与文件写出提示之间的空行 | 终端空行含一个空格，摘要为空记录 | 显式输出空字符串，继续逐字核对最终报告 |
| 损坏的 `seed.wfn` | `INQUIRE(NAME=)` 返回绝对路径，原断言只接受相对路径 | 保留生产诊断，用 `samefile` 核对文件身份。七种坏输入仍须非零退出、报告对应错误且不发布新波函数 |

最终三套均通过 Ni、Zn 高角动量、默认网格和头文件输入四项测试，没有在比较前改写程序输出。
另取 Ni 的 88 个轨道，用 Thomas–Fermi、屏蔽氢样、自定义偏移 +0.5 和 −0.5 及非默认摘要设置做对照。
每套内部五组 `.initial.wfn` 修复前后逐字节相同，共 15/15。
[高 n 径向分量](evidence-0043-hydrogenic-orbitals.md)的跨工具链位模式比较另列。

Workflows 从 `805c261` 到 `b9471e8` 修复了独立的下游问题。为遵守 80 列限制，
轨道来源可能单独占下一行。旧监控逐行匹配，三套工具链的 88 个氢样来源各识别出 0 个。
新监控只把相邻的无来源轨道行与匹配的来源行合并判读，原始日志保留换行。
已生成的作业内嵌旧监控，需要重新生成才能采用修复。

- 新增的 12 个跨行用例在旧模板上失败。修复后 30 个监控用例全部通过，
  已包含在六个脚本相关测试文件的 613 个通过项内。
- 另从生成的 MCDHF 作业中提取监控函数，通过 Zsh 调用三套实际初猜程序。
  四种初猜分别切换 `allow_hydrogenic_fallback`，共 24/24 通过。
  允许时每个氢样输入产生 88 条告警并继续，禁止时首次匹配返回 1。Thomas–Fermi 对照没有误报。
  这里直接选择初猜选项，没有制造真实体系的 Thomas–Fermi 求解失败。

## 数值范围与未验项

首轮额外导出的数值分别见[轨道与截尾](evidence-0043-hydrogenic-orbitals.md)、
[求解残差](evidence-0044-solver-dimensions.md)和[Breit 核、Ni I 小块](evidence-0045-breit-angular-limits.md)。
Ni I 七 CSF 小块的两组能量逐位相同，系数有末位差异。各轮 CTest 通过不能代替这些逐值对照。
本轮没有提交 SLURM 作业，未验证跨节点、真实存储耗尽、生产模型物理收敛或性质精度。
[Apple 后端异常](evidence-0042-mcdhf-davidson-warm-start.md)仍待复查。

## 本轮 69 项 CTest 名称

按实际是否使用 MPI 启动器分组。下列清单可分别用于 CTest 的 `--tests-from-file`。
四进程混合流补测和 Workflows 对照单独统计。

### 非 MPI 启动，39 项

```text
mpi_module_local_sparse
wfn-estimator_Ni_high_l
wfn-estimator_Zn_high_l
wfn-estimator_default_grid
wfn-estimator_header_input
f2018_scf_state_lifecycle
f2018_library_modules
f2018_strict_warning_boundaries
f2018_breit_procedure_hooks
f2018_ci-solver_breit_cutoff
f2018_breit_radial
f2018_davidson_contracts
f2018_davidson_early
f2018_davidson_cluster
f2018_davidson_limit
f2018_ci-solver_matrix_summary
f2018_ci-solver_sparse_serial
f2018_ci-solver_disk_serial
f2018_rk_count
f2018_linear_algebra_contracts
f2018_radial_orbital_interpolation
f2018_library_source_style
f2018_application_source_style
f2018_source_style_interface_scope
f2018_mcdhf_provenance
f2018_numeric_provenance
f2018_array_memory
f2018_breit_angular_limits
f2018_breit_tables
f2018_hydrogenic_limits
f2018_hydrogenic_empty
f2018_solver_dimensions
f2018_ci_workspace_rejection
f2018_sparse_offset_counts
f2018_rci_restart_position
f2018_mixing_output
f2018_davidson_mcdhf
f2018_ci_damping_mcdhf
f2018_ci_zero_norm_mcdhf
```

### MPI 启动，30 项

```text
ci-solver_mpi_breit
f2018_breit_radial_mpi
f2018_davidson_driver_mpi_1
f2018_davidson_driver_mpi_2
f2018_davidson_driver_mpi_4
f2018_davidson_checks_mpi
f2018_ci-solver_sparse_mpi_1
f2018_ci-solver_dense_mpi_1
f2018_ci-solver_disk_mpi_1
f2018_ci-solver_sparse_mpi_2
f2018_ci-solver_dense_mpi_2
f2018_ci-solver_disk_mpi_2
f2018_ci-solver_sparse_mpi_4
f2018_ci-solver_dense_mpi_4
f2018_ci-solver_disk_mpi_4
f2018_breit_tables_mpi
f2018_ci_workspace_rejection_mpi
f2018_mixing_output_mpi
f2018_davidson_mcdhf_mpi
f2018_ci_damping_mcdhf_mpi_1
f2018_ci_damping_mcdhf_mpi_2
f2018_ci_damping_mcdhf_mpi_4
f2018_ci_zero_norm_mcdhf_mpi
f2018_sparse_empty_rank
f2018_sparse_empty_rank_4
f2018_mpi_contracts_1
f2018_mpi_contracts_2
f2018_mpi_contracts_4
f2018_mpi_count_overflow_2
f2018_mpi_count_overflow_4
```

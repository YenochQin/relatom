# Plan 0040-11 · gj 朗德因子

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。在 `[gj]` 中写 `source = "mcdhf"` 或 `source = "ci"`。MPI 使用相同的表并拒绝非默认径向设置。

[独立诊断程序](../../src/diagnostics/README.md)为 `gj_diag` 和 `gj_mpi_diag`，与正式程序读取相同的计算表。

## 正式流程

保留角动量、混合系数来源、磁矩与 g 因子计算。与 hyperfine 共用物理积分和 CSF 读取过程。

[gj.f90](../../src/apps/gj/serial/gj.f90) · [gj_mpi.f90](../../src/apps/gj/mpi/gj_mpi.f90)

## 源码分离

把属性程序调试文件、标志初始化和额外轨道打印与正式入口分离。保留用户要求的因子、进度、来源和错误信息。

## 落地实现

[正常计算](../../src/apps/gj/serial/gj_run.f90)只接收混合态、轨道和物理参数，保留普通和反常磁矩项。额外角系数及 `.dbg` 由[诊断端](../../src/diagnostics/apps/gj/)持有。

## 验收

用相同测试基组比较串行与 MPI 结果、零角动量状态处理、MCDHF 与 CI 两种来源，验证无调试输出泄露。

[专项测试](../../test/test_lande_factors.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

用 LS 极限、重排根和错误输入检查态身份。Ni 两种来源的 Landé 因子报告在各自布局内逐文件对照。

# Plan 0040-3 · ci-solver CI 矩阵装配与对角化

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[ci-solver]`。通过 `levels_by_block` 选根。冷启动在表内选择物理修正。`restart`、`save_matrix_source` 和 `reuse_matrix` 分别指定重启、封存来源和目标复用包，`davidson_profile` 选择工作区。

[独立诊断程序](../../src/diagnostics/README.md)为 `ci-solver_diag` 和 `ci-solver_mpi_diag`，与正式程序读取相同的计算表。

## 正式流程

保留 Coulomb 与 Breit 的选择规则、同位素项、截断、矩阵布局、重启及跨基组复用。独立的 CI 收集器必须在物理截断后储存，普通库收集器仍接受所有权重。

[rci_main.f90](../../src/apps/ci-solver/serial/rci_main.f90) · [rci_mpi_main.f90](../../src/apps/ci-solver/mpi/rci_mpi_main.f90) · [rci_matrix_reuse.f90](../../src/apps/ci-solver/common/rci_matrix_reuse.f90) · [ci_storage_plan.f90](../../src/apps/ci-solver/common/ci_storage_plan.f90)

## 源码分离

移除只把所有调试开关写成假的初始化。把打印、磁盘乘法计时、Davidson 对照求积和预算报告移至诊断端。把矩阵元阈值从调试状态分离。显式处理闭壳层调用和回调接口。

## 落地实现

[物理矩阵与复用](../../src/apps/ci-solver/common/rci_matrix_reuse.f90)保留装配次序、阈值、身份与完整性检查。块求解同正式程序共用[Davidson 数值步骤](../../src/lib/davidson_eigensolver/davidson_steps.f90)。[诊断模块](../../src/diagnostics/apps/ci-solver/common/ci_profile.f90)管理磁盘乘法观察、存储信息和阶段时钟。

## 验收

覆盖 Breit 开关、截断边界、CSF 分区、重启、直接和迭代求解。比较 CI MIX、所选根、复用范围及磁盘行次序。对故意破坏的输入核对错误传播。

[专项测试](../../test/test_rci_matrix_reuse.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

Ni 固定轨道 CI 的 9 个根和 `cimix` 文件在串行与双进程同布局对照中逐位一致。检查跨基组封存、损坏包回退、重启及部分写入后重试。

# Plan 0040-10 · hyperfine 超精细结构

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[hyperfine]`。`source` 指定 `mix` 或 `cimix` 的来源。核自旋及核矩来自同一计算的 `nucleus.nml`。MPI 使用默认径向设置。

[独立诊断程序](../../src/diagnostics/README.md)为 `hyperfine_diag` 和 `hyperfine_mpi_diag`，与正式程序读取相同的计算表。

## 正式流程

保留核自旋和核矩、轨道与角动量选择、对角与非对角矩阵元、归约和两个科学报告。不得将非对角输出当作调试文件。

[hyperfine_main.f90](../../src/apps/hyperfine/serial/hyperfine_main.f90) · [hyperfine_mpi_main.f90](../../src/apps/hyperfine/mpi/hyperfine_mpi_main.f90) · [hyperfine_one_electron_element.f90](../../src/apps/hyperfine/common/hyperfine_one_electron_element.f90)

## 源码分离

拆出调试文件和额外阶段计时。MPI 不在正式流程为耗时执行最大值归约。保留计算结果所需的通信和错误同步。

## 落地实现

[正式 MPI 流程](../../src/apps/hyperfine/mpi/hyperfine_mpi_run.f90)保留核因子、物理矩阵元归约和主报告、非对角报告发布。移除汇总过程未用的作业形参。[诊断端](../../src/diagnostics/apps/hyperfine/)管理调试输出和额外阶段统计。

## 验收

分别核对超精细常数及非对角矩阵元。覆盖串行和 MPI，核对输入来源、输出清单与未开启调试时的文件集合。

[专项测试](../../test/test_hyperfine_constants.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

单电子夹具检查角动量与核矩依赖。Ni 的 MCDHF、CI 来源在串行和双进程下逐文件比较超精细输出，并检查相位变化。

# Plan 0040-12 · radial-density 电子径向密度

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[radial-density]`。`source` 必填。`order = 1` 按主导成分排列自然轨道，`order = 2` 按占据数递减并保留纯轨道，默认使用 2。

[独立诊断程序](../../src/diagnostics/README.md)为 `radial-density_diag` 和 `radial-density_mpi_diag`，与正式程序读取相同的计算表。

## 正式流程

保留阈值、密度矩阵、自然轨道、网格和排序规则。串行与 MPI 保持相同入口和真实通信差异。

[radial_density_main.f90](../../src/apps/radial-density/common/radial_density_main.f90) · [density_calculation.f90](../../src/apps/radial-density/common/density_calculation.f90) · [natural_orbitals.f90](../../src/apps/radial-density/common/natural_orbitals.f90)

## 源码分离

分离调试配置、逐项打印和额外观测。矩阵元的筛选精度由物理计算模块提供，不能依赖调试模块的初始化。

## 落地实现

[密度求积](../../src/apps/radial-density/common/density_calculation.f90)计算各能级的密度矩阵。串行转交原数组，MPI 先按能级归约并只向 rank 0 转移结果。移除串行空归约过程。额外调试输出位于[独立入口](../../src/diagnostics/apps/radial-density/common/radial_density_main.f90)。

## 验收

同一来源、顺序与布局内比较径向密度表和自然轨道。分别验证主成分排序与占据数排序，异常输入不得产生有效输出。

[专项测试](../../test/radial_density/regression.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

以解析密度、简并本征空间、电子数和自然轨道为判据。Ni 从两种混合文件生成的密度及自然轨道报告按布局逐文件对照。

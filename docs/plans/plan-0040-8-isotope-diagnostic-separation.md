# Plan 0040-8 · isotope 同位素电子因子

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[isotope]`。`source` 必填，`higher_order_field_shift` 和 `save_angular_cache` 分别选择高阶场位移和写出角缓存。MPI 的 `index_method` 与 `index_budget` 分别默认 `d1` 和 `legacy`。

[独立诊断程序](../../src/diagnostics/README.md)为 `isotope_diag` 和 `isotope_mpi_diag`，与正式程序读取相同的计算表。

## 正式流程

保持一、二体算符和积分秩筛选，保留正常质量位移、比质量位移、接触密度及高阶场位移拟合。维持固定分组归约、稀疏索引和冷、热缓存策略。

[isotope_main.f90](../../src/apps/isotope/serial/isotope_main.f90) · [isotope_mpi_main.f90](../../src/apps/isotope/mpi/isotope_mpi_main.f90) · [isotope_fixed_groups.f90](../../src/apps/isotope/common/isotope_fixed_groups.f90) · [isotope_direct_rows.f90](../../src/apps/isotope/mpi/isotope_direct_rows.f90)

## 源码分离

分离积分跟踪、每组计时、额外诊断全秩路径和内存明细。正式路径只传结构、实际贡献和资源需求。预算不足仍需回退或给出失败原因。

## 落地实现

[正式程序](../../src/apps/isotope/)保留一体、二体固定分组、物理截断与缓存完整性。串行和 MPI 的额外系数输出及内存报告由[诊断实现](../../src/diagnostics/apps/isotope/)管理。

## 验收

按相同能级和来源核对 NMS、SMS、场位移因子以及两种缓存。使用串行、双进程、空分组、受限工作区和外部 CI 混合系数。

[专项测试](../../test/test_isotope_shifts.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

对 Ni 的 MCDHF 和 CI 各 9 个能级核对 NMS、SMS、接触密度及拟合项。冷启动和再次读取缓存得到相同因子，两份角缓存也按文件校验。

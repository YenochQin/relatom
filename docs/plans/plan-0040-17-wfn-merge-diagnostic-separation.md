# Plan 0040-17 · wfn-merge 轨道合并与回读

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[wfn-merge]`。使用 `mode = "select"`、`"inspect"`、`"merge"` 或 `"verify"`。选择操作以 `input` 和 `map` 指定列。多源合并把 `path` 与 `map` 写在同一 `sources` 条目中。

## 正式流程

保留选择、映射、投影、目标网格回读、清单和可交付性判定。合并后验证用于保护下游，仍由正式入口执行。

[wfn_merge_main.f90](../../src/apps/wfn-merge/wfn_merge_main.f90) · [orbital_readback.f90](../../src/apps/wfn-merge/orbital_readback.f90) · [orbital_handoff.f90](../../src/apps/wfn-merge/orbital_handoff.f90) · [orbital_merge_report.f90](../../src/apps/wfn-merge/orbital_merge_report.f90)

## 源码分离

从回读层去掉求解器调试标志、节点追踪的假 rank 等历史耦合。正式模块不能为关闭观测而写全局开关。

## 落地实现

[命令参数对象](../../src/apps/wfn-merge/wfn_merge_command.f90)由校验后的 TOML 构造。母集保护、两遍正交化、相位、原始和生产回读、V3 文件身份验证仍在正式流程。回读不依赖伪造的 MPI rank 或节点追踪设置。

## 验收

核对选择顺序、WFN 文件、回读误差、合并清单和非法输入的拒绝行为。确认不会产生求解器调试文件。

[专项测试](../../test/wfn_merge/test_handoff.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

核对选列顺序与原始位、投影残差及归一化、输入冲突保护、交接哈希和串行及 MPI 的生产读取。

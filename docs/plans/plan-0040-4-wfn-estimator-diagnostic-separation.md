# Plan 0040-4 · wfn-estimator 初猜轨道生成

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[wfn-estimator]`。`header` 可替换由 `conf` 推导的头文件。`previous_wfn`、`previous_orb` 描述父轨道，`new_add_method`、`new_add_orb` 和 `revisions` 描述补齐及重估。缺文件、控制字符或超长路径在写结果前失败。

[独立诊断程序](../../src/diagnostics/README.md)为 `wfn-estimator_diag`，与正式程序读取相同的计算表。

## 正式流程

按原规则生成 Thomas–Fermi 或类氢初猜并投影父层轨道。保留核模型、网格、轨道选择、回退条件、相位、归一化和逐轨道来源。

[wfn_estimator_main.f90](../../src/apps/wfn-estimator/wfn_estimator_main.f90) · [generate_initial_radial_wavefunctions.f90](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90) · [estimate_from_saved_orbitals.f90](../../src/apps/wfn-estimator/estimate_from_saved_orbitals.f90) · [build_thomas_fermi_potential.f90](../../src/apps/wfn-estimator/build_thomas_fermi_potential.f90)

## 源码分离

把调试路径、径向表、读轨道过程打印及势函数跟踪放入独立诊断程序。保留输出与输入冲突保护，不能在正式流程创建调试文件。

## 落地实现

[正式入口](../../src/apps/wfn-estimator/wfn_estimator_run.f90)将估算和正交化写出分成两个阶段。初猜来源、投影和最终正交化表属于正式结果。[诊断入口](../../src/diagnostics/apps/wfn-estimator/wfn_estimator_main.f90)在两阶段之间预览未正交化轨道，单独管理 `.dbg`。

## 验收

从头生成与读取已有轨道各走一次。比较初始 WFN、能量参数、网格、P/Q、来源与缺失轨道行为，再交由相同求解器读取。

[专项测试](../../test/rwfnestimate/header_input.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

核对默认与显式 header 的字节一致性，覆盖 Ni、Zn 高角动量、点核与有限核、保存态投影、路径保护和非默认摘要。

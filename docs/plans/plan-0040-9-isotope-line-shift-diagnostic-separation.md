# Plan 0040-9 · isotope-line-shift 同位素谱线位移

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[isotope-line-shift]`。顶层 `conf` 是上态，`lower_state` 是下态。`source` 与 `fitted_factors` 必填。选择 `report_mode`、`units` 和质量项后，按模型提供两核质量与半径平方差，或两组核形状参数。

## 正式流程

读取上下态电子因子报告，保留状态对应、质量及电荷半径差、符号、频率与能量单位换算和报告发布。这些检查决定结果是否可用。

[isotope_line_shift_main.f90](../../src/apps/isotope/isotope_line_shift_main.f90)

## 源码分离

审查独立主程序和共享库的实际依赖。去除不参与计算的调试状态。错误输入和单位校验留在正式程序，测试造数只在夹具中执行。

## 落地实现

[谱线计算](../../src/apps/isotope/isotope_line_shift_main.f90)直接消费逻辑量与数值。已删除转写成 `y`、`n` 再解释的中间步骤。状态、因子、单位和标签文件的核对属于正式路径，无独立诊断入口。

## 验收

用已知因子比较不同报告模式、单位和相对论修正。确认错误质量、单位或输入表头不会生成有效报告。

[专项测试](../../test/ris4/isotope_line_shift_units.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

核对 GHz、MHz、meV 三种单位、相对论质量项、拟合因子、正反态及同位素顺序、截断报告与非法核参数。

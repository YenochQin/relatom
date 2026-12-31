# Plan 0040-16 · wavefunction-quality 波函数质量评估

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[wavefunction-quality]`。顶层 `conf` 为文件名前缀。表内指定 `input_dir` 与新建的 `output_dir`，仅支持 `mode = "inspect"`。

## 正式流程

评估波函数及混合快照本身就是程序用途。保留节点、网格、归一化、重叠和质量报告，保留只读语义。

[wavefunction_quality_main.f90](../../src/apps/wavefunction-quality/wavefunction_quality_main.f90) · [radial_grid_identification.f90](../../src/apps/wavefunction-quality/radial_grid_identification.f90) · [radial_snapshot_inspection.f90](../../src/apps/wavefunction-quality/radial_snapshot_inspection.f90) · [mixing_snapshot_inspection.f90](../../src/apps/wavefunction-quality/mixing_snapshot_inspection.f90)

## 源码分离

移除为了禁用求解器追踪而写入的共享调试标志。使用无跟踪的径向过程，不让评估器因为环境变量改写求解日志。

## 落地实现

[只读评价](../../src/apps/wavefunction-quality/wavefunction_quality_command.f90)使用正式的径向和混合读取过程。质量结论、摘要和各张 CSV 是工具本身的结果，不再关闭或改写求解器的全局跟踪状态。

## 验收

比较径向和混合检查输出及异常数据路径。确认输入字节、修改时间和求解日志不变。

[专项测试](../../test/wavefunction_quality/test_inspect.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

核对节点、归一化、网格、混合质量和退出码。检查只读输入、已有输出目录和缺失数据，确认求解器跟踪环境不影响结果。

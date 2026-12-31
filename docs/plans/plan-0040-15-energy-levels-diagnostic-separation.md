# Plan 0040-15 · energy-levels 能级整理

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　保留位置参数、交互选择和 `--output FILE`。不要求 `relatom.toml`，不新增 `[energy-levels]` 表。

## 正式流程

保留已有命令行和状态名读取、混合文件解析、能级排序、参考能选择、表格发布及防止覆盖输入的检查。

[energy_levels_main.f90](../../src/apps/energy-levels/energy_levels_main.f90)

## 源码分离

区分能级表的常规输出与开发记录。核查对共享文件格式和计时模块的依赖，不把文件身份及输出路径检查当作诊断删除。

## 落地实现

[状态询问和混合文件选择](../../src/apps/energy-levels/energy_input.f90)由该程序独占。其他应用及共享库不再引入这些过程。能级表、排序、间隔、标签和输出文件保护均为正式功能。

## 验收

比较单文件、多文件和输出冲突情形。核对排序、能量差、单位、输入文件不被覆盖及错误状态。

[专项测试](../../test/energy-levels/regression.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

覆盖单文件、多文件、终端应答、标签匹配、文件导出与冲突保护。固定数据比较 9 个能级的排序、能量和间隔。

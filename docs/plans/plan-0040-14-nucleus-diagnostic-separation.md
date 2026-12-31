# Plan 0040-14 · nucleus 核参数文件

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。顶层 `conf` 指定当前状态，在 `[nucleus]` 逐项设置核模型、质量、自旋和核矩。点核省略两个 Fermi 参数，有限核要求两个半径参数为正。

## 正式流程

保留核参数合法性、有限值检查、核模型选择和 nucleus.nml 序列化。程序在 `[configurations]` 报告核参数，输出文件使用原有 NAMELIST 格式。

[nucleus_main.f90](../../src/apps/nucleus/nucleus_main.f90)

## 源码分离

核对主程序及链接闭包，确保没有测试数据、调试开关或阶段剖析入口。无可用观测时不增加同功能的诊断程序。

## 落地实现

[入口](../../src/apps/nucleus/nucleus_main.f90)只校验并写入本层核数据，调用共享的 NAMELIST 接口。没有独立诊断入口或测试数据分支。

## 验收

验证有效核参数输出可由初猜与求解程序读取。对不合法参数检查错误退出，确认不改动输入配置。

[专项测试](../../test/f2018/check_nucleus_data_input.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

对照默认文件与带空格的相对路径配置，核对生成的 `nucleus.nml`、已有文件保护、不可读文件、非法核模型和下游读取。

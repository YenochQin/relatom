# Plan 0040-7 · transition_phase 带符号跃迁矩阵元

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。与 `transition` 共用 `[transition]`，选择双状态与多极列表。该程序只提供串行版本。

[独立诊断程序](../../src/diagnostics/README.md)为 `transition_phase_diag`，与正式程序读取相同的计算表。

## 正式流程

与 transition 共享串行算法，保留 signed_elements 对物理矩阵元列的选择和相位约定。此选项是程序的用途。

[rtransition_phase_main.f90](../../src/apps/transition/serial/rtransition_phase_main.f90) · [transition_serial_driver.f90](../../src/apps/transition/serial/transition_serial_driver.f90) · [transition_line_report.f90](../../src/apps/transition/common/transition_line_report.f90)

## 源码分离

不为带符号输出复制一套角向或径向计算。复用共享变换和报告过程，去掉任何为了调试而流入正式流程的开关。

## 落地实现

[相位入口](../../src/apps/transition/serial/rtransition_phase_main.f90)选择 `signed_elements` 并调用同一个串行驱动。符号列是正式结果。额外的 Bessel 和角向记录由[独立相位入口](../../src/diagnostics/apps/transition/serial/rtransition_phase_main.f90)打开、关闭。

## 验收

比较两种串行入口的共同列，单独核对带符号列及相位翻转。确认缓存复用不改变符号，安装后仍可独立执行。

[专项测试](../../test/test_radiative_transitions.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

单独比较三组夹具的相位 CSV。核对符号翻转及矩阵元平方与线强的关系，同时检查普通 CSV 的列定义。

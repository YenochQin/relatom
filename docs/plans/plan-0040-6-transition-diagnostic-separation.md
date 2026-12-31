# Plan 0040-6 · transition 辐射跃迁

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[transition]`。`conf`、`final_state`、`source` 和 `multipoles` 指定态对、混合来源和多极列表。`batch_size` 默认 8192，0 表示直接落盘。

[独立诊断程序](../../src/diagnostics/README.md)为 `transition_diag` 和 `transition_mpi_diag`，与正式程序读取相同的计算表。

## 正式流程

保留选择定则、Bessel 表、单粒子矩阵元、角系数排序与收缩、规范选择和跃迁结果。保持缓存身份、分段、发布及逐 rank 协调。

[rtransition_main.f90](../../src/apps/transition/serial/rtransition_main.f90) · [rtransition_mpi_main.f90](../../src/apps/transition/mpi/rtransition_mpi_main.f90) · [transition_angular_generation.f90](../../src/apps/transition/common/transition_angular_generation.f90) · [transition_csf_contraction.f90](../../src/apps/transition/common/transition_csf_contraction.f90)

## 源码分离

清除无法启用的历史打印和调试参数。把可用的径向、角系数列表、分配报告留在诊断工具。校验磁多极情形不读未初始化的电多极列。

## 落地实现

[共同的强度计算](../../src/apps/transition/common/transition_strengths.f90)保留物理筛选、分块、振幅归约与 CSV 事务。MPI 先把选择结果放入连续向量再核对一致性。无消费方的 MPI 重叠循环已经移除。串行的逐对重叠及额外角系数记录位于[独立实现](../../src/diagnostics/apps/transition/)。

## 验收

覆盖 E/M 多极、两种规范、热冷缓存及非等分 MPI。核对跃迁集合、数值、标签和缓存内容，并检查错误输入不发布伪结果。

[专项测试](../../test/test_radiative_transitions.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

E1 和 M1 的强线、弱线、反相夹具均比较能量、波长、跃迁率、振子强度及线强。同布局的正式和诊断 CSV 均与基准逐字节一致。

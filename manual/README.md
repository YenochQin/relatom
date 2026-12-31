# RelAtom 使用手册

先[构建并设置程序路径](build.md)，再查阅[计算流程和文件交接](workflow.md)。
[终端输出与文件导出](workflow.md#终端输出与文件导出)说明如何核对运行阶段、停止原因和实际产物。
已有 RelAtom 波函数的用户可直接进入对应的后处理程序页面。

除 `energy-levels` 外，各程序默认从启动目录的 [relatom.toml](config.md) 读取计算参数。使用 `-c FILE` 选择其他文件，`--check-config [FILE]` 只做配置校验。

## 核参数与原子结构

| 程序 | 用途 |
| --- | --- |
| [`nucleus`](nucleus.md) | 生成核参数文件 `nucleus.nml`。 |
| [`wfn-estimator`](wfn-estimator.md) | 导入已有波函数或生成初猜径向轨道。 |
| [`spin-angular`、`spin-angular_mpi`](spin-angular.md) | 生成 MCDHF 所用的自旋角系数。 |
| [`mcdhf`、`mcdhf_mpi`](mcdhf.md) | 优化径向轨道，得到 MCDHF 混合系数。 |
| [`ci-solver`、`ci-solver_mpi`](ci-solver.md) | 用固定径向轨道执行 RCI，支持矩阵续算。 |

## 能级与辐射跃迁

| 程序 | 用途 |
| --- | --- |
| [`jj2lsj_omp`](jj2lsj.md) | 转换 jj 耦合展开并生成 LSJ 标签。 |
| [`energy-levels`](energy-levels.md) | 合并和排序一个或多个混合文件中的能级。 |
| [`biorthtransform`、`biorthtransform_mpi`](biorthtransform.md) | 为不同态之间的跃迁准备双正交轨道和混合系数。 |
| [`transition`、`transition_mpi`、`transition_phase`](transition.md) | 计算电、磁多极跃迁及可选的带符号矩阵元。 |

## 原子性质

| 程序 | 用途 |
| --- | --- |
| [`gj`、`gj_mpi`](gj.md) | 计算 Landé 因子，附仓库样例运行步骤。 |
| [`hyperfine`、`hyperfine_mpi`](hyperfine.md) | 计算超精细常数、非对角矩阵元和电子 Landé 因子。 |
| [`radial-density`、`radial-density_mpi`](radial-density.md) | 计算径向电子密度和自然轨道。 |
| [`isotope`、`isotope_mpi`](isotope.md) | 计算各能级的质量位移及场位移电子因子。 |
| [`isotope-line-shift`](isotope-line-shift.md) | 从两态报告得到谱线同位素位移。 |

[径向和混合系数二进制格式](file-formats.md)提供字段布局及 NumPy 读取示例。
[技术文档索引](../docs/README.md)汇总实现细节和验证记录。

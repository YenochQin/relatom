# Plan 0040-13 · jj2lsj_omp jj 到 LSJ 变换

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。`jj2lsj_omp` 读取 `[jj2lsj]`。`source` 选择混合来源，`serial` 与 `post_serial` 控制串行范围。部分能级按块写入 `levels_by_block`，空串跳过该块。

[独立诊断程序](../../src/diagnostics/README.md)为 `jj2lsj_omp_diag`，与正式程序读取相同的计算表。

## 正式流程

保留投影、耦合系数、唯一标签、舍弃阈值及输出排序。保留工作区实际增长限制和 OpenMP 线程私有数据，不能因此改换求和算法。

[jj2lsj_main.f90](../../src/apps/jj2lsj/jj2lsj_main.f90) · [jj2lsj_conversion.f90](../../src/apps/jj2lsj/jj2lsj_conversion.f90) · [jj2lsj_configurations.f90](../../src/apps/jj2lsj/jj2lsj_configurations.f90) · [jj2lsj_unique_labels.f90](../../src/apps/jj2lsj/jj2lsj_unique_labels.f90)

## 源码分离

把 JJ2LSJ_PROFILE、阶段计时、文件规模和额外工作量采样移入独立工具。正式调用不传用于汇总的时间和计数。原有激活空间、LS 变换和报告文件是科学输出。

## 落地实现

转换、排序和唯一标签分配共用同一套算法。[主控过程](../../src/apps/jj2lsj/jj2lsj_driver.f90)独立于[带计时的主控过程](../../src/diagnostics/apps/jj2lsj/jj2lsj_driver.f90)。选择串在跳过空块前赋给局部变量，按混合文件顺序去重，避免临时字符串重复释放。

## 验收

固定输入及线程数，对照 LS 展开项、主成分、标签唯一性、舍弃量和输出文件。分别检查单线程、多线程及退化情况。

[专项测试](../../test/jj2lsj/check.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

按原始位比较完整列、稀疏列、正负零、选择逆序与重复位置。对照 OpenMP 各线程数和 f⁶、f⁸ 的归一性、相位与标签。

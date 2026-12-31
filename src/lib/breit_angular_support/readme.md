# Breit 角系数支持库

`breit_angular_support` 提供双电子 Breit 相互作用的径向积分系数计算和角系数缓冲区写入例程。

| 源文件 | 职责 |
| --- | --- |
| [breit_angular_coefficient_buffer.f90](breit_angular_coefficient_buffer.f90) | 定义外部 `collect_breit_angular_coefficient` 的显式接口和无筛选的模块存储过程。 |
| [breit_radial_weights.f90](breit_radial_weights.f90) | 模块过程 `calculate_breit_radial_integral_coefficients` 计算 Breit 有效相互作用展开中各径向积分的权重。 |
| [collect_breit_angular_coefficient.f90](collect_breit_angular_coefficient.f90) | 默认外部收集过程，组装积分标签、按调试标志打印并追加系数。 |

## 角系数缓冲

`store_breit_angular_coefficient(labels, coefficient)` 每次调用追加一条记录，包括系数为零的情况。计数超过当前容量时，调用 `grow_angular_buffer()` 将容量翻倍并保留已有记录。每条记录由一个实数系数和六个整数标签组成，标签依次是左态的两个轨道索引、右态的两个轨道索引、径向积分阶数和有符号的积分类型码。 [缓冲区扩容实现](../core/angular_coefficient_buffer.f90)

完整库的调试标志 `angular_coefficient_debug_flag` 非零时，默认收集器和 CI 收集器都会向角系数调试单元写出 CSF 对、轨道主量子数及对称性标签、积分阶数、类型码和系数。两个 CSF 索引在收集器中仅用于这一行调试输出。

[正式生成器](../../apps/spin-angular/README.md#正式运行与诊断)使用独立构建的短接口。它省略前导两个 CSF 索引和打印过程，保留径向阶数、四个轨道、带符号积分类型码和系数。CI 仍使用完整的外部过程签名，保留先跟踪再筛选的顺序。

RCI 用类型码的绝对值选择径向积分。正码的贡献加到当前矩阵元，负码的贡献计入闭壳层能量平移。 [RCI 矩阵装配](../../apps/ci-solver/serial/assemble_hamiltonian_block.f90)

## 径向权重的分支

角核接收两个 bra 轨道、两个 ket 轨道及其有符号的 `2*kappa`。直接配对为 $(1,3),(2,4)$，交换路径先互换两个 ket 轨道。调用方按三角条件和奇偶选择径向阶数 $\nu$ 与张量阶数 $K$，再按轨道相等关系选分支。角核先把 12 个输出槽清零。

| 分支 | 有效槽位 |
| --- | --- |
| 通用配对 | $\nu=K$ 或 $K+1$ 使用槽 1–4，$\nu=K-1$ 还使用槽 5–12。 |
| 单个径向对重合 | $\nu=K$ 且 $K$ 为奇数时可产生槽 1 的权重。 |
| 两个直接对重合 | 奇数阶的磁 F 项使用槽 1。 |
| 两个交换对重合 | 磁 G 项使用槽 1–3，$\nu=K-1$ 时另有四个 H 项。 |

各路径把这些权重与 CSF 重耦合系数相乘，再为各槽附加径向阶数、轨道排列和积分类型码。 [阶数选择](../spin_angular/breit_radial_rank_ranges.f90) · [角核](breit_radial_weights.f90) · [同占据分支](../spin_angular/fixed_occupations.f90)

## 链接与数值实现

`collect_breit_angular_coefficient.f90` 单独编译为静态归档成员。自旋角库和 RCI 闭芯路径直接调用外部收集过程。串行和 MPI RCI 在链接时各自提供实现，只记录绝对值大于阈值的系数。两条路径都用共享的径向积分系数模块过程计算权重。

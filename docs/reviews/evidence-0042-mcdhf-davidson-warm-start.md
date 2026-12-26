# 串行 MCDHF 跳号选根与失败处理

2026-12-16，基线 `a35199a8`。以下结果来自[合成单元测试](../../test/f2018/davidson_mcdhf.F90)，不涉及原子体系的物理收敛或精度。

## 两条已复现的路径

1. **跳号选根。** [选根过程](../../src/lib/core/block_level_selection.f90)分别保存根的数量和最大根号。选 1、3 时只保存两个混合向量，但 Davidson 要求前三列初猜。旧串行代码在第二轮只写第 1、3 列，第 2 列取决于分配器留下的数据。即使数组下标合法，投影基也可能失去正交归一性。
2. **迭代超限。** Davidson 返回状态 2048 时保留最后一批 Ritz 近似。旧串行调用方输出警告后继续复制这些值。用对角元为 2、相邻耦合为 −1 的 4001 阶三对角矩阵，从第一坐标向量开始求一根，旧调用方在第 200 轮后返回，触发测试的错误断言。修复后调用方报告块号和状态码，复制前退出。

第一项测试用 4001 行跨过直接对角化上限。矩阵对角为 1、2、3、4、5、…、5，只有首尾之间的非对角耦合为 $c$。第一根的解析值为 $3-\sqrt{4+c^2}$。第二轮 $c=0.25$，期望值为 0.9844355629253627。在 macOS 上启用 `MallocScribble=1` 后，旧串行代码得到约 $-1.28\times10^{-39}$。该错误值依赖内存内容，回归判据只使用解析解、残差、相位和块边界。

[串行入口](../../src/apps/mcdhf/serial/diagonalize_hamiltonian_block.f90)与 [MPI 入口](../../src/apps/mcdhf/mpi/diagonalize_hamiltonian_block_mpi.f90)现在[共用初猜检查](../../src/apps/mcdhf/common/mcdhf_initial_basis.f90)。四次调用依次覆盖首次、跳号、零列、完整复用，期望热启动标志为 F、F、F、T。前三次重建完整初猜。将缺列填零仍然无法得到合法基。串行[稀疏初猜过程](../../src/lib/core/sparse_eigensolver_initial_basis.f90)还检查输入有限性、DSPEVX 状态、实际返回根数和结果有限性。

## 回归范围和未决问题

macOS arm64、GNU Fortran 16.2.0、Open MPI 和 FlexiBLAS Netlib 下，Check 和 Release 的 33 项定向检查各通过 33 项。覆盖 Davidson、CI 存储、阻尼、零范数、源码样式与来源。串行测试在两种构建下另以 `MallocScribble=1` 通过。

后续 [Linux 跨编译器 Release 回归](evidence-0046-runtime-cross-compiler-regression.md)包含
`f2018_davidson_mcdhf` 和 `f2018_davidson_mcdhf_mpi`。GNU、oneAPI、AOCC 均通过这两项。
这些用例覆盖上述初猜和失败传递。后续[证据 0047](evidence-0047-davidson-root-selection-and-damping.md)
另测 4001 阶块请求第 4000 根时的投影容量，以及分根阻尼后实际发布的向量。
前者与本记录的跳号热启动缺列有不同触发条件。跨块重入和完整状态生命周期仍需独立验证。

另有[历史记录](../archive/plan-0009-fortran-variable-naming.md)中的 MPI 稀疏 CI 故障。Check 配合 Apple 后端时，1、2、4 个进程均触发 SIGILL。三个崩溃报告的调用链均为 `solve_local_packed → DSPEVX → DSTEIN → libBLAS`。同一批 Check 二进制切换 Netlib 后通过，Apple 后端 Release 也通过这三项。现有证据未确定具体指令或触发条件，不能据此认定所有后端的行为。

## 在其他工具链复核

从已配置的独立构建树执行，`build_dir` 指向相应工具链的构建目录。以下两项要求启用 MPI，使用合成输入。

```fish
cmake --build "$build_dir" --parallel 4 --target test.f2018_davidson_mcdhf test.f2018_davidson_mcdhf_mpi
ctest --test-dir "$build_dir" -R '^f2018_davidson_mcdhf(_mpi)?$' --output-on-failure
```

推广排查时，先固定输入、编译器、数学库、线程数与进程数，记录每块的根号、初猜来源、迭代状态和残差。每次只变一个条件，比较首次出现差异的阶段。优先覆盖直接解与迭代解的切换、跨块偏移、连续运行与中断恢复、不同进程分片。近简并根按子空间比较，避免把向量整体变号误判为错根。对能复现的偏差，先用解析解或独立小矩阵对照确认，再把触发条件和失败判据加入回归。

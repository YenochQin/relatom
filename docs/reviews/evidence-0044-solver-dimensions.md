# Evidence 0044 · CI 工作区与 MCDHF 跨块偏移

2026-12-16，关联 [Plan 0021 B](../plans/plan-0021-runtime-correctness-and-scaling.md)。
RelAtom 基线为 `a35199a8` 加[已有热启动修复](evidence-0042-mcdhf-davidson-warm-start.md)。
按默认 32 位整数、64 位实数和 LP64 数学库验证。保留现有 ABI、文件格式和默认规模参数。
超限输入现在提前失败。本次没有把整个求解器迁移到 64 位下标。

## 两组最小反例

从工作区 GRASP 和修改前的 RelAtom 中分别提取原尺寸表达式，编译成独立 Fortran 驱动。
逐项对照宽整数结果，不分配对应矩阵。GRASP 原文件相对于 `src/appl/` 的路径及 SHA-256 前 16 位如下。

| 上游例程 | 摘要 | 继承的计算 |
| --- | --- | --- |
| `rci90/maneig.f90` 第 389–392 行 | `9c0bcda5f5f45dad` | 串行 CI 的 LIM 和 LWORK |
| `rmcdhf90/scf.f90` 第 116–124 行 | `1873d0794f3a9061` | 串行 NEVECPAST、NVECSIZ |
| `rmcdhf90_mpi/scfmpi.f90` 第 127–137 行 | `21adb75cf6d5055e` | MPI 对应偏移与总长度 |

串行 CI 的最高根号 $m=30$，$L=\min(N,2m+60)=120$，$W=(2N+2L+11)L+m=240N+30150$。
MCDHF 混合数组长度为 $\sum_b N_b r_b$，其中 $r_b$ 是保留列数。

| 输入 | 精确元素数 | GRASP 和旧 RelAtom 在本机的结果 | 新检查 |
| --- | ---: | ---: | --- |
| CI，8,947,722 行 | 2,147,483,430 | 2,147,483,430 | 允许该尺寸 |
| CI，8,947,723 行 | 2,147,483,670 | −2,147,483,626 | 选根阶段拒绝 |
| MCDHF，2 块各 40,000,000 行、30 列 | 2,400,000,000 | −1,894,967,296 | 偏移函数拒绝第 2 块 |

最后一行仅隔离旧偏移表达式。真实求解可能先超过单块限制。为此增加 12 块各 6,000,000 行、
每块保留前 30 根的反例。串行 $L=100$、MPI $L=140$，较大的 MPI 主进程工作区为 1,680,040,770 个元素，
每块均可表示。前 11 块合计 1,980,000,000 个混合系数，第 12 块使总量达到 2,160,000,000，触发跨块保护。
这个例子只测试布局与输入处理，不宣称能够在本机求解这些块。

## 逐阶段检查

| 阶段 | 检查及结果 |
| --- | --- |
| 描述符 | [Rust 读取器](../../src/lib/csf_descriptor/src/descriptor_reader.rs)校验块起点和长度，检查总行数加法。[Fortran 接口](../../src/lib/core/csf_descriptor_reader.f90)在缩窄头部及块长前检查整数范围。合法的总行数仍可能产生超限的列乘积。 |
| 选根 | [共用入口](../../src/lib/core/block_level_selection.f90)用初始子矩阵阶数约束范围展开，CI 为 2,000，MCDHF 为 4,000。[解析器](../../src/lib/core/level_selection_parser.f90)在累加前检查可表示性。8,947,723 行时选 1 和 2 通过，选 1 和 30、选 1 到 30 均因求解跨度达到 30 被拒绝。 |
| 工作区 | [尺寸函数](../../src/lib/core/solver_dimensions.f90)用宽整数计算，先界定 $NL$，再计算乘加。零返回值表示不能分配。[串行 CI](../../src/apps/ci-solver/diagonalize_hamiltonian_block.f90)在重定位前复查。[MPI](../../src/lib/mpi/mpi_davidson.f90)各进程先核对主进程尺寸，工作进程只申请 $(N+1)m$。直接法以实际求解跨度为准。 |
| 求解器 | [Davidson 控制层](../../src/lib/davidson_eigensolver/davidson_solver_control.f90)用宽整数检查包含约束列的最小空间、整数辅助区和谱端判断。分配公式中每列预留 11 个附加元素，内部最小值按原布局保留 10。工作区的可表示性仍受默认整数下标和 LP64 接口约束。 |
| 共同混合数组 | [串行](../../src/apps/mcdhf/run_scf_iterations.f90)与 [MPI](../../src/apps/mcdhf_mpi/run_scf_iterations_mpi.f90)共用零基前缀。正行数、正列数保证乘积之和同时界定行数和列数之和。只为 MCDHF 检查全局混合数组，CI 逐块输出。 |
| 文件和稀疏存储 | [混合文件](../../src/lib/core/mixing_file_format.f90)另算 64 位字节位置。临界点的 2,147,483,670 个双精度工作元素对应 17,179,869,360 字节。稀疏列末地址和续算记录计数沿用 64 位。复用 `f2018_sparse_offset_counts`、`f2018_rci_restart_position`、`f2018_mixing_output` 和 MPI 读写对照。 |
| 通信 | [MPI 计数](../../src/lib/mpi/mpi_element_counts.f90)检查单次元素数与 C int 上限。[Davidson 广播](../../src/lib/mpi/mpi_davidson_checks.f90)在字节范围检查后分段。两进程用 3、3、2 个元素传输，验证顺序与两侧哨兵。保留进程数多于行数的空分区和单进程计数超限的集体终止测试。 |

## 验收与限制

[边界夹具](../../test/f2018/solver_dimension_limits.f90)直接测试最大合法下标、超限一项、超大乘积及三块哨兵。
[CI 文件入口夹具](../../test/f2018/ci_workspace_rejection.F90)在临时目录预置 `boundary.cimix`，
从标准输入提交 `1 30`，分别由生产串行和两进程 MPI 入口运行。
[验证脚本](../../test/f2018/check_solver_dimensions.py)要求非零退出、诊断指向第 1 块、旧文件内容逐字节不变。
MPI 主进程走已有终止路径，其他进程没有挂起。该保证针对混合文件，计算日志可在选根前打开。

与[专项 A](evidence-0043-hydrogenic-orbitals.md)共用 GNU Fortran 16.2.0、Open MPI 5.0.11、
FlexiBLAS 的 NETLIB 后端，设置 `OPENBLAS_NUM_THREADS=1`。无随机输入。
全量构建后在 Check、Audit、Release 各执行相同的 53 项定向 CTest，每组通过 53 项，
其中串行 28 项、MPI 25 项，覆盖 1、2、4 进程。包含稠密、稀疏、磁盘路径以及来源和风格检查。
以上为首轮本机合成回归，未测试实际分配十几 GB、超长报文、跨节点通信或真实大体系收敛。
先前记录的 Apple 后端异常未在本次 NETLIB 测试中复查。

## 跨编译器复核与写入失败

在 `c07fe0d` 的 GNU、oneAPI、AOCC Release 组中，选根和跨块尺寸边界、空分区、分段传输及计数超限检查均通过。
对串行稀疏和磁盘路径、MPI 稀疏、稠密和磁盘路径的第 1、3 根，每套共 22 条记录。
最大能量绝对误差均为 8.882e−16，最大残差依次为 3.972e−17、3.961e−17、3.301e−17。

选根阶段拒绝超限输入时，旧混合文件保持不变。另一个失败场景发生在写入已经开始之后。
AOCC 串行版能报告写入错误，但会在退出清理时自锁。`abed381` 在终止前断开活动输出流。
对已开始的首次写入和重写，三套均保留 256 字节的 `GRMIXTMP` 文件并返回 1。
此时旧文件已被替换，不提供回滚保证。详见[退出栈、MPI 行为与回归范围](evidence-0046-runtime-cross-compiler-regression.md)。

上述尺寸检查只保证工作区可寻址。后续 [D2 反例](evidence-0047-davidson-root-selection-and-damping.md)
在 2001 阶块请求第 2000 根，工作区合法，但旧投影只求出 1998 根。D1 又表明即使每个本征对
的残差为零，输出根号也可能错配。两项均已在 `ce7ad33` 修复。

# 证据 0052 · 统一 CI 与 MCDHF 的 Davidson 配置

2026-12-16。[Plan 0021 D8](../plans/plan-0021-runtime-correctness-and-scaling.md) 后续。
基线为 RelAtom `4272dea` 加[重入和清理修复](evidence-0051-davidson-reentry-and-scf-cleanup.md)及同一工作树的 SCF 变更。
本记录保留初版的代码路径、合成数值问题和存储成本。此后根据
[Zn I AS2 固定 CI 矩阵重放](evidence-0053-zn-i-as2-ci-rediagonalization.md)和
[完整 MCDHF 对照](evidence-0054-zn-i-as2-mcdhf-davidson.md)，四个入口均改为 2000 阶直接解与冷初猜上限。
下文的 4000 阶及最高根号描述仅适用于初版。

## 四个入口共用一份配置

[配置及尺寸计算](../../src/lib/core/solver_dimensions.f90)使用 `davidson_options` 的类型默认值。
各主程序在读入计算选项前构造本次运行的配置，按只读实参传给[选根预检](../../src/lib/core/block_level_selection.f90)、
分块求解和初猜。没有跨计算保存的可变求解策略。
[MPI 入口](../../src/lib/mpi/mpi_davidson.f90)由 rank 0 读取环境，广播两种配置之间唯一可变的额外列数。
[运行说明](../../src/lib/davidson_eigensolver/readme.md#生产配置)列出环境变量、日志字段和容差。

| 项目 | 统一前 | 统一初版 |
| --- | --- | --- |
| CI 直接解边界、初猜最大阶数 | 2000 | 4000 |
| MCDHF 直接解边界、初猜最大阶数 | 4000 | 4000 |
| CI 额外列数 | 60 | 默认 80，紧凑 40 |
| MCDHF 额外列数 | 串行 40，MPI 80 | 默认 80，紧凑 40 |
| CI 每根基础预算 | 串行 200，MPI 100 | 200 |
| MCDHF 每根基础预算 | 200 | 200 |
| Davidson 本征值、系数和残差容差 | `1e-17`、`1e-9`、`1e-9` | 数值不变，取自同一配置 |
| 每轮最大扩展宽度 | 内存 1，CI 磁盘为最高根号 | 取值不变，共用计算过程 |

记 $N$ 为单块 CSF 数，$m$ 为最高根号。
[串行 CI](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90)和
[MPI CI](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90)使用
$\max(200m,\lfloor N/10\rfloor)$。
[串行 MCDHF](../../src/apps/mcdhf/serial/diagonalize_hamiltonian_block.f90)和
[MPI MCDHF](../../src/apps/mcdhf/mpi/diagonalize_hamiltonian_block_mpi.f90)使用
$\min(200m,N)$。是否保留两种块阶数项需另行评价。
本次未改变 LAPACK 的 `ABSTOL`、矩阵分片与存储选择、SCF 停止规则或混合流格式。

### 容量与输出

直接解不构造 Davidson 基。迭代时 $L=\min(N,2m+c)$，实数工作区需要
$(2N+2L+11)L+m$ 个元素。以 $m=30$ 为例，[尺寸回归](../../test/f2018/solver_dimension_limits.f90)
覆盖默认整数可寻址边界。表中上限只考虑此工作区。

| 额外列数 $c$ | $L$ | 最后合法 $N$ | 下一阶 |
| ---: | ---: | ---: | ---: |
| 40 | 100 | 10 737 312 | 10 737 313 |
| 60，历史 CI 对照 | 120 | 8 947 722 | 8 947 723 |
| 80 | 140 | 7 669 438 | 7 669 439 |

默认配置可能拒绝旧版能够预检通过的大块。可以显式选用 `compact`，不会静默降级。
[MPI 势缓存估算](../../src/apps/mcdhf/mpi/mcp_density_contractions.f90)使用相同的初猜阶数、
子空间上限及工作区尺寸。非法环境值在四个 GNU 生产程序上均触发非零退出。
[文件保护夹具](../../test/f2018/check_solver_dimensions.py)还验证预检失败时原有混合文件不变。

CI 的最高可选根号随冷初猜上限升至 4000。原三位字段会把第 4000 根写成 `***`。
[摘要夹具](../../test/f2018/rci_matrix_summary.f90)在修改前报 `unreadable root label`。
[共用标签](../../src/lib/relatom_base/angular_symmetry_labels.f90)借用一个分隔空格，保留 1–999 的原有对齐。
CI、SCF 的能量与间隔表及 CI 主成分表均能输出 4000。
CI 自能表也按原根号标注，计算仍按所选列的位置取混合向量。

## 对照与验证

[CI 边界夹具](../../test/f2018/check_ci_boundary.py)核对两种配置。1999、2000、2001、3999、4000 阶走直接解。
4001 阶内存分支求前三根，预算 600，扩展宽度 1。磁盘分支求前两根，预算 400，扩展宽度 2。
[MCDHF 夹具](../../test/f2018/check_davidson_mcdhf.py)核对直接解、冷启动、热启动、零列和错误传播。
直接解与迭代解均以原始根号和独立向量参照判定。

[配对测试](../../test/f2018/davidson_policies.f90)将旧 CI 2279 阶反例固定为前导 2000 阶、66 列，
避免新默认值直接对角化而遗漏旧故障。另将 280 点链移至第 3 行及 4001–4279 行。
GNU Release 结果如下，其他配置的退出状态和轮次相同。

| 受控问题 | $L$ | 预算 | 实际轮数 | 独立残差 | 状态 |
| --- | ---: | ---: | ---: | ---: | ---: |
| 旧 CI 2279 | 66 | 300 | 300 | 1.177e−6 | 2048 |
| 旧 CI 2279 | 66 | 600 | 319 | 8.235e−10 | 0 |
| 新 CI 4279 | 86 | 600 | 309 | 6.276e−10 | 0 |
| MCDHF 4169，紧凑 | 42 | 200 | 200 | 1.425e−8 | 2048 |
| MCDHF 4169，默认 | 82 | 200 | 187 | 9.293e−10 | 0 |

同一配置内，五组串行与双进程 rank 0 的向量和能量均逐位一致。2048 的近似解仅作诊断。
这些例子无法证明跨数学库、不同 MPI 归约顺序或近简并簇的逐位一致性。

### 2000 与 4000 阶冷初猜的开销

另用 GNU Release、单线程 OpenBLAS 和串行 CI 生产块入口。固定 4279 阶矩阵，前三根中
前两根为 −4、−3，第三根来自第 3、2001–2140、4141–4279 行的 280 点三对角链。
这样两种初猜分别覆盖链的 1 和 141 个坐标。两者都进入 Davidson，预算 600。
试验驱动显式覆盖阶数，未增加生产环境参数。每种组合运行三次，轮换执行顺序。
下表为中位数。初猜计时包含提取和求解前导子矩阵，总时间为整个块求解调用。
峰值取 Linux 进程 `VmHWM`，包括块求解以外的常驻开销。

| 配置 | 初猜阶数 | 迭代轮数 | 初猜时间 ms | 块求解时间 ms | 峰值 MiB |
| --- | ---: | ---: | ---: | ---: | ---: |
| 默认 | 2000 | 309 | 10.35 | 401.65 | 22.41 |
| 默认 | 4000 | 286 | 41.66 | 401.95 | 68.79 |
| 紧凑 | 2000 | 347 | 10.00 | 196.29 | 22.26 |
| 紧凑 | 4000 | 302 | 40.48 | 206.68 | 68.92 |

12 次均满足原残差要求。默认模式扩大初猜后少迭代 23 轮，块总时间接近，峰值增加约 46 MiB。
另一组 4169 阶问题在紧凑模式耗尽预算。单机短时测量受负载影响，不能据此判定真实原子矩阵的最优配置。
首次计时脚本从父进程继承峰值记录，且未识别日志中多个空格，故舍弃首次统计，改用 `VmHWM` 并重新采样。

### 回归范围与日志

GNU Fortran 16.2.1 的 Release、Check、Audit，oneAPI ifx 2026.0.0 和 AOCC aof 的 Release，
本机 LP64，数学库单线程。每套分批核对 51 个不同名称，25 个非 MPI 启动和 26 个 MPI 启动，
共 255 项次。包含 1、2、4 进程、错误退出、源码快照及篡改检查。AOCC 首次编译工作区拒绝夹具时缺少
Davidson 模块查找路径，补齐测试目标依赖后重建通过。未运行完整 F2018 验收矩阵或物理计算。

```fish
ctest --test-dir "$build_dir" --output-on-failure -R '^f2018_(scf_state_lifecycle|davidson_.*|ci_.*|ci-solver_((sparse|dense|disk)_.*|matrix_summary)|solver_dimensions|mcdhf_provenance|numeric_provenance|.*source_style.*)$'
```

工作区 `temp/tests/unified-davidson.D4eBO1By` 保留 `summary.tsv`、`*-ctest.log`、`*-labels.log`、
`repro.log`、`invalid/`、`bench.f90`、`measured.py`、`chain-measured/bench.csv` 和原始输出。
归档的 Zn I 奇宇称 AS2 仅核对 4 份分片的记录结构、块阶数和选根，详见 `archive-preflight.log`。
未重新对角化这些矩阵，未提交 SLURM。上述日志与私有数据均不入库。

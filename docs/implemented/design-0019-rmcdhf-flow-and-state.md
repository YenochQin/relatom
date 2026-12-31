# rmcdhf 计算流程、核心例程与共享状态

> **现行接口**　计算参数从 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他单层配置。额外跟踪、计时和回放由[独立诊断程序](../../src/diagnostics/README.md)执行。下文涉及旧入口的说明保留对应版本的实现背景。

核查日期：2026-11-10。源码基准：`d181bf4c14c6aecf55f5549cc1faebabd75cb095`。

状态：依据源码完成普通串行主路径的静态梳理；没有修改计算实现，也没有运行新的物理计算或性能测试。
范围是 `src/apps/mcdhf/serial/` 的串行目标及其主要共享库依赖。输入入口原核对到 `0f35673`。
串行 AS0 角系数预读说明基于 `274d73ce` 后的工作树。
以下保留历史内核简称以便对照上游公式。MPI 路径见 [MPI 自旋角系数说明](design-0020-rmcdhf-mcp-io.md)。
strict/diag 独立变体已按用户决定[移除](adr-0002-retire-strict-and-diagnostic-rmcdhf.md)。
本文是计算与状态导航，不是所有深层例程的完整线程安全证明。

## 1. 程序计算什么

`rmcdhf` 在给定 CSF 空间中迭代改善径向轨道和组态混合系数。
普通 EOL 路径的反馈关系是：

```text
当前径向轨道 + rangular 角系数
    → 径向积分 → 哈密顿矩阵 → 本征值/混合系数
    → 能量权重、有效占据数和轨道方程系数
    → 约束、直接势、交换势 → 逐个改善径向轨道
    → 用更新后的轨道重建矩阵，进入下一轮
```

[rangular](design-0017-rangular-flow-and-state.md) 生成的角系数在这一过程中复用；
径向积分、矩阵、混合系数和势随 SCF 迭代变化。源码同时保留 EAL 路径，
但当前普通输入链通常进入 EOL，具体条件见下一节。

[串行构建定义](../../src/apps/mcdhf/serial/CMakeLists.txt)链接 `rmcdhf_common`、`davidson_eigensolver`、`core` 和 `relatom_base`。
[串行入口](../../src/apps/mcdhf/serial/rmcdhf_main.f90)使用 [serial_mpi_context](../../src/apps/mcdhf/serial/serial_mpi_context.f90) 提供的单进程布局。

| 输入或输出 | 作用与主要读写者 |
| --- | --- |
| `nucleus.nml` | 核与同位素输入，由串行和 MPI 选项读取例程调用公共读入模块。 |
| `name_desc.parquet` 与配套 TOML | `load_csf_basis_data` 安装 V3 占据和对称块信息，并与自旋角系数元数据核对。 |
| `name.initial.wfn` | 径向初猜或续算轨道。 |
| `name.spin-angular` | ANG-CSFS 稀疏结构、一电子和二电子角系数及选项元数据。串行启动时读入内存。 |
| 交互输入 | 优化目标与权重、冻结轨道、改善顺序、求解方法、阻尼、精度和迭代上限。 |
| `name.wfn` | 写出当前径向轨道，收敛状态见计算摘要。 |
| EOL 的 `name.mix` | 保存混合结果。 |
| `name.rmcdhf.summary`、可选 `name.rmcdhf.dbg` | 计算摘要和调试输出。配置见标准输出 `[configurations]`。 |

## 2. 初始化与 EOL 主流程

入口初始化常量和摘要，经 `connect_mcp_files` 和 `load_csf_basis_data` 安装自旋角系数与 CSF。
基组与核心核对通过后，[读者](../../src/lib/core/angular_reader.f90)逐块预读所有角系数并关闭文件。预读分配失败时直接报错退出。
随后读取 SCF 设置、写入输入摘要、为 EOL 打开混合输出、初始化阶乘表并进入 SCF。
核心轨道数不一致时直接 `ERROR STOP`。

[GETSCD](../../src/apps/mcdhf/serial/read_scf_options.f90) 的物理数据初始化顺序为：

```text
SETISO → 设置网格默认值及 ACCY → 可选交互修改
       → SETQIC → RADGRD → NUCPOT → SETRWFA
       → GETOLD 或 GETALD → 设置 SCF/轨道改善控制参数
```

`ACCY=H**6` 在交互修改网格之前初始化，随后在容差提示前按实际 H 刷新默认值。显式输入优先，详见[公共参数约束](design-0003-shared-grid-parameters.md)。

`GETSCD` 根据自旋角系数元数据选择分支：`DIAG=.TRUE.` 时进入 EAL/`GETALD`；
`LFORDR=.TRUE.` 时进入 EOL/`GETOLD`；其余路径当前直接设置 `EOL=.TRUE.`，
原来的 EOL/EAL 提问已注释。当前普通 `rangular` 又将 `DIAG` 设为假，
因此下图描述这条常用输入链的 EOL 执行过程。

```mermaid
graph TD
    A([RSCFVU：完成输入与初始化]) --> B[[SCF 分配状态与 block 偏移]]
    B --> C[[初始 MATRIX → NEWCO]]
    C --> D{{还有 SCF 轮次？}}
    D -->|有| E[[SETLAG：更新正交约束乘子]]
    E --> F[[按 IORDER 逐个 IMPROV，跳过 LFIX]]
    F --> G[[MAXARR：按 NSIC 上限追加改善最不自洽轨道]]
    G --> H[检查最大变分轨道误差]
    H --> I[按 ORTHST 选择轮末正交化；ORBOUT]
    I --> J[[MATRIX → NEWCO：更新混合系数和能量]]
    J --> K[核对能量变化与所选停止模式]
    K --> L{结束迭代？}
    L -->|否| D
    L -->|是| M([ENDSUM、关闭和释放])
    D -->|无| N[报告超过最大 SCF 轮数]
    N --> M
```

### 停止条件与更新次序

[串行](../../src/apps/mcdhf/serial/run_scf_iterations.f90)和 [MPI](../../src/apps/mcdhf/mpi/run_scf_iterations_mpi.f90)
每轮先更新轨道并按上限追加改善最差轨道，再写轨道、重建矩阵、更新混合系数和加权能量。
原 `CONVG` 的两条路径由[共享停止判据](../../src/apps/mcdhf/common/scf_stopping.f90)统一处理。
变分 EOL 默认使用 `joint`，轨道与能量同轮达标即停止。从第 2 个完整更新轮起检查能量，
未启用能量检查时仅检查轨道。`legacy` 允许单项触发停止，`joint2` 要求连续两轮联合达标，`fixed` 用于观察固定预算轨迹。
达到上限仍保留输出，须结合停止原因判断状态。见[各模式与诊断](../../src/apps/mcdhf/README.md#停止模式和逐轮诊断)。
以上核对常用 EOL 路径，未对 EAL 做数值验收。

## 3. 矩阵、混合系数与径向积分

### MATRIX → SETHAM → MANEIG → NEWCO

[MATRIX](../../src/apps/mcdhf/serial/solve_hamiltonian_blocks.f90) 逐块使用内存中的角系数。

1. 切换当前 `NCF/NELMNT`，从常驻结构复制 `IROW/IENDC`，分配 `EMT`。
2. `SETHAM` 用当前径向轨道生成矩阵元素；返回后 `MATRIX` 计算对角元素的平均值，
   保存到 `EAVBLK`，并从对角线上减去该值。
3. `MANEIG` 求选定的本征态。后续处理包括混合系数阻尼和正交化、结果写出，随后释放该 block 的矩阵工作区。

若某块的 `NEVBLK=0`，则跳过该块的矩阵构造和本征态求解。

[SETHAM](../../src/apps/mcdhf/serial/assemble_hamiltonian_block.f90) 同时包含两类贡献：

- 用 `IQ/FCO/GCO` 等计算角系数的解析对角项，配合 `RINTI/SLATER` 累加。
- 从常驻字典取得一电子和二电子标签，每个积分标签计算一次对应径向积分，再按原窗序和组内位置将 `TEGRAL*COEFF` 加入 `EMT`。

不同积分标签的贡献可以落到相同的 `EMT` 元素，因此并发装配仍须处理写入冲突和累加顺序。

[MANEIG](../../src/apps/mcdhf/serial/diagonalize_hamiltonian_block.f90) 的路径不能一概称为 Davidson：

- `NCF=1` 为直接处理的特殊情况。
- 原基线的直接解边界为 4000。[现行配置](../../src/lib/davidson_eigensolver/readme.md#生产配置)
  将直接解和冷初猜上限统一为 2000。阶数不超过 2000 的块直接求解。
- 较大块用前 2000 行列求冷初猜，后续可复用完整的旧混合向量，再用 Davidson 迭代。
  [Zn I AS2 分块计时](../reviews/evidence-0054-zn-i-as2-mcdhf-davidson.md)记录了 3066 阶块切换后的热启动开销。

[NEWCO](../../src/apps/mcdhf/serial/update_scf_mixing.f90) 使用新混合系数归一化权重、
计算平均能量 `WTAEV`、有效占据数 `UCF` 和 CSF 权重，供下一轮势与轨道方程使用。

### 积分内核和矩阵乘回调

| 例程 | 输入 → 产物 | 隐含依赖 |
| --- | --- | --- |
| [RINTI](../../src/lib/core/one_electron_radial_integral.f90) | 两个轨道标签及当前径向轨道/核势 → 一电子积分。 | `DPBDT`、`QUAD`；使用共享径向临时数组，`ZZ` 保存核库仑势。 |
| [SLATER](../../src/lib/core/slater_radial_integral.f90) | 四个轨道标签和 k → 二电子径向积分。 | `YZK → QUAD`；读取 `PF/QF` 并写积分工作区。 |
| [YZK](../../src/lib/core/hartree_yz_functions.f90) | 轨道对、k、径向网格 → 径向积分核。 | 使用 `TA/TB/MTP`；按需填充持久网格幂次缓存，内部含递推。 |
| [QUAD](../../src/lib/core/radial_quadrature.f90) | `TA` 中被积函数、`MTP`、网格及求积系数 → 标量积分。 | 会将 `TA` 尾部补零，不是仅有一个输出形参的无状态纯函数。 |
| [SPICMV2](../../src/lib/core/sparse_symmetric_matvec.f90) → [DMERGE](../../src/lib/core/sparse_dot_and_scatter.f90) | `sparse_hamiltonian_storage` 稀疏矩阵和一组向量 B → C。 | 利用对称存储；每次 `ICOL` 迭代既写当前分量，也散加到其他分量。 |

## 4. 单轨道改善与径向方程求解

`IMPROV(EOL,J,...)` 是轨道改善的调度例程，不是一个无副作用的“旧轨道 → 新轨道”函数。
它读取当前整组轨道、混合系数和约束，并会影响后续轨道所看到的状态。

```text
IMPROV
  COFPOT
    SETCOF：构造当前轨道的直接、交换和导数项系数
    YPOT / XPOT：构造直接势、交换势
    LAGCON / DACON：加约束与导数项
  DEFCOR：计算延迟修正
  SOLVE：反复试探轨道能量、积分径向方程、匹配与检查节点
  QUAD：计算候选径向函数的范数
  CONSIS：计算 SCNSTY（普通版本在归一化前执行）
  归一化候选 P/Q/P0
  方法切换检查；必要时重试
  DAMPCK / DAMPOR：选择阻尼并写回 radial_wavefunctions
  若 ORTHST，则 ORTHY：同 kappa 轨道正交化
```

[IMPROV](../../src/apps/mcdhf/serial/improve_orbital.f90) 中，`SOLVE` 失败时若当前方法不是 2，
会改为方法 2，执行 `ORTHSC/SETLAG` 后重试；方法 2 仍失败则 `ERROR STOP`。
方法切换与重试不是只影响局部数组：约束、轨道状态及控制量也可能变化。

[SOLVE](../../src/apps/mcdhf/common/solve_radial_orbital.f90) 从 `ESTIM/EIGEN` 得到能量估计，
设置势与方程系数，经 `START/OUT/IN` 按[独立原点容差与 T6](../../src/apps/mcdhf/README.md#radial-t6)求解六点起始区，向外、向内积分，
按方法处理齐次/非齐次解及变分项，再匹配、求范数、数节点并由 `NEWE` 更新能量，直至成功或报告失败。
`OUT/IN` 和积分核中的网格递推有前后点依赖，不能把所有网格点当作独立任务。

[DAMPOR](../../src/apps/mcdhf/common/damp_orbital_update.f90) 将结果写回 `PF/QF/PZ/MF`；
[ORTHY](../../src/apps/mcdhf/common/orthogonalize_same_kappa_orbitals.f90) 还可能改写同 kappa 的其他轨道。
因此按 `IORDER` 后处理的轨道会读取此前已经更新的轨道。
若改为所有轨道使用同一轮旧快照并同时求解，就改变了迭代算法，需要另外验证收敛行为。

### 核心调度与势构造例程

| 例程 | 计算职责与产物 | 主要状态或调用 |
| --- | --- | --- |
| [RSCFVU](../../src/apps/mcdhf/serial/rmcdhf_main.f90)、[GETSCD](../../src/apps/mcdhf/serial/read_scf_options.f90) | 输入检查、网格/核势/初猜、优化方式与控制参数。 | `SETMCP/SETCSL/SETISO/RADGRD/NUCPOT/SETRWFA`。 |
| [SCF](../../src/apps/mcdhf/serial/run_scf_iterations.f90) | 外层轮次、轨道顺序和追加改善、停止判定及输出。 | `MATRIX/NEWCO/SETLAG/IMPROV/MAXARR/ORBOUT`。 |
| [SETLAG](../../src/apps/mcdhf/serial/calculate_lagrange_multipliers.f90) | 首次建立受约束的轨道对，之后计算正交约束乘子。 | `IECC/ECV`；势、积分及当前轨道工作区。 |
| [SETCOF](../../src/apps/mcdhf/serial/assemble_orbital_potential_coefficients.f90) | 当前混合系数、占据和角系数 → 当前轨道的 `DA/XA/YA` 及索引列表。 | `FCO/GCO/DSUBRS`、自旋角系数读取和动态缓冲。 |
| [COFPOT](../../src/apps/mcdhf/serial/build_orbital_potential.f90) | 汇总当前轨道方程所需势与附加项。 | `SETCOF → YPOT → XPOT → LAGCON → DACON`。 |
| [YPOT](../../src/apps/mcdhf/serial/build_direct_radial_potential.f90)、[XPOT](../../src/apps/mcdhf/serial/build_exchange_radial_potential.f90) | 系数与径向积分核 → 直接势 `YP`、交换项 `XP/XQ`。 | `YZK`、当前径向轨道；调试分支还有输出。 |
| [LAGCON](../../src/apps/mcdhf/common/apply_lagrange_constraints.f90)、[DACON](../../src/apps/mcdhf/common/apply_off_diagonal_integrals.f90)、[DEFCOR](../../src/apps/mcdhf/common/calculate_deferred_corrections.f90) | 约束项、导数项与延迟修正。 | `orbital_lagrange_multipliers`、`scf_radial_potentials`、`radial_dirac_workspace` 的工作数组。 |
| [IMPROV](../../src/apps/mcdhf/serial/improve_orbital.f90)、[CONSIS](../../src/apps/mcdhf/common/evaluate_radial_self_consistency.f90) | 求候选轨道、计算自洽差异、阻尼与更新。 | 普通版 `CONSIS` 在归一化前执行。 |
| [SOLVE](../../src/apps/mcdhf/common/solve_radial_orbital.f90)、[OUT](../../src/apps/mcdhf/common/integrate_radial_outward.f90)、[IN](../../src/apps/mcdhf/common/integrate_radial_inward.f90)、[NEWE](../../src/apps/mcdhf/common/update_trial_orbital_energy.f90) | 径向方程积分、边界匹配、节点控制和能量迭代。 | `radial_dirac_workspace/scf_radial_potentials/atomic_calculation_state/scf_iteration_state`；当前轨道能量 `E(J)`。 |

## 5. 共享状态及生命周期

这里的“共享”首先指串行例程之间的数据传递方式。模块中常混合只读配置、
持久结果和可变工作区，不能给整个模块统一贴上只读或线程私有标签。

| 状态及定义 | 写入者与消费者 | 生命周期与风险 |
| --- | --- | --- |
| [radial_grid_state](../../src/lib/relatom_base/radial_grid_state.f90)：`N/R/RP/RPOR/H` 等；[nuclear_potential_state](../../src/lib/relatom_base/nuclear_potential_state.f90)：`ZZ` | `GETSCD/RADGRD/NUCPOT` 初始化；积分、势及方程求解读取。 | 在一次固定网格 SCF 中可只读共享；改变网格还必须考虑依赖网格的缓存。 |
| [orbital_csf_basis](../../src/lib/relatom_base/orbital_csf_basis.f90)：量子数、`IQA/NCF`、`E/PED` | CSF 输入设置量子数/占据；`MATRIX` 切换 block；轨道求解更新能量相关量。 | 同时含输入、当前 block 和当前轨道能量，不能将整个模块视为常量。 |
| [radial_wavefunctions](../../src/lib/relatom_base/radial_wavefunctions.f90)：`PF/QF/PZ/MF` | 初猜加载；`DAMPOR/ORTHY/ORTHSC` 改写；所有径向积分和势读取。 | 整个 SCF 生命周期；轮内有顺序依赖，轨道之间并非隔离的输出列。 |
| [eigenstate_expansions](../../src/lib/relatom_base/eigenstate_expansions.f90)：`EVAL/EVEC`；[block_mean_energies](../../src/apps/mcdhf/common/block_mean_energies.f90)：`EAVBLK`；[atomic_calculation_state](../../src/lib/relatom_base/atomic_calculation_state.f90)：`WT/WEIGHT` | `MATRIX/MANEIG/NEWCO` 等更新；系数、占据数和能量构造读取。 | 随 EOL 对角化更新；block 偏移决定各结果片段，阻尼还读取上一轮结果。 |
| [hamiltonian_symmetry_blocks](../../src/lib/relatom_base/hamiltonian_symmetry_blocks.f90)、[symmetry_block_offsets](../../src/apps/mcdhf/common/symmetry_block_offsets.f90)、[transition_block_indices](../../src/apps/mcdhf/common/eol_level_blocks.f90) | 输入、根选择及 SCF 建立 block 规模、选根和偏移。 | 大部分映射在本次计算中稳定，但调用者还依赖其他模块里的“当前 block”状态。 |
| [sparse_hamiltonian_storage](../../src/lib/relatom_base/sparse_hamiltonian_storage.f90)：`NELMNT/EMT/IENDC/IROW` | `MATRIX` 分配、装载和释放；`SETHAM` 写矩阵，`SPICMV2` 读取。 | 单个 block 的矩阵上下文；并发 block 不能共用这些指针。 |
| [scf_iteration_state](../../src/apps/mcdhf/common/scf_iteration_state.f90)：`DA/XA/YA`、`NDA/NXA/NYA` 及容量/计数 | `SETCOF` 分配或改写；`YPOT/XPOT/DACON` 消费。 | 当前轨道的系数工作区，下一次构势可覆盖；存在分配与扩容状态。 |
| 同一 `scf_iteration_state`：`UCF/METHOD/SCNSTY` 及能量界限 | `NEWCO` 更新有效占据数；轨道改善更新方法、自洽程度和求解边界。 | 有逐轨道持久结果，也有当前求解临时量；划分任务时须逐变量判断。 |
| [scf_radial_potentials](../../src/apps/mcdhf/common/scf_radial_potentials.f90)：`YP/XP/XQ` | `COFPOT` 调用链生成，`SOLVE` 等使用。 | 当前轨道势工作区；不同轨道的计算会覆盖彼此。 |
| [radial_dirac_workspace](../../src/apps/mcdhf/common/radial_dirac_workspace.f90)：`P/Q/P0/Q0/MTP0/TF/TG/XU/XV` | 方程初始化、积分与匹配例程写；`IMPROV` 归一化和阻尼读取。 | 当前候选轨道和方程工作区，不等同于已提交的 `radial_wavefunctions`。 |
| [radial_quadrature_workspace](../../src/lib/relatom_base/radial_quadrature_workspace.f90)：`TA/TB/MTP` | `RINTI/SLATER/YZK/QUAD`、势和归一化等反复读写。 | 最广泛复用的积分临时区之一；仅将顶层积分返回值私有化不能隔离它。 |
| [atomic_calculation_state](../../src/lib/relatom_base/atomic_calculation_state.f90)：`DP/DQ` 与 `ACCY/NSCF/NSIC/NSOLV` 等 | `DEFCOR` 写修正；初始化设置控制参数；`IMPROV` 可能减少 `NSIC`。 | 常数、控制和临时数组混在同一模块；不能整模块按只读处理。 |
| [orbital_lagrange_multipliers](../../src/apps/mcdhf/common/orbital_lagrange_multipliers.f90)：`NEC/IECC/ECV` | `SETLAG` 建立/更新；约束项读取；SCF 收尾释放。 | 轨道对列表及乘子跨轨道调用复用，失败重试还可能重新计算。 |
| [scf_orbital_order](../../src/apps/mcdhf/common/scf_orbital_order.f90)、[fixed_orbital_flags](../../src/apps/mcdhf/common/fixed_orbital_flags.f90)、[scf_damping_factors](../../src/apps/mcdhf/common/scf_damping_factors.f90)、[scf_orthogonality_control](../../src/apps/mcdhf/common/scf_orthogonality_control.f90) | 输入及改善流程维护 `IORDER/LFIX/ODAMP/CDAMP/ORTHST`。 | 决定顺序、冻结、阻尼和正交化方式；需要与波函数提交时序一起保留。 |
| 自旋角系数、混合文件和日志的连接/位置 | `MATRIX/SETHAM/SETCOF` 等读写或复位自旋角系数；矩阵路径更新混合结果。 | 单元 30 及系数单元 31 以上、混合单元 25 等存在顺序位置；并行调用不能独立控制同一连接。 |

### 模块之外的持久状态

| 例程 | 已见状态 | 审计含义 |
| --- | --- | --- |
| `MATRIX`、`SETLAG`、`DEFCOR` | `FIRST` 等跨调用初始化标记。 | 初始化、重用和重置边界是进程/调用历史相关的，不天然属于独立求解器实例。 |
| `IMPROV` | `DATA` 初始化的 `IPR/ED1/FIRST` 等局部数据。 | 需要检查实际读写用途；局部变量并不都具有每次调用独立的存储。 |
| `YZK` | `SAVE` 的 `KCALC/RTTK/RTTKM/RTTK1/RTTKM1/RM`；`KCALC` 由 `DATA` 初始化。 | 首次使用某阶 k 时填充网格幂次缓存；即便之后只读，首次初始化也不能并发写同一实例。 |
| [DVDSON 求解控制模块](../../src/lib/davidson_eigensolver/davidson_solver_control.f90) | `SAVE` 声明及驱动/向量更新过程的持久工作状态。 | 不宜直接把整个 Davidson 调用作为可重入的 block 任务；应先审计或封装独立求解器状态。 |

以上为主要计算路径上已确认的状态，并非所有共享库 `SAVE/DATA` 的完整清单。
调试输出、错误恢复、内存扩容和回调同样需要纳入后续并发调用闭包。

## 6. 对后续 OpenMP 分析的直接含义

以下仅为候选边界和静态难度判断，没有实施或速度预测。

| 候选边界 | 困难程度及原因 | 前置条件 |
| --- | --- | --- |
| 固定轨道快照下的一批径向积分 | 中到高；数学输入可固定，但 `TA/TB/MTP`、延迟/积分工作区和 `YZK` 缓存隐式共享。 | 显式工作区或可靠的线程隔离；明确缓存初始化；先分离积分计算与 `EMT` 累加/文件读取。 |
| `SETHAM` 按积分标签分工 | 高，多个标签可散加到同一矩阵位置。 | 定义输出归并顺序，并控制线程局部累加的内存开销。 |
| `SPICMV2` 稀疏矩阵乘 | 中到高；直接并行 `ICOL` 循环时，`DMERGE` 对其他分量的散加产生竞争。 | 选用无冲突表示、局部累加归并或其他明确的同步方案；实际带宽和内存代价需测量。 |
| `SPICMV2` 按向量分工 | 相对清楚，但并行宽度可能不足。 | 不同向量列可分开写；需实测回调的 M，当前 `MANEIG` 设置 `MBLOCK=1`，不能假定每次都有很多向量。 |
| 独立对称性 block 的 CI | 高；当前矩阵指针、block 上下文、文件位置及 Davidson 持久状态共享。 | 独立矩阵/求解器上下文，加上有序输入输出；还需评估多个大矩阵并存的峰值内存。 |
| SCF 外层轨道改善循环 | 很高，涉及算法。 | 除全部工作区隔离外，还须处理轮内新旧轨道依赖、同 kappa 正交化、约束和失败重试；不能仅添加循环并行指令。 |

下一步应先对初始化、每轮 `SETLAG`、轨道改善、`SETHAM`、对角化及输出分段计时，
再决定是否深入积分或矩阵乘内核。没有计时证据时，不能把某个深层调用多的例程直接认定为主要热点。

后续验证至少应区分小 block 与 Davidson 路径、单/多根、多 block、冻结轨道、
阻尼与正交化、失败重试及续算；比较矩阵、能量、轨道、自洽量和迭代轨迹。
浮点累加顺序改变可能影响接近阈值时的停止轮次，因此只比较最终能量不足以确认迭代行为保持一致。
完整 EAL 验证应在定义路径复核后单独安排。

## 7. 与其他文档的关系

- [rangular 计算流程与共享状态](design-0017-rangular-flow-and-state.md)：角系数、稀疏结构的生成端。
- [已否决变体的移除](adr-0002-retire-strict-and-diagnostic-rmcdhf.md)：普通求解器不继承被否决分支的停止策略或比较时序。
- [单节点 MPI 诊断计划](../plans/plan-0003-rmcdhf-mpi-stall-diagnostics.md)：实际性能现象及待执行诊断，与本次静态流程梳理互补。
- [F2018 迁移计划](../archive/plan-0004-f2018-follow-up-validation.md)：标准符合性、接口与状态审计背景；串行正确性和线程安全需分别验证。

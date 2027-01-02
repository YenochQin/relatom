# Plan 0024 · 按程序与阶段管理内存和 I/O

<a id="plan-0024--relatom-统一自适应内存管理"></a>
<a id="plan-0024--按程序与阶段重设计内存和-io"></a>

**分窗 CSC 已投入生产，按阶段授权待实施。P0-2 后续测试暂缓。**
RelAtom 0.7.1 从 `28ca7ae` 开始核对[预算旁路](../reviews/evidence-0134-budget-comparison.md)。
[作业 209](../reviews/evidence-0138-cd-as6-j3-reuse.md)使用 `8043ec0` 加工作树改动及包内探针。
`8c72c72` 收录旁路、对象台账、行号借还和分窗复用。仍按原规则授权，保留 50% 预留与求解器默认 `report`。
旧全局 CSC 的外排、封池和多路归并已退出生产，不再列为实施任务。
[证据 0125](../reviews/evidence-0125-cd-as6-memory.md)及后续记录保留历史实验，索引见[第 8 节](#8-排序与归并改进计划)和[第 11 节](#11-生成排序与写入的分阶段改进计划)。

[设计 0048](../implemented/design-0048-adaptive-memory-management.md)定义当前设置和资源口径。
[Plan 0023-1](../archive/plan-0023-1-spin-angular-mcdhf-sparse-storage.md#closeout)负责分片协议、数值与 LBL 发布验收。
本计划负责同一协议下的节点与作业余量、应用工作集、容量选择和求解预检。
范围限 Linux 单节点，串行与 MPI 分开验收。本文件中的候选策略均未改变当前默认值。

[径向缓存 M1–M6](#radial-memory)为待实施的独立工作，依据 [0043 的 B3 验收](plan-0043-radial-kernels-and-reciprocals.md#stage-8-acceptance)和 [0038 的 A9 预算交接](plan-0038-ci-isotope-restart.md#radial-handoff)。先补计量，再分程序评审授权。保留现行 50% 预留、求解器默认 `report` 和用户上限。收缩组表额度、CI 共享对象额度和诊断台账均不直接授权径向私有数组。此项不启动 [0042 联合阶段 9](plan-0042-physical-constants.md#joint-sequence)，不改变原 P0–P3 的完成状态。

## 1. 本次决策和证据边界

| 优先级 | 当前任务 | 交付与完成条件 |
| --- | --- | --- |
| P0-1 已完成 | 清理旧全局 CSC 待办 | [第 8 节](#8-排序与归并改进计划)记录去向，[第 11 节](#11-生成排序与写入的分阶段改进计划)保留实验与否决依据 |
| P0-2 部分完成，后续测试暂缓 | [公共预算与业务决策解耦](#7-公共层只统一观测核算和安全约束) | 已核对 Cd AS6 最大单块的行号借还、窗口复用与采样残差。跨块、受限资源、未覆盖对象和完整数值验收待做 |
| P0-3 | [生成前选择窗宽和核实容量](#2-spin-angular-分窗容量与正式写入) | 全算能在写文件前作一致决策，复用不破坏父层约束，预测与实际峰值可对账 |
| P1-1 | [MCDHF 缓存与索引](#3-mcdhf-缓存与索引的实际收益) | 分开验证串行预读和 MPI 流式路径，测清完整工作集、受限回退与整轮净收益 |
| P1-2 | [Hamiltonian 和 Davidson](#4-矩阵装配与-davidson-按实际共存峰值预检) | 用实际分配和释放点校准峰值，在已知可行及不可行两侧验证预检 |
| P2-1 | [CI 存储分支](#5-ci-solver-先识别存储分支) | 真实规模、冷热重启和受限资源下核实候选可行性与总成本 |
| P2-2 | [同位素和双正交变换](#6-isotope-和-biorthtransform-各自的共享边界) | 分别验证现有试验开关、物理结果和默认切换条件 |
| P3 | [迁移与关闭](#9-实施顺序与回退) | 按程序独立接受、保留原方案或否决，按[第 10 节](#10-判定方法)记录理由 |

### 已经取得的结果

- `9bea241` 接入[旧布局的混合封池和内存观测](../reviews/evidence-0126-angular-memory-redesign.md)。作业 175 消除了封池追加写入和中间物化，
  但第 3、4 块遍历仍外排 551.24 GiB。该结果解释了为什么后来改换布局。
- `a341cc5` 引入分窗 CSC。`274d73c` 移除旧全局 CSC 的生产读写与排序流，确立默认窗宽、势索引及 MPI LBL。
  旧 `order_kind=1` 分片不能作为当前输入或父层，首次迁移需用配套程序全算。
- `d453522` 接入串行完整预读与按实际覆盖轨道数估算位图。`633480a` 补录旧作业 176 的恢复证据，
  `28ca7ae` 更新启动版本信息。不能把补录日期或版本横幅当成算法生效时间。
- [作业 177](../reviews/evidence-0131-angular-windowed-csc.md#8-作业-177-完整回传)的 Cd AS6 在 48 rank 下生成用时
  4,649.218 s，正式分片约 747.90 GiB，无临时外排和归并。MCDHF 用时 6,468.822 s，34 轮双收敛。
  相对[175 生成与 176 恢复求解](../reviews/evidence-0131-angular-windowed-csc.md#77-作业-177-的程序用时与分片长度)的合计用时缩短 52.60%，该参照由两次作业组成。
- [作业 179](../reviews/evidence-0131-angular-windowed-csc.md#11-作业-179-复用作业-177-分片的-scf-结果)复用 177 分片，
  SCF 用时 4,169.691 s，相对 177 的 6,468.822 s 缩短 35.54%。与 177 的收敛轮数、迭代输出及最终 `.mix`、`.wfn` 摘要一致。
  179 没有重新生成角系数。不能把 177 生成与 179 求解相加，宣称测得当前构建的端到端墙钟。

### 计划边界

[Plan 0023-1 第 9.2 节](../archive/plan-0023-1-spin-angular-mcdhf-sparse-storage.md#92-不重复实施的工作)已接受上述大样本性能证据。
不要求为关闭旧布局重跑 Zn AS5 完整 SCF 或补做三对旧版时间对照。新试验必须回答一个尚未解决的资源问题。
GNU 告警覆盖、[作业 214 的 AS3 两路完整求解](../reviews/evidence-0132-angular-storage-closeout.md#job-214)及调度器恢复验收均已记录在归档的
[协议验收清单](../archive/plan-0023-1-spin-angular-mcdhf-sparse-storage.md#linux-checks)。
[旧堆排序位差裁决](../archive/plan-0023-1-spin-angular-mcdhf-sparse-storage.md#order-review)已否决旧序迁移，保留现行规范序。
本计划引用这些结果，不另建平行清单，不将中断结果视作验收通过。

<a id="2-spin-angular-从一条贡献追到正式分片"></a>

## 2. spin-angular 分窗容量与正式写入

<a id="当前执行顺序决定了优化能发生在哪里"></a>

**现行时序。** `selected_order()` 返回 `order_kind=100+k`，未设置 `RELATOM_ANGULAR_WINDOW_POWER` 时取 `k=20`，
显式值限 1–23。目前不能自动选窗。

- [MPI 主程序](../../src/apps/spin-angular/mpi/rangular_mpi_main.f90)启动时读取排序策略。选择 LBL 复用后，
  [open_parent](../../src/apps/spin-angular/mpi/angular_parent_input.f90)先比较父层 `h%order_kind` 与 `selected_order()`。
  随后 [open_mcp_outputs_mpi](../../src/apps/spin-angular/mpi/open_mcp_outputs_mpi.f90)读取并广播相互作用选项，
  调用[写者](../../src/apps/spin-angular/common/angular_output.f90)再次取窗宽并创建 `.part`，之后才核对各 rank 的窗宽。
- [串行主程序](../../src/apps/spin-angular/serial/rangular_main.f90)通过 [open_mcp_outputs](../../src/apps/spin-angular/serial/open_mcp_outputs.f90)
  读取相互作用选项并打开输出，直到[块计算](../../src/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90)才调用 `read_sort_policy()`。
- 两条路径都在打开输出后的块循环中分配、载入本块 CSF。[MPI 块计算](../../src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90)
  由 `plan_sort_budget` 取得本块额度，串行由 `channel_capacity` 核算。两者均用 `limits%applied` 调用 `tiles%start`。

**P0-3 拟议决策点。** 在 `read_calculation_options` 完成后、`output%open` 之前选择或核验文件级窗宽。
此时须已确定 `diagonal_only`、`use_first_order_restriction`、`active_csf_cutoffs` 及最大多极秩。
串行将排序策略提前读取并沿用到块循环。MPI 复用时，`open_parent` 可先验证父层并保留其窗宽约束。
完成选项广播后，核对各 rank 的窗宽设置状态和值是否一致，再做容量预检。将统一的 `order_kind` 传给写者，避免再次取默认值。

### 先对齐授权和实际数组

[排序预算](../../src/apps/spin-angular/common/angular_sort_budget.f90)和[MPI 协调](../../src/apps/spin-angular/mpi/angular_sort_budget_mpi.f90)
仍用 `slot_bytes` 做最低申请和诊断折算，`channel_capacity` 不能表示一窗能放下的贡献数。
`block_workspace(columns)` 的行号与列末端估算还使用 `batch_capacity`（[编译期默认值 4096](../../src/apps/spin-angular/common/CMakeLists.txt)），
并计入段编码和输出工作区。MPI 将其与非空列 rank 的最低申请一起计入 `mandatory`，串行 `auto/fixed` 从观测额度中扣除它。
须将这两部分分别与实际数组对账，避免漏计或重复扣减。

- [ ] **从打开输出前的快照推算各块余量。** 对块 `b`，按占据数、亚壳层量子码和角耦合码三组 int8 数组预扣
  `C_b = csf_counts_by_block(b) × (4 × max_orbitals + csf_angular_code_count)` 字节。
  按[编译期参数](../../src/lib/relatom_base/cal_constants.f90)做受检运算，默认每个 CSF 为 637 B。
  串行计一份私有数组。[MPI 共享窗口](../../src/lib/mpi/mpi_shared_csf_descriptors.f90)在共享域只计一份实物，沿拥有者所在 cgroup 逐级核算，
  每个 rank 的地址空间计完整映射。逐块从相应 `H_s` 扣除尚未计入的 `C_b` 后再模拟原预留和块授权，不累加互斥块。
  用 `before_csf`、`loaded_csf` 与块内实授量核对预测。块内重新采样后不再扣除已反映在快照中的描述符。

[分窗写者](../../src/apps/spin-angular/common/angular_window_writer.f90)按本地稀疏位置切窗。
同一位置可能有多条贡献，块字典还会跨窗增长。以下复核 `reserve(extra)` 在各次调用时的字节口径。

```
窗内检查值 = 4W + 12D + 20A + 20S + 4Q + K + extra
W = 本块实际预留的行号容量，受 2^k 与本地列数乘块 CSF 数共同限制
D = 已分配的块字典容量，A = 已分配的贡献输入容量
S = 排序缓冲容量，Q = 目录字容量，K = 位置编码缓冲字节数
extra = 新申请及上述各项未含的同时存活临时量
```

- [ ] 在同一 rank、块、窗口序号下记录有效位置、贡献数、不同键数、扩容前后容量与限制来源。
  分开核实输入增长时的新旧数组、稳定排序副本、字典合并、窗目录、位置编码和结束时的标签数组。
  比较同时存活量，不能把互斥峰值相加，也不能把上述检查值当成完整 RSS。
- [ ] 将块外工作区、共享 CSF、运行库和[父层导入](../../src/apps/spin-angular/common/angular_window_prefix.f90)的
  列末端、slot 映射、段解码及未满尾窗列入同一时间轴。用[对象快照](../../src/diagnostics/apps/spin-angular/common/angular_lifetime.f90)
  对齐块间残留。已释放对象、分配器留存、文件缓存和应用可复用容量分别记录。
- [ ] 用[证据 0132](../reviews/evidence-0132-angular-storage-closeout.md#builds)中单窗要求 1,316,920 B、
  仅获 1,146,880 B 的缺测回退作为反例。该记录来自非 Linux 环境，只复现容量边界，不推断 Linux 性能。

### 窗宽选择与失败语义

1. **先做旁路预测。** 只使用打开输出前可取得的输入信息、布局、可见限制和可核实的历史统计。
   单独检验“位置数相同但贡献密度不同”和“字典继续增长而窗内贡献变少”两类反例。
   对同一基组和布局，记录每个候选的预测范围、最紧块与 rank、信息缺口和置信依据。
   用完成后的逐窗数据核对误差。禁止用已完成的贡献数冒充启动时已知量；若需预扫描，单列额外时间和读取量。
2. **再检验全算选窗。** 显式窗宽与用户上限优先，二者冲突时报告具体缺口。对未显式指定的全算，比较默认 `k=20`、`k=21` 和受限节点的小窗候选。
   依据所有块与 rank 的峰值风险以及下游扫描代价选定一个文件级 `k`。无本地列的 rank 参加共同决策。
   较小窗可能增加目录、段数和重复处理，不能只按最大可容纳窗宽选择。
3. **复用服从父层。** MPI 全相互作用选 `y` 时，保留[父层分片一致性](../../src/lib/mpi/mpi_mcp_calculation_input.f90)、
   进程与列布局、段容量、相互作用和 V3 相邻层校验。将 `open_parent` 中与默认值的直接比较改为核对显式要求。
   未设置窗宽时继承已验证的父层 `order_kind`，显式指定时必须匹配。随后按子层各块及父层导入峰值核验该窗宽。
   以首层全算选出 `k=18` 为例。容量足够时，下一层未设置或显式设为 18 均应复用。显式设为 20 或任一 rank 容量不足时，
   在创建 `.part` 前一致拒绝，报告冲突或缺口及从起始层全算的条件。不得自行缩窗或改选全算。串行仍全算。
4. **保留运行时检查。** 候选估计不能保证每窗都放得下。预测失准时先保证原有容量检查、统一失败和未发布代次保护，
   报告所需量、实授量与可选的重建路径。首轮不做自动重算。真实块跨度未验证前保持原默认。

### 正式写入的性能验收

- [ ] 用第 4 块分解正式写入长尾。按[现有计时边界](../reviews/evidence-0131-angular-windowed-csc.md#103-生成端计时边界)
  对齐 `window_sort`、`window_dictionary`、`window_preflight`、`window_pack`、`window_append` 及发布同步。
  `window_write_calls` 包含在追加耗时内，缓冲排空还可能覆盖前一窗。不要将嵌套计时相加或把调用返回当作设备写回完成。
- [ ] 对齐进程 CPU 时间增量、主线程等待、Dirty、Writeback、同域内存事件、I/O PSI 和设备完成量。
  按[存储检查](../../src/apps/spin-angular/common/angular_storage_check.f90)核实新旧代共存空间，区分首次全算和 LBL。
  若瓶颈转到字典或同步，按实际占比调整研究顺序。旧临时流的后端成绩不能替代此项。
- [ ] 输出逐候选的峰值误差、成功与失败原因、正式字节、生成至发布墙钟及配套读者的完整成本。
  同窗宽同代次逐字节比较，跨窗宽按第 10 节的解码与数值规则比较。

<a id="3-mcdhf-先算一次缓存命中的价值"></a>

## 3. MCDHF 缓存与索引的实际收益

### SCF 缓存与安全预留的配对标定

**P1-1 从读者的实际驻留方式开始。** [串行入口](../../src/apps/mcdhf/serial/rmcdhf_main.f90)核对基组后
[完整预读](../../src/lib/core/angular_reader.f90)，随后关闭角系数文件。MPI 保留当前块的行号、列末端和字典，
按窗、按段读取载荷。`block` 密度随当前窗计算，`direct` 按贡献计算。不能再用旧全局 CSC 整块密度公式决定当前容量。

| 路径 | 当前边界 | 要验证的取舍 |
| --- | --- | --- |
| 串行预读 | 预读分配失败会退出。若 `cache_budget < needs%table`，跳过建表，从常驻数据按需回放。额度足够时才尝试分配完整组表，分配失败则退出 | 分开核实常驻数据、组表和索引。比较首次装入、常驻峰值与回放代价，再评估提前拒绝或流式后备 |
| MPI 流式 | [读取器模型](../../src/apps/mcdhf/common/angular_reader_memory.f90)计入结构、字典、段解码、窗内工作区和已有数组 | 不把文件载荷当作同时驻留量。完整组表放不下时核实按需文件回放成本 |
| 收缩周期 | [组表](../../src/apps/mcdhf/common/angular_contractions.f90)按混合状态和轨道覆盖复用。常规 EOL 更新混合后失效，EAL 可跨轮保留 | 一次迭代、一次建表、一次回放分别计数，冻结伙伴改变覆盖时核实重建 |
| 势系数索引 | [索引](../../src/apps/mcdhf/common/potential_group_index.f90)默认 `both`，查找表与位图允许各自回退 | 先保完整组表，再比较索引收益，不能按命中次数直接推断提速 |

- [ ] **先补串行预读的旁路观测。** 目前 `preload()` 前没有预算预检，随后 [plan_serial_cache](../../src/apps/mcdhf/common/contraction_budget.f90)
  的 `resident` 分支直接应用额度，跳过 `observed_room`。在基组核验后、预读分配前接入第 7 节旁路，先不改变拒绝条件。
  用文件头和块目录估算列末端、行号、块字典及每条贡献 12 B 的常驻载荷。
  [逐窗组索引与长度](../../src/lib/core/angular_window_storage.f90)另需 `8 × Σ窗口组数` 字节，同一键可跨窗重复，
  不能用块字典的 `group_count` 代替。每块可先用 `min(贡献数, 窗口数 × 块字典键数)` 作为组数上界。
  若为精确计数预扫窗头，单列读量和耗时。
  预读后对照 `resident_bytes`，另核对窗表、解码临时区和已装入块的共存峰值。
- [ ] 验证串行内存回放的三种触发条件。将 `RELATOM_CONTRACTION_MIB` 设为零或不足以容纳完整表的正值，
  或在 `fixed` 下不设该变量且表大于默认 64 MiB。另测额度恰好够时成功建表、额度足够但分配失败时退出，区分预读失败与建表失败。
- [ ] 固定同代分片、求解器、初猜、轨道覆盖与布局，分开比较 `scan / lookup / bitmap / both`，
  再固定索引比较 `block / direct` 与显式零额度。分别覆盖完整表、只能保表、部分索引可用和必须回放。
  对照设置为 `RELATOM_POTENTIAL_INDEX`、`RELATOM_DENSITY_MODE` 和 `RELATOM_CONTRACTION_MIB`，每次只改变一项。
  时间对照采用相同诊断等级，详细计数单独采集。作业 179 支持当次负载的组合选择，尚未分离两项收益。
- [ ] 对照[收缩预算](../../src/apps/mcdhf/common/contraction_budget.f90)与实际分配。
  串行按实际覆盖轨道估计，MPI 在请求前估计，需检查变分轨道与约束伙伴差异。
  按周期记录结构与载荷读取、解码、密度求值、查找和过滤、建表及复用、缺页、回退原因与下轮矩阵重读。
  将文件页缓存作为可能有益的竞争者，不能静态加回全部 `active_file`。
- [ ] 先回放每种选择的净收益，只有在受限和充足两端都能解释结果时才评审下一周期的自适应决策。
  要求逐组收缩、势、乘子及完整 SCF 结果通过。若只省局部 CPU 却拖慢整轮，保留现行策略。

## 4. 矩阵装配与 Davidson 按实际共存峰值预检

**P1-2 先对账再决定拒绝。** [MCDHF 块预检](../../src/apps/mcdhf/common/mcdhf_solver_memory.f90)、
[求解工作区](../../src/lib/core/solver_memory.f90)及 [MPI 预检](../../src/lib/mpi/mpi_solver_memory.f90)
已有尺寸模型和诊断。默认求解器策略为 `report`，非法尺寸始终拒绝。显式 `auto` 或 `fixed` 才会按已知估算缺口提前拒绝。
全局设置 `auto` 可能同时改变求解预检，不能用它单独隔离缓存试验。

- [x] 作业 203 与 209 单独运行 Cd AS6 原第 4 块，已核对[矩阵装配、实际读取和屏障等待](../reviews/evidence-0138-cd-as6-j3-reuse.md#墙钟读盘与归因)。
- [ ] 在多块切换时复核[矩阵装配](../../src/apps/mcdhf/mpi/solve_hamiltonian_blocks_mpi.f90)，
  分开核对读取器替换、段及目录解码、列索引释放和能移归约。
- [ ] 再复核第 3 块 [Davidson](../../src/lib/mpi/mpi_davidson.f90) 的乘法、正交化、扩展向量和集合通信。
  复用 [davidson_workspace_size](../../src/lib/core/solver_dimensions.f90) 的实际实参，区分完整根区间、占位根、诊断副本、
  根进程完整子空间与工作进程工作区。预检、首次触页和释放分别对齐。
- [ ] 对直接解、单 CSF、冷热初猜、非连续选根、诊断开关及重启，分别给出装配、初猜、迭代和结果写出的最大共存量。
  [串行](../../src/apps/mcdhf/serial/solve_hamiltonian_blocks.f90)和 MPI 分别测恰好够、少 1 B、单工作 rank 受限与共享映射。
  先并列报告旧判据、候选判据和实际结果。存在未解释低估时不自动放行或默认启用强制拒绝。

## 5. CI-solver 先识别存储分支

**P2-1 已有旁路模型，尚未授权自动选路。** [存储判定](../../src/apps/ci-solver/common/ci_storage_plan.f90)统一了分支入口。
[串行](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90)在迭代范围比较存储字数，
[MPI](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90)先看最重 rank 的条目限制，再比较稀疏与局部打包矩阵。
`fits_recorded_share` 只表示候选与原预检记录的本地额度关系，不能证明重新协调后一定可行或不可行。

P2-1 先覆盖现行 `.restart` 格式。[Plan 0038](plan-0038-ci-isotope-restart.md#radial-handoff)负责跨同位素复用与 A9 工作区，
按本计划的阶段共存口径补计每 rank 的组缓冲、超长行和目录，并按挂载点核算替换期间源分片与目标 `.part` 的同时占盘峰值。

- [ ] 固定矩阵、根和初猜，用真实输入分别核对直接、稀疏、MPI 打包、磁盘、部分恢复与完整恢复。
  分开计[装配](../../src/apps/ci-solver/mpi/solve_hamiltonian_blocks.f90)、重启流建立与定位、初猜和后续矩阵乘法。
  [磁盘分支](../../src/apps/ci-solver/common/rci_disk_product.f90)一行服务同批多个右端，读量按实际批次核算。
- [ ] 对每条可行路径记录峰值、空间和文件数、每批读校验、计算、归约与整次求解时间。
  用[已有夹具和逐位对照](../reviews/evidence-0127-ci-isotope-biorth-memory.md#2-ci-的选路和磁盘批次)检查边界。
  只有所有 rank 同意、重启兼容、数值通过且确有总成本收益，才另评自动切换。否则保留原选路。

## 6. isotope 和 biorthtransform 各自的共享边界

**P2-2 先验收现有试验路径。** [证据 0127](../reviews/evidence-0127-ci-isotope-biorth-memory.md)记录两套构建各 48 项检查，
属于例程级证据。两项开关都默认 `legacy`，试验要求对应程序的有效策略为 `auto`，无需全局显式设置。

### isotope 的固定归约组与可选索引

- [ ] 同输入对照 `RELATOM_ISOTOPE_INDEX_BUDGET=legacy|shared`。保持 [384 个固定组](../../src/apps/isotope/common/isotope_fixed_groups.f90)
  及[收集次序](../../src/apps/isotope/mpi/isotope_group_collectives.f90)。分别测根独写、缓存全命中、部分命中、无索引、D1、D2。
- [ ] [共享路径](../../src/apps/isotope/mpi/isotope_direct_rows.f90)已分开核实根构造和发布，重采样后不重复申请已驻留构造量。
  核对一份共享实物、各地址空间完整映射和每 rank 私有堆。显式零仍关闭索引，不足时全体回到原遍历。
  按物理能级比较 NMS、SMS、场移和密度，报告构造、访问与收集总成本。[Plan 0025](plan-0025-isotope-mpi-direct-calculation.md)负责算符和筛选契约。

### biorthtransform 的分组暂存与计数排序

- [ ] 同输入对照 `RELATOM_BIORTH_BUDGET=legacy|coordinated`。[协调入口](../../src/apps/biorthtransform/mpi/biorthogonal_budget_mpi.f90)
  已在命中者进入归约前核实重建需求。初态和末态分别测全命中、混合命中与全重建。禁止在只有重建者经过的循环里增加全体通信。
- [ ] 以真实长尾 κ 组核对[暂存释放](../../src/apps/biorthtransform/common/biorthogonal_staging.f90)、
  [计数排序](../../src/apps/biorthtransform/common/sort_biorthogonal_mcp.f90)的标签跨度、稳定排列与权重写窗。
  汇总同时占盘与最慢 rank，核对变换后系数。收益不足或只能把等待移到归约时不切换默认。

## 7. 公共层只统一观测、核算和安全约束

### 为什么放弃统一 50%

**P0-2 先暴露差异，再改变策略。** [公共计算](../../src/lib/core/memory_budget.f90)仍先取 `floor(H/2)` 再扣承诺和必需量。
[本地检查](../../src/lib/core/memory_settings.f90)也减半，SLURM 兜底另有配额折算。
[MPI](../../src/lib/mpi/mpi_memory_budget.f90)按作用域分别核算并报告主机预留。
例如同域余量 300 GiB、必需新增 200 GiB、无未兑现承诺时，旧公式产生 50 GiB 的预留缺口。
这不证明物理空间不足，也不能保证后续分配必然成功。不得直接删掉所有除以二的表达式。

| 责任 | 保留 | 待交付 |
| --- | --- | --- |
| [资源观测](../../src/lib/core/memory_snapshot.f90) | 主机、cgroup 祖先、SLURM、进程地址空间、时间和缺测来源 | 原始观测、可回收估计与可信范围分别输出。不能把 PSS 合计当成同作业完整用量 |
| 核算与协调 | 受检整数、用户上限、共享对象一次计费、私有映射、共同安全点、一致失败 | 统一串行和 MPI 的缺口分类。只对可分割的弹性需求考虑注水，不能把完整组表或共享索引当作任意字节可用 |
| 应用阶段 | 最低可执行路径、数值契约和回退语义 | 分别给出实际共存对象、可选路径、预期少做的工作及回退成本。公共层不替程序决定缓存或矩阵分支 |

### 每 rank 分配台账

[公共对照与各程序申报边界](../implemented/design-0048-adaptive-memory-management.md#budget-comparison)已接入
`detail`。[作业 176 的离线核对](../reviews/evidence-0134-budget-comparison.md)复现 140 次原预检。
第 4 块沿用当时的需求，即使去掉全部预留仍有估算缺口。换用当时的分阶段估算，保留 50% 即可覆盖申报量。
该反例说明要单独验证需求模型。现行分窗构建的 U 和误拒率仍未知。

- [x] 将[生成边界快照](../../src/diagnostics/apps/spin-angular/common/angular_lifetime.f90)、读者、组表和矩阵的主要数组接入
  [逐 rank 对象台账](../implemented/design-0048-adaptive-memory-management.md#rank-ledger)。
  [证据 0135](../reviews/evidence-0135-rank-memory-ledger.md)核对了合成输入的共存峰值、扩容重叠、所有权转移、
  失败回滚、空列和待写入承诺。原授权和求解器拒绝条件不变。
- [x] [作业 189](../reviews/evidence-0136-cd-as6-j3-ledger.md)核对 Cd AS6 的 3⁺ 单块。48 个 rank 的窗内计费吻合，
  144 次求解和 96 次建表的登记增量均未超过模型。外部采样已经是字节，须用修正后的分析结果。
  58 次求解的 PSS 增量超过模型，集中于初始化和第一轮。作业只跑两轮到上限，保留原授权。
- [x] [作业 203](../reviews/evidence-0137-cd-as6-j3-pages.md)按 189 的 11 个工作 rank 复核。首次热启动正残差未复现。
  释放前后匿名驻留无净降幅，复制前后源行号均驻留，目标数组首次写入解释了该区间的匿名增量。
  复制时的额外轻微缺页也见于其他工作 rank，不能据此反推 189 换入过行号页。
- [x] [作业 209 对照 203](../reviews/evidence-0138-cd-as6-j3-reuse.md)验证行号借还和分窗复用。
  SCF 登记峰值下降 32.381 GiB，终态 `.mix`、`.wfn` 逐字节一致。窗口工作区分配减少 96.25%，
  生成阶段节点登记峰值增加 3.146 GiB。两次均有 47 个工作 rank 在初始化时采样 PSS 增量超过模型。
  装配读盘量也发生变化，保留实际用时与直接复制耗时的区别。
- [x] [数值数组首次写入](../reviews/evidence-0139-hamiltonian-first-write.md)已按申请、清零、装配和释放分段核对。
  作业 209 三次清零共 50,931,400 次轻微缺页。跨轮保留的离线估算会让收缩组表存活期间的登记峰值
  从 35.845 增至 100.608 GiB。暂缓复用与初始化试验，保留每块申请、清零和释放。
- [ ] 保留 189 起点差异的原因待查。若重现建表期间匿名驻留骤降，同步核对源数组页状态、交换及 NUMA 计数。
  在大小交替和空块上对齐首次触页与最后使用点。补齐未登记的临时数组，
  分开核对存活容量、可证明的复用、分配器留存和文件缓存。核实哪些旧承诺仍未反映到同域快照。
- [x] 在同一作用域和快照上对照现行判定与以下旁路模型，首个候选 `p` 采用原申报必需量，U 未标定时仅报告缺口下界。所有量使用字节。

```
Δ_s(p) = max_t Σ 在时刻 t 共存、尚未计入快照或旧承诺的新增对象
缺口_s(p) = max(0, pending_s + Δ_s(p) + U_s(p) − H_s)
```

  `H_s` 为同一范围的余量及来源。`pending_s` 只含旧授权中尚未反映在快照、仍需兑现的部分。
  `U_s` 为模型未覆盖的库开销和边界间波动。缺少样本时标为未标定，不填零。地址空间核对映射，
  物理风险核对同时驻留。只有证明寿命互斥时才取最大值，其余按可能共存计。用户总上限另含已在用的受限对象。

### 安全预留的分阶段标定

1. [ ] 按[当前约束](../implemented/design-0048-adaptive-memory-management.md#32-预算算法)重放已知零、缺测、无限、读失败、
   父子组、多个共享域、无同域作业用量、空列、根和工作 rank 单点不足。较小子组的份额不能跨组转借。
   保留无可靠 SLURM 用量时的保守兜底和显式零。区分硬缺口、仅估算不足、未观测和实际分配失败。
2. [ ] 分别测分窗增长与写入、串行预读、MPI 组表与索引、矩阵装配和求解的模型残差。
   例如 `H=300 GiB`、`pending=0`、必需新增 200 GiB，旧规则报告 50 GiB 的预留缺口，实际硬限制尚未证明不足。
   只有在其他约束也通过且未覆盖开销已评估时，才讨论候选路径能否放行。
   固定 50% 和 `max(固定底线, 阶段比例×H)` 只作对照。对未参与标定的块、其他规模和受限节点复核。
   进程与系统[压力时间](https://docs.kernel.org/accounting/psi.html)、[脏页阈值](https://docs.kernel.org/admin-guide/sysctl/vm.html#dirty-ratio)
   和[写回作用域](https://docs.kernel.org/admin-guide/cgroup-v2.html#writeback)分别解释，脏页和缓存不重复扣减或加回。
3. [ ] 交付逐项差异表，列出原判定、候选判定、实际峰值、误拒、低估和回退原因。
   旁路不得改变业务分配、求解器拒绝或归约顺序。已知硬缺口放行、未解释低估、OOM 或数值变化均阻止默认切换。

<a id="8-排序与归并改进计划"></a>
<a id="区分历史版本"></a>
<a id="遍历期写回与封池的分界"></a>
<a id="i7-rank-内共享排序预算"></a>
<a id="i8-归并阶段重新分配内存"></a>
<a id="i9-自适应多路归并"></a>
<a id="i11-按实际通道需求分配排序内存"></a>
<a id="子帧游标的实施边界"></a>
<a id="路数成本和退出条件"></a>
<a id="规范序回退和发布"></a>

## 8. 旧排序与归并任务的处理决定

以下条目关闭或退出生产范围，均不再排期。历史“已实施”只指表中对应版本。
复核旧结果时使用当时的生成器和读者，不把当前 `fixed` 或 `report` 当作旧引擎的复现方式。

| 历史条目 | 证据与结论 | 当前去向 |
| --- | --- | --- |
| 原全局 CSC 与页池前基线 | [早期 Cd 验收](../reviews/evidence-0057-cd-i-angular-memory.md)、[168–171](../reviews/evidence-0125-cd-as6-memory.md#7-cd-i-as6-外排与写回证据)、[历史版本](../reviews/evidence-0125-cd-as6-memory.md#10-spin-angular-历史版本对照) | 保留旧序位差、失败和空间口径。旧堆排序不能作为当前稳定序基准 |
| I7 固定页与最大通道排空、I11 受控子批与变帧目录 | [页池合成回归](../reviews/evidence-0125-cd-as6-memory.md#i7-页池与-i11-受控子批回归)、[作业 174](../reviews/evidence-0125-cd-as6-memory.md#作业-174-正式页池的阶段复核) | 不再优化页池、128 MiB 子批或旧帧目录。仅将跨块驻留问题迁移到现有输入数组和字典 |
| I8 封池授权、I9 子帧及多路直出 | [子帧](../reviews/evidence-0125-cd-as6-memory.md#i9-两路子帧归并回归)、[多路](../reviews/evidence-0125-cd-as6-memory.md#i8-授权与-i9-多路直出回归)、[尾部反例](../reviews/evidence-0125-cd-as6-memory.md#第-3-块尾部保留的可行性反例) | 不再安排提前封池、驻留尾部与磁盘混合归并或归并路数选择 |
| 第二轮 `release / hybrid` | [封池对照](../reviews/evidence-0126-angular-memory-redesign.md#1-spin-angular-封池对照)、[作业 175](../reviews/evidence-0129-cd-as6-hybrid-replay.md) | 曾消除封池追加写和中间物化，未消除遍历外排。旧 `RELATOM_ANGULAR_SEAL` 不再是生产选项 |

[作业 170、171](../reviews/evidence-0125-cd-as6-memory.md#92-作业-170-和-171-的分阶段证据)和
[第 3 块现场截面](../reviews/evidence-0126-angular-memory-redesign.md#cd-as6-第-3-块遍历期现场截面)解释旧版等待。
[作业 174 第 3 块](../reviews/evidence-0125-cd-as6-memory.md#块边界与实际去向)遍历写 186.33 GiB，封池另写 157.21 GiB，240 个外排实例直接归并。
保留全部尾部再整通道排序的回放在 48 个 rank 的 V(1) 均超额。
175 第 3、4 块 4,411 个满帧共 551.24 GiB，[连续容量下界](../reviews/evidence-0129-cd-as6-hybrid-replay.md#遍历外排的容量下界)
为 543.25 GiB。[满批时延](../reviews/evidence-0129-cd-as6-hybrid-replay.md#满批耗时的突增)包含拼接、排序和写入。
这些数字不能作为当前正式分窗的峰值、预计写入量或验收目标。

<a id="实施顺序"></a>

## 9. 实施顺序与回退

1. **P0-2，建立旁路记录。** 先交付公共约束差异表和每个业务对象的责任清单。沿用现有采样器和同域协调器。
   用同一输入比较原授权与旁路输出，确认仅开诊断不改变分支、发布状态或数值。
2. **P0-3，先核实可行性，再选择窗宽。** 固定原预留验证窗宽模型。另固定窗宽回放候选预留。
   两项分别成立后再组合。优先复核[作业 177 第 4 块](../reviews/evidence-0131-angular-windowed-csc.md#82-生成阶段与第-4-块写入延迟)
   的 8,317 个窗。排序和写入计时中位数 0.129 s、P95 为 16.76 s，最慢 37.41 s。这一合计不能直接归因于磁盘。
3. **P1，固定读者输入。** 先在同一代分片上测缓存和索引，再测装配与 Davidson。分别评估预读的峰值与生命周期。
   不同时改变窗宽、缓存、预留、数学库与求解选项。保留显式零、报告模式和原生产路径。
4. **P2，按应用独立评审。** CI 继续旁路比较，性质和变换先用现有显式开关。缺少真实验收时维持原默认，
   不由 Cd AS6 结果推断其他程序也适用。验证后才提取共同的资源接口。
5. **P3，形成决定。** 每项给出已验收、否决或有理由的不适用结论，列出适用规模、环境、已知失败和回退办法。
   对保留原方案或否决的项目注明重启条件。同步设计 0048、程序指南和诊断说明后再决定归档。

一次只让一个程序的一个阶段进入候选路径。新试验若需单独控制程序或阶段，先定义与全局策略、用户上限的优先级
及跨 rank 一致性检查。未实施的开关不列为可用配置。
在提交正式输出前，只有能回到已核实边界才允许重试。
部分写出后无法证明可回滚时，废弃本代次并按 Plan 0023-1 从失败层重建。
配置不兼容、内存不足或输入损坏必须可区分，不可修改 CSF、物理模型、轨道、根区间、筛选阈值、归约次序或收敛容差来通过测试。

<a id="radial-memory"></a>
### 9.1 径向缓存 M1–M6 的实施顺序与验收

**2027-01-02 · 规划，尚未实施。** 本节统一顺序、预算及放行条件。[0043](plan-0043-radial-kernels-and-reciprocals.md#radial-policy)定义工作集、数值和性能验收，[0038](plan-0038-ci-isotope-restart.md#radial-handoff)定义已有承诺、命中及复用边界。M1 → M2 → M3 → M4 → M5 → M6 依次评审，上一项须有通过或明确维持旧路径的记录。M2 的预算交接未通过时，M3、M4 不得启动动态授权。每次只变一个因素。M 编号不对应联合阶段号，候选可独立准备，默认策略变更仍按 [S4 生产准入](plan-0043-radial-kernels-and-reciprocals.md#production)逐项批准。

| 阶段 | 实施与依赖 | 通过条件与未通过时的处理 |
| --- | --- | --- |
| M1 只观测 | 将 CI 正逆幂、Bessel 扩展区及 SCF 两列接入[逐 rank 台账](../implemented/design-0048-adaptive-memory-management.md#rank-ledger)。沿用 B3 固定上限，另用已有实验构建覆盖非零分配 | 对照关、开诊断时的旧授权、实际分支、数值和发布结果，均不得变化。按实际数组复算字节，覆盖失败、部分容量、重建及提前退出。释放后活动载荷和未兑现承诺均归零，保留峰值。缺项只补观测 |
| M2 CI 共存模型 | M1 后接收 A9 交接。在安装积分表后、分配临时缓存前计算预表、装配、求解各阶段峰值。先旁路输出候选容量，不改变存储分支 | 串行及 MPI 逐项重放冷算、单组命中、全命中、共享关闭、部分及完整恢复。逐域核算能对回各 rank 申请和实际释放。无重复扣款、超额承诺或跨域转借。不能对账则维持原固定容量 |
| M3 Bessel 自动选择 | M2 通过后先固定 B3 幂表规则。申请完整所需扩展区，任何 rank 额度不足或分配失败都回到原四槽 | 按 [0043 的 M3 条件](plan-0043-radial-kernels-and-reciprocals.md#radial-ci)通过容量、位型和端到端对照后，建议将自动选择作为默认。无可靠余量或收益未证实时默认仍关，部分容量仅用于实验 |
| M4 正逆幂按需授权 | 固定 M3 已选策略，替换每 rank 固定 128 KiB 的生产容量决策，按安全阶界和实际整列计费。保留零列现场计算 | 覆盖整对列、末尾单列、无表和失败。全部与同布局 B3 位型一致。比较幂表挤出完整 Bessel 时的候选组合，不能仅凭分配顺序决定优劣。未通过则维持原幂表策略 |
| M5 SCF 按需接入 | 复用 M1 公共核算，按 [0043 的 M5 条件](plan-0043-radial-kernels-and-reciprocals.md#radial-scf)独立验证 SCF 存活期和共同准备点，默认仍关 | 无需求跳过，有需求时覆盖两列、单列、无表和换代。不得挤出完整组表、使索引降级或改变求解路径。与原式逐位一致且无提前退出泄漏，否则关闭 |
| M6 默认策略与交付 | 汇总 M1–M5，分别决定各程序的默认值。按实际同时启用的组合重测，并同步 Design 0048、程序指南及诊断说明 | 对照每项实际收益、回退、节点峰值和同版恢复，逐项注明采用、暂缓及重启条件。SCF 若只有局部收益仍默认关。未获批准不增加配置、不修改预留或求解器默认值 |

#### 共用核算与授权规则

1. 串行沿用[本地容量观测](../../src/lib/core/memory_settings.f90)，MPI 复用 [coordinate_memory](../../src/lib/mpi/mpi_memory_budget.f90) 和 [memory_request](../../src/lib/mpi/mpi_memory_constraints.f90)。每个作用域分别执行[现行计算](../../src/lib/core/memory_arithmetic.f90#L51-L63)。在余量有效且必需量可满足时，可选量上界为 $E_s=\max(0,\lfloor H_s/2\rfloor-P_s-M_s)$，再受用户上限、各域共同约束与请求量限制。$P_s$ 仅含尚未反映在快照中的已承诺量，$M_s$ 仅含还须新增的必需量。实际驻留已反映在余量时不再扣一次。按第 7 节保留硬缺口、预留缺口、观测未知、溢出和实际分配失败的独立原因，未知不能当无限。未标定的安全余量模型不用于本次授权。
2. 先按主机、cgroup 祖先、SLURM、进程地址空间及用户限额分别核算。每 rank 私有数组按同时存活的进程求和，共享物理对象只计一次，每个映射仍计入本进程地址空间。台账记录请求、授权、待兑现、实配、峰值、归还、所有者、阶段、作用域和失败原因。节点峰值按同一时刻的存活量求和，不能相加各 rank 不同时刻的 RSS 高水位。
3. CI 在写头前确定必需路径和算法。安装表后按命中扣除已完成工作。必需量包括仍会建立的 Slater、Breit 结果表、原四槽和预计算工作区。应用从剩余授权中优先保留易获益的正逆幂整列，再尝试完整 Bessel。若两者冲突，分别比较仅幂表、仅完整 Bessel、两者共存及全部现场计算。不得以缩小物理模型、调整截断或借用其他程序额度释放内存。
4. CI 峰值取各阶段真实共存集合的最大值。预表后须证明幂表与扩展区都已释放才可归还相应额度。积分结果表、映射和仍在履行的承诺随寿命跨阶段结转。SCF 因子可能贯穿整轮作业，必须与角读取工作区、收缩组表、索引及求解阶段共同核算。串行预读与 MPI 分窗分别建模。优先满足必需数据和回放工作区，再保完整组表、势索引，最后考虑两列因子。不能把 CI 的短寿命假设套给 SCF。
5. M6 评审运行时 `auto`、`off`、`fixed` 的必要性。候选语义为自动按工作集申请、显式禁用、用户限定上限。显式零优先，固定值仍受安全授权约束，报告模式只观测，MPI 先核对模式和上限。优先复用现有内存配置，CMake 字节选项保留给受控实验与回归。上述模式尚未作为径向选项提供。

## 10. 判定方法

### 对照顺序与验收条件

| 检查 | 最少证据 | 否决条件 |
| --- | --- | --- |
| 资源与失败 | 同域原值、授权和可复用量、预测与实际共存峰值、首次触页、释放、最慢 rank、完整采样轮 PSS | 隐藏超发、丢失硬限制、单 rank 失败导致挂起、残缺代次可被读取 |
| 文件和顺序 | 相同布局与代次逐字节比较。不同代次仅归一化已确认字段。跨窗宽按全局位置、积分键、重复次数、同键发射次序及系数位核对 | 记录缺失、变序、提前合并、位差未解释或父层与子层混用 |
| 数值 | 固定构建、布局和初猜，比较分窗收缩、势、乘子、装配与平移后的矩阵、每轮能量和误差、停止原因、选根、混合向量与径向 P/Q。性质按物理态对齐 | 超轮次或中断冒充收敛，仅用打印能量相同证明等价，未经评审引入容差 |
| 性能 | 生成至发布、完整 SCF、其他程序及真实链路墙钟。独立记录 CPU、等待、逻辑与设备字节、读回和同时占盘 | 只转移等待、只提高内存使用率，或以未计入的预扫描、校验、重建和下游成本换取局部收益 |

- [ ] **合成边界。** 复用[预算](../../test/mpi_memory_budget_probe.f90)、[缓存](../../test/angular_cache_probe.F90)、
  [求解器](../../test/test_solver_memory.py)、[分窗数值参照](../../test/windowed_reference.py)和
  [应用预算](../../test/test_application_budgets.py)。覆盖串行和 MPI 1、2、4 rank，含短尾、空块、单位置高贡献、
  字典扩容、宽目录、受限作业、分配失败和缺测。分辨完整路径与仅元数据边界。
- [ ] **真实验证。** 依据[复现规范](../reference/design-0043-experiment-reproducibility.md)固定源码和二进制摘要、编译器、
  数学库、MPI、绑定、输入、代次和显式环境变量。先做小样本逐项核对，仅在需要回答新问题时安排受限节点或大样本。
  对照轮换执行，报告每对差值、中位数及范围。计时、详细诊断和峰值采样分开。标出并发负载和页缓存初态。
- [ ] **证据归属。** [作业 181](../reviews/evidence-0131-angular-windowed-csc.md#13-作业-181-默认值验收与-lbl-生产范围)
  的 Cd 两轮是默认值回放，停止原因为上限。作业 182 与[证据 0132](../reviews/evidence-0132-angular-storage-closeout.md#lbl)
  覆盖不同阶段的 Zn 复用。不得将这几次运行拼接为完整现行版本验收。原[验收矩阵](../reviews/evidence-0125-cd-as6-memory.md#6-原验收矩阵与完成条件)
  仅用于历史对照。

<a id="11-生成排序与写入的分阶段改进计划"></a>

## 11. 历史候选与实验记录

[第一轮计划](https://github.com/YenochQin/relatom/blob/7227ff392ea666e386d59f7298351b98b1eb90b6/docs/plans/plan-0024-adaptive-memory-management.md)
和[分窗迁移后、此次清理前的完整计划](https://github.com/YenochQin/relatom/blob/633480a4425b103502e1ddc6a569dfc03ed3de5b/docs/plans/plan-0024-adaptive-memory-management.md)
保留原始公式、测试步骤、故障处理及当时的待办。下面的结论仅决定这些方案在本计划中的去向。

<a id="优先验证能否省去临时列号"></a>
<a id="整数编码的独立试验"></a>
<a id="i10-将角系数生成与排序分离"></a>

### 旧记录减量和 I10

**取消旧临时流去列与差分编码。** [列号反查合成试验](../reviews/evidence-0125-cd-as6-memory.md#子帧与列号合成核对)
及[容量算例](../reviews/evidence-0125-cd-as6-memory.md#数量级复核)只针对旧四列流。
当时每条 20 B 包含列号、位置、标签与系数。当前窗内输入的 20 B 是 int64 键、int32 位置和 binary64 系数。
同样大小不代表同一布局，不能再从当前记录扣除一个 4 B 列号。若将来修改正式编码，须回到协议计划另行评审。

**否决在现行路径接入 I10 未排序原始流。** 旧模型在无法整通道读回时可能既写原始前缀又写初排流，
临时写入为 `20d_k + U_k + ΣM_j`，另计头尾。分窗生成已取消这些中间文件，不重新引入整块原始流。
[证据 0130](../reviews/evidence-0130-angular-position-order.md)的纯位置序候选与窗内按积分分组不同。
其旧模型约 95.26% 的逻辑字节交点不适用于新布局。只有新的同口径数据证明现行正式布局成为主瓶颈，才另立协议评估。

<a id="i12-将内存缓存容量和磁盘写入粒度分离"></a>
<a id="临时排序流的写入后端"></a>
<a id="af-单因素对照"></a>
<a id="文件所有权对齐和完成条件"></a>
<a id="进入条件与否决标准"></a>
<a id="保留的写入粒度和回收候选"></a>

### I12 临时流后端与正式分片写回

[证据 0128](../reviews/evidence-0128-i12-local-io.md)保留 Linux 本机 A–F、P/Q 对照与完整性检查。
四进程约 4 GiB 的满批排序后立即归并，A、B、D 两轮中位用时分别为 2.789、2.816、2.833 s。
E、F 避免受测文件的数据页驻留，却在归并时各从设备重读约 4 GiB。
旧后端未进入生产，原服务器临时流 A/B 对照随该路径退役，不能把未执行写成通过。

小窗连续写、首次排空错峰、异步队列、直接 I/O 和主动回收均不作为当前发布的前置任务。
若第 2 节的新证据定位到正式写入阻塞，只围绕当前正式写者评估，保持校验、文件所有权、LBL 和发布语义。
异步须证明可重叠计算和在途缓冲峰值，直接 I/O 须计下游重读，回收提示不得驱逐马上需要的数据。
不通过清空系统缓存、修改内核阈值或在生产作业旁制造磁盘负载来证明收益。

### 固定版本与结果索引

- [文件缓存计费修复](../reviews/evidence-0125-cd-as6-memory.md#文件缓存修复的验证范围)与
  [MCDHF 分阶段观测](../reviews/evidence-0126-angular-memory-redesign.md#2-mcdhf-的缓存和求解器)分别保留合成边界和当时的日志口径。
  旧版按整块位置分配密度的回退次数不能用作当前分窗读者的命中率。
- [作业 175 收缩预检](../reviews/evidence-0129-cd-as6-hybrid-replay.md#收缩预检为何拒绝)把磁盘载荷误计入工作区。
  [作业 176 恢复](../reviews/evidence-0133-cd-as6-scf-recovery.md)复用 48 份旧分片，34 轮双收敛。
  七个能量与历史值逐位一致，混合向量及 11 条变分轨道仍有位差。不能凭能量消除这项历史差异。
- 176 的建表使用 61.19% 的贡献但读到全部贡献段。177 的分窗建表载荷覆盖为 64.9953%。
  这两种比例的分母不同，见[分窗离线统计与真实回传](../reviews/evidence-0131-angular-windowed-csc.md)。
  [作业 182](../reviews/evidence-0131-angular-windowed-csc.md#14-作业-182-zn-67-相邻层复用与全算对照)的 Zn 相邻层结果另列，
  不能把复用成功等同于稳定提速。
- 分窗与旧全局路径并存时的源码（`a341cc5`）见[angular_group_sort](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/angular_group_sort.f90)、
  [angular_merge_budget](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/angular_merge_budget.f90)、
  [angular_page_pool](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/angular_page_pool.f90)、
  [angular_runs](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/angular_runs.f90)、
  [coefficient_staging](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/coefficient_staging.f90)。
- 分窗与旧全局路径并存时的探针（`a341cc5`）见[angular_budget_probe](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/test/rangular/angular_budget_probe.f90)、
  [angular_pool_probe](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/test/rangular/angular_pool_probe.f90)、
  [angular_staging_probe](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/test/rangular/angular_staging_probe.f90)。

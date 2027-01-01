# 设计 0048 · Linux 单节点自适应内存管理

> **现行接口**　计算参数从 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他单层配置。额外跟踪、计时和回放由[独立诊断程序](../../src/diagnostics/README.md)执行。

原设计基于 `ebf3429`。角系数部分按 `a341cc5b` 后的分窗写入和收缩索引更新。
[算例与历史版本](../reviews/evidence-0125-cd-as6-memory.md)记录已测边界。
[Plan 0024](../plans/plan-0024-adaptive-memory-management.md)列出其后的候选方案。

## 1. 运行策略

角系数生成器的摘要和详细报告由[独立诊断程序](../../src/apps/spin-angular/README.md#正式运行与诊断)提供。正式生成器保留授权、缺口拒绝和失败信息，不持有观测台账。其他应用沿用下表。

正式角系数生成器单独编译内存模块。节点协调保留授权、缺口、原因和共享余量四个回复量。详细报告使用的第五个作用域字段、报告者编号广播和分层对照只在完整库保留。串行排序仍扣除块工作区并检查最低容量。MPI 请求的 `mandatory` 保留在授权计算中，与串行旁路对照参数分开。

下表列出当前默认策略及显式覆盖方式。保留现有交互输入和文件格式。

| 配置 | 目标语义 |
| --- | --- |
| `RELATOM_MEMORY_POLICY` | 未设置时排序与收缩缓存用 `auto`，求解器用 `report`。显式 `report` 沿用旧策略，`fixed` 默认上限 64 MiB/rank。显式 `auto` 或 `fixed` 同时启用求解器已知缺口拒绝 |
| `RELATOM_ANGULAR_SORT_MIB` | 未设置时按策略决定，显式正整数作为排序弹性数组每 rank 上限。0 和非法值拒绝 |
| `RELATOM_CONTRACTION_MIB` | 未设置时按策略决定，显式非负整数作为组表与可选索引每 rank 上限。0 继续强制按需回放 |
| `[mcdhf]` 的 `density_mode` | 保留 `block` 和 `direct`。显式指定不能突破安全额度 |
| `RELATOM_MEMORY_REPORT` | 仅独立诊断程序支持 `off`、`summary`、`detail`。默认关闭，已知必需空间不足时另有失败诊断 |

先解析并验证所有显式设置。跨 rank 配置不一致时在第一次业务分配前统一报错。优先级为安全约束、用户上限、自动策略、实际需求，取同时满足条件的可行额度。生产运行不新增必答问题，不依赖 Python、外部命令或管理员权限。

无可证实的 SLURM 作业余量时，用已有两个 MiB 上限分别下调自动基线，设置大于 64 的值不能放大该基线。

摘要按节点输出主机可用量、限制类型、作业余量、本地 rank 数、预留量、必需增量、可选额度和最终路径。详细记录含采样时间、阶段、块号、rank、字节数、预算前后值和降级原因。原因至少区分 `rank_limit`、`shared_headroom`、`unknown_headroom`、`allocation_failed`、`mandatory_shortfall`。缺测记录原因，离线解析为空值，不能填零。日志不得包含完整 cgroup 路径、用户名或集群私有标识。

## 2. 范围与接口边界

RelAtom 仅面向 Linux。本计划覆盖 `spin-angular`、`mcdhf`、`ci-solver` 及各自 MPI 版本。当前验收限单节点，仅管理主机内存，串行走单进程路径，不链接 MPI。OpenMP 线程私有数组按实际并发线程计。GPU 显存、改变 MPI 布局和替换本征求解算法不在本计划内。

| 模块 | 职责 | 不得承担的职责 |
| --- | --- | --- |
| `src/lib/core/memory_snapshot.f90` | 采集系统、进程、作业限制及时间戳，统一为 int64 字节，允许注入合成输入 | 不读物理模型，不决定求解策略 |
| `src/lib/core/memory_budget.f90` | 纯函数处理约束、受检算术、需求峰值、预留和回退原因 | 不访问文件、不调用 MPI、不直接分配业务数组 |
| `src/lib/mpi/mpi_memory_budget.f90` | 节点内协调、按作用域分配额度、全作业传播失败 | 不重复发放同一共享域的余量 |
| 各业务模块 | 报告对象尺寸与寿命，选择允许的策略，实施分配、释放和计数 | 不各自解释 cgroup、SLURM 或重复计算同一份可用量 |

[Plan 0040-1](../archive/plan-0040-application-separation-completed.md#plan-0040-1) 将生成器的[正式运行库](../../src/apps/spin-angular/runtime/)与完整库分开。
两者共用[资源读取与工作集扣减](../../src/lib/core/memory_resources.f90)、[受检算术和预留](../../src/lib/core/memory_arithmetic.f90)、
[本地额度](../../src/lib/core/memory_policy_rules.f90)和[MPI 分组与分配](../../src/lib/mpi/mpi_memory_domain.f90)。
正式生成器的采样不读取进程 PSS、文件 I/O 或内存事件，域内回复含四个整数。
完整库在同一次采样中保留额外计数器和分层快照，第五个回复字段报告限制所在的作用域。
[预算对照](../../src/diagnostics/lib/core/memory_comparison.f90)和[逐块台账](../../src/diagnostics/apps/spin-angular/common/angular_block_profile.f90)只用于观测。

各程序共享采样、受检算术和授权接口。生成、读者、收缩和矩阵的主要数组已使用[逐 rank 对象台账](#rank-ledger)。
`pending` 是调用方申报的承诺，不能由此推断所有已分配未触页对象都已登记。

## 3. 设备与作业余量

### 3.1 采集规则

| 作用域 | 采集方式 | 使用规则 |
| --- | --- | --- |
| 主机 | Linux `MemTotal`、`MemAvailable` | 总量仅供报告。以可用量约束新增申请，不计交换空间，不再次加上页缓存 |
| cgroup v2 | 解析 `/proc/self/cgroup` 与 `/proc/self/mountinfo`，确定实际挂载根，逐层读取 `memory.max`、`memory.current`、`memory.high` 和所需的 `memory.stat` 计数 | 有限硬上限减去同级估算工作集，取各级有效余量的最小值。`max` 只表示该级无硬上限。另用 `memory.high` 的剩余额度和 `memory.events` 观察压力 |
| SLURM | 核实 `SLURM_MEM_PER_NODE`、`SLURM_MEM_PER_CPU`、本节点实际分配 CPU 数及作业或步骤范围 | 统一调度器单位。按 CPU 配额用实际分配量换算，不能用单任务线程数或全作业 rank 数代替。仅在能取得同范围已用量时求剩余额度 |
| 进程 | 地址空间软限制、当前虚拟空间、RSS、峰值 RSS，诊断时采样 PSS | 有限地址空间按虚拟空间求余量。RSS、PSS 供解释和验证，不当作整个作业的已用量 |
| MPI | `MPI_COMM_TYPE_SHARED` 内的本地进程数、rank 身份、可见限制路径和共享对象 | 按共享域计节点资源。进程限制逐个生效，共享窗口只计一份 |

所有采样区分有效、无限、未知、读取失败、已耗尽。空文件、负值、单位异常、乘加溢出、路径越界和不匹配的作业范围都需记录。不能将读取失败解释为无限或零。遇到已知的零余量，其他源缺失也不能放宽它。在 cgroup v1 环境、受限容器中或因权限限制无法从 `/proc` 获取可靠数据时采用保守策略，并保留显式配置能力。

#### cgroup v2 文件缓存计费

**修改原因。** 扫描大型角系数文件时，Linux 会把读过的文件页保留在页缓存中。
主机的 `MemAvailable` 已估计可回收空间，而 [cgroup v2](https://docs.kernel.org/admin-guide/cgroup-v2.html#memory)
的 `memory.current` 仍包含计入该组的文件页。旧算法直接用 `memory.max - memory.current`，
把可回收的文件页也当作必须常驻的内存。即使 SCF 各轮的密度数组大小不变，随着缓存积累，
MPI 分给各 rank 的额度也可能缩小，导致 I4 反复重算密度、查找列号。主机的 `MemFree` 不能代表作业可用量，
整机的 `buff/cache` 也不能全额计入某个作业。

**现行规则（`1f02fcb`）。** [采样器](../../src/lib/core/memory_snapshot.f90)的 `working_usage`
只用同一级 `memory.stat` 估算可回收的非活跃干净文件页。以下各量均为字节。

```
clean_s = max(0, inactive_file_s - file_dirty_s - file_writeback_s)
used_s  = memory.current_s - clean_s
```

- 脏页和回写页可能与非活跃文件页重叠，保守地全额扣除两项。四个计数必须齐全、有效，且满足
  `0 ≤ inactive_file ≤ file ≤ memory.current`。统计缺失、读取失败或不一致时保留原始 `memory.current`。
  若用量本身缺测，沿用缺测处理。估算值不保证这些页可立即回收。
- 常规采样时，`walk_limits` 用修正后的 `used_s` 分别计算有限的 `memory.max` 余量和 `memory.high` 压力余量。
  旧排序对照路径 `legacy_sort_headroom` 仍用原始用量。
  [本地扩容复核](../../src/lib/core/memory_settings.f90)只能收紧已有额度。
  [MPI 节点协调](../../src/lib/mpi/mpi_memory_budget.f90)通过 `group_headroom` 对每级硬上限使用相同算法。
  父子组余量分别约束各自成员，不能相加或按 rank 重复发放。
- 主机仍直接使用 `MemAvailable`，不再加回 `clean_s`。第 3.2 节的 50% 安全预留、必需工作区优先、
  用户上限和分配失败回退均保留。修复只调整预算估算，不修改内核限制或主动清空页缓存。

**文件页观测。** SCF 重读 `ANG-CSFS` 可能使干净页进入活跃链表。`detail` 在 `stage=cgroup` 行末追加
`active_file_B`、`file_mapped_B`、`shmem_B`，缺测为 `unknown`。三者只用于核对页迁移与重叠，
不影响四项必需计数的有效性，计费仍为 `max(0, inactive_file − file_dirty − file_writeback)`。

### 3.2 预算算法

以**本次采样后仍需新增的字节**为统一口径。对同一节点、作业、步骤、子组或进程中的每个有效作用域 `s`，计算

```
H_s = max(0, limit_s - used_s)                 仅适用于同范围的一对值
A_s = max(0, H_s - pending_s - reserve_s)
E_s = max(0, A_s - mandatory_s)
deficit_s = max(0, mandatory_s - A_s)
```

1. 主机直接用 `MemAvailable` 作为 `H_s`。调度器只有总配额时，它仅约束可证明的作业总量，不得当作可追加的空间。缺少作业用量且无法由其他来源保证安全时禁止自动放大预算。
2. `pending_s` 包含已批准但尚未反映在采样值中的承诺，例如尚未首次写入的数组。已经计入 `used_s` 的常驻 CSF、共享窗口和缓存不再扣减。不得仅因重新采样就把未兑现的承诺全部清零。
3. `reserve_s` 覆盖 MPI、BLAS、分配器和不可准确预测的波动。首版沿用 G 的保守起点，最多发放可用余量的一半，按同一快照重新计算，不同作用域各自计算后取约束交集，禁止逐层连续减半。报告预留的来源和字节数。该比例尚未完成实测标定。
4. `mandatory_s` 是至下一个安全释放点之间必需增量的最大同时存活值。包含单份共享新增量和各 rank 的私有新增量。对可错开的临时对象取阶段最大值，对共存对象求和。已预留到 `pending_s` 的部分不得再计。
5. 先满足必需工作集，再在共同安全点按作用域做最大最小公平分配。先以需求、显式上限和私有地址空间截断，
   再自底向上依次处理每一级 cgroup 和主机。每级只下调成员现有上限，保证 `Σ grant_i ≤ E_s`。
   子组未用满的私有额度不会变成兄弟组的额度。仍有需求的兄弟组只能在自身上限以内竞争共同祖先的剩余量。
6. 若 rank 分别处于不同子 cgroup，祖先共享上限仍只分一次。子组上限仅由其成员分享。不能让每个进程独占整节点余量，也不能把每个独立进程上限再除以全节点进程数。挂载身份不一致时不给出正授权。

**同域注水。** [协调器](../../src/lib/mpi/mpi_memory_domain.f90)按最后一个成员访问路径前缀，确保先处理子组。
各级从剩余额度除以仍有需求的人数，固定不超过该份额的成员并扣去实际授予量，迭代至其余成员均可等分。
不足整除的字节按域内 rank 升序逐一发放。只汇总已饱和的有限值，避免累加多个最大整数需求。
父级只能缩小子级已经可行的分配，因此在每一级均守恒。共享实物仅在拥有者路径计一次，每个映射的地址空间单独计费。
任何必需量缺口、需求溢出或未知硬约束仍传播到全作业。

**算例。** 一个节点有 4 个 rank。节点可用 48 GiB，作业上限 64 GiB、当前已用 40 GiB，同范围有效余量为 24 GiB。若保留 50%、没有未兑现承诺、下一阶段还需新增 4 GiB，则弹性空间为 8 GiB，全员需求充足时各得 2 GiB。若仅一个 rank 的地址空间只允许再增加 512 MiB 弹性数组，其余三者各得 2.5 GiB。已有数组已经包含在 40 GiB 中。

<a id="budget-comparison"></a>

### 同一快照的预算对照

基于 `28ca7ae` 增加的 [P0-2](../plans/plan-0024-adaptive-memory-management.md#7-公共层只统一观测核算和安全约束)
仅在 `RELATOM_MEMORY_REPORT=detail` 下输出 `stage=budget_comparison`。
[本地入口](../../src/lib/core/memory_settings.f90)复用本次采样，[MPI 组长](../../src/lib/mpi/mpi_memory_budget.f90)
复用同一成员表、地址空间余量和逐级读取值。没有额外采样或集合通信。各行独立比较一个作用域。
`owner`、`first_local_rank` 和 `depth` 区分同次协调的共享域、成员和同层兄弟组。重复轮次按日志顺序区分。
若串行无法逐级解释采样器的汇总结果，另报 `cgroup_summary`。调度器只有配额时 `slurm` 行的余量未知。

| 字段 | 解释 |
| --- | --- |
| `raw_room_B`、`headroom_B` | cgroup 分别按原始和估算工作集计算余量。主机和地址空间沿用同一读数 |
| `pending_B`、`delta_B` | 调用方申报的旧承诺和必需新增量。串行暂未登记旧承诺，按现行 0 回放。MPI 对共享实物及承诺只在拥有者路径计一次，对每个映射分别计费 |
| `old_source`、`old_reserve_B`、`old_deficit_B`、`old_elastic_B` | 对本行重放 3.2 的固定预留，尚未取各域交集、注水或应用上限。最终授权和回退看原节点行与应用行 |
| `minimum_gap_B`、`margin_B` | 分别为 `pending + delta − H` 的正部和负部绝对值。前者是按申报量计算的缺口下界，后者是能容纳未覆盖开销的最大余额 |
| `uncertainty_B`、`candidate_gap_B` | 未覆盖开销 U 及含 U 的缺口。生产尚未标定，两项均为 `unknown`。纯函数接受已知 U 供回放 |

[对照函数](../../src/lib/core/memory_budget.f90)对地址映射超过有限余量报 `hard_shortfall`，对主机可用量或
cgroup 工作集估算不足报 `estimate_shortfall`。两者都以申报量为前提。下界为零且 U 未知时为 `uncalibrated`。
已知 U 才可得到 `within_model` 或仅因 U 超额的 `uncertainty_shortfall`。
`unobserved`、`unlimited`、`invalid_requirements` 分别标记缺测、该级无限和需求非法或溢出。
即使某一级无限，也要保留其他约束。实际分配失败仍由分配点报告。

| 申报方 | 当前对照量与尚待核实的对象 |
| --- | --- |
| spin-angular | 块工作区和最低排序单位，MPI 空列只计工作区。分窗输入、字典、扩容副本和父层导入留给 P0-3。串行旧 `report` 路径不使用本次采样 |
| MCDHF 收缩 | 流式回放工作区。组表和索引看应用授权与生命周期。串行已常驻输入直接按上限建表，未补采快照 |
| MCDHF 和 CI 求解 | 各 rank 申报的阶段最大值及共享量。查询剩余额度的最大整数不计入。各 rank 峰值之和可能高于同步峰值 |
| isotope | 固定归约组按实际槽数。MPI 索引按构造、发布各自尚待分配的量核算，发布时不重计已有构造数组 |
| biorthtransform | MPI 仅查询弹性额度，必需增量为 0。串行无必需量申报。实际重建开销看分组暂存、计数排序与输出边界 |

<a id="rank-ledger"></a>

### 逐 rank 对象台账

本次在 `28ca7ae` 及旁路对照基础上加入[对象记录](../../src/diagnostics/lib/core/memory_ledger.f90)。
`RELATOM_MEMORY_REPORT=detail` 时由各进程主控线程写出 `memory stage=allocation`。
台账不分配业务数组、不调用 MPI、不补采系统快照，也不向授权器写入任何额度。
关闭详细报告时保留固定大小的记录字段，不产生事件。详细模式的输出开销须与性能测量隔离。

每次运行按 rank 维护从 1 开始的 `seq`，`generation` 取本次对象申请序号，与分片代次、缓存代次分别解释。
同名对象可同时存活。`block=0` 表示跨块或未指定块。私有对象由本 rank 拥有，共享窗口由共享域内 rank 0 拥有。

| 事件 | 计费与证据 |
| --- | --- |
| `request → acquire / rollback` | 申请时记录上界，成功换成数组容量，失败撤销申请。按同一分配语句或同寿命数组组记账。无法观察到部分成功后立即回滚的中间峰值 |
| `touch / reuse` | 在批量写入或边界记录有效量。窗结束后仍持有的输入、排序、目录和位置编码缓冲标记 `reuse`，释放不产生可复用额度。未观测的有效量保留 `unknown` |
| `extend → retain / cancel` | 每块一个常驻载荷记录，逐窗追加解码容量，失败保留此前窗口。避免额外持有逐窗台账数组 |
| `move / release` | 扩容由 `replaces` 指向旧代。新代分配到旧代释放之间两份均计费。`move_alloc` 保持新代身份，读者切块转移常驻结构时不复制计费。局部临时数组随作用域退出结束记录 |

**未兑现承诺。** `reserved_B` 汇总申请中尚未确认的地址容量。成功分配后，仅显式声明的待写入字节进入
台账 `pending_B`。按已确认写入的前缀扣减，同一前缀重复写入不重复扣减。释放时仍未确认的字节累计到
`cancelled_pending_B`。未使用的排序额度、查询到的求解器余量和全部空闲容量都不自动转为承诺。
该值反映软件写入边界。首次确认写入可能晚于实际触页，未逐页确认 RSS 或同域用量。它与
`budget_comparison.pending_B` 分列，不能直接相加，也不能从已计费容量中再扣一次。

**覆盖范围。** [诊断分窗写者](../../src/diagnostics/apps/spin-angular/common/angular_window_writer.f90)记录输入、排序副本、字典、目录、编码段和标签，
另计列结构、通道、系数缓冲、CSF 及[父层导入](../../src/apps/spin-angular/common/angular_window_prefix.f90)。
[读者](../../src/lib/core/angular_window_storage.f90)记录索引、行号、常驻载荷和临时解码数组。
[收缩](../../src/apps/mcdhf/common/angular_contractions.f90)记录组表、可选索引及扫描数组。
串行和 MPI MCDHF 记录混合数组、矩阵、基向量和对角工作区，另含 [MPI Davidson](../../src/lib/mpi/mpi_davidson.f90) 的批向量等数组。
尚未穷尽派生类型描述符、窗表、势系数增长、初猜及库内临时量，其他程序只覆盖执行到的共享代码。
详见[合成验证](../reviews/evidence-0135-rank-memory-ledger.md)。

### SLURM 的保守基线

**SLURM 作业余量未证实。** [配额解析](../../src/lib/core/memory_snapshot.f90)接受
[`SLURM_MEM_PER_NODE` 或 `SLURM_MEM_PER_CPU × SLURM_CPUS_ON_NODE`](https://slurm.schedmd.com/sbatch.html#SECTION_OUTPUT-ENVIRONMENT-VARIABLES)。
即使域内 PSS 齐全，也可能遗漏同作业其他步骤、非 MPI 进程和未映射的文件页。以 RSS 补缺还可能重复计算共享页。
程序不从总配额减去这两种合计，不发布 `slurm_estimated` 余量，报告级别不影响授权。

- 在确认调度环境后，若所有可见层级均无有限硬上限，或可读到 v1 成员记录而无 v2，
  排序和收缩的 `auto` 可选用保守基线。MPI 正授权可见 `source=slurm_baseline scope=unknown_headroom`，域内来源不同时汇总可为 `mixed`。
  此时 `ready=T` 只表示可以采用受限策略，作业剩余量仍未知。求解器无此授权。
- 每 rank 缓存上限取 64 MiB、用户上限、实际需求、私有可用份额与 `floor(E_host/N)` 的交集。
  排序最低一个容量单位已计入必需量，只从 64 MiB 中申请差额。本域可解析的最小正配额 `Q` 还把基线对应的总弹性上限
  收紧到 `max(0, floor(Q/2) − pending − mandatory)` 后均分。它不产生新的必需量拒绝依据。
  不借用空列 rank 的保守份额。该策略保证可见约束和基线不超发，无法保证未知的作业剩余量足够。
- 读不到主机、挂载身份不一致、有限硬上限用量缺失或非法地址限制不适用基线。MPI 维持全作业取消建议，
  排序按原最低工作集回退，收缩按需回放。已知弹性为零时只保留必需量，已知必需量缺口按策略一致拒绝。
  `RELATOM_CONTRACTION_MIB=0` 优先，基线不能恢复组表。即使有正授权，完整表放不下仍回放。

### 3.3 何时重算

- 计算量不等的 rank 可在不同时间增长。只在所有成员都会到达的安全点调用集体通信。窗内追加、单个轨道和单个积分组的内循环不得发起临时集合操作。
- 两次同步之间只使用已授予的本地额度。分窗扩容前检查字节额度，新增额度留到下次协调。按批首次写入数组，观察实际常驻和压力变化。`allocate(stat=0)` 不能保证后续页面一定可用。
- 失败时先收回未完成的分配。在安全点统一失败状态，无法安全抵达同步点时走已有 MPI 中止路径。禁止单个 rank 退出后其他 rank 继续进入集合通信。

**分窗期间的约束。** 各 rank 在遍历中只使用已获授的本地字节数。一个窗结束后可复用数组，
但不能在局部循环临时向其他 rank 请求额度。收缩期间的查找表、位图也只使用完整组表之后的余额。

## 4. 业务工作集

### I3 · 角系数生成与分窗写出

[分窗写者](../../src/apps/spin-angular/common/angular_window_core.f90)在每块开始时按本地位置预留行号空间。
默认窗宽为 $2^{20}$，通过 `[spin-angular]` 的 `window_power` 指定 1–23 的整数指数。
每个位置可有多条贡献。因此固定位宽或位置数无法单独确定峰值字节数。
[串行预算](../../src/apps/spin-angular/common/angular_sort_budget.f90)和
[MPI 协调](../../src/apps/spin-angular/mpi/angular_sort_budget_mpi.f90)预留必需工作区，再给出本块排序额度。
`channel_capacity` 是预算折算值，实际分配受 `applied_B` 限制。

- 每个本地位置的行号占 4 B。待排序贡献每条含 int64 键、int32 窗内位置和 binary64 系数，合计 20 B。
  块字典的键和 slot 占 12 B/项，按分配容量计。扩容时旧数组仍然存活。
- 每个窗在同一 rank 内稳定排序。顺序扫描已有键和窗内各组，按首次发现次序填入 slot 和组长。
  没有新键时直接编码目录。否则按组长倒序定位新键，原地向后归并。有效键数与分配容量分开，
  容量不足时优先扩至原容量的 1.5 倍或所需项数中的较大值，受格式上限约束。若扩容重叠或
  后续工作区无法保证，先回退到精确项数。写出时只取有效标签和 slot。
- 令 `W` 为本地行号容量（至少 1），`A`、`S`、`D`、`Q` 分别为输入、排序、字典和目录字的容量，
  `K` 为位置编码缓冲字节数。每次申请检查 `4W + 20A + 20S + 12D + 4Q + K + extra`。
  `extra` 含新申请及同时存活的外部临时量，扩容时旧数组仍计费。窗间保留可复用的工作区，
  排序缓冲按已遇到的最大记录数增长。[对象快照](../../src/diagnostics/apps/spin-angular/common/angular_lifetime.f90)
  的 `arrays_B` 包含输入、排序、目录和位置编码缓冲。块结束在分配标签前释放后三项。
- `4W + 63A + 24D` 只用于判断能否保留余量。它按最多 `A` 个组、`2A` 个目录字、`3A` 个编码字节
  和新旧字典同时存在估算。余量不足时按当前窗的实际需求申请。输入增长前先释放装不下新窗的排序缓冲，
  必要时释放其他空闲缓冲并收紧字典容量，再检查新旧输入重叠。父层尚待处理的 slot 不能提前收紧。
  宽松额度下，大窗后的小窗可能保留更大的工作区，分配次数下降时共存峰值仍可能上升。
  [多窗回归](../../test/test_window_reuse.py)核对分配次数、台账峰值和少 1 B 时的拒绝。
- [LBL 导入](../../src/apps/spin-angular/common/angular_window_prefix.f90)会占用同一额度。
  父层列末端、slot 映射和段解码缓冲随导入释放。未满尾窗若还有后续新列，需和新增贡献共同排序。
- 额度不足会报告请求量和获授量并停止，不自动变更窗宽。可在起始层降低指数或提高可用额度。
  [磁盘预检](../../src/apps/spin-angular/common/angular_storage_check.f90)只反映当时的文件系统余量。
  父层正式分片与子层暂存分片会共存到发布。旧版外排、归并设计见
  [原工作集说明](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/docs/implemented/design-0048-adaptive-memory-management.md)。

### I4 · MCDHF 密度与收缩缓存

基于 `274d73ce` 的串行 AS0 改动将[角系数预读](../../src/lib/core/angular_reader.f90)放在基组核对之后。
串行保留所有块的行号、列末端、字典、各窗组号和组长，以及每条贡献的位置与系数。
文件在预读结束时关闭。预读或串行组表分配失败时程序退出。密度周期只更新收缩表及索引，
位图预算按实际覆盖集计入约束两端。串行收缩缓存按需求及显式上限分配，不再按节点余量缩减。

MPI [读者](../../src/apps/mcdhf/common/angular_reader_memory.f90)每次常驻一个块的行号、列末端和块字典。
按实际数组计费，压缩载荷无需整体驻留。每次扫描保留一个物理段的编码和解码数组、窗目录、积分组值与筛选掩码。
相位探针还可能请求一份绝对值和。默认密度切片按当前块实际窗宽计入必要工作区。
`density_mode = "direct"` 按贡献计算密度，可以省去切片。

令 `G` 为本 rank 跨块总组数，`C` 为通道数，`K` 为块数，`n` 为轨道数，`m` 为覆盖轨道数。
[收缩表预算](../../src/apps/mcdhf/common/contraction_budget.f90)按如下顺序使用可选额度。

| 对象 | 字节数 | 额度不足时的行为 |
| --- | ---: | --- |
| 跨块组标签、组值和范围 | `12G + 16CK` | 串行从内存回放，MPI 从分窗文件回放 |
| DA、YA、XA 首次匹配下标 | `4(n+n²+n³)` | 顺序查找 |
| 轨道组位图 | `8m ceil(G/64)` | 逐组筛选 |

`potential_index = "both"` 默认申请两项索引，也可以指定 `scan`、`lookup` 或 `bitmap`。
表按全部组数申请，位图实际分配使用筛选后组数。索引各自允许回退。单次计算的密度周期结束时释放组表和索引。
`RELATOM_CONTRACTION_MIB=0` 强制按需回放。缓存额度不包含必需的读取工作区。
[作业 179](../reviews/evidence-0131-angular-windowed-csc.md#11-作业-179-复用作业-177-分片的-scf-结果)
给出了特定 Cd AS6 输入上两项索引的实际占用。

### I5 · Hamiltonian 与 Davidson 分配前预检

- 统一[串行 MCDHF](../../src/apps/mcdhf/serial/solve_hamiltonian_blocks.f90)、[MPI MCDHF](../../src/apps/mcdhf/mpi/diagonalize_hamiltonian_block_mpi.f90) 和 [CI 串行](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90)、MPI 对应分支的需求描述。先算矩阵装配峰值，再算求解峰值，二者以存活对象为准。
- `n` 为当前块 CSF 数，`P` 为本地位置数，`L` 为本地列数。串行与 MPI 的 `mcdhf_sparse` 及残差评估
  新增矩阵容量为 `8P + 8(n+1)`，包括值和全块偏移。MPI 装配时另有本地列末端 `4(L+1)`。
  `ci_sparse` 仍自行分配伙伴行号，矩阵容量为 `12P + 8(n+1)`。本地位置数不再除以 rank 数。
- MCDHF 先选块，再分配偏移。求解和残差评估期间，[读者](../../src/lib/core/angular_reader.f90)
  通过 `move_alloc` 借出整型行号，台账令牌随数组移交，归还前禁止选块或关闭读者。
  `reader_arrays_B` 始终包含这份 `4P`，`matrix_B` 只计新增矩阵数组，`borrowed_rows_B` 只标识借用量。
  两条路径都先归还行号，再释放值和偏移。
- 直接调用 [davidson_workspace_size](../../src/lib/core/solver_dimensions.f90)，与实际分配共用参数，不复制近似公式。返回零时沿用尺寸非法或溢出的失败语义。根数以实际求解范围为准，保留占位根，不能只数最终输出的能级。
- 对照 [mpi_davidson](../../src/lib/mpi/mpi_davidson.f90) 的根进程完整子空间和工作 rank 的 `limit=0` 工作区。两者均计输入、乘积及诊断副本，根进程另计选择和整数工作数组。覆盖单 CSF、直接求解、冷启动、热启动、打包初猜和 LAPACK 临时工作区。
- CI 分别评估稀疏、打包稠密和磁盘分支的矩阵、重启读取和向量空间。只作预检，不自动改变已有存储分支。若需新增切换另列数值验收。

[通用需求计算](../../src/lib/core/solver_memory.f90)
和 [MPI 预检](../../src/lib/mpi/mpi_solver_memory.f90)按分配边界检查新增工作集。
求解器默认保留原执行策略，报告开关默认关闭。显式 `auto`、`fixed` 才对已知安全余量缺口实施提前拒绝。
估算后资源仍会变化，未知余量时记录缺测并保留原分配检查。矩阵分支、CSF、根范围和收敛参数不随余量改变。

- [MCDHF 块预检](../../src/apps/mcdhf/common/mcdhf_solver_memory.f90)先检查混合数组及后续轮次的上一轮副本，
  每块取读者切块解码与矩阵装配的较大新增量。解码结束后才有矩阵偏移和 MPI 列末端。
  装配、初猜、迭代和结果阶段按新块读者容量超出现有容量的部分计费，首次加载包括行号，
  同块复用和串行预读不再追加。热启动使用已验证的完整向量集合，
  否则保留完整的冷初猜。单 CSF 跳过 Davidson。MPI 的诊断比较副本在更新混合系数前另行检查。
- CI 在装配前检查描述符和行缓冲，取得实际存储量后在对角化前复核当前分支。串行迭代沿用稀疏或磁盘选择。
  [MPI CI](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90)的打包分支按本地循环列长度求和，
  直接解的完整三角矩阵每个 rank 各持一份。预运行副本在求解完成后、写出结果前检查。
- `assembly_B`、`initial_B`、`iteration_B`、`results_B` 取最大值作为 `private_peak_B`。
  显式数组按元素和类型估算，包含 DSPEVX 数组、MPI 输入与乘积、可选参考副本、重启检查差矩阵和 Gram 工作区。
  诊断临时数组按可达上界估算。运行库内部空间、动态积分表增长和文件缓冲仍依赖安全预留。
  估算不代表实测 RSS，也不保证文件系统或后续分配成功。

### I6 · 诊断边界

[日志与部署](../../scripts/README.md#内存诊断与部署)和[独立采样](../../scripts/README.md#单节点-mpi-内存采样)
用于区分域内授权、rank 复核和实际驻留峰值。`scope=local` 记录本进程观察，不代表该级只有一个使用者。
`scope=node` 记录域组长看到的成员集合及硬约束。两者可能处于不同采样时刻。
[分析器](../../scripts/analyze_angular_profile.py)保留缺测原因，不将跨时刻的进程峰值相加。

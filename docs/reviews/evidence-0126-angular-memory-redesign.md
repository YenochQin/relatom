# 证据 0126 · 角系数封池和 MCDHF 内存观测

2026-12-27，基于 `042aa0b` 的工作树。对应 [Plan 0024](../plans/plan-0024-adaptive-memory-management.md)
第二轮的程序级试验。保留[现行授权与预检规则](../implemented/design-0048-adaptive-memory-management.md)。
本地验证覆盖 Linux 单节点构建和合成检查。另列用户提供的在跑作业截面，与
[Cd AS6 作业 174](evidence-0125-cd-as6-memory.md#作业-174-正式页池的阶段复核)分开判读。
后续[作业 175 回传](evidence-0129-cd-as6-hybrid-replay.md)补齐四块生成记录与收缩预检失败复算。

## 1. spin-angular 封池对照

`RELATOM_ANGULAR_SEAL` 仅用于串行和 MPI 角系数生成。MPI 在建立内存域时核对选项，所有 rank 必须一致。
`release` 和 `hybrid` 要求排序策略为有效的 `auto`，包括未显式指定策略时的排序默认值。
同时指定 `fixed` 或 `report` 会报错。不要为试用封池而全局打开 `RELATOM_MEMORY_POLICY=auto`，这还会启用求解器的强制预检。

| 取值 | 冻结后顺序 | 用途 |
| --- | --- | --- |
| 未设置或 `baseline` | 先封池，再释放 CSF 与计算核缓冲 | 当前对照 |
| `release` | 先释放，再按原规则封池 | 单独测量释放顺序及同步等待变化 |
| `hybrid` | 同 `release`，尝试保留有序尾部 | 与 `release` 配对，隔离存储算法变化 |

[页池](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/angular_page_pool.f90)冻结追加，逐通道检查新增数等于磁盘前缀加尾部。
已写的前缀和已排队的数据都保持原发射顺序。没有页池授权时继续走连续数组。
候选只用原排序额度，释放 CSF 不自动增加授权。按页对齐的子批在原页仍在时计入拼接、稳定排序副本、
计数表和区间描述符。排序成功才归还相应页。已保留数组在后续通道排序期间仍收费。
局部压力或申请失败时，先把已排序而尚未消费的前缀写成原格式帧，再处理余下页链。
区间过多或最低工作区不足时继续使用原排空路径。封池后仍由原有共同归并预检决定可用工作区。

[归并器](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/angular_runs.f90)只允许驻留区间加入末轮直出，磁盘帧和内存区间总数最多 64。
堆按标签和原区间序裁决。内存区间转交数组所有权，额外申请只含游标、堆、磁盘输入窗和输出窗。
磁盘长度、目录和尾标仍只按磁盘前缀核验。区间连续性、有效数值、同键位置和最终消费数另验。
共用原来的分组写者和父层合入逻辑。窗口分配失败可在输出前缩窗，输出开始后不重放已消费区间。

### 分阶段解释

- `RELATOM_MEMORY_REPORT=detail` 增加 `sort_freeze`、`sort_pages`、`angular_objects`、`angular_heap`。
  在装载、冻结、释放、封池、列交接、逐通道完成、封块、发布和校验边界取样。
  共享 CSF 映射按 rank 记录，求节点实物时不能逐 rank 相加。VMA 数和 glibc 可用时的
  `mallinfo2` 统计只用于归因。分配器空闲量、匿名 RSS、PSS、文件页及进程 I/O 计数相互有重叠。
  采样会干扰计时，性能配对另跑。没有在生产路径整理堆或清理页缓存。
- [分析器](../../scripts/analyze_angular_profile.py)的 `generation.sort_resources.pool_blocks`
  按每份 CSV 的行序，以 `pair_generation_and_buffering` 分界。每批计 `20n+72` B。
  完整块核对初始流与各通道记录。临时写入为遍历期、封池期和中间物化三项之和。
  未结束块的 `complete=false` 只表示已观测部分。正式分片的结构、系数段、目录和校验后的文件长度分别报告。
- `ideal_copy_peak_B` 和 `ideal_pack_peak_B` 按当前及后续尾部主体加本通道一份或两份副本回放。
  旧 CSV 的授权只在日志中恰好匹配一条同 rank、同块的 `sort` 记录时补入。一次只输入同一运行的文件。
  理想缺口大于零可排除对应模型。缺口为零仍需检查页空槽、目录、归并窗、父层与未建模开销。

### Cd AS6 第 3 块遍历期现场截面

用户提供的第 3 块（682,697 CSF，2+）两次 CSV 查询先后显示，48 份文件最后一条块内记录均为
`sort_pool_batch`，随后 `pair_generation_and_buffering` 计数为 0。
按 [MPI 主循环](../../src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90) 的记录顺序，
采样时各 rank 已完成过遍历期外排，尚未记录遍历结束。此时还未进入本块的 hybrid 尾部保留。

按程序名筛选的一次 `ps` 快照显示 12 个 `D / balance_dirty_pages`、36 个 `R / -`。
这支持部分写入者当时正受[内核脏页限速](https://github.com/torvalds/linux/blob/master/mm/page-writeback.c)。
25% 是单次进程占比。缺少同一时间窗内的进程 CPU 时间增量、等待点序列、作业身份核对和设备计数，
无法据此解释所报的 1% CPU，或判定设备持续饱和。未取得完整运行日志及作业号。

沿 `Plan 0024 [pool-spill]` 标记区分[页池同步排空](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/angular_page_pool.f90)、
[临时排序帧写入](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/src/apps/spin-angular/common/angular_runs.f90)和[稀疏行写入](../../src/apps/spin-angular/common/angular_columns.f90)。
CSV 只记录已完成的批次，不含尚未返回的写入。等待点不能识别具体文件。

## 2. MCDHF 的缓存和求解器

[收缩表](../../src/apps/mcdhf/common/angular_contractions.f90)的详细报告以 rank、密度周期和覆盖代次区分。

- `cache_lifetime` 在失效或释放时记录 EAL/EOL、原因、覆盖数、请求数、建表数、重复命中及不同命中轨道数、
  表容量与已用字节。复用回放决定不会增加表命中。实际取表次数可能与准备请求数不同。
- `cache_scan` 的 `build`、`table`、`replay`、`phase` 分别表示建表扫描、正常表消费、按需回放和相位探针。
  记录结构、尾部目录、实际解码的系数段逻辑字节和窗口读段次数。按 `elapsed_ticks/ticks_per_s` 换算区间时间。
  建表计时从分配成功后开始，轨道扫描不含前置对角势。不要和嵌套的逐通道计时重复相加。
- [文件格式](../../src/lib/core/angular_sparse_storage.f90)为结构、系数段、尾部目录。
  旧预检取 `directory_offset−sparse_offset` 为结构长度，会混入系数段，且 `data_offset−directory_offset`
  对非空段为负。读取统计已改用真实分段。详细报告的 `replay_model` 与 `solver_model`
  同列旧预检和[按真实布局计算的旁路值](../../src/apps/mcdhf/common/angular_reader_memory.f90)。
  旁路值区分含填充的编码长度、解码数组容量和已驻留数组，考虑换块时尚在的旧段。
  当前授权、拒绝、密度选择及求解分支仍使用旧规则。改用新模型前需对照真实峰值和受限作业。
- `matrix_objects` 记录本地矩阵、列末端、当前及上次混合、索引和段容量。
  `basis_objects` 记录初猜就绪与进入 Davidson 前的实际工作区、对角和应用侧整数数组。
  MPI 工作 rank 的子空间上限为零时仍持有结果工作区。上述容量不包含库内临时申请。

## 3. 合成验证与未决项

使用 GNU Fortran 16.2.1、Open MPI 5.0.11、OpenBLAS LP64、CMake 4.5.2、Python 3.15.2。
构建 `spin-angular`、`spin-angular_mpi`、`mcdhf`、`mcdhf_mpi`。两种构建分别执行 12 项合成检查。

| 夹具 | 结果 |
| --- | --- |
| [30 万条同输入、1 MiB 排序额度](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/test/rangular/test_angular_pool.py) | 初始流从 6,002,736 B 降到 5,491,088 B。保留 25,568 条，少写 4 个帧头尾。中间物化从 12,005,472 B 降到 0 B |
| [页池与有序流](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/test/rangular/angular_pool_probe.f90) | 两热通道、驻留分段、磁盘加尾部、单记录窗、重复项和负零逐位核对。拒绝少 1 B、漏区间、错序、坏尾标与计数不符。压力突降和后段分配失败回退 |
| [正式写者](https://github.com/YenochQin/relatom/blob/a341cc5b32dd7b475c0e87dcb74b6e83cfedee36/test/rangular/angular_budget_probe.f90)及 [MPI](../../test/mpi_memory_budget_probe.f90) | 固定代次普通分片及 LBL 父子分片逐字节一致。1、2、4 rank 核对混合归并和空 rank 参与 |
| [收缩](../../test/test_contraction_budget.py) | 120 B 完整组表、119 B 和零额度回放，分开核对密度预计算、列映射、查列、相位绕过和覆盖失效。两块 EOL 收缩值与手算逐位一致 |
| [矩阵与初猜](../../test/solver_memory_probe.f90) | 12 CSF、本地 20 位置、3 列的 MPI 夹具，6 条贡献时旧装配估算 576 B，旁路 628 B。换成 1,024 条、固定读窗，旁路仍为 628 B。另查冷热启动、非连续根、单 CSF、工作 rank 和溢出 |

30 万条夹具的两趟物化收益包括改变末轮窗宽的效果。作业 174 第 3 块中间物化原本就是零。
还需在相同分片、相同径向版本和布局下完成跨块驻留归因、受限环境与 Cd 配对，再核对收敛轨迹、混合和径向 P/Q。
本轮未运行原子计算，不能据此推断实际提速、峰值安全或物理精度。

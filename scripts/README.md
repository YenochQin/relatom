# GRASP 辅助脚本

2026-11-16：网格工具同时识别原版及语义变量名，命令行/TOML 参数保持不变。
`atomic-suite` 覆盖登记的网格入口和两个 RCI 续算入口。串行 `rtransition` 与 `rtransition_phase` 共用 [transition_serial 的网格入口](../src/apps/transition/serial/read_transition_options.f90)。`hyperfine`、`gj`、`isotope`、`radial-density` 的串行和 MPI 版共用 [core 的性质计算网格入口](../src/lib/core/property_radial_grid.f90)。
集中配置及 `grasp_parameters` 转导的正式名称见[共同参数说明](../docs/implemented/design-0003-shared-grid-parameters.md)。

大规模 RMCDHF MPI 停顿采样使用 [sample_rmcdhf_mpi.py](sample_rmcdhf_mpi.py)，
只读附着到指定 Linux PID 树，记录线程状态、等待位置、I/O、缺页和系统压力。
用法、原版流程对照及验证边界见 [RMCDHF MPI 诊断](../docs/implemented/design-0021-rmcdhf-mpi-diagnostics.md)。

当前生产 CSF 输入与构建方式见[原生描述符说明](../docs/implemented/design-0001-native-csf-descriptors.md)。
计算程序直接链接 Rust reader，不调用下列开发/对照脚本。
串行和 MPI 比较默认只记录外部墙钟与文件核验结果。采集阶段计时时传入
[诊断程序](../src/apps/spin-angular/README.md#正式运行与诊断)，串行按需选
`--reference-timings`、`--candidate-timings`，MPI 选 `--timings`。
串行候选的缓存统计与候选计时一同启用，单独设置缓存容量不会请求报告。
诊断程序使用独立源码和相同的角系数算法。在独立计算目录使用[单层配置](../manual/config.md)并核对 `conf`、分区和父层复用选择。

- [compare_rangular_versions.py](compare_rangular_versions.py) 比较默认和显式描述符路径及不同程序版本；
  串行对照可用 `--config FILE` 指定 `conf = "csfs"` 的配置，默认生成全相互作用的 `relatom.toml`。对照脚本用 `--descriptors` 与 `--header` 选定 V3 文件对，计算程序只从本层 TOML 取参数。
- [compare_rangular_mpi_inputs.py](compare_rangular_mpi_inputs.py) 对照同一 MPI 程序的默认/显式原生输入，
  要求 `--descriptors`、`--header`；保留自旋角系数哈希，可选逐 rank 计时。
- [verify_csf_descriptors.py](verify_csf_descriptors.py) 调用不安装的测试 oracle，核对原文本与原生数组。
- [旧 GCSDESC1 转换器](archive/prepare_csf_descriptors.py) 已归档，仅服务历史格式夹具；当前程序拒绝其输出。

角系数文件的解析、统计和原版/候选程序对比见
[自旋角系数解析与比较工具](../docs/implemented/design-0024-mcp-compare.md)，入口为
[spin_angular_compare.py](spin_angular_compare.py)。只读取 Final 约定 2、出口 `1e-12` 的 `ANG-CSFS` 串行
`.spin-angular` 主文件与平铺 MPI 分片，以及 JSON 全局 rank 路径映射；不运行原子计算。
`export` 输出原序贡献与结构/通道标记，`compare` 分别报告逐片原序和全局物理比较。
- [verify_angular_records.py](verify_angular_records.py) 读取 `spin-angular_diag`/`spin-angular_mpi_diag` 的
  `--presort-records` 发射记录，独立重建标签和稀疏位置，与正式分片核对内容、原始位、重复键计数和发射顺序。
- [capture_angular_baseline.py](capture_angular_baseline.py) 按 JSON 规范收集基准提交、构建/二进制摘要、
  输入（`inputs.config` 指向 `relatom.toml`）和串行、MPI 单 rank 与多 rank 的 `ANG-CSFS` 样本，写出带 SHA256SUMS 的新归档目录；不运行计算。
- [analyze_angular_profile.py](analyze_angular_profile.py) 归一化生成器阶段计时、求解器 trace/串行 profile
  和 `sample_rmcdhf_mpi.py` 的 `/proc` 样本，分开报告应用字节、进程 I/O 计数、设备字节和页缓存。
  记录格式与各阶段约定见 [design-0037](../docs/implemented/design-0037-angular-presort-record-check.md) 和
  [design-0038](../docs/implemented/design-0038-angular-baseline-and-timing.md)。
- [analyze_angular_windows.cpp](analyze_angular_windows.cpp) 以 C++17 流式读取证据 0131 的旧式未分窗分片（仅历史分析）。
  一次位置扫描比较多个窗宽的局部组长、目录字节和轨道筛选的整段覆盖，可对照 MCDHF 建表日志。
  构建、独立夹具和测试机运行命令见[证据 0131](../docs/reviews/evidence-0131-angular-windowed-csc.md#4-测试机运行)。
- [check_windowed_as6.py](check_windowed_as6.py) 对照[作业 177 清单](windowed_as6_177.json)只读核对分片统计、
  SCF 逐轮日志及输入输出摘要。支持回传归档和测试机目录。详见[分窗验收](../docs/reviews/evidence-0131-angular-windowed-csc.md#9-后续改造与验收)。
- [run_as6_potential.py](run_as6_potential.py) 仅运行一次 MCDHF，直接复用作业 177 的 48 个原始分片。
  [Slurm 入口](as6_potential.sbatch)从测试包根目录提交。[汇总工具](analyze_as6_potential.py)配对势系数和用表记录，
  按轮次、轨道和 rank 提供时间与计数。运行和判据见[分片复测](../docs/reviews/evidence-0131-angular-windowed-csc.md#10-作业-177-分片复测)。

## SCF 周期离线筛查

[scf_cycle_screen.py](scf_cycle_screen.py) 只读串行或 MPI 的详细 EOL 标准输出。每个文件一条轨迹，
从 RelAtom 根目录运行，`scf_log` 指向已有日志。

```fish
../relatom-workflows/.venv/bin/python -B scripts/scf_cycle_screen.py "$scf_log"
```

每个文件输出一行 JSON。`first_growth_by_index` 由 `SCF trial` 回放各轨道首次大范数连续上升告警，
包含追加改善。旧日志没有试解行时无法回放增长。`first_cycle` 记录首个候选的结束轮、最短匹配周期及轨道。
`null` 表示未检出。失败、已记录的 V1 反弹、缺轮、轨道集或容差变化会断开周期窗口。
没有详细记录时不从低精度表格推断周期。

对 2–32 轮的每个周期，比较连续三段的 `SCF energy delta` 和至少一条轨道的
`SCF accepted sc_error`（该轮末次更新）。分别要求三段峰峰值没有连续缩小，
同相位极差不超过最小峰峰值的 5%（可用 `--phase-fraction` 调整）。轨道峰峰值须大于
10 倍工作容差，能量差峰峰值须大于窗口内 EOL 能量最大浮点间距的 8 倍。
这些是离线筛查参数，可能漏掉能量近乎不变的轨道振荡。脚本不重建 V1 的适用轨道集合，也不调整阻尼。

## SCF 停止规则离线比较

[compare_scf_stopping.py](compare_scf_stopping.py) 只读 SCF-D 的连续 `fixed` 日志和已核验的分析表，
用法及数据范围见[证据 0064](../docs/reviews/evidence-0064-scf-offline-stopping.md#3-复现)。
每个 `--case` 依次给出算例分析目录和 `fixed/stdout.log`，目录名用作唯一算例名。
分析目录须含 `trajectory.csv`（逐轮汇总及终点差）、`roots.csv`（根匹配）和 `quality.csv`（正序评价）。
程序核对更新集合、逐根能量和生产残差，重算后续最大能量和间隔漂移。混合及径向终点差沿用分析表。
截断、重启拼接、缺生产根或缺全量更新的轨迹不受支持。

- `--accepted-l2` 和 `--eta` 必填。可选 `--residual-eh` 对三种候选逐根筛查
  $\|Hc-Ec\|_2/\|c\|_2$，省略时仅报告。原 `joint2` 只看生产能量和原始轨道误差。
- 新目录下 `summary.csv` 分列各规则可用轮 `available` 和共同采样轮 `common`。`first_pair` 为连续两轮
  通过的后一轮；`later_missing` 与 `later_failures` 分开计数。无确认或无后续样本的漂移留空。
- `sweeps.csv` 列出每轮阻断原因。缺少实际混合标志只阻断严格守卫，缺正序评价只阻断 η；
  出现 `SCF failed` 时三种候选均保守地排除该轮。`roots.csv` 的间隔只取同块已选根，
  无邻根、零间隔或无 Rayleigh 残差时不报比值。全部输出供离线探索，不能直接判定物理精度。

### 通用固定预算轨迹评价

[compare_scf_replay.py](compare_scf_replay.py) 支持连续 fixed EOL 轨迹。需要 Python 3.11+、NumPy 2
以及源码树 test 中的流读取器。从 RelAtom 根目录运行。下例的环境变量为解包后的生产目录和新输出目录。

```fish
set python_bin (path normalize "$PWD/../relatom-workflows/.venv/bin/python")
"$python_bin" -B scripts/compare_scf_replay.py "$production" "$output"
```

- 生产根目录下每条轨迹单独一个子目录，包含 stdout.log、一个 *_desc.parquet、snapshots/sweep-K
  的 WFN、MIX、context、ready 和 MPI 分片摘要 shards.json（可放根目录）。自动识别轨道、κ、
  更新顺序、根、权重、网格、布局和轮数。谱学轨道从 case.json 的 node_cutoff 读取截止。
  113 对照还核对 case.json、分片原件及布局。部分失败时用 `--case ni_b` 等参数单独处理已完成组。
- 可在生产目录和输出目录之间加入回放目录，采用 112 的表字段、commands.jsonl 的正序记录、
  source.json 或 source111.json 的生产日志摘要。允许整轮未采样，已采样轮必须完整。
  未提供 η 时无需探针的规则仍可比较，`missing_eta` 表示所需评价缺失。区分请求与实际可用的探针数。
- updates.csv 保留更新序号、追加标志、尝试与实际混合；orbitals.csv 保留标签、方法、有效末点和节点；
  kappa.csv 只在存在多条同 κ 变分轨道时生成。相邻轮和全部后续轮的子空间与旋转量分开记录。
  对每个确认点同时比较未来最坏单根、间隔、径向和 CI 漂移。后续有效性未通过时标记 unverified_future。
  评分和比较窗口见 [Plan 0019 §5.2](../docs/plans/plan-0019-wavefunction-quality-and-orbital-damping.md#52-p20-通用离线评价)。
- 默认两级确认的第一层要求 A、单根与间隔同时满足。历史 P1 的第一层仅使用 A 与间隔，
  复现下方 Cd AS1 的旧分析时在命令末尾加 `--p1`。

### MPI 固定轨迹的受约束峰值

[scf_constraint_screen.py](scf_constraint_screen.py) 仅读取多 rank、每个 κ 只有一条变分轨道、
每轮每条轨道更新一次的 fixed EOL 记录。目录须包含 stdout.log 的完整 SCF sample、
描述符文件和从 sweep-0 开始的连续 snapshots。以归档的作业 146 为例，从 RelAtom 根目录执行。

```fish
set python_bin (path normalize "$PWD/../relatom-workflows/.venv/bin/python")
set run_dir "$PWD/../temp/tests/davidson125-job146/davidson125-146-2hpbavlk/cd/mpi/standard/base"
set work_dir (mktemp -d "$PWD/../temp/tests/constraint.XXXXXXXX")
"$python_bin" -B scripts/scf_constraint_screen.py "$run_dir" "$work_dir/screen"
```

输出 updates.csv、partners.csv、sweeps.csv 和 scores.csv。without_partner 为仅省去该冻结方向后重算的
共同支撑峰值。scores 的 20 和 all 分别截取后续最多 20 轮和全部已观察余程，observed 为实际长度。
tracked 只核对所选根内的匹配。空白表示无候选或无后续数据。仅用于[离线归因](../docs/reviews/evidence-0097-mpi-lbl-constraint-screen.md)，不修改生产停止或裁尾。

### 联合同态响应与历史保护

[scf_constraint_history.py](scf_constraint_history.py) 对齐已核验的 MPI 生产轨迹、合并的根与观测表、
同态回放和上一步受约束峰值表。仅离线评估。从 RelAtom 根目录运行，输出目录须不存在。

```fish
set python_bin (path normalize "$PWD/../relatom-workflows/.venv/bin/python")
set tests (path normalize "$PWD/../temp/tests")
set work_dir (mktemp -d "$tests/history.XXXXXXXX")
"$python_bin" -B scripts/scf_constraint_history.py "$tests"/p2-job114.*/p2-114-*/ "$tests"/tail-job116.*/join "$tests"/tail-job116.*/replay-116-*/ "$work_dir/check" --case cd_relative "$tests/mpi-joint-screen/screen.pUgPhbzx/114-cd_relative"
```

可重复传入 `--case`。same_state.csv 保留第 k 轮独立未阻尼响应与第 k+1 轮生产更新。
decisions.csv 的 missing 标注确认对中缺回放的轮次，未以邻轮代填。trace.csv 仅使用截至当前轮的历史。
edges.csv 对受约束峰值与历史保护同时通过的首对计算连续预算区间，unsafe_until 给出观察到的超限段上界。
各规则和评分限制见[证据 0098](../docs/reviews/evidence-0098-scf-constraint-history.md)。

### MPI 余程预测与历史评分

[scf_causal_drift.py](scf_causal_drift.py) 仅读取同 κ 单变分列的固定 MPI 历史。使用作业 114、116 和
[实验 126 补点](../docs/reviews/evidence-0099-scf-constraint-supplement.md)的合并表，从 RelAtom 根目录运行。

```fish
set py (path normalize "$PWD/../relatom-workflows/.venv/bin/python")
set tests (path normalize "$PWD/../temp/tests")
set work (mktemp -d "$tests/drift.XXXXXXXX")
"$py" -B scripts/scf_causal_drift.py "$tests"/p2-job114.*/p2-114-*/ "$tests"/tail-job116.*/join "$tests/constraint126-job133/merged.csv" "$work/results" --case cd_d95 "$tests/mpi-joint-screen/screen.pUgPhbzx/114-cd_d95"
```

可重复传入 `--case`。trial 使用逐轮阻尼前试解，probe 只用已有的同态独立响应。trace 记录逐轮条件和连续对。
decisions 中 first_observed 可能晚于更早缺测的候选对，此时 first 留空。forecasts 中 actual_* 以及
orbitals 的 actual_step、actual_remaining 只用于事后评分。window 为后验观察长度，不截断几何预测。
edges 给出稠密轨迹的连续预算分段。定义和局限见[证据 0100](../docs/reviews/evidence-0100-scf-causal-drift.md)。

### P2.1 历史窗口与剩余漂移

[compare_scf_history.py](compare_scf_history.py) 只读取上节已通过核验的连续 fixed EOL 评价目录，
需至少两个目标根。以该目录为 `$output`，新目录为 `$history_out`，从 RelAtom 根目录执行。

```fish
set python_bin (path normalize "$PWD/../relatom-workflows/.venv/bin/python")
"$python_bin" -B scripts/compare_scf_history.py "$output" "$history_out"
```

- 核对 observations.csv 和 roots.csv 的轮次、标签、单根及间隔增量。R5 照旧连续两轮确认。
  W 为回看长度，median6 为六步趋势。lead、all、hold 的数字为相邻两段各自长度，均叠加同长度回看。
  lead 取最近段净变化最大的单根和间隔，all 检查全部可估量，hold 还要求两项主导量可估。
- risk.csv 只保留各规则在该轮的能量要求，未含 R5 的有效性、A 和残差等门槛。
  trends.csv 将每个主导量按块号和根号固定，旧段与近段用带符号增量，预测用绝对幅度。
  predicted 是无限几何和，predicted20 是未来 20 轮估计。不可估留空。fixed、worst、end 和
  actual_label 系列只用于后验评分。空尾不能当零漂移。
- decisions.csv 给出四档预算的首次确认及后续 10、20、50 轮与全部余程评分。short 为尚无反例但
  观察不足，none 为未确认，invalid 为未来有效性未通过。intervals.csv 枚举首次确认不变的预算区间，
  下端含、上端不含，首段包含最高预算。unsafe_until 为已观察超限部分的右端，不覆盖的低预算未确认。
  [方法与限制](../docs/reviews/evidence-0081-scf-history-and-drift.md)列出失效情形及开发集结果。

### Cd AS1 的逐轮 η 和间隔对照

[compare_scf_replay.py](compare_scf_replay.py) 接受已核验的作业 111 生产目录、112 回放目录和一个不存在的输出目录。
使用 NumPy 2 及本仓库 test 内的 WFN、MIX 读取器。命令、规则和适用范围见[证据 0078](../docs/reviews/evidence-0078-cd-i-as1-stop-screens.md#5-复现与边界)。
仅支持本组七根、七条关联轨道、四分片、连续 100 轮 fixed 数据。清单、输入、更新或根记录错配时拒绝分析。

- `decisions.csv` 的每行对应一组轨迹、预算及规则。A 为整轮最大接纳步长，root、gap 分别检查单根和间隔步长。
  `A_gap_last` 和 `A_gap_both` 先等待两轮通过，再查后一轮或两轮的裁尾 η，失败后整对清零。
  `trace` 每轮只列首个阻断原因或通过状态，止于首次确认；`later_blocks` 单列此后的逐轮条件失守次数。
  `probe_sweeps` 和 `probe_seconds` 只统计确认前及确认当次所需的归档正序调用，含启动和 I/O。
- `observations.csv` 和 `roots.csv` 保留逐轮、逐根检查和后验结果。future 和 end 字段不进入决策。
  `earliest_observed` 是第 3–99 轮中最早满足两项后续能量预算的轮次，`offset` 为确认轮减该轮。
  未确认及无后续样本分别标为 `no_confirmation` 和 `censored`。
- `budget_edges.csv` 给出连续预算下的首次确认区间，左闭右开，最高档包含上界。
  `unsafe_until_cm` 非空表示从区间下界至该值之前存在后续超预算。单轮结果仅用作反例。

## 内存诊断与部署

[自适应内存管理](../docs/implemented/design-0048-adaptive-memory-management.md) 的诊断沿用现有计时 CSV。
对应的[独立诊断程序](../src/diagnostics/README.md)接受 `RELATOM_MEMORY_REPORT=off|summary|detail`，未设置时关闭。MPI 各 rank 需使用相同设置。
Linux 单节点上，未设置 `RELATOM_MEMORY_POLICY` 时，串行和 MPI 的角系数排序与 MCDHF 收缩缓存均按 `auto` 工作。
求解器默认检查尺寸，开启报告可查看估算。显式指定 `auto` 或 `fixed` 还会让 MCDHF 和 CI 求解器在已知预算不足时提前停止。
`report` 恢复旧排序与缓存策略。上限可分别用 `RELATOM_ANGULAR_SORT_MIB` 和 `RELATOM_CONTRACTION_MIB` 约束。

以下示例采集默认策略的诊断，计时和外部内存采样时关闭详细输出。

```fish
begin
    # 如已导出 RELATOM_MEMORY_POLICY，请在未设置该变量的环境中采集默认策略。
    set -lx RELATOM_MEMORY_REPORT detail
    "$RELATOM_BIN_DIR/diagnostics/spin-angular_diag" 2> memory.log
end
```

在 relatom 根目录用共享 Python 环境离线读取已有的标准错误日志和生成器计时文件。
两类输入都可单独使用。`--json` 要求目标文件尚不存在。

```fish
../relatom-workflows/.venv/bin/python scripts/analyze_angular_profile.py \
    --memory-log memory.log --generation generation*.csv --json report.json
```

- `memory.events` 按输入编号和行号保存各次决策。`stage=node` 每次协调按共享域记录一行。
  `owner` 是组长的全局 rank。`mandatory_B` 包含各 rank 私有增量及一份共享新增量。
  `reserve_B` 是主机层预留，`min_cgroup_B` 取可见成员约束最小值，不能当作可借用的节点配额。
  求解器的 `elastic_B` 只表示查询到的余量。不同成员限制不同可显示 `mixed`。
- `detail` 的 [预算对照](../docs/implemented/design-0048-adaptive-memory-management.md#budget-comparison)
  保存在 `stage=budget_comparison`。`memory.budget_comparisons` 按操作、块、作用域、旧判据和候选判据统计观测行数。
  同一协调可有多个约束，行数不能当作失败次数。候选行不进入 `shortfall_event_indices`。
- `detail` 的[逐 rank 台账](../docs/implemented/design-0048-adaptive-memory-management.md#rank-ledger)按输入文件和 rank
  流式回放 `stage=allocation`，汇总到 `memory.rank_ledgers`，不在 `events` 再复制全部分配事件。
  一次程序运行使用一份完整日志，允许多个 rank 交错。各 rank 从序号 1 开始，断号或乱序会拒绝分析。
  `peaks` 保存达到峰值时的对象和日志行号，`growth` 保存各类扩容最大重叠，`last_release` 保留最近一次释放的写入边界。
  `address_B` 含每个共享映射，`owned_B` 只在拥有者计共享容量。两者均为已登记数组容量。
  `detail` 快照的 `ledger` 是该 rank 此前事件的合计。日志末端的 `live`、`outstanding` 分别列出未见释放和未见申请结果的对象，
  不能仅凭它们判断泄漏。不同 rank 的峰值不得相加作为节点峰值。
- `detail` 追加带采样时钟的 RSS、PSS、虚拟空间和压力信号。`ticks` 按 `ticks_per_s` 换算，仅适合进程内时间差。
  `stage=sort_usage` 记录封批前的容量、外排批数、压力回退和分配失败次数。页池路径的 `resize_bound_B` 取生成期计费峰值。
  `stage=sort_pool` 的 `peak_B` 为页池计费峰值，`live_B` 为移交给归并的数组和目录字节。
  `page_capacity_B` 和 `unused_peak_B` 分别为页主体容量峰值和领取页时的未用字节峰值。
  `packed_B` 是累计拼接字节。`directory_B` 按目录分配容量计，`batch_limit_B` 和 `largest_batch_B` 分别为子批主体上限和实测最大值。
  CSV 中每个 `sort_pool_batch` 的 `records` 是该次外排的实际条数。`channel_capacity` 在页池路径仅作旧策略对照。
  `stage=merge` 分别报告封块后的驻留量、未兑现承诺、必需工作区、原额度与最终额度。
  `stage=density` 的 `mode=replay` 表示本周期无法保留组表。
- JSON 中 `_B` 为字节。无上限、未知、无效、读取失败都保留为 `null` 并由 `missing` 说明原因。
  `shortfall_event_indices` 是已知缺口的记录索引，同一次跨 rank 拒绝可能对应多条记录。
- `generation.sort_resources` 保留每条记录的 rank、块号和来源。`merge_bytes_each_direction` 只统计物化归并轮次
  每个方向的逻辑字节数，包含帧头尾。未采集记为 `null`。`max_single_observation` 是单次最大值。
  `sort_merge_temp_bytes` 是当前选择预计需要的最大额外中间流，`sort_disk_bound_bytes` 仍含退化时的空间上界。
  `sort_merge_workspace_bytes` 计已分配窗口、输入游标和堆，`sort_merge_fan_in` 与 `sort_merge_final_inputs` 分别记录选定路数和末轮实际路数。
  `sort_merge_direct` 计末轮消费的记录，耗时已包含在 `sort_scratch_readback` 中，不能重复相加。
  不能把旧 `stage_totals.records` 的跨块和当作峰值，也不能把不同 rank 的峰值相加作为节点实测值。
- Linux 采样依赖可读的 procfs 和 cgroup v2。SLURM 配额可收紧自动缓存基线，不能证明作业余量。日志不输出完整 cgroup 路径。
  部署前需按实际作业系统核对单节点内存限制的可见性，保留原有分支和显式上限作为对照。

### 核对文件缓存和密度回退

在 `detail` 日志中，先按 `operation`、`rank` 和 `block` 找到对应的预算决策。
`stage=cgroup` 按有限约束逐层报告，`depth` 从可见挂载根的 0 开始。相同深度可能有多个子组。
`scope=node` 是 MPI 组长核算共享硬上限时读取的值，`local_ranks` 表示该约束覆盖的进程数。
`scope=local` 是单进程采样，包含有限的 `memory.high`。两次采样时间可能不同。
用 `current_B`、`inactive_file_B`、`file_dirty_B`、`file_writeback_B` 核对 `clean_B` 和 `used_B`。
统计不可用时检查 `missing`，不能假设可回收量。各层 `cgroup_B` 不可相加。

`stage=density` 建表后记录周期额度 `budget_B`、组表 `table_B`、整块密度需求 `block_density_B`
和实际选择的缓存 `optional_B`。组表之外的额度还受 `pressure_room_B` 限制，最终可用量见 `available_B`。
跳过本地复核时 `pressure_room_B` 为 `unknown`。按需回放时查 `block=0 mode=replay`。
旧日志只有 `Angular cache fallback` 时也可直接分析。每个输入的 `memory.cache_by_block` 分开统计回退警告、
原因和实际扫描路径。先退到 `direct` 再退到 `lookup` 会产生两条警告。缺少扫描记录时无法推断缓存命中率。

```fish
../relatom-workflows/.venv/bin/python scripts/analyze_angular_profile.py \
    --memory-log before.log after.log --json cache-comparison.json
```

### 单节点 MPI 内存采样

独立采样时关闭程序详细报告。将 `launcher_pid` 设为当前节点上已有启动进程的 PID，
`rank_count` 设为该节点的全部 MPI 进程数。若启动进程看不到所有子进程，可重复提供各个 `--pid`。
以下命令仅读取指定进程树。输出目录和 JSON 文件必须尚不存在。

```fish
../relatom-workflows/.venv/bin/python scripts/sample_rmcdhf_mpi.py \
    --pid "$launcher_pid" --memory-ranks "$rank_count" --output memory-samples
../relatom-workflows/.venv/bin/python scripts/analyze_angular_profile.py \
    --samples memory-samples --json memory-peaks.json
```

`--memory-ranks` 只采集可识别 rank 的内存和进程 I/O，跳过线程、栈和文件描述符扫描。
在 `io_samples.files[].rank_memory` 检查完整轮数和缺测轮数。仅当 0 到 N−1 各出现一次且所有 PSS
可读时才合计该轮 PSS，取这些合计的最大值 `max_sweep_pss_B`。采样依次读取各进程，不能保证捕获瞬时峰值。
`max_rank_rss_B` 和 `max_rank_hwm_B` 均为单进程最大值。每级 cgroup 单列区间采样最大值
`max_current_B` 和内核记录的 `reported_peak_B`。后者可能包括采样前的用量和同组其他进程。
进程 `read_bytes` 的差值只覆盖可观测区间，无法归因到具体文件或求解阶段。诊断、独立采样和墙钟计时应分开执行。

<a id="ci-capacity"></a>
## CI 容量计量

使用新版诊断时，须在全相互作用冷算的 `[ci-solver]` 显式设置 `shared_cache = "off"` 和 `angular_source = "off"`。

[ci_capacity.py](ci_capacity.py) 只读核对同次 N3 冷算的 MIX 与完整 restart。以下示例在 RelAtom 根目录执行，`run` 指向已有结果，`python` 为工作区环境。MPI 把全部 rank 分片依次传给 `--restart`。

```fish
python scripts/ci_capacity.py --mix "$run/test.cimix" --restart "$run/test.rci.restart"
```

[独立诊断版](../src/diagnostics/README.md)可在启动前设置环境变量 `RELATOM_CI_ROW_COUNTS=1`。只适用于全相互作用独立冷算，禁用预跑、续算、矩阵来源读写。分别捕获各 rank 未添加前缀的标准错误，再按 rank 顺序用 `--rows` 传入每个日志。每块结束须有 `CI_BLOCK_V1`，每行须有 `CI_ROW_V1`。未给日志只核算现有矩阵。`radial_snapshot` 记录当前块结束时的表统计，不跨块累加同一张表。`shared_radial_B` 按每种完整预制表 160 B 头、每条 12 B 和每个阶偏移 4 B 估计一份共享副本。未写出这些表。

可选 `--timing FIRST_EXTRA COLD REPLAY` 使用同一时间单位，返回严格回本的最小同位素数，无单次节省时为 null。`--resources FILE` 读取 JSON 的三个数组，每条代表同一时刻的独立存活量或一次传输。字段示例见[合成测试](../test/test_ci_capacity.py)。所有 `_B` 字段以字节计。

- `memory` 包含 `rank`、窗口容量 `A` 与 `S`、`map_B`、`contract_B`、`long_row_B`、`index_B`。窗口按 `20A + 20S` 单列，报告每 rank 的最大同时存活量。
- `storage` 包含 `mount`、`old_B`、`read_only_B`、`target_B`、`stage_B`、`sort_B` 和同口径 `budget_B`。旧代与在读代为同一文件时只计一次。若某一时刻超过预算，`fits` 为假。此判断不改变求解器授权。
- `io` 包含 `direction`（`read` 或 `write`）、`logical_B`、`effective_Bps` 和可选的 `device_B`。以逻辑字节除以对应方向的有效带宽，未观测到设备量时保留 null。

[小例审计](../test/plan0038/audit_capacity.py)单独接收 N3 串行结果目录和有独立来源证明的 N2.5 串行 trace 目录。它读取旧版原序记录并核对矩阵，不为生产续算提供数据。容量公式、口径和局限见[证据 0165](../docs/reviews/evidence-0165-ci-capacity-audit.md)。

## 跨基组 LBL 角系数复用

同一次 `csfs-split` 的相邻层可以使用[生产入口的分层复用](../src/apps/spin-angular/mpi/README.md#全相互作用-lbl-复用)。
要求 Final 约定 2、全相互作用、相同进程布局、相邻描述符和上一层的 `ANG-CSFS` 分片。第一层设 `reuse = false`，下一层设 `reuse = true`。
旧的 `--save-lbl-source` 和 `--lbl-reuse` 选项已移除。

[离线前缀工具](prepare_lbl_angular.py) 仍可用 `rcsfs match-csfs` 对照描述符并导出前缀供诊断。
`--source-output` 目录应包含唯一的串行主文件或完整的平铺 MPI 分片。工具核对内嵌基组摘要、
截断、约定、阈值和轨道基数，在导出前后比较源文件摘要。历史诊断格式 `GLBLPRE1` 保持不变，`provenance.json` 同时记录角约定和出口值。生产程序不会读取这种离线导出包。

## 固定轨道的 RCI 子矩阵复用

`ci-solver` 和 `ci-solver_mpi` 可在两次固定轨道、全相互作用的 RCI 计算间复用共同 CSF 的主子矩阵。支持 Dirac–Coulomb、Breit、真空极化、正常与比质量位移，以及写入矩阵对角元的自能。源层使用 `[ci-solver]` 中的 `save_matrix_source = true`，正常完成冷启动后，每个普通 `.restart` 文件旁会出现 `.restart.source`。它记录基组、生成批次、rank 布局、筛选阈值、工作精度及分片 SHA-256。rank 0 的完成记录还绑定最终 `.cimix` 的 SHA-256。带修正的冷启动还写出 `.restart.settings`，记录各块的满壳层分类及实际逐轨道自能积分，其 SHA-256 写入完成记录。准备程序要求全部源分片及其配套文件。

重启文件使用 8 字节签名（串行 `RCI-SER3`，MPI `RCI-MPI3`）和无长度标记的 Stream 布局。旧分片不能作为新来源，需用新求解器冷算并重新封存。准备器核对源分片的基组、自能截止、共同运行标识和 48 B Final 数值身份。核验签名与运行标识一致后，跨作业物理头摘要统一按 `RCI-SER3` 和全零运行标识计算，允许串行与 MPI 之间准备共同矩阵。完成记录校验磁盘原始字节。重新冷启动并封存后，可为下一轮重新准备复用包。`.source`、`.settings` 和 `GRCISUB5/6` 的[版本与字段](../docs/implemented/design-0034-cache-restart-mcp-names.md#rci-restart)须与求解器及 Rust 摘要库配套。

[compare_rci_runs.py](compare_rci_runs.py) 默认要求两侧都是 N3。仅在离线迁移审计时可用 `--legacy-left` 读取左侧旧签名，报告其数值身份为空，右侧仍须通过全部 Final 检查。该选项不用于续算、封存或准备复用包。

以下纯 Coulomb 串行示例从计算目录运行。两个单块算例各自已有 `case_desc.parquet`、`case_header.toml`、`case.wfn` 和 `nucleus.nml`，并选取第一根。`suite`、`tools_root` 分别指向 RelAtom 和 RelAtom Workflows 的源码目录，两个有绑定的 NPY 来自同一全池。

将以下内容写入 `previous/relatom.toml`。将同一份输入放入 `next/relatom.toml`，把最后一项换成 `reuse_matrix = "../rci-common"`。

```toml
conf = "case"
[ci-solver]
levels_by_block = ["1"]
breit = false
vacuum_polarization = false
self_energy = false
save_matrix_source = true
```

```fish
pushd previous
ci-solver
popd

env PYTHONPATH="$tools_root" "$tools_root/.venv/bin/python" "$suite/scripts/prepare_rci_matrix.py" \
    --source previous/case_desc.parquet --source-header previous/case_header.toml \
    --target next/case_desc.parquet --target-header next/case_header.toml \
    --source-restart previous/case.rci.restart --output rci-common \
    --pool pool_desc.parquet --source-indices previous/case_sampled_idxs.npy \
    --target-indices next/case_sampled_idxs.npy

pushd next
ci-solver
popd
```

- **匹配与准备。** `--pool` 路径调用 Tools 的 `match_sampled_rounds` 校验两个 NPY、伴随 JSON 和实际描述符行。独立生成的基组可省略三个全池参数，程序调用 `rcsfs match-csfs` 做精确匹配。若两侧为带 `[lbl]` 的相邻拆分层，程序直接使用已验证的前缀映射。重复对称块可用 `--block 旧块=新块` 显式对应。两轮须有相同的有序 core、peel 轨道表。准备程序逐行校验源矩阵，按目标块和下三角坐标重排稀疏项，只保存两端都留用的元素。完整数据和 `provenance.json` 一起发布到新目录。[准备程序](prepare_rci_matrix.py)
- **计算与续算。** 目标作业使用自己的实际输入。准备程序根据源头记录构造预期目标头，仅替换基组身份、块数及全相互作用的逐块行数。目标比较自己刚写出的头摘要，核对核势、光速、网格、有效径向轨道 P/Q 等记录，并核对数值阈值。每个 rank 按块分两行打印 `reused_pairs` 和 `computed_pairs`。解析时按块号和 rank 配对。普通 RCI 装配写出目标稀疏行、重新累计能量位移并求解所选根。随后可从目标的标准重启文件续算；目标冷启动同时加 `[ci-solver]` 中的 `save_matrix_source = true` 可供下一轮使用。
- **MPI 与回退。** MPI 源在 `relatom.toml` 顶层指定 `mpi_tmp = "mpi_tmp"` 时，向 `--source-restart` 传入所有 rank 的文件，例如 `previous/mpi_tmp/*/case.rci.rank*.restart`。目标进程读取同一已发布目录，按本轮 rank 数分行。沿用 RCI 对每个显式块至少一个 CSF/rank 的要求。当前准备器支持 RelAtom 的小端 `RCI-SER3` 和 `RCI-MPI3` 重启文件（含 64 位运行标识和规则字）。源数据或索引绑定校验失败时，准备程序报错。目标包损坏、径向输入或设置不符时，目标重算相应范围。zero-first、预运行筛选和普通 restart 使用原计算路径。

带修正的两轮计算使用相同的物理选项。目标先校验实际核质量、横向光子频率比例、算符、网格及径向头记录，再逐块核对满壳层掩码、自能最大主量子数及逐轨道积分。分类发生变化的块全量重算。分类相同时，Breit 块的第一个对角元仍走内核，为本轮生成独立的闭壳层位移。旧稀疏行中的对角元已经含自能，复用时保留原值；新增对角元加上本轮自能。输出中的 `reused_pairs` 统计实际跳过的候选对。

Tools 生成的生产 ML 作业可通过 `server_settings.rci_matrix_preparer` 指定本仓库的 `scripts/prepare_rci_matrix.py` 来启用这条路径。第一轮保存源分片，后续轮通过实际发布的采样绑定做准备并继续保存下一轮的来源。缺少可验证的前轮数据时，作业记录原因，继续全算。不同算例的对照见 [plan-0008](../docs/archive/plan-0008-cross-basis-csf-pair-reuse.md)。

**中断与恢复。** LBL 或 RCI 源文件写出中断后，可在本轮目录使用相同输入与保存来源的选项冷启动重试。若中断的是准备程序，向同一尚未发布的 `--output` 路径重新运行即可。进程被强制停止后，私有暂存目录或 MPI 角系数的 `.part-*` 文件可能保留；读取器从正式发布路径读取。

Tools 启用跨轮矩阵复用且要求跳过已完成步骤时，使用以下检查核对混合文件的完成签名、基组、块目录、文件长度及 rank 0 封存的混合文件 SHA-256，以及全部源分片的完成记录、批次、修正元数据和实际文件 SHA-256。任一检查失败就重跑 RCI。手工核验示例（MPI 分片位于各编号目录）：

```fish
python "$suite/scripts/prepare_rci_matrix.py" verify-source \
    --source case_desc.parquet --mixing case.cimix \
    --source-restart mpi_tmp/*/case.rci.rank*.restart
```

## 续算与固定输入对照

- [串行 CI 续算](accept_rci_serial_restart.py)从算例的 `cold/relatom.toml` 和 `restart/relatom.toml` 分别读取两阶段配置。`case.json` 的 `sha256` 应含这两个文件的摘要，状态名须一致，续算阶段设置 `restart = true`。
- [AS6 势函数对照](run_as6_potential.py)默认使用 `mcdhf_mpi_diag` 和[冻结配置](windowed_as6_177.toml)。脚本保留 `relatom.toml` 的冻结副本，将索引和跟踪设置写入 `profile.toml`，用 `-c profile.toml` 运行。脚本参数 `--config FILE` 可指定内容一致的副本。旧报告仍按原始输入摘要校验。

## 批量修改 RelAtom 径向网格

`patch_grasp_grid.py` 根据脚本文件的实际位置找到与 `scripts/` 同级的 `src/`。
要修改某个 RelAtom 副本，请运行该副本 `scripts/` 中的脚本。命令行 `--nnnp` 和 TOML
`nnnp` 都设置 [cal_constants.f90](../src/lib/relatom_base/cal_constants.f90)
中的编译期容量 `max_radial_points`。工作区容量按 `max_radial_points + 10` 自动派生。
只传容量时，脚本只修改该中央定义。有限核默认点数引用 `max_radial_points`，因此会随容量改变。
如需指定有限核运行时的默认点数，使用 `--n` 或 TOML `n`。

脚本使用 Python 3.11 或以上版本的标准库。本工作区使用 `relatom-workflows/.venv`。
每组参数使用独立的 RelAtom 源码副本。修改完成后，按[构建说明](../README_ZH.md)全量重编译
所有实际使用的串行和 MPI 程序。`relatom.toml` 和 RCI 续算文件可覆盖新默认网格，
`GRASP_COUNT_ACCY` 可覆盖工作容差。数值收敛须通过独立计算验证。
见[容量和默认值](../docs/implemented/design-0003-shared-grid-parameters.md)及[网格实验方案](../docs/plans/plan-0001-radial-grid-validation.md)。

### TOML 配置

将 [config.example.toml](config.example.toml) 复制为脚本同目录的 `config.toml`。
备份和恢复的相对路径以配置所在目录为基准，也可使用绝对路径或 `~/`。
本地配置由 Git 忽略。

```toml
RUN_MODE = "preview"
PRINT_DIFF = true

[GRID_PARAMETERS]
nnnp = 1990
```

`GRASP_SOURCE` 和 `SOURCE_LAYOUT` 已移除。使用旧配置时，删除这两个字段。
`RUN_MODE` 默认为 `"preview"`，`PRINT_DIFF` 默认为 `true`。
正常修改需在 `[GRID_PARAMETERS]` 中填写至少一个参数。省略的网格参数保留原赋值。

```fish
../relatom-workflows/.venv/bin/python scripts/patch_grasp_grid.py
```

先预览改动，再设置 `RUN_MODE = "apply"` 写入，最后可用 `RUN_MODE = "check"` 验证。
检查一致时退出 0，需要修改时退出 1，配置错误或源码布局不匹配时退出 2。

### 命令行

显式命令行请求独立于 `config.toml`。以下命令预览当前脚本所属 RelAtom 的容量修改。

```fish
../relatom-workflows/.venv/bin/python scripts/patch_grasp_grid.py --nnnp 1990 --diff
```

在同一命令后加 `--apply` 写入，或加 `--check` 检查。以下选项控制各入口的默认值。

| CLI / TOML | 默认值的作用范围 |
| --- | --- |
| `--n` / `n`、`--h` / `h`、`--rnt-scale` / `rnt_scale` | 有限核分支和 RCI 的公共初始化。尺度系数除以核电荷后得到 `radial_grid_scale`。 |
| `--point-n` / `point_n`、`--point-h` / `point_h`、`--point-rnt-scale` / `point_rnt_scale` | 有点核分支的入口。 |
| `--hp` / `hp` | 两种核模型的公共渐近步长。设为 0 时选用指数网格。 |
| `--accy` / `accy` | 工作容差，包括两个 RCI 续算入口。设为 0 时使用 `transformed_grid_step**6`。 |

脚本检查登记的网格入口、串行与 MPI 共用的 RCI 续算容差赋值和六项共享容量的转导，并扫描整个 `src/`，
发现未知网格初始化或重复的容量定义时退出。MCDHF 在应用网格设置后读取 `working_tolerance`。
脚本只修改默认值，`relatom.toml` 的显式容差仍然优先。

### 扩容并固定有限核默认点数

使用 [config.capacity-only.example.toml](config.capacity-only.example.toml) 中的
`CAPACITY_ONLY = true`，或传入 `--capacity-only`。该模式要求同时提供 `nnnp` 和 `n`，
且只接受这两个网格参数。下面以扩容到 1990 并保留 590 个有限核默认点为例。

```fish
../relatom-workflows/.venv/bin/python scripts/patch_grasp_grid.py \
  --capacity-only --nnnp 1990 --n 590 --diff
```

### 备份与恢复

应用补丁时，可通过 `--backup-dir /path/to/new-backup` 或 TOML 顶层
`BACKUP_DIRECTORY` 指定尚不存在的备份目录。脚本保存改动文件的原始字节和校验和。
预览、检查及无变化的重复应用不会创建备份。

```fish
../relatom-workflows/.venv/bin/python scripts/patch_grasp_grid.py \
  --restore /path/to/new-backup --diff
```

预览后追加 `--apply` 执行恢复。使用 TOML 时，把 `RESTORE_DIRECTORY` 放在
`[GRID_PARAMETERS]` 之前，先用 `RUN_MODE = "preview"`，再用 `RUN_MODE = "apply"`。
恢复模式忽略网格参数和备份目录。恢复完成后删除 `RESTORE_DIRECTORY`。

请用生成备份的 RelAtom 副本中的脚本执行恢复。脚本核对源码路径和校验和以保护后续改动。
完整修改计划在写入前生成，写入使用逐文件原子替换，遇到异常会回滚已完成的文件。
强制终止后可使用备份或保留的源码副本恢复。运行脚本时避免并发编辑同一源码树。

### 离线验证

```fish
../relatom-workflows/.venv/bin/python test/test_patch_grasp_grid.py
```

Fortran 编译器可用时，测试会编译最小用例，验证中央容量经转导后能用于共享数组。

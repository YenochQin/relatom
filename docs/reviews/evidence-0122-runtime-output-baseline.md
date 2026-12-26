# Plan 0026 §5.1 · 运行输出基线与消费者清单

2026-12-26，RelAtom `5b1dc698d12f91fc5d996cc8374d8c66bf5e0ef3` 加未提交工作树。
[Plan 0026](../archive/plan-0026-unified-runtime-output-template.md#51-补齐基线与消费者清单) 的 25 个目标均取得正常退出和预期失败记录。
两份独立源码快照各运行 61 个夹具用例。以下数字按每份快照统计，**B 为后续终端迁移的对照**。

## 1. 基线范围与复核方法

### 1.1 版本和边界

采集期间 [Plan 0036](../archive/plan-0036-shared-binary-stream-writer.md) 相关工作树仍在变化。
A 和 B 均从当时实际存在的跟踪文件及未忽略的新文件复制，保留各自的源码、HEAD、状态、补丁和未跟踪文件清单。
两次均包含新增的二进制流写入实现。同一 HEAD 不能代替完整源码身份。

| 快照 | `meta/source.sha256` 自身的 SHA-256 | `index.tsv` 自身的 SHA-256 |
| --- | --- | --- |
| A，首次采集 | `1334dfb6098733261f2a9be635dccbdb26369ad0e35983d254a450a79e76fbe5` | `02abfbc20009c103d5ecd283a2efdaffc8f6ae14f5029b9a33e3a3169c484a71` |
| B，独立复采 | `1221757e8579e440ed1563b01d31f360a0f6f827ceef19dfc2607cc3a95b2c14` | `f21e3427ef6ed7d2f241675a1ad51dc02865eb81b4d74fd0c18a1a35ba5ae50a` |

- `meta/code.sha256` 覆盖 `src`、`rust`、`cmake` 中的非 Markdown 文件及顶层构建配置。
  两份清单的差异是 `binary_stream_writer.f90` 中 C 接口的 `int8` → `c_int8_t` 和四个旧构建文件。
  B 冻结后另观察到 `transition_common` 中 7 个文件的分配失败处理等改动，未混入 B，单独核对见 §2.3。
- 采用 GNU Fortran 和 MPI 包装器 16.2.1、Open MPI 5.0.11、OpenBLAS LP64、CMake 4.5.2、
  F2018 Release、Python 3.15.2 和 `rcsfs` 4.3.4。使用离线缓存中的配套 Rust 静态库。
  启用串行和 MPI，9 个 MPI 目标均用本机 2 ranks。OpenMP、OpenBLAS 每进程各设 1 线程。
  未提交集群作业，未运行新的物理模型。
- B 的 `meta/fixtures.sha256` 与 A 相同。每个用例独立保存 `input/`、运行结束时的 `work/`、原始
  `stdin`、`stdout`、`stderr` 和 `run.json`。JSON 记录命令、工作目录、显式环境、进程数、退出码、
  超时、二进制和三条流的哈希、运行前后文件哈希及新增或重写文件。锁文件、空文件和失败残留一并留存。
  原始文件存放在工作区的 `temp/tests/`，不提交计算输出、机器路径和外部源码。
- 迁移前先核对 `meta/code.sha256` 和夹具身份。如果科学实现、二进制格式或构建条件变动，用新版本另取对照。
  迁移后按相同目标、用例、输入和布局复跑。先查原始字节差异，再定位时间戳、目录、运行标识和 MPI 输出次序，
  不用跨布局结果替代同布局比较。

### 1.2 夹具与采集路径

每个目标均含 `success` 和 `failure`。正常路径使用下表的输入。失败路径保留相同命令和回答，在空输入目录启动，
只有 `nucleus` 改用立即 EOF。没有用帮助命令代替正常运行。

| 目标 | 正常路径和输入来源 | 检查重点 |
| --- | --- | --- |
| `nucleus` | 从 [nucleus.nml](../../data/nucleus.nml) 取八个核参数作为输入 | 启动、问答、写出核文件和缺失首个回答 |
| `wfn-estimator`、`spin-angular`、`mcdhf` 及适用的 MPI 版本、`jj2lsj_omp` | [状态工作流](../../test/test_state_workflow.py) 的 N 夹具，两个 CSF，Thomas–Fermi 初猜，选根 1，变分 1s，最多一轮。LS 转换读串行混合文件 | 角数据按布局独立生成，记录上限路径、轨道、混合、日志、摘要和标签 |
| `ci-solver`、`gj`、`hyperfine`、`isotope` 和对应 MPI 版本 | [描述符流水线](../../test/test_descriptor_pipeline.py) 的单电子单块双 CSF 输入，属性程序读 MCDHF 来源，未选择写角缓存 | CI 冷启动和续算、g 因子、主及非对角报告、同位素主报告 |
| `biorthtransform`、`transition` 和对应 MPI 版本、`transition_phase` | 同一流水线的 left/right 双态多块夹具，MCDHF 来源，变换全部 J，选择 E1 | 两侧变换文件、manifest、角缓存、普通 CSV 和相位 CSV |
| `radial-density`、`radial-density_mpi`、`energy-levels` | [解析单电子多块夹具](../../test/radial_density/regression.py)，密度使用 `case --nonci`，能级读取 `case.mix` | 密度、自然轨道、终端能级表与文件导出 |
| `isotope-line-shift` | [线位移单位夹具](../../test/ris4/isotope_line_shift_units.py)，上下态合成报告，参数模式，MCDHF 用 GHz，CI 用 MHz | `.fi`、`.cifi` 和终端路径 |
| `wavefunction-quality` | [检查夹具](../../test/wavefunction_quality/test_inspect.py)的 4 个轨道、2 块、3 根，`inspect` | 成功生成 JSON 和四个 CSV，缺少两种输入时退出 2 |

另外 11 条为两种布局的 CI `restart`、能级 `export`、线位移 `ci`，以及
[停止条件夹具](../../test/f2018/check_scf_stopping.py)的 7 条记录。后者包括一次估计、两次角数据生成
和两种布局各一次 `joint`、`fixed`。单 CSF 的 `sweep` 取自[首轮夹具](../../test/f2018/compare_first_sweep.py)。
`joint` 沿用测试专用容差 1e−5 和 24 轮上限，`fixed` 用 3 轮预算，先输入无效模式检查重试。

## 2. 实测结果与已知差异

- 36 条正常退出，25 条按预期失败，无超时。失败时 24 个目标退出 1，`wavefunction-quality` 退出 2。
  所有失败记录均有 stderr，均无成功结束块。9 个 MPI 失败 stderr 各含一个 NUL 字节，原始流按字节保存。
  CI、超精细、MCDHF 和角系数的串行与 MPI 共 8 条失败路径留下文件，含空报告或日志。不能仅凭文件存在判成功。
- 25 条主正常记录中，23 条有标准计时，22 条含 `[Input]`，11 条含 `[Output]`，没有独立的 `[Results]`。
  stdout 超过 80 列的主样本只有两个 CI 入口，均为 102 列的 `Davidson profile=`。
  详细 SCF 模式的长记录单列在 `width.tsv`。部分正常退出也有浮点下溢或非正规数提示，未清洗 stderr。
- 能级终端表经[现有表格提取过程](../../test/energy-levels/regression.py)还原后与导出文件逐字节相同。
  两种布局的 CI 热启动各自与冷启动的 `.cimix` 逐字节相同。两进程热启动的 stdout 各 rank 一条续算计数，
  `.cisum` 只有一条。
- [冻结乘子解析器](../../scripts/compare_frozen_multiplier_runs.py)的 `logged_science` 复读 6 份 SCF 日志，
  每种布局依次读出 2、8、4 组根能量与加权能量（含初始化）。一轮上限夹具每轮一个约束对，
  单 CSF 的两个夹具无约束对。仅 `joint` 样本满足作业检查所需的唯一联合停止行。

### 2.1 串行与双进程

两种布局的初始轨道文件逐字节相同，最终 `.wfn` 和 `.mix` 在三组中均有位差。独立解码确认轨道身份、径向网格、
根号、块 J/宇称和 CSF 数对应。表中 ΔE 为 MPI 减串行，其他列为对应元素的最大绝对差，完整值见 `scf-pairs.tsv`。

| 用例 | 两种布局的停止记录 | ΔE (Eh) | 混合系数 | P | Q |
| --- | --- | ---: | ---: | ---: | ---: |
| N | `limit iteration=1 energy=first` | 4.55e−13 | 1.11e−16 | 2.66e−15 | 2.78e−16 |
| sweep 联合停止 | `both iteration=7 energy=passed` | 5.68e−14 | 0，系数字节相同 | 2.85e−13 | 1.01e−14 |
| sweep 固定预算 | `fixed iteration=3 energy=failed` | 2.16e−12 | 0，系数字节相同 | 1.51e−12 | 5.93e−14 |

### 2.2 两份快照的同布局对照

共对照 254 个输入目录文件条目和 377 个结束目录文件条目。两者都包括从上一步复制的文件。
16 个输入条目和 29 个结束条目的原始 SHA-256 不同。`paired-files.tsv` 保留全部原始哈希，
`id-differences.tsv` 定位全部 45 处条目差异。逐字节检查其中 44 个条目，变化仅落在以下运行标识内。

- [角分片](../../test/test_angular_sparse_storage.py)的头部及尾部 generation。
- [双正交角缓存](../../src/apps/biorthtransform/common/biorthogonal_angular_cache.f90)尾部的 generation。
- [MPI 续算](../../src/apps/ci-solver/common/rci_restart_records.f90)头部的 run ID。

剩余一个条目是检查工具 `summary.json` 的 `elapsed_seconds` 和 `peak_rss_kib`。
其他文件条目字节一致。该比较未要求原始终端日志跨目录、时刻和调度逐字节相同。
这些观察只刻画 §5.1 的夹具，未覆盖全部失败分支、所有 MPI 布局或后续报告迁移，不构成物理精度或大规模性能验收。

### 2.3 冻结后的跃迁复查

在 B 副本之外，仅同步上述 7 个文件。复查时 `meta/code.sha256` 对应的 807 项与工作树一致，
补充副本的代码清单哈希为 `a5c9b492961b76a7f34996a5515dd6afc1cfa3f04da9a8537b709d3733ef1d04`。
重新构建 `transition`、`transition_mpi`、`transition_phase`，对每个目标用 B 保存的原始输入各复跑正常和缺文件路径。
6 条记录均与 B 的输入、退出码、进程布局及工作目录文件哈希一致，单独存于 `transition-check/`，
不计入 B 的 61 条。未模拟内存分配失败。

## 3. 终端输出消费者

本表按读取位置说明迁移约束。合并日志表示消费者合并两个流，不能由此推断发送端可以改流。
“保留”要求保持文本、次数、顺序和原流，直到对应消费者迁移。“可移”仅允许整块移动，仍保留表内关系和原流。
“同步改”表示必须与相应测试、脚本或手册一起迁移。未列入主样本的条件分支来自静态核对。

### 3.1 通用与求解器

| 标记或字段 | 来源与消费者 | 迁移约束 |
| --- | --- | --- |
| `Start Calculation:`、`Input files`、80 个等号、`Name of state:` | stdout，[状态工作流](../../test/test_state_workflow.py)、[工作目录](../../test/f2018/check_cpath_io.py) | 保留顺序、次数、时间戳精度和时区。问答不能进入 stderr。 |
| `Participating nodes:`、`MPI ranks`、`Start Dir:`、`Serial I/O Dir (rank 0):`、`Work Dir (Parallel I/O):` | stdout，[工作目录](../../test/f2018/check_cpath_io.py)、[worker 探针](../../test/f2018/check_worker_output.py) | 保留 rank 0 唯一汇总及路径续行。worker 静默失败的 `MPI worker output warning` 和致命 rank 信息保留在 stderr。 |
| `Calculation Completed :`、`Wall time:` | stdout，[首轮比较](../../test/f2018/compare_first_sweep.py)、[冻结乘子](../../scripts/compare_frozen_multiplier_runs.py)还读取合并日志 | 保留相邻两行和格式。首轮比较会分别规范化两条流的时间等元数据，新增报告行也会产生差异。失败不能伪造结束块。 |
| `[Input]`、`State`、`CSF file`、`CSF header`、`Mixing`、`Radial orbitals` | stdout，[状态工作流](../../test/test_state_workflow.py)、[描述符流水线](../../test/test_descriptor_pipeline.py) | 同步改。现有字段宽度不全相同，确认摘要和启动模板分开核对。 |
| `source_wfn`、`Initial orbitals after orthogonalization`、`Wrote initial wavefunction` | stdout 及独立摘要，[头文件输入](../../test/rwfnestimate/header_input.py)、[默认网格](../../test/rwfnestimate/default_grid.py) | 同步改。`[Output]` 后的单来源、多来源图例和轨道表有位置断言。保留来源与轨道对应关系，摘要文件不随终端重排。 |
| `Block = … , csf_count =`、`Block … completed`、`density of non-zero elements of H(DC):`、`Angular coefficients block … sorted` | stdout，[状态工作流](../../test/test_state_workflow.py) | 保留空行、80 列分隔、密度分子和分母、紧邻的单电子和双电子计数。 |
| `CSF i/n (rank 0)`、LBL/RCI 的块、rank 和配对计数 | stdout，[进度探针](../../test/test_mpi_progress_install.py)、[排版检查](../../test/check_terminal_output.py)、[跨基组重试](../../test/test_cross_basis_retry.py) | 阶段进度可移，保留 rank 归属和计数行可解析性。共享进度与各 rank 的复用统计分开。 |
| `Columns: block index,   J/parity,    CSF count.`、`Initialization`、`Iteration number` | stdout，[串行 MCP](../../test/test_serial_mcp_identity.py)、[状态工作流](../../test/test_state_workflow.py)、[冻结乘子](../../scripts/compare_frozen_multiplier_runs.py) | 保留初始化和每轮唯一标题、连续编号、前导分隔线。初始化不计为第 1 轮。 |
| `Average energy`、`Level … Energy = … Weight =`、`Weighted average energy:` 或 `Weighted average energy of these levels =` | stdout，冻结乘子脚本读取合并日志，串行 MCP 测试读取块号和 J/宇称 | 保留 `Average energy` 等号在第 32 列，根行前缀、行尾块身份和顺序。单根与多根的加权能量标签分别保留，初始化也计一组。 |
| `Constraints`、乘子对、轨道表、`Match/Last`、ASF 主成分和占据数 | stdout，[MCP 路径](../../test/test_rmcdhf_mcp_paths.py)、串行 MCP 测试及冻结乘子脚本 | 保留逐轮配对和轨道列位置。解析器把 `Returned hydrogenic function` 与下一次更新配对。`reset to lower_trial_energy_bound` 仅走 stderr。 |
| `SCF policy multiplier=`、`SCF extra_updates=`、`SCF stopping mode=`、`SCF correlation_phase=` | stdout，[停止测试](../../test/f2018/check_scf_stopping.py)读取合并日志 | 保留逐行格式及相邻关系。无效模式重试消息在 stderr，不得把随后成功重试当作致命失败。 |
| `SCF result`、`Status … Converged after`、上限、固定预算、`SCF stop reason=` 及下一行的 `max_error=`、`tolerance=` | stdout，停止测试、[停止比较](../../scripts/compare_scf_stopping.py)和 §3.3 的作业检查 | 保留唯一原因行及 `iteration`、`energy` 键。两条上限提示 `Maximum iterations in SCF Exceeded.`、`Self-consistent field did not converge within maximum_scf_iterations =` 保留在 stderr。 |
| 详细模式的 `SCF update/raw/trial/mix/accepted`、`stage`、`damping`、`gram`、`level`、`energy`、`residual`、`maxima`、`decision`、`failed` 等 | stdout 或存档日志，[快照读取](../../scripts/scf_snapshot_data.py)、[轨迹比较](../../scripts/compare_scf_replay.py)、[周期筛查](../../scripts/scf_cycle_screen.py)、[约束筛查](../../scripts/scf_constraint_screen.py)、停止比较 | 保留前缀、键值和时序，尤其 `mix` 与前一更新的关联。转入独立日志前同步改读取端和来源哈希。 |
| `Davidson profile=`、`direct_limit`、`initial_order`、`extra_columns`、`iterations_per_root` | stdout，[CI 边界](../../test/f2018/check_ci_boundary.py)、状态工作流、描述符流水线 | 同步改。现有回归明确放行长行，拆行需迁移整行匹配。 |
| `Solving Hamiltonian blocks`、`==== BEGIN CI block`、`Entering QED`、`---- END CI block`、`[Output]` | stdout，[CI 续算](../../test/test_rci_restart.py)读取合并日志，状态工作流核对输出路径 | 保留块身份和先后关系。在原清单增加新角色，不移除 Mixing 和 Summary。 |
| `rows read from restart file` | 终端 stdout 由 CI 续算测试核对，另有独立的 `.cisum` 文件由[串行验收](../../scripts/accept_rci_serial_restart.py)读取 | 保留。MPI 热启动每 rank 一条终端行，摘要只写一次。串行冷启动本次也打印零行读取计数，不能套用 MPI 冷启动的缺省规则。 |

### 3.2 双态、属性与工具

| 标记或字段 | 来源与消费者 | 迁移约束 |
| --- | --- | --- |
| `Initial state - Name of state:`、`Final state - Name of state:`、两侧 CSF 文件及头文件 | stdout，[描述符流水线](../../test/test_descriptor_pipeline.py)、[双正交测试](../../test/test_biorthogonal_states.py) | 保留提问顺序和次数。摘要可移到选择后，字段宽度及 `[Input]` 分割点同步改。 |
| 两侧径向读取、`Reading mixing coefficients`、轨道排序、缓存读取与重建 | [跃迁测试](../../test/test_radiative_transitions.py)分别读取 stdout、stderr，双正交测试另核对合并日志 | 读取状态留在 stdout，缓存诊断按原流。保留与块数及 rank 对应的次数，不能把不同块的读取当成重复。 |
| `Mixing file blocks`、`stored_block`、`block_csf`、`block_ASF`、`2J+1`、`parity`、电子和轨道计数 | stdout，描述符流水线、[Landé 测试](../../test/test_lande_factors.py) | 表可整块移动。保持列末位置、标签、唯一表头和既有计数，保留同位素 `[Output]` 紧邻的主报告行。 |
| 径向密度的状态名、混合来源、轨道排序提示及输入错误 | [密度回归](../../test/radial_density/regression.py)读取合并日志，密度和自然轨道另读文件 | 摘要可移。保留问答顺序、失败后不再提问的短路行为和退出状态。 |
| `Upper state`、`Lower state`、`Upper report`、`Lower report`、`Line shifts` | [线位移测试](../../test/ris4/isotope_line_shift_units.py)读取 stdout，失败读 stderr，科学表读 `.fi/.cifi` | 保留输入及输出块内相邻行、单位和文件格式。无需增加终端科学表。 |
| `jj2lsj OpenMP:`、线程和批次行、`mix_orbital_count`、权重提示 | [LS 转换测试](../../test/jj2lsj/check.py)读取 stdout 和合并日志，源码的 `Attention!!!` 走 stderr | 同步改线程配置次数和批次行。告警保持 stderr，标签文件独立校验。 |
| `Energy levels for ...`、`No Pos  J `、`  \| `、`Date and Time:`、`Wrote energy levels to` | [能级回归](../../test/energy-levels/regression.py)匹配完整 stdout 并读取导出表 | 同步改。导出模式不在终端重印能级行，表头到末分隔线之间不能插入阶段或路径。 |
| `Usage: wavefunction-quality inspect`、`wavefunction-quality:`、报告目录和退出码 | [检查工具测试](../../test/wavefunction_quality/test_inspect.py)分别读帮助 stdout、失败 stderr、JSON 和 CSV | 检查摘要可重排。保留命令前缀、帮助、报告发布语义及退出码 0、1、2、3。 |

### 3.3 工作区和历史解析器

下列是工作区可见的外部消费关系。只登记接口，不将私有源码或计算路径复制到仓库。
本地 `locations.tsv` 另列候选文件相对路径、文件 SHA-256、匹配组及行号。关键词命中包括生产者、文档和测试数据，
不能把每个命中都当成活动解析器。扫描未涵盖远端作业目录或压缩包中的未知脚本。

| 消费者 | 实际来源 | 迁移约束 |
| --- | --- | --- |
| Workflows `run_checked.sh` 和 `lbl_state_tracking.py` | 前者合并 stdout、stderr，后者检查保存的 `scf.stdout` 和 `State` | 启用联合收敛校验时必须恰有一条停止记录，整行匹配 `SCF stop reason=both iteration=<正整数> energy=passed`。状态行与文件身份匹配，不能依赖退出码或结束块。 |
| Workflows 估计程序检查和 `analyze_radial_orbitals.py` | 合并作业日志、归档的径向运行日志 | 保留轨道来源行与其续行的邻接、氢样回退、网格尾部和 Thomas–Fermi 诊断。宽松的停止关键词只用于定位日志。 |
| Kit `energy_file_loader.py`、Workflows 能级表处理 | 导出文件 | 保留 `No Pos  J `，数据从表头下第三行开始，到横线终止。终端新增块不能写入导出文件。 |
| 归档 `analyze_archived.py`、`finalize.py`、`eol.py`、`validate.py` | 已保存的 SCF 运行日志 | 依赖迭代标题切分、末轮轨道列或最后若干 `Level … Energy … Weight` 记录。保留根顺序、数值位置和标题。 |
| 归档 `iteration_table.py`、`driver.py`、`run_mr.py`、`odd_mr.py`、`seed_test.py` | 历史 stdout 或合并日志 | 部分还要求旧 `Radial nodes` 表或 `RMCDHF: Execution complete.`。这些脚本未证明能读现版。保留历史证据，复用前单独适配，不恢复旧版打印。 |
| 归档 `select_mr_checked.py`、`verify.py`、`write_report.py` | 完成标记、Davidson 失败信息、迭代数和上限提示 | 保留完成标记与异常的区分。仅保存 stdout 的日志可能缺少 stderr 上限提示。 |

[工作流手册](../../manual/workflow.md#终端输出与文件导出)、[MCDHF 手册](../../manual/mcdhf.md)、
[SCF 终端说明](../../src/apps/mcdhf/README.md#terminal-report)、[轨道估计](../../manual/wfn-estimator.md)、
[能级导出](../../manual/energy-levels.md)、[LS 转换](../../manual/jj2lsj.md)和
[检查工具](../../src/apps/wavefunction-quality/README.md#退出码)随相关变更同步维护。
[Plan 0011](../archive/plan-0011-terminal-output-formatting.md)、[Plan 0014](../archive/plan-0014-standard-output-routing.md)
和 [Plan 0015](../archive/plan-0015-program-stdout-adjustments.md)仅作历史对照。

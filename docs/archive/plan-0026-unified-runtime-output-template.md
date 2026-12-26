# Plan 0026 · RelAtom 统一运行输出模板

**2026-12-26 结项。** 25 个目标完成迁移。现行规则见[统一运行输出](../implemented/design-0046-unified-runtime-output.md)，
[验收证据](../reviews/evidence-0123-runtime-output-acceptance.md)记录实际配置、逐项结果、例外和未覆盖范围。

2026-12-20 首次审计基于 `ef50fbb`。§5.1–§5.5 基于 `5b1dc69` 和各节开始时的工作树，
§5.6 在 `b4916c8` 加未提交改动的副本上验收。提交号不能单独复现这些工作树。
参见[迁移前基线](../reviews/evidence-0122-runtime-output-baseline.md)、[实施步骤](#5-实施步骤)和[验收](#6-验收)。

按 [应用构建配置](../../CMakeLists.txt) 和各应用的 `add_executable` 声明统计，共 25 个目标。
串行、MPI 和 `transition_phase` 分别计数，共用入口也按目标计数。以下只统计存在相应输出路径的目标，
实际出现的阶段取决于运行分支。

| 源码中已有的报告内容 | 目标数 | 范围 |
| --- | ---: | --- |
| 图样或单行启动标题 | 25 | `wavefunction-quality inspect` 使用轻量单行标题 |
| 标准启动和结束计时 | 23 | `energy-levels` 使用非计时启动和末尾时间戳，轻量工具不走公共计时 |
| `[Input]` | 25 | 结果表与轻量工具已接入 |
| `[Output]` | 25 | 仅列实际写出的持久文件。能级表仅在导出时列路径。 |
| `[Results]` | 2 | `energy-levels` 终端表和 `wavefunction-quality inspect` 检查结论 |

### MCDHF 实施记录

2026-12-23 · RelAtom `45dbfff2` 及已接入 T6 的工作树。`mcdhf` 与 `mcdhf_mpi` 已共享
[报告模块](../../src/apps/mcdhf/common/scf_report.f90)和[终端字段排版](../../src/lib/core/terminal_output.f90)。
[使用说明](../../src/apps/mcdhf/README.md#terminal-report)记录实际布局。为兼容已归档的解析脚本，
每轮沿用一个 `Iteration number` 标题，保留 `Average energy` 与 `Level … Energy = … Weight =` 前缀，
将块号、J/宇称并入行尾，不另印重复的能量表。轨道表改为 `Match/Last`。诊断开关沿用现有 `s` 菜单。
流程检查覆盖串行、MPI、单根、多块同号根、冻结、上限、固定预算、重放和长路径。
该次迁移只涉及 MCDHF 族。

共享报告迁移见提交 `a4289cb`。[Design 0044 的核验记录](../implemented/design-0044-mcdhf-radial-scf.md#验证范围)
记载当时通过 17 项串行和布局检查、4 项 MPI 回归。该记录提到 1、2、4 进程输出配对，
本次工作树的四种布局和同布局比较见 §6。

## 1. 目标与边界

统一 RelAtom 各程序面向人的终端报告。公共层管理启动、输入、阶段、结果、输出和结束块的顺序及排版。
各程序保留自己的用途说明、物理阶段、科学表格和文件写入逻辑。兼容行由原有事件生成，避免重复打印整张表。

本计划保留以下边界。

- 不修改 `RAD--WFN`、`CSF--MIX`、`CSF--ANG`、角缓存、RCI restart、CSV 或文本结果文件格式。
- 不新增 JSON/JSONL 事件日志、不引入机器可读输出协议。
- 不改变数值算法、单位、有效位、表头字段和计算输出字节。
- 不改变交互问题的读取顺序、默认值、重试规则和 stdin 接收方式。
- 不合并不同程序的物理结果表列结构。

## 2. 统一模板

### 2.1 标准运行骨架

见[现行规范 §2.1 标准运行骨架](../implemented/design-0046-unified-runtime-output.md#21-标准运行骨架)。

### 2.2 固定规则

见[现行规范 §2.2 固定规则](../implemented/design-0046-unified-runtime-output.md#22-固定规则)。

### 2.3 轻量工具模板

见[现行规范 §2.3 轻量工具模板](../implemented/design-0046-unified-runtime-output.md#23-轻量工具模板)。

### 2.4 SCF 阶段的可读性设计

见[现行规范 §2.4 SCF 阶段的可读性设计](../implemented/design-0046-unified-runtime-output.md#24-scf-阶段的可读性设计)。

### 2.5 归档运行日志审计与逐程序修正

2026-12-20 抽查了 2026-12-03 至 2026-12-13 的不同版本日志。下表保留当时的观察及复查依据。
历史日志用于选择回归场景，当前实现以 §3、§4 为准。

| 历史观察 | 对本计划的影响 |
| --- | --- |
| MCDHF 一次 251 轮运行超过一万行。逐轮 ASF 主成分和占据数占比高，初始化和首轮容易混淆，跨块根号重复。 | 保留紧凑与详细两种路径，逐块检查平均能量和根身份。原九列轨道表加缩进可达 89 列，已采用 `Match/Last`。 |
| 核参数问答缺摘要，估计程序反复询问轨道来源，角系数和 CI 程序曾在问答前显示标题。 | 分开检查启动问答、选择预览和确认摘要。§5.3 已将角系数和 CI 的确认摘要置于输入选择之后。 |
| CI 旧日志有重复的 `Calling solve_hamiltonian_blocks...`、矩阵计数、逐 rank 续算行和空输出块。 | §5.3 将矩阵计数并入逐块摘要。保留逐 rank 续算行，文件清单按写出状态生成。 |
| 属性、跃迁和 LS 转换日志中有大量逐项进度、浮点运行时消息、重复线程信息、长构型和旧式告警。 | 复用已有的时间间隔进度，单独检查其他进度、诊断来源及长行。保留运行时异常信息，避免混入正常报告。 |
| 双正交和跃迁的两态选择、工作目录和调试信息交错，若干应用仅在启动时给出文件模板。 | 区分同态复用、异态新文件、共享结果和 rank 分片。只对实际产物生成最终清单。 |
| 能级构型可能产生长行。`gj`、`radial-density`、`isotope-line-shift`、`wavefunction-quality` 缺完整旧日志。 | 保留能级导出的一条记录一行。§5.1 已用当前夹具补齐四项基线，未据此推断历史输出。 |

## 3. 各应用模板映射

### 已实现的程序路径

各应用的阶段、产物及省略条件已移入[25 个目标的对照表](../implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)。

## 4. 公共实现

### 4.1 共享模块

见[现行规范 §4.1 共享模块](../implemented/design-0046-unified-runtime-output.md#41-共享模块)。

### 4.2 输出文件清单

见[现行规范 §4.2 输出文件清单](../implemented/design-0046-unified-runtime-output.md#42-输出文件清单)。

## 5. 实施步骤

§5.1–§5.6 均已完成。以下记录各阶段的实施范围和当时的验证边界。

### 5.1 补齐基线与消费者清单

- [x] 已冻结[两份工作树及夹具基线](../reviews/evidence-0122-runtime-output-baseline.md#1-基线范围与复核方法)。
  每份包含 25 条正常、25 条预期失败和 11 条补充记录，保留原始 stdout、stderr、输入、选项、退出码、
  MPI 布局及文件哈希。使用 B 作为对照，二进制 I/O 变化和[同布局差异](../reviews/evidence-0122-runtime-output-baseline.md#22-两份快照的同布局对照)单列。
- [x] 已扩充[终端输出消费者清单](../reviews/evidence-0122-runtime-output-baseline.md#3-终端输出消费者)，按输出流、
  文件和读取方式标明保留、整块移动或同步修改的约束。下表保留主要入口。

迁移前核对冻结副本与实际源码。按目标、用例和 MPI 布局配对，不能拿串行文件代替 MPI 基准。
CI 的 102 列 `Davidson profile=`、失败残留文件、SCF 的上限与预算状态均记录于迁移前基线，
不表示已满足 §6。科学代码或文件格式继续变化时，先在对应版本重采受影响路径。

| 现有消费者 | 必须先核对的内容 |
| --- | --- |
| [状态工作流](../../test/test_state_workflow.py)、[描述符流水线](../../test/test_descriptor_pipeline.py) | 阶段顺序、字段列宽、双态标签、混合块表、CI 和同位素文件路径 |
| [初始轨道头文件](../../test/rwfnestimate/header_input.py)、[默认网格](../../test/rwfnestimate/default_grid.py) | §5.3 已把 `source_wfn` 和正交化轨道表断言迁到 `[Initial orbitals]`，文件摘要保持原格式 |
| [CI 续算](../../test/test_rci_restart.py)、[串行续算验收](../../scripts/accept_rci_serial_restart.py) | MPI 热启动逐 rank 的终端计数与独立的 `.cisum` 计数分别保留，串行验收脚本读取后者 |
| [SCF 停止](../../test/f2018/check_scf_stopping.py)、[首轮对比](../../test/f2018/compare_first_sweep.py)、[冻结乘子对比](../../scripts/compare_frozen_multiplier_runs.py) | 迭代标题、策略、能量、权重、停止标记和诊断模式 |
| [能级回归](../../test/energy-levels/regression.py)、[LS 转换](../../test/jj2lsj/check.py) | 完整 stdout、表格起止、时间戳、续行还原、导出和 LSJ 标签 |
| [线位移](../../test/ris4/isotope_line_shift_units.py)、[波函数检查](../../test/wavefunction_quality/test_inspect.py) | 文件表与终端摘要的区别、错误前缀、报告和退出码 |
| [MPI 工作目录](../../test/f2018/check_cpath_io.py)、[worker 输出](../../test/f2018/check_worker_output.py) | 启动顺序、路径、静默失败告警、worker 异常和集体退出 |

### 5.2 补齐公共接口

- [x] [公共模块](../../src/lib/core/run_report.f90)复用 `run_timer` 和 `terminal_output`，
  保留原公共接口。阶段标题由各报告实例管理，结果和清单在首项出现时才输出标题。
  诊断不决定退出码，公共层不读 stdin、不写科学文件。专用 SCF 表保持原实现。
- [x] [完整模板探针](../../test/run_report_probe.F90)和[分流检查](../../test/check_run_report.py)
  覆盖空块省略、多文件、结果续行、长路径、UTF-8 标签、错误后无成功结束块、rank 0 过滤、
  私有行前缀及 worker 静默。已用 `energy-levels` 临时副本验证单应用接入。
- [x] [工作流手册](../../manual/workflow.md#终端输出与文件导出)已区分模板规则、现有程序例外和 MPI 行为。

2026-12-26，GNU Fortran 16.2.1、Open MPI 5.0.11，基于 `5b1dc69` 和当时工作树。
改动前已核对 §5.1 跃迁补充副本的代码清单。25 个正式应用均构建通过。
定向 CTest 通过 `terminal_output_layout`、`energy_levels_file_output`、`run_report_template`、
`run_report_template_mpi`、`f2018_worker_output` 和 `f2018_cpath_io_mpi`。
MPI 模板用 2 和 4 ranks 验证，串行探针另以 F2018 严格编译选项和运行时检查验证。
关闭 MPI 后独立构建并通过串行模板测试。两种构建的 F2018 注册清单均通过检查，未执行全套严格验收。

验证期间工作树的 `binary_stream_writer.f90`、`posix_services.f90` 和 `stream_files.c` 另有变动。
在 §5.1 的跃迁补充副本中只叠加本节的公共层和测试改动，重新构建并通过串行、双进程模板探针、
既有终端排版与能级导出回归，以及下述单应用对照。

用 §5.1 的 B 夹具对照改动前程序、链接新库的正式程序和试接副本。三者分别检查默认终端表、指定文件导出、
缺失输入、导出目录不存在和参数缺失。前两条均退出 0，后三条均退出 1，默认和失败路径未产生新文件。
终端表还原后及导出文件均与 B 的 `levels.txt` 字节相同。正式程序的成功输出仅归一化时间戳后与 B 一致。
试接副本新增阶段和清单，参数及打开导出文件的错误通过新接口报告。缺失输入仍由原有路径解析过程终止。
§5.2 仅验证临时副本，正式能级表和完整 stdout 消费者已在 §5.5 同步迁移。

### 5.3 补齐核心结构程序

2026-12-26，基于 RelAtom `5b1dc69` 及本节开始时的工作树。八个目标使用 §5.2 的公共报告，
专用表、原问答顺序、数值单位和科学文件仍由原程序管理。

- [x] **nucleus** 显示已验证的 Z、A、核模型、质量、自旋、核矩和适用的 Fermi 参数。
  [核输入回归](../../test/f2018/check_nucleus_data_input.py)覆盖点核、有限核、非法数字、EOF 和同名文件保护。
  临时副本将输出记录长度限制为 1，触发真实的写入错误，确认 stderr 标明输出阶段、退出 1、删除不完整文件且不印成功清单。
- [x] **wfn-estimator** 将[网格问答](../../src/apps/wfn-estimator/read_calculation_options.f90)与确认摘要分开。
  轨道来源选择、缺失轨道和图例归入 `[Initial orbitals]`，在释放径向数组前打印正交化后的轨道表。
  写出后列初猜和本次创建的可选文件。文件摘要仍保留原来的来源图例和写出提示。
- [x] **spin-angular、spin-angular_mpi** [共用输入与块报告](../../src/apps/spin-angular/common/rangular_input_summary.f90)。
  原调试菜单仍不启用。串行截断问答或 MPI 头文件分区确认后显示输入。T/V 生成计数保留，
  新增的排序组数含保留组，MPI 为分片之和。输出列实际角数据、日志、可选摘要、计时、排序前记录和复用统计。
- [x] **mcdhf、mcdhf_mpi** [根选择摘要](../../src/lib/core/block_level_selection.f90)只读求解器输入。
  [EOL 权重](../../src/apps/mcdhf/common/eol_weights.f90)共用原有顺序和归一化规则，摘要使用独立数组。
  `SCF radial_failure` 在默认 stdout 续行，详细模式保留完整记录。重试与失败走不同的 stderr 诊断。
  [快照捕获](../../src/apps/mcdhf/common/scf_snapshot.f90)列目录及 `.wfn`、`.mix`、`.context`、`.ready` 模板，
  只读回放省略输出块。
- [x] **ci-solver、ci-solver_mpi** [共享 CI 报告](../../src/apps/ci-solver/common/ci_report.f90)在续算和根选择后确认输入。
  `Davidson profile=` 分为两行，保留全部参数。保留 CI 块标题、QED 提示和[逐 rank 续算行](../../src/apps/ci-solver/mpi/assemble_ci_matrix.f90)，
  将[稀疏矩阵内部计数](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90)改为逐块的下三角存储量和求解状态。
  [续算回归](../../test/test_rci_restart.py)核对完整复用、部分分片补写及 `.source`、`.settings` 发布状态。

**验证范围。** GNU Fortran 16.2.1、Open MPI 5.0.11，OpenMP 与 OpenBLAS 各 1 线程。
Release 定向回归共 25 个不同测试，覆盖串行与 MPI 工作流、轨道估计、分片、LBL、停止、快照、
告警和失败分流、CI 边界及 1、2、4 ranks 续算。另用 `f2018-check` 构建八个目标，
通过 8 项串行和 3 项双进程定向检查。未执行全套 F2018 警告预算验收。

针对并行变动的二进制 I/O，另在本节开始时冻结的副本上只叠加本节改动。复用 §5.1 B 的输入，
按相同目标和布局比较 25 组运行（含 8 条预期失败）。退出码全部一致。71 个新增或变化文件条目含失败残留，
63 个逐字节一致，6 个角文件只差 generation，2 个 MPI 冷启动检查点只差 run ID。
六组 SCF 的迭代和停止记录、能量、混合系数及径向 P/Q 在各自布局内一致。
不同布局之间仍按 §5.1 分列。以上不代替 §6 的全套验收或物理精度评估。

### 5.4 补齐跃迁与性质程序

2026-12-26，基于 RelAtom `5b1dc69` 和本节开始时冻结的工作树。正式接入 13 个目标。
结果表与轻量工具见 §5.5。实际块顺序见 §3，交互和清单约定见[工作流手册](../../manual/workflow.md#终端输出与文件导出)。

- [x] **biorthtransform、biorthtransform_mpi** 完成 J 选择后再确认[双态输入](../../src/lib/core/biorthogonal_state_files.f90)。
  异态在 manifest 成功关闭后报告目录、两侧轨道和混合文件、manifest 和新写缓存。同态说明复用原文件，不列新产物。
- [x] **transition、transition_mpi、transition_phase** 光速、网格、多极和不同 J 限制先于输入摘要。
  [角系数报告](../../src/apps/transition/common/transition_angular_generation.f90)保留多极总数，增加各初末态块对的计数。
  [CSV](../../src/apps/transition/common/transition_line_report.f90)关闭后列实际路径和新发布缓存，LSJ 输入提示不作为输出。
- [x] **gj、hyperfine、isotope 及各自 MPI 版本** 在[网格问答](../../src/lib/core/property_radial_grid.f90)和读取校验后，
  由 rank 0 一次报告已确认的状态、网格、微扰、计数和混合块。保留 CSF 进度。按来源列实际报告、非对角文件及调试文件。
  三个 MPI 入口拒绝非默认设置时仍提前停止，打印阶段告警，退出 0 且没有成功结束块。
- [x] **isotope、isotope_mpi** 高阶场移在输入摘要前确认，保存问题保留在检查缓存之后。
  [串行](../../src/apps/isotope/serial/calculate_isotope_shifts.f90)与 [MPI](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90)
  都只列[已发布的角缓存](../../src/apps/isotope/common/open_isotope_shift_angular_cache.f90)。分别检查两个算符，全命中时只列主报告。
- [x] **radial-density、radial-density_mpi** 在轨道排序确认后报告输入，统一列进度与完成提示。
  分 κ 保留密度矩阵、占据数和本征向量的科学表格及续行规则。结束时列实际密度报告与自然轨道路径。

**兼容性和验证。** [双正交测试](../../test/test_biorthogonal_states.py)及[跃迁测试](../../test/test_radiative_transitions.py)
区分全命中、部分重建和临时缓存。MPI 的命中标记与原有排序计数一起归约，
rank 0 按来源进程输出 `Rank N: Angular data read from file:`，避免 worker 消息插入输入路径的续行。
部分重建时按模板列文件，并给出实际写入分片数。[描述符流水线](../../test/test_descriptor_pipeline.py)
核对阶段次序、串行非默认问答和 MPI 限制。[同位素缓存](../../test/ris4/cache_reuse.py)和
[径向密度](../../test/radial_density/regression.py)各自复核终端与文件。

GNU Fortran 16.2.1、Open MPI 5.0.11，OpenMP 和 OpenBLAS 均为单线程。Release 定向检查覆盖
13 项串行测试、12 项 MPI 测试及两个旧 Makefile 构建。另用 `f2018-check` 验证串行和 MPI 路径。
在运行时检查中发现 worker 的缓存命中提示曾插入 rank 0 的长文件名续行，
改为归约后统一打印，并在双态测试中检查命中信息不能出现在输入摘要内。

使用 §5.1 B 的输入，在相同程序和布局下比较 37 组记录。13 条主正常路径、13 条预期失败、
7 条缓存复用、2 条同态双正交和 2 条同位素缓存保存的退出码均与改动前一致。
按运行前后文件名与哈希统计，53 个新增或内容变化的文件条目中，49 个逐字节一致，
4 个 MPI 双正交角缓存只在尾部 generation 字段有差异。复用时原缓存字节不变。
检查范围限于本节夹具，不代替 §6 的全套验收。

### 5.5 补齐结果表与轻量工具

- [x] **energy-levels** 保留逐文件读取及交互选择，确认全部输入后一次列出 `[Input]`。
  默认在 `[Results]` 打印能级表，保留 `  | ` 续行。导出时一条记录一行，关闭成功后在 `[Output]` 列路径。
  两种模式保留 `Date and Time:`。[能级回归](../../test/energy-levels/regression.py)核对完整 stdout、
  多文件、长构型、UTF-8 路径、导出失败和输入冲突。
- [x] **isotope-line-shift** 保留 `[Input]` → `[Output]`。汇总两态报告、混合来源、参数、单位及成对采用的
  LSJ 标签。非法选项仍终止且不重问，原先无状态码的 `stop` 改为非零退出并报告 `Error [Input]`。
  [线位移回归](../../test/ris4/isotope_line_shift_units.py)核对两种来源、单位转换、标签和输入失败。
- [x] **jj2lsj_omp** 在混合块预览和问答后汇总选定能级数、阈值、标记约定与输出选项。
  `[LS coupling conversion]` 只报告一次后端配置，逐块列并行批量大小和实际处理行数，权重告警走 stderr。
  关闭文件后按实际选择列标签、CSF 列表、展开、唯一标签及摘要、profile 和新写出的变换缓存。
  [转换回归](../../test/jj2lsj/check.py)覆盖九壳层续行、权重告警、串并行系数和缓存写入与回放。
- [x] **wavefunction-quality** 采用 §2.3 模板。[检查回归](../../test/wavefunction_quality/test_inspect.py)
  核对帮助、输入错误、报告写入失败和正常报告。只有摘要发布后才列目录、`summary.json`、`orbitals.csv`、
  `overlaps.csv`、`blocks.csv` 和 `roots.csv`。另用受限内存夹具核对退出 3 时的未完成状态和完整清单。

本节用 GNU Fortran 16.2.1 在 OpenMP 开启的 Release 和关闭 JJ2LSJ OpenMP 的 `f2018-check` 下
各通过 10 项定向测试。用 §5.1 B 输入及补充夹具对照本节改动前后的 21 个场景，退出码一致。
33 份文件对照中，30 份逐字节一致，1 份 profile CSV 仅耗时不同，2 份检查摘要仅耗时或峰值内存不同。
非法选项的退出码修正另行测试。帮助沿用原有 81 列用法行。后续合并验收见 §5.6。

### 5.6 整理文档与回归

- [x] 执行 §6 全部十类检查，记录[配置、证据和未覆盖范围](../reviews/evidence-0123-runtime-output-acceptance.md)。
- [x] 更新[手册](../../manual/workflow.md#终端输出与文件导出)、应用 README 和[索引](../README.md)，
  将稳定规范移入 [Design 0046](../implemented/design-0046-unified-runtime-output.md)。保留 [Plan 0011](../archive/plan-0011-terminal-output-formatting.md)、
  [Plan 0014](../archive/plan-0014-standard-output-routing.md)、
  [Plan 0015](../archive/plan-0015-program-stdout-adjustments.md) 的历史结论。

## 6. 验收

**通过，范围限于下表和[验收记录](../reviews/evidence-0123-runtime-output-acceptance.md)列出的夹具。** Release 定向测试 84 项，
`f2018-check` 本地测试 52 项。121 条运行记录覆盖 25 个目标，包括 9 个 MPI 目标的 1、2、4 进程布局。
与 §5.1 B 的 61 条记录做同布局对照。其余记录补测复用、退出分支及其他进程数。

| 已通过的检查 | 通过条件 |
| --- | --- |
| 模板完整性 | 对 25 个目标逐项比对 §2 和 §5。检查标准计时路径、能级工具的时间戳、轻量模板以及同态复用、回放、无文件输出等例外。 |
| 排版 | 默认报告、轨道表、长路径和续行含缩进不超过 80 显示列。字段对齐，块间空行一致，UTF-8 字符和完整路径可还原。单列显式诊断与兼容记录的例外。 |
| 交互 | 同一输入得到相同问题顺序、默认值和重试行为。提示及时刷新，应答后留一空行。可恢复的无效应答允许重试成功，不要求非零退出。 |
| 失败与输出流 | 正常报告写 stdout。不可恢复的 EOF、非法状态、文件 I/O 或计算错误保留已输出阶段，stderr 含阶段和原因，按原有失败契约退出。核对非零状态及缺少成功结束块，区分正常 EOF、帮助和检查结果码。 |
| 进度与诊断 | 共享进度使用固定里程碑或时间、工作量间隔。重复内部计数、逐项追踪和运行时异常不混入普通报告。保留已登记的兼容行并验证对应消费者。 |
| 文件清单 | 按实际目录核对角色、路径、可选产物、MPI 分片和同态复用。未生成的文件不列，启动模板不能替代结束清单。 |
| 内容兼容 | 同一科学基线下对照结果文件字节、表头、数值、单位及旧解析行。能级终端表去除结构和续行标记后与导出表一致，文件中每个能级一条完整记录。 |
| SCF | 覆盖单块单根、多块同号根、多根、约束、冻结、长迭代、捕获和回放。区分初始化与首轮、块对角平均与加权能量、默认与详细模式。分别核对收敛、固定预算、上限和失败的状态、诊断、退出码及实际保存文件。 |
| MPI | 对适用入口用支持 1、2、4 ranks 的夹具检查共享块仅出现一次，rank 0 报告结束，worker 私有诊断可识别，失败无挂起。保留续算行和静默机制的现有测试。 |
| 工具与文档 | 检查 `energy-levels --output`、LSJ 标签、线位移报告、轻量工具帮助及四种退出码，核对手册链接和 fish 示例。 |

验收范围限于终端报告、输出契约及既有计算结果的兼容性。物理精度、SCF 物理收敛和大规模性能需要独立证据。

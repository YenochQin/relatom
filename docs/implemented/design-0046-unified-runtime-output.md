# 统一运行输出

2026-12-26。覆盖 RelAtom 的 25 个应用目标。开发者可查[公共接口](../../src/lib/core/readme.md#终端报告接口)，
使用者可查[工作流手册](../../manual/workflow.md#终端输出与文件导出)。
[实施记录](../archive/plan-0026-unified-runtime-output-template.md)和[验收证据](../reviews/evidence-0123-runtime-output-acceptance.md)分别说明迁移过程和已测分支。

## 1. 如何判断一次运行的结果

- 先看退出码和 stderr。常规报告和进度走 stdout，`energy-levels` 另保留终端提问。解析时保留原始两条流，
  合并日志中来自其他进程的诊断可能与主进程进度交错。
- 再核对该程序的结束标记和状态。计时结束只说明执行到结束路径。
  SCF 的联合收敛要求唯一的 `SCF stop reason=both iteration=<正整数> energy=passed`，
  并核对 `State`、所选根和当前结果文件。固定预算和迭代上限也能正常返回。
- 最后查 `[Output]` 和实际文件。启动时的模板可能包含未选择的输出。
  中途失败可能留下文件。读取科学表格时优先使用程序提供的结果文件。
- `gj_mpi`、`hyperfine_mpi`、`isotope_mpi` 只支持默认设置。配置中指定 `default_settings = false` 时校验失败，程序返回非零状态。

## 2. 统一模板

### 2.1 标准运行骨架

```text
<program banner，单行程序名或图样>

    <程序用途说明，一至两行>

Start Calculation: YYYY-MM-DD HH:MM:SS.mmm ±HHMM

Input files
  <角色名>          <路径或模板>
  ...

<MPI 程序显示 Participating nodes 和适用的工作目录信息>

[configurations]
  toml_file        = "<配置文件名>"
  conf             = "<状态名>"

  <当前分支的参数> = <值>

[<程序阶段 1>]
  <该阶段的参数、计数、进度或算法自己的表格>

[<程序阶段 2>]
  <该阶段的迭代、块进度或算法自己的表格>

[Results]                     # 仅当程序直接在终端显示结果表时出现
  <程序自己的结果表>

[Output]
  <角色名>          <实际输出文件路径>
  ...

Calculation Completed : YYYY-MM-DD HH:MM:SS.mmm ±HHMM
Wall time: N seconds
```

发生不可恢复的运行错误时，保留已经输出的阶段，在 stderr 报告原因并以非零状态退出。一般格式如下。

```text
Error [<阶段>] <原因，附状态名、文件路径、iostat 或 rank>
```

可恢复的问题使用以下告警格式。单层配置校验失败时报告错误并退出。

```text
Warning [<阶段>] <原因>
```

### 2.2 固定规则

| 项目 | 约定 |
| --- | --- |
| 首部 | 允许 Unicode、ASCII 图样或单行程序名。用途说明缩进四格，串行与 MPI 复用 `program_banners`。 |
| 计时 | 计时程序保留公共起止时间、时区、精度和空行。下述能级工具与 §2.3 的轻量工具单独处理。 |
| 输入文件 | `Input files` 列出输入角色和路径或模板。没有外部输入文件时可省略。 |
| 配置参数 | `[configurations]` 只列配置文件名、状态名和本次分支允许用户设置的参数。按本段最长键名对齐等号，长值对齐值列，浮点数最多 12 位有效数字。MPI 仅由 rank 0 输出。`energy-levels` 保留原有问答和 `[Input]`。 |
| 阶段与字段 | 适用阶段独占一行，采用 `[阶段名]`。配置段以外的普通字段缩进两格、标签区 18 列、值从第 21 列开始。标签占满或超过标签区时，值在下一行从第 21 列开始。长路径换行，不截断。 |
| 行宽 | 默认人类可读报告含缩进不超过 80 显示列。显式诊断、调试或重放中已有解析器依赖的长记录单独核对，不能据此放宽默认报告。 |
| 结果 | 算法表格可留在所属阶段。独立终端结果表或轻量检查结论使用 `[Results]`，不将仅写文件的表搬到终端。 |
| 输出 | `[Output]` 列出本次实际写出的持久文件和角色。没有新文件时省略，启动时的模板提示不能代替最终清单。 |
| 输出流 | 正常报告和问题写 stdout，告警和错误写 stderr。既有兼容行保留原文、缩进、顺序和输出流，修改前先核对消费者。 |
| MPI | rank 0 负责共享启动、阶段、进度、汇总和结束。私有信息用 `Rank N: ` 标识，保留 worker 静默和异常转发机制以及已有兼容格式。 |

常规报告的 80 列限制包括前缀和缩进。显式 SCF 诊断保留逐条记录。帮助用法行、底层文件或描述符
错误、Fortran 运行时和 MPI 启动器输出可能更长。保留完整错误上下文和可匹配的文件名。
`Rank N:` 标识进程私有行。已有文件错误还可能在独立行给出 `MPI rank N`。

两个结果程序的区分如下。

- [energy-levels](../../src/apps/energy-levels/energy_levels_main.f90) 默认将能级表写到 stdout，
  放入 `[Results]`。`--output FILE` 将表写入文件，终端只需在 `[Output]` 报告路径。
  保留单行标题、`Date and Time:` 和 `  | ` 续行，不加求解器计时块。
- [isotope-line-shift](../../src/apps/isotope/isotope_line_shift_main.f90) 将线位移表写到
  `isotope_shift_output_unit` 对应的 `.fi` 或 `.cifi`。保留 `[configurations]` → `[Output]`，
  不要求 `[Results]`。[单位与文件测试](../../test/ris4/isotope_line_shift_units.py)从报告文件读取数值。

### 2.3 轻量工具模板

`wavefunction-quality` 的 `inspect` 模式使用以下布局，无求解器计时块。

```text
wavefunction-quality

    <检查说明>

[configurations]
  toml_file  = "relatom.toml"
  conf       = "<状态名>"
  input_dir  = "<目录>"
  output_dir = "<目录>"

[Checks]
  <检查项目或检查状态>

[Results]
  <检查结论>

[Output]
  Directory         <报告目录>
  Summary           <summary.json 路径>
  <四个 CSV 表的角色与路径>
```

保留 `wavefunction-quality:` 错误前缀，阶段诊断须与现有消费者兼容。
[退出码](../../src/apps/wavefunction-quality/README.md#退出码)为 0 检查全部完成、1 报告写出失败、
2 参数、路径、格式或身份等输入错误、3 检查未完成。参数和路径错误可能没有报告。
输入内容无效或检查未完成时仍可能有报告，清单以实际写出情况为准。

### 2.4 SCF 阶段的可读性设计

串行和 MPI 共用
[阶段报告](../../src/apps/mcdhf/common/scf_report.f90)、[迭代表](../../src/apps/mcdhf/common/scf_iteration_output.f90)
和[停止状态](../../src/apps/mcdhf/common/scf_stopping.f90)。普通 EOL 路径按以下顺序输出。

1. 块选择前列出 J/宇称和逐块 CSF 数。`[configurations]` 汇总配置文件及当前分支的设置，见[显示规则](../../manual/config.md#查看本次配置)。
   `[Spin-angular coefficients]` 报告角数据路径、块数和 CSF 总数。
2. `[Self-consistent field iterations]` 中的 `Initialization` 单列首次 Hamiltonian 求解和混合更新。
   只读回放使用 `Snapshot replay`。非 EOL 路径不强制出现 EOL 专用表。
3. 每轮保留一次 `Iteration number`。按需显示 `Constraints` 中的轨道对和 Lagrange 乘子，
   以及 `Orbital updates` 中的 `Orb.`、`Energy (Eh)`、`Meth`、`Origin par`、`SC error`、
   `Norm error`、`Damp` 和 `Match/Last`。最后一列合并匹配点和末网格点，表头及常规数据按 80 列排版。
4. `Blocks` 中每个 `Average energy` 对应一个块的 Hamiltonian 对角平均。
   `Levels` 保留 `Level … Energy = … Weight =`，能量行右侧附块号和 J/宇称，允许跨块同号根。
   `Energies` 中的 `Weighted average energy` 是优化目标。保留原行顺序和数值格式。
5. 默认在 EOL 结果处集中显示 ASF 主成分和带轨道标签的占据数。要在相同的默认停止条件下查看逐轮明细，
   在[现有菜单](../../src/apps/mcdhf/common/scf_policy.f90)中选择 `s`、`joint`。
   详细诊断写 stdout，允许保留可解析的长记录。没有 `--scf-detail` 选项。
6. `SCF result` 区分 `Converged after …`、`Fixed SCF budget completed`、`Iteration limit reached`
   和已接入失败报告的 `Failed`。正常停止时列出原因、已完成轮数和容差，按适用条件显示非冻结轨道最大误差、
   能量变化和相对阈值。保留 `SCF stop reason=`、`max_error=` 和 `tolerance=`。
   上限分支在 stderr 保留 `Maximum iterations in SCF Exceeded.` 和
   `Self-consistent field did not converge within maximum_scf_iterations = N`。
   `Calculation Completed` 只表示程序走到结束路径，不能据此判定收敛。
7. 常规 `[Output]` 列轨道、EOL 混合文件、日志和摘要。串行按选项列计时和验证文件，
   MPI 按选项列角数据追踪和验证分片。捕获模式报告快照目录和四种文件模板。只读回放不列新结果文件。

## 3. 各应用模板映射

表中按运行顺序列出阶段和产物报告。表头、启动区文件模板、参数回显和结束计时不计入阶段。
带条件的路径按实际运行分支解释。同一入口的多种工作模式共用一行。

| 应用目标 | 数量 | 当前阶段顺序 | 当前输出行为 |
| --- | ---: | --- | --- |
| [`nucleus`](../../src/apps/nucleus/nucleus_main.f90) | 1 | `[configurations]` → `[Output]` | 报告确认后的点核或有限核参数，文件写入和关闭成功后列出 `nucleus.nml`。 |
| [`wfn-estimator`](../../src/apps/wfn-estimator/wfn_estimator_main.f90) | 1 | `[configurations]` → `[Initial orbitals]` → `[Output]` | 轨道阶段含来源与正交化后轨道表，最后列初猜、实际生成的摘要及调试文件。 |
| [`spin-angular`](../../src/apps/spin-angular/serial/rangular_main.f90)、[`spin-angular_mpi`](../../src/apps/spin-angular/mpi/rangular_mpi_main.f90) | 2 | `[configurations]` → `[Spin-angular coefficients]` → `[Output]` | 分块报告 J/宇称、CSF 数、密度、T/V 计数和排序组数。列角数据和启用的附加文件。 |
| [`mcdhf`](../../src/apps/mcdhf/serial/rmcdhf_main.f90)、[`mcdhf_mpi`](../../src/apps/mcdhf/mpi/rmcdhf_mpi_main.f90) | 2 | `[configurations]` → `[Spin-angular coefficients]` → `[Self-consistent field iterations]` → `[Output]` | 见 §2.4，回放省略输出清单。 |
| [`ci-solver`](../../src/apps/ci-solver/serial/rci_main.f90)、[`ci-solver_mpi`](../../src/apps/ci-solver/mpi/rci_mpi_main.f90) | 2 | `[configurations]` → `[Configuration interaction]` → `[Output]` | 确认根选择，保留块 BEGIN/END 和 QED 提示。列混合、摘要、新建或补写的检查点和实际发布的复用文件。 |
| [`biorthtransform`](../../src/apps/biorthtransform/serial/biorthtransform_main.f90)、[`biorthtransform_mpi`](../../src/apps/biorthtransform/mpi/biorthtransform_mpi_main.f90) | 2 | 异态 `[configurations]` → `[Biorthogonal transformation]` → `[Output]` | 异态列目录、两侧变换文件、manifest 和新写缓存。同态显示 `[configurations]` 与复用提示。 |
| [`transition`](../../src/apps/transition/serial/rtransition_main.f90)、[`transition_mpi`](../../src/apps/transition/mpi/rtransition_mpi_main.f90)、[`transition_phase`](../../src/apps/transition/serial/rtransition_phase_main.f90) | 3 | `[configurations]` → `[Transition]` → `[Output]` | 列出多极与筛选，按块对报告排序计数。普通和带相位的串行入口共用[驱动](../../src/apps/transition/serial/transition_serial_driver.f90)，列实际 CSV 和新写缓存。 |
| [`gj`](../../src/apps/gj/serial/gj.f90)、[`gj_mpi`](../../src/apps/gj/mpi/gj_mpi.f90) | 2 | `[configurations]` → `[Landé g factors]` → `[Output]` | 根据混合来源列 `.gj` 或 `.cigj`。 |
| [`hyperfine`](../../src/apps/hyperfine/serial/hyperfine_main.f90)、[`hyperfine_mpi`](../../src/apps/hyperfine/mpi/hyperfine_mpi_main.f90) | 2 | `[configurations]` → `[Hyperfine structure]` → `[Output]` | 列主报告和非对角报告，保留原有矩阵元进度。 |
| [`isotope`](../../src/apps/isotope/serial/isotope_main.f90)、[`isotope_mpi`](../../src/apps/isotope/mpi/isotope_mpi_main.f90) | 2 | `[configurations]` → `[Isotope shifts]` → `[Output]` | 高阶场移选择进入输入摘要，列出缓存保存设置。列主报告与本次发布的一体、二体缓存。 |
| [`isotope-line-shift`](../../src/apps/isotope/isotope_line_shift_main.f90) | 1 | `[configurations]` → `[Output]` | 列输入报告、来源、模式、单位、参数和实际采用的 LSJ 标签文件。数值表只写 `.fi` 或 `.cifi`。 |
| [`radial-density`、`radial-density_mpi`](../../src/apps/radial-density/common/radial_density_main.f90) | 2 | `[configurations]` → `[Radial density]` → `[Output]` | 确认轨道排序。[密度计算](../../src/apps/radial-density/common/density_calculation.f90)复用 CSF 进度，按 κ 报告矩阵与占据数，列密度和自然轨道文件。 |
| [`jj2lsj_omp`](../../src/apps/jj2lsj/jj2lsj_main.f90) | 1 | `[configurations]` → `[LS coupling conversion]` → `[Output]` | 先预览混合块，确认选项后由[运行报告](../../src/apps/jj2lsj/jj2lsj_report.f90)汇总输入、线程配置和实际产物。[转换过程](../../src/apps/jj2lsj/jj2lsj_conversion.f90)按块报告 LS 行进度和权重告警。 |
| [`energy-levels`](../../src/apps/energy-levels/energy_levels_main.f90) | 1 | `[Input]` → `[Results]` 或 `[Output]` | 确认全部文件后汇总混合数据。终端表和文件导出互斥，保留 `Date and Time:`。 |
| [`wavefunction-quality`](../../src/apps/wavefunction-quality/wavefunction_quality_command.f90) | 1 | `[configurations]` → `[Checks]` → `[Results]` → `[Output]` | 无计时块。摘要发布后列目录和五个文件，参数与路径错误可提前返回。 |

## 4. 公共实现

### 4.1 共享模块

| 模块 | 已承担的职责 |
| --- | --- |
| [run_report](../../src/lib/core/run_report.f90) | 集中阶段名、普通字段、终端结果行、实际文件清单、共享及进程私有诊断。每次运行使用一个 `terminal_report`，MPI 版本用 `report_for_rank` 设置进程身份。见[接口说明](../../src/lib/core/readme.md#终端报告接口)。 |
| [program_banners](../../src/lib/core/program_banners.f90)、[run_timer](../../src/lib/core/run_timer.f90) | 程序标题、说明、输入模板、时间戳、`begin_run_timer`、`finish_run_timer` 和 `write_run_stage`。阶段名由调用方传入。 |
| [terminal_output](../../src/lib/core/terminal_output.f90) | `terminal_columns = 80`、`write_line`、`write_field`、`rank_prefix`、CSF 输入、混合块表、CI 块标题、稀疏度和排序计数。核心结构、跃迁与性质目标经公共报告接口复用字段排版。 |
| [calculation_state_files](../../src/lib/core/calculation_state_files.f90)、[biorthogonal_state_files](../../src/lib/core/biorthogonal_state_files.f90) | `report_state_inputs` 和 `report_pair_inputs` 分别用于保留的单态入口和双态输入。双态摘要按实际来源列原始文件、变换文件及 manifest。 |
| [property_report](../../src/lib/core/property_report.f90) | 统一性质程序的实际网格、微扰选项、混合块摘要和报告文件关闭。双态程序复用网格字段。 |
| [csf_progress](../../src/lib/core/csf_progress.f90) | 按 CSF 规模选择 1、5、10 或 20 秒间隔，另有完成提示。角系数、跃迁及多种属性程序已经使用，不要求再增加一套百分比进度。 |
| [mpi_utilities](../../src/lib/mpi/mpi_utilities.f90)、[mpi_run_logging](../../src/lib/mpi/mpi_run_logging.f90) | rank 0 启动和结束、节点和工作目录汇总、按程序选用的 worker 静默。应用内部负责选择报告时机。 |
| [application_config](../../src/lib/core/application_config.f90)、[input_error_handling](../../src/lib/relatom_base/input_error_handling.f90) | 校验所选表并报告错误。`energy-levels` 的终端输入留在[应用目录](../../src/apps/energy-levels/energy_input.f90)。 |

### 4.2 输出文件清单

串行和 MPI 均把配置写到标准输出。程序不另写 `.log` 文件。可用 `tee` 保存运行输出，详见[单层配置](../../manual/config.md)。

公共接口 `report%output(role, path, written)` 在首个有效条目前写出 `[Output]`，跳过未分配、
空白或明确未写出的路径。实际写出状态由应用提供。常规串行 EOL 的字段布局示例如下。

```text
[Output]
  Orbitals          name.wfn
  Mixing            name.mix
  Summary           name.rmcdhf.summary
```

MPI 共享结果只列一次，私有文件用 `<rank>` 模板。用于读取的旧缓存、未选择的可选输出和未成功写出的文件
不能作为本次新产物。重复使用的输入和输出路径需按实际角色区分。

在双正交和跃迁缓存模板中，`<scratch>` 表示各进程的临时根目录，`<rank>` 表示进程编号。
只补写部分分片时，用 `Shards written` 核对写出数和总进程数。自旋角文件将编号放在文件名中。
CI 完整复用时保留每个 rank 的 `rows read from restart file`，摘要文件只保留一份计数。

## 5. 维护和回归

改动输出前查[消费者清单](../reviews/evidence-0122-runtime-output-baseline.md#3-终端输出消费者)。
新增字段优先调用 `terminal_report`，按事件打印一次。修改兼容记录时，同步修改对应解析器和断言。
保留科学表格的单位、精度、行边界、列顺序及原文件格式。除 `energy-levels` 外，计算参数只从 `relatom.toml` 或 `-c FILE` 选择的 TOML 读取。

[基础排版](../../test/check_terminal_output.py)、[无提示启动](../../test/check_terminal_prompts.py)、
[串行和 MPI 报告探针](../../test/check_run_report.py)覆盖公共规则。涉及数值或文件的程序还需运行
[逐程序回归](../reviews/evidence-0123-runtime-output-acceptance.md)，并按相同输入、相同并行布局比较结果。

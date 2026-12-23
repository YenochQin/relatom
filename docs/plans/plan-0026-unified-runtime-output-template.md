# Plan 0026 · RelAtom 统一运行输出模板

2026-12-20，分程序实施中。源码核对基线为 RelAtom `ef50fbb` 及当日工作树。本计划只规范程序运行时写入终端的
人类可读报告，不改变科学结果文件格式、数值计算流程或交互输入顺序。勾选项只表示已经核实的事实，
后续代码改动和验收均需另行实施。

### MCDHF 实施记录

2026-12-23 · RelAtom 45dbfff2 及已接入 T6 的工作树。`mcdhf` 与 `mcdhf_mpi` 已共享
[报告模块](../../src/lib/mcdhf_common/scf_report.f90)和[终端字段排版](../../src/lib/core/terminal_output.f90)。
[使用说明](../../src/apps/mcdhf/README.md#terminal-report)记录实际布局。为兼容已归档的解析脚本，
每轮沿用一个 `Iteration number` 标题，保留 `Average energy` 与 `Level … Energy = … Weight =` 前缀，
将块号、J/宇称并入行尾，不另印重复的能量表。轨道表改为 `Match/Last`。诊断开关沿用现有 `s` 菜单。
流程检查覆盖串行、MPI、单根、多块同号根、冻结、上限、固定预算、重放和长路径。
本次只迁移 MCDHF 族，后文其它程序的目标和验收清单继续保留。

## 1. 目标与边界

25 个应用目标已经共享 `program_banners`、`run_timer` 和 `terminal_output`，每个程序也都有自己的
banner、启动块、阶段或输出提示。但各程序的报告结构仍不一致：

- `wavefunction-quality` 没有 banner 和统一计时块；
- `nucleus` 只有 `[Output]`，没有输入摘要块；
- `gj`、`hyperfine` 等属性程序把输出文件写在启动提示中，没有统一的 `[Output]` 列表；
- `energy-levels`、`isotope-line-shift` 直接在终端打印结果表，没有更明确的 `[Results]` 与 `[Output]` 区分；
- `biorthtransform`、`transition` 等程序的输入报告和阶段标题顺序不完全相同；
- 各程序对字段对齐、阶段名称和输出路径列表仍有局部写法。

本计划统一的是**运行打印报告的模板骨架**，不是把所有程序的正文改成同一句话，也不把所有结果文件
改成同一种编码。每个程序继续使用自己的 banner、阶段名称、科学表格和结果文件，但启动、输入、
计算阶段、结果、输出和结束块的位置和排版方式由公共模板控制。

不在本计划范围内：

- 不修改 `RAD--WFN`、`CSF--MIX`、`CSF--ANG`、角缓存、RCI restart、CSV 或文本结果文件格式；
- 不新增 JSON/JSONL 事件日志、不引入机器可读输出协议；
- 不改变数值算法、单位、有效位、表头字段和计算输出字节；
- 不改变交互问题的读取顺序、默认值、重试规则和 stdin 接收方式；
- 不合并不同程序的物理结果表列结构。

## 2. 统一模板

### 2.1 标准运行骨架

```text
<program banner，单行程序名或图样>

    <程序用途说明，一至两行>

Start Calculation: YYYY-MM-DD HH:MM:SS.mmm ±HHMM

Input files
  <角色名>          <路径或模板>
  ...

<MPI 时：Participating nodes 及各工作目录信息>
<交互问答；仅交互运行时出现，问题独占一行，应答后留一空行>

[Input]
  State             <状态名>
  <其他已确认输入摘要>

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

失败时保留已经输出的阶段，在 stderr 追加统一格式的诊断，并以非零状态退出：

```text
Error [<阶段>] <原因；附状态名、文件路径、iostat 或 rank>
```

非致命问题使用：

```text
Warning [<阶段>] <原因>
```

### 2.2 固定规则

| 项目 | 模板约定 |
| --- | --- |
| banner | 所有程序都必须有报告首部。允许 Unicode 图样、ASCII 图样或单行程序名；单行名称也属于 banner 槽位。 |
| 程序说明 | banner 后方四格缩进；由 `program_banners` 维护，串行和 MPI 共享。 |
| 启动与结束 | 由公共计时模块写 `Start Calculation`、`Calculation Completed` 和 `Wall time`；保留原有时区、精度和空行。 |
| 输入文件清单 | 统一 `Input files`；每项两格缩进，角色名与路径分列对齐；没有外部文件输入时允许省略本块。 |
| 交互问答 | 放在启动块之后、`[Input]` 之前；提示写 stdout 并刷新，回答后留一空行；不放入结果表块中。 |
| 阶段标题 | 统一写成独占一行的 `[<阶段名>]`；阶段名由公共常量维护，不在各应用自行拼写。 |
| 字段行 | 两格缩进，标签列宽十八字符，值从第 21 列开始；超长字段由 `terminal_output::write_line` 按 80 显示列换行。 |
| 结果表 | 放在所属阶段块或独立的 `[Results]` 块中；列名、单位和数据由程序决定，行宽和续行规则遵循公共排版。 |
| 输出清单 | 统一 `[Output]`；列出实际写出的持久结果文件和相应角色名；没有文件输出的程序省略该块。 |
| 错误流 | 正常阶段、字段和结果只写 stdout；告警和错误写 stderr，不混入正常报告。 |
| MPI | 共享启动块、全局阶段、汇总和结束块只由 rank 0 写；worker 的私有信息使用 `Rank N: ` 前缀；沿用已有 worker 静默与异常转发规则。 |
| 兼容行 | 已有脚本依赖的关键行保留原文字和所属输出流；新增模板只补充结构和公共排版，不改变数值字段。 |

`energy-levels` 和 `isotope-line-shift` 直接在 stdout 输出的表格使用 `[Results]`。`[Results]` 是可选的，
不能因为统一模板而把写入结果文件的表格搬到终端。`nucleus` 和 `wfn-estimator` 等工具型程序按实际
拥有的块输出；模板允许省略不适用的阶段块，但块出现时必须遵循同一顺序和排版。

### 2.3 轻量工具模板

`wavefunction-quality` 不进行求解和迭代，采用同一模板的轻量形式：

```text
wavefunction-quality

    <检查说明>

[Input]
  State             <状态名>
  Input directory   <目录>
  Output directory  <目录>

[Checks]
  <检查项目或检查状态>

[Results]
  <检查结论>

[Output]
  Report            <summary.json 及表文件>
```

错误仍写 `wavefunction-quality: <message>` 并由 `Error [Input]` 或 `Error [Checks]` 统一包装；退出码
0、2、3 的语义保持不变。若未来要求图形 banner，可以只补 banner 槽位，不改变检查流程。

### 2.4 SCF 阶段的可读性设计

复核归档运行日志后，`mcdhf` 与 `mcdhf_mpi` 的实际 SCF 输出比单块单根样例复杂：

- 启动问答后先有一次初始 Hamiltonian 求解和初始混合系数报告，然后才进入 `Iteration 1`；
- 多 `J/parity` 块时，每次求解会为每个块各输出一行 `Average energy`，不能当作一个全局标量；
- 多根计算中 `Level` 编号可以在不同块中重复，单看 `Level 1` 无法区分能级；
- 每轮还包含 `Include Lagrange multipliers between:`、`Lagrange multipliers:`、
  `Weights of major contributors to ASF:` 和 `Generalised occupation numbers:`；
- 一次 251 轮的实际日志已超过一万行，其中逐轮重复的 ASF 主成分和占据数占据大部分篇幅；
- 非收敛运行会输出 `Self-consistent field did not converge within maximum_scf_iterations = N`，
  旧日志还出现 `Maximum iterations in SCF Exceeded.`；
- 部分问答在阶段标题之后才出现，导致标题、块选择和后续阶段混在一起。

统一模板把输入选择、初始状态、单轮迭代、可选详细数据和最终结果分开。标准人类可读输出采用下列
形式（多块、多根时展开表格；单块时仍保留表头）：

```text
[Self-consistent field iterations]
  Selected levels        7
  Symmetry blocks        4
  Variational orbitals   12
  Maximum iterations     250
  Working tolerance      1.00E-08

  Initialization
    Blocks
      Block  J/parity  Hamiltonian mean diagonal (Eh)
          1  0 +       -1.7931222629E+03
          2  1 +       -1.7930956858E+03
          3  2 +       -1.7930873587E+03
          4  3 +       -1.7930607136E+03
    Levels
      Block  J/parity  Level  Energy (Eh)          Weight
          1  0 +            1  -1.794637635725E+03   0.040000
          1  0 +            2  -1.794416686883E+03   0.040000
          ...
    Energies
      Weighted average energy  -1.7944049310E+03 Eh

  Iteration 1
    Constraints
      Pair             Lagrange multiplier (Eh)
      2p   4p          2.624374827E-03
      ...
    Orbital updates
        Orb.  Energy (Eh) Meth Origin par  SC error Norm error   Damp Match/Last
        1s+  -1.234567890E+02    3  1.102E+02  4.35E-03  1.77E-02  0.125    364/434
        ...
    Blocks
      Block  J/parity  Hamiltonian mean diagonal (Eh)
          1  0 +       -1.7930790999E+03
          ...
    Levels
      Block  J/parity  Level  Energy (Eh)          Weight
          1  0 +            1  -1.794646778294E+03   0.040000
          ...
    Energies
      Weighted average energy  -1.7944085239E+03 Eh

  SCF result
    Status                 Converged
    Stop reason            orbital and energy
    Completed iterations   13 / 250
    Maximum orbital error  1.52E-09
    Tolerance              1.00E-08
```

迭代块和结果块的规则：

- **输入选择先于阶段标题。** `[Input]` 中列出状态、对称性块、每块 CSF 数和所选 ASF 根/权重、变分轨道、
  最大轮数和容差。当前在阶段标题后才读取的块选择和轨道选择问答，应在不改变问题顺序和 stdin
  语义的前提下收进 `[Input]` 或 `[Input]` 前的问答区，避免阶段的标题已经出现却还没有确定输入。
- **初始化单独成块。** 首次 Hamiltonian 求解和混合系数更新放在 `Initialization`，使用与迭代块
  相同的 `Blocks`、`Levels`、`Energies` 子结构，不冒充 `Iteration 1`。
- **块信息不可省略。** `Blocks` 表逐块列出 `Block`、`J/parity` 和 Hamiltonian 对角平均
  `Hamiltonian mean diagonal (Eh)`；`Levels` 表必须同时列出 `Block`、`J/parity`、`Level`、`Energy (Eh)`、
  `Weight`，避免多块中重复的 `Level` 编号产生歧义。权重是优化权重，表头注明 `Weight`。
- **每次迭代只写一次标题。** 使用 `Iteration N`，不再让每一行重复带 `Iteration number`。
- **子块按需出现。** `Constraints`、`Orbital updates`、`Blocks`、`Levels`、`Energies` 等使用固定
  小标题；没有内容的子块省略。单个字段行沿用两格缩进，长表格由公共 80 列换行过程处理。
- **约束单独呈现。** 有 Lagrange 乘子时，`Constraints` 列出轨道对和乘子值；没有约束时只在初始摘要
  中说明 `No inter-orbital constraints` 或保留 `Lagrange multipliers are not required` 兼容行，不再在
  每轮打印无标题的成对轨道列表。
- **轨道更新表必须控制在 80 列内。** 使用带单位 `Energy (Eh)` 和明确列名的表头；把
  `matching_grid_index` 与 `last_grid_index` 合并为 `Match/Last`（值如 `364/434`），将
  `Orb.`、`Energy`、`Meth`、`Origin par`、`SC error`、`Norm error`、`Damp` 和 `Match/Last` 排成
  不超过 80 显示列的表。原设计的 9 列轨道表加缩进后可达 89 列，违反 `terminal_columns` 上限，
  不得直接沿用。若保留旧列名 `Norm_-_1` 供解析器读取，应以兼容行或单独日志写出，不与新表头混排。
- **初态与每轮能量含义明确。** `Hamiltonian mean diagonal` 是对角平均零点移，`Weighted average energy`
  才是多能级优化的加权目标；两者分别位于 `Blocks` 和 `Energies` 子块。单块单能级时若数值相同，
  只保留有明确含义的标签，不重复打印两个同值行。
- **大表格按详细级别输出。** `Weights of major contributors to ASF`（每能级最多五个系数及 CSF 编号）
  和 `Generalised occupation numbers`（按轨道顺序的长向量）在默认终端逐轮打印会造成日志膨胀。
  标准模板默认每轮只显示 `Levels`、`Orbital updates`、`Energies` 等紧凑信息；ASF 主成分和占据数
  在最终 `SCF result` 或 `--scf-detail`/现有详细诊断路径中输出，并写入 `.rmcdhf.summary` 等文件。
  若需要逐轮轨迹，使用明确的详细模式写入独立文件，仍按轨道标签（`1s`、`2p-` 等）标注占据数，
  不使用无标签的六列数字块。原有逐轮文本在兼容期内可继续写日志，但不再作为默认终端主版面。
- **收敛量集中到结果块。** 每轮只显示本轮能量、轨道更新和必要残差；停止后在 `SCF result` 中集中显示
  `Status`、`Stop reason`、完成轮数、最大轨道误差、能量变化和 `Tolerance`。`SCF stop reason=` 的
  `energy=...`、`max_error=...`、`tolerance=...` 字段拆成带单位的可读行，同时保留旧兼容行。
- **收敛与执行状态分开。** `Status` 使用固定词汇：`Converged`、`Fixed SCF budget completed`、
  `Iteration limit reached`、`Failed`。达到上限时写入当前实际诊断
  `Self-consistent field did not converge within maximum_scf_iterations = N`，并保留旧版
  `Maximum iterations in SCF Exceeded.` 兼容行；失败时写 `Error [Self-consistent field iterations]`。
  `Calculation Completed` 只表示程序按结束路径退出，不能暗示 SCF 已收敛；退出码和是否保存结果沿用
  现行契约并在文档中写明。
- **数值格式统一。** 绝对能级使用固定列宽和足够有效位；残差、能量变化和阈值使用带 `E` 指数的
  紧凑科学格式；同一表列不混用 `D`、`E` 和不同有效位数。保留旧数值字符串的地方明确标为兼容行。
- **详细诊断不进入默认版面。** `Strict SCF` 追踪、Davidson 循环、`SCF update/raw/trial` 采样、径向
  波函数打印和浮点异常提示属于调试或诊断输出，进入独立文件或显式详细模式，不插入普通迭代块。
- **兼容标记。** 现有脚本和测试依赖的 `Iteration number`、`Level ... Energy = ...`、`Average energy`、
  `Weighted average energy`、`SCF stop reason=`、`Status           Converged after ...` 和
  `Maximum iterations in SCF Exceeded.` 在过渡期由同一报告模块从同一事件源生成，或写入现有日志
  文件；消费者迁移完成后再删除重复行。多块日志中旧版重复的 `Level` 行仍按原顺序写出，不能用新模板
  的块表替代旧解析契约。

### 2.5 归档运行日志审计与逐程序修正

2026-12-20 对归档运行日志中 `2026-12-03` 至 `2026-12-13` 的实际输出做了抽样审计；历史日志包含不同版本，
只用于发现内容、噪声和排版问题，最终实现以当前源码为准，并重新捕获当前版本基线。审计结果需要修正
统一模板的以下内容：

- **统一输入问答的位置。** 多个程序的日志在 `Name of state:`、默认设置和来源问答之前已经写出
  `[Input]` 或计算阶段标题，随后又出现块选择、轨道选择、基组选择或参数问答。所有程序应把状态、
  来源、块/根、轨道、阈值和最大轮数等问答收进启动块后的输入区，并在确认后输出 `[Input]` 摘要；
  不改变提问顺序、默认值、重试和 stdin 语义。
- **统一进度输出。** 过渡、超精细、同位素、JJ2LSJ 和径向程序的实际日志逐项打印
  `CSF current/total (rank 0)`、`ls_csf_index = ...` 或按列完成，长任务可达数百至数千行。统一定义
  阶段进度格式，按固定里程碑（开始、25%、50%、75%、完成）或固定间隔输出，共享阶段只由 rank 0
  报告；逐项进度放入详细日志文件。保留原有进度行的地方应标为兼容输出。
- **统一诊断隔离。** 日志中的 `Note: The following floating-point exceptions are signalling: ...`、
  `Calling solve_hamiltonian_blocks...` 重复行、`stored_matrix_element_count = ...` 每次迭代值、
  `mpi_rank = ...`、`rank_scratch_root = ...`、`SCF update/raw/trial`、Davidson 循环和 `Strict SCF`
  属于运行时/调试诊断，不进入默认人类报告；需要保留时写入独立诊断文件或 stderr，并带明确阶段。
- **统一输出清单。** 实际日志中普遍存在启动时先写 `Output files:`、结束时没有 `[Output]` 的情况，
  或 `[Output]` 只给目录或为空（`ci-solver`、`hyperfine`、`isotope`、`rangular`、`transition`、
  `biorthtransform` 等）。正常结束前必须列出实际写出的文件和角色；未写出的可选文件不列。
- **统一数值和单位表头。** `energy-levels`、`wfn-estimator`、`jj2lsj` 的宽表或长定义行必须由
  `terminal_output` 按 80 显示列换行；长配置名和 LSJ 展开不截断。能级导出文件仍保持逐行完整记录。

逐程序实日志发现：

| 程序族 | 实日志现象 | 模板修正 |
| --- | --- | --- |
| `nucleus` | 旧日志只有核参数问答，没有输入摘要和输出路径；当前版本已有 banner 和计时。 | 问答后增加 `[Input]` 摘要（Z、A、核模型/矩）和 `[Output]`（`nucleus.nml`）；保留核参数问题文本。 |
| `wfn-estimator` | 启动后有状态/默认设置问答，随后是状态、电子/轨道/闭壳层、核模型、网格参数、轨道来源菜单、`Orbitals still needed`、重复的来源问答和宽轨道表；最后写 `Wrote initial wavefunction`。 | `[Input]` 保存确认后的状态/头文件/网格/核参数；增加 `[Initial orbitals]` 阶段承载轨道来源选择和正交化后轨道表；`[Output]` 列 `.initial.wfn` 和可选摘要；宽轨道表按 80 列重排，保留来源与网格列。 |
| `spin-angular`、`spin-angular_mpi` | 日志先写 `[Input]` 再问答；`Analysing sparse matrix array definition file ...`、每块进度、密度和 sorted 计数混合；没有结束 `[Output]`。 | 问答移到 `[Input]` 前；阶段内按块显示块号/J/CSF 数、稀疏位置/密度、T/V 计数和排序计数；进度按里程碑输出；`[Output]` 列角数据分片、日志和可选复用文件。MPI worker 信息带 rank 并默认不重复共享头。 |
| `ci-solver`、`ci-solver_mpi` | 日志先写 `[Input]` 再问答；出现大量重复 `Calling solve_hamiltonian_blocks...`、每块数百行 `stored_matrix_element_count`、`Entering QED ...` 后逐 rank 的 `rows read from restart file`，以及 `RCI90 MIXing coefficients File generated.`；结束时 `[Output]` 为空。 | 问答集中在启动后；`[Configuration interaction]` 阶段显示块表、积分/矩阵构建摘要、每块求解状态和 QED 自能摘要；重复调用、每次矩阵计数、逐 rank 续算行进入详细日志；`[Output]` 列 `.cimix`、`.cisum`、`.ci-solver.log` 和实际续算/复用文件。 |
| `jj2lsj_omp` | 日志先写 `[Input]` 再问答；每个块重复 `jj2lsj OpenMP: max threads=...`；`ls_csf_index` 进度、jj/LS 主成分表、`Definition of leading CSF` 长行超过 80 列；`Attention!!!` 和权重和检查写 stderr；没有结束 `[Output]`。 | 问答前移，块计数表和阈值放 `[Input]`；阶段内显示 OpenMP 配置一次和按里程碑的进度；主成分/CSF 定义默认进入详细文件或只在最终摘要显示，终端显示按 80 列重排；stderr 使用 `Warning [LS coupling conversion]`；`[Output]` 列标签、CSF 列表、展开、唯一标签、profile 和变换缓存。 |
| `hyperfine`、`isotope` 及属性类程序 | 日志有启动时 `Output files:`，`Reading radial wavefunctions`、`Mixing file blocks` 表、逐 CSF 进度、每 rank 的 `... wall time (max rank)` 行、装饰性 `Execution Begins/Finished` 和大量浮点异常提示；旧 `ris4` 日志还有逐列 `Column N complete;` 且缓冲后乱序；没有结束 `[Output]`。 | `[Input]` 显示状态、来源、径向/混合块表；阶段内显示进度里程碑和收敛/完成摘要；`[Output]` 列报告、缓存和计时/日志文件；装饰性开始/结束行改为兼容行或移除；浮点异常作为 stderr/详细诊断。 |
| `isotope-line-shift`（旧 `fical`） | 归档目录没有找到旧的完整运行日志；当前依据源码和测试契约。 | 在实施前用当前版本生成独立基线日志；保持 `[Input]` 问答、`[Results]` 线位移表和 `[Output]` 导出文件，不根据旧样例臆造字段。 |
| `biorthtransform`、`biorthtransform_mpi` | 日志出现逐 rank 的 `mpi_rank = ...`、`rank_scratch_root = ...`、重复 `Reading mixing coefficients`；`[Input]` 之后才问变换 J 对称性；结束时只给结果目录；旧日志缺少完整文件清单。 | 输入问答和双态信息集中在 `[Input]`；阶段内只保留共享进度/角缓存/重叠变换摘要；worker 调试隔离；`[Output]` 列出两侧轨道、混合流、`manifest` 和结果目录。 |
| `transition`、`transition_mpi`、`transition_phase` | 日志在 `[Input]` 后继续询问光速、网格和多极列表；阶段有逐 CSF 的过渡角系数进度和 `sorted` 统计；结束没有 `[Output]` 文件清单。 | 所有参数问答收进输入区；阶段按多极/块报告里程碑进度和排序计数；`[Output]` 列主 CSV、相位 CSV、可选 LSJ 标签和实际缓存。 |
| `energy-levels` | 实际日志已有单行 banner、Input files、混合摘要和结果表，但没有统一 `Start Calculation`/`[Input]`/`[Results]`/`[Output]` 块；结果表中的构型标签可导致长行。 | 增加标准块结构；`[Results]` 放能级表，终端按 80 列换行并保留 `  | ` 续行；`[Output]` 列 `--output` 导出文件；结束时保留 `Date and Time:` 兼容行，是否增加标准计时按消费者迁移决定。 |
| `radial-density`、`gj`、`wavefunction-quality` | 归档运行日志中未找到完整旧记录；当前以源码、手册和测试为准。 | 实施前生成当前版本基线；保留其既有阶段/结果语义，并套用统一输入、进度、输出和错误格式，不臆造旧日志字段。 |

## 3. 各应用模板映射

下表给出首批统一后的阶段顺序。阶段内部已有的算法表格和进度行保留；未列出的诊断日志写入独立文件。

| 目标 | 阶段块顺序 | 结果/输出说明 |
| --- | --- | --- |
| `nucleus` | `[Input]`（可选）→ `[Output]` | `[Output]` 列 `nucleus.nml`；交互问答位于启动块后。 |
| `wfn-estimator` | `[Input]` → `[Initial orbitals]` → `[Output]` | `[Input]` 列状态、头文件、核模型和网格；`[Initial orbitals]` 列来源选择和正交化后轨道表；`[Output]` 列 `.initial.wfn` 和可选摘要文件。 |
| `spin-angular`、`spin-angular_mpi` | `[Input]` → `[Spin-angular coefficients]` → `[Output]` | 角日志、诊断和可选复用文件列入 `[Output]`。 |
| `mcdhf`、`mcdhf_mpi` | `[Input]` → `[Spin-angular coefficients]` → `[Self-consistent field iterations]` → `[Output]` | SCF 迭代表保留在迭代阶段；`.wfn`、`.mix`、日志和摘要列入 `[Output]`。 |
| `ci-solver`、`ci-solver_mpi` | `[Input]` → `[Configuration interaction]` → `[Output]` | CI 块 BEGIN/END 和 QED 表保留在配置相互作用阶段；`.cimix`、`.cisum`、续算文件列入 `[Output]`。 |
| `biorthtransform`、`biorthtransform_mpi` | `[Input]` → `[Biorthogonal transformation]` → `[Output]` | 两侧轨道、混合流和 `manifest` 列入 `[Output]`；同态复用提示保留在启动后。 |
| `transition`、`transition_mpi`、`transition_phase` | `[Input]` → `[Transition]` → `[Output]` | 状态对、双正交输入和缓存路径列入 `[Input]`；CSV 结果及可选标签列入 `[Output]`。 |
| `gj`、`gj_mpi` | `[Input]` → `[Landé g factors]` → `[Output]` | `.gj` / `.cigj` 统一列入 `[Output]`，启动提示中的输出文件名保留为兼容行。 |
| `hyperfine`、`hyperfine_mpi` | `[Input]` → `[Hyperfine structure]` → `[Output]` | 主报告和非对角报告列入 `[Output]`。 |
| `isotope`、`isotope_mpi` | `[Input]` → `[Isotope shifts]` → `[Output]` | `.isotope-shift` 报告及可选角缓存列入 `[Output]`。 |
| `isotope-line-shift` | `[Input]` → `[Results]` → `[Output]` | 终端打印线位移表放入 `[Results]`；写出 `.fi` / `.cifi` 时列 `[Output]`。 |
| `radial-density`、`radial-density_mpi` | `[Input]` → `[Radial density]` → `[Output]` | 密度报告和自然轨道列入 `[Output]`；密度矩阵/占据进度保留在阶段内。 |
| `jj2lsj_omp` | `[Input]` → `[LS coupling conversion]` → `[Output]` | 标签、可选 LS 展开和变换缓存列入 `[Output]`；权重表放在转换阶段。 |
| `energy-levels` | `[Input]` → `[Results]` → `[Output]` | 默认能级表放 `[Results]`；`--output FILE` 时在 `[Output]` 列导出文件。 |
| `wavefunction-quality` | 见轻量工具模板 | 检查表、`summary.json` 和报告目录统一列入 `[Output]`。 |

阶段标题集中为一个共享模块中的常量，不改变各阶段内部的科学文本。现有解析器依赖的行，如
`Iteration number`、`Level ... Energy = ... Weight = ...`、`Average energy`、`Weighted average energy`、
`SCF stop reason=`、`Status           Converged after ...`、`Solving Hamiltonian blocks`、
`==== BEGIN CI block ...` 和 `Calculation Completed`，保留原文字、缩进和输出流。

## 4. 公共实现

### 4.1 共享模块

在 `src/lib/core` 增加运行报告模板模块（暂定名 `run_report.f90`，随实施最终命名）：

```fortran
call begin_report(program_name, startup, input_files)
call write_report_stage("Input")
call write_report_field("State", state_name)
call write_report_field("CSF descriptor", descriptor_path)
call write_report_output("Orbitals", orbital_path)
call write_report_warning("Input", message)
call write_report_error("Input", message)
call finish_report()
```

公共过程负责：

- 调用现有 banner、说明和计时过程，保持启动/结束块一致；
- `write_report_stage` 和可选阶段名常量；
- 字段标签宽度、长值按 80 列换行、空行间隔；
- `[Output]` 角色名与路径对齐；
- `[Results]` 的表格标题和表格前后留白；
- stdout/stderr 分流、MPI rank 0 过滤、rank 前缀和错误/告警统一前缀；
- 不直接承接任何科学计算或结果文件写入。

`run_timer` 和 `terminal_output` 继续保留现有公共接口作为底层或兼容包装，避免大规模破坏已有调用方。
交互问答继续复用 `yes_no_input` 和 `input_error_handling`，不通过报告模块读取 stdin。

### 4.2 输出文件清单

各应用应提供“角色名 + 实际路径”的输出信息，不只使用当前的临时打印语句。例如：

```text
[Output]
  Orbitals          name.wfn
  Mixing            name.mix
  Log               name.rmcdhf.log
  Summary           name.rmcdhf.summary
```

MPI 程序列共享结果时只列一次；每 rank 私有文件和分片用 `<rank>` 模板或按现有约定说明，不把 worker
路径逐 rank 打印到全局块。若某个文件因交互选择或错误分支未写出，不列入清单。

## 5. 实施步骤

1. **冻结基准与消费者清单。**  
   已完成归档日志的初步审计（见 2.4、2.5）；实施前再为 25 个目标各保存一份当前源码的成功运行和
   失败运行 stdout、stderr、退出状态和输出文件哈希，补齐 `gj`、`radial-density`、`isotope-line-shift`
   和 `wavefunction-quality` 等日志缺口。列出解析终端输出的脚本、测试和文档，包括
   `test/energy-levels/regression.py`、`test/f2018/check_worker_output.py`、
   `test/f2018/check_cpath_io.py`、`test/f2018/compare_first_sweep.py`、
   `test/test_state_workflow.py` 和 `scripts/compare_frozen_multiplier_runs.py`。不运行新物理计算，
   只用已有夹具和合成探针。

2. **定义模板和公共接口。**  
   实现 `run_report` 的阶段名常量、字段/输出/结果/告警/错误过程及模板单元探针。
   同步更新 `manual/workflow.md` 的“终端输出与文件导出”，写明块顺序、缩进、80 列和 MPI 规则。

3. **迁移核心结构程序。**  
   先迁移 `nucleus`、`wfn-estimator`、`spin-angular*`、`mcdhf*`、`ci-solver*`，覆盖 `[Input]`、
   计算阶段和 `[Output]`。SCF 需覆盖单块单根、多 `J/parity` 块、多根、带 Lagrange 约束、初始
   Hamiltonian 求解、长迭代和非收敛路径；保留 SCF/CI 阶段内部的现有数值文本和顺序，并通过成功、
   无效应答重试、输入缺失和迭代上限路径验证 stdout/stderr。逐轮 ASF 主成分和占据数的详细输出模式
   与默认紧凑模式分开验证。

4. **迁移跃迁与性质程序。**  
   迁移 `biorthtransform*`、`transition*`、`gj*`、`hyperfine*`、`isotope*`、`radial-density*`。
   重点核对双态输入报告、缓存提示和多个输出文件；同态和异态都列出完整 `[Output]`。

5. **迁移结果表与工具程序。**  
   迁移 `energy-levels`、`isotope-line-shift`、`jj2lsj_omp`、`wavefunction-quality`。确保
   `energy-levels --output` 导出的表与终端结果保持既定逐字节关系；能级表解析器和 LSJ 标签路径不因
   新增块而失效。`wavefunction-quality` 保留命令帮助、错误前缀和退出码。

6. **整理文档与回归。**  
   更新 `manual/` 中涉及输出/提示的页面、相关应用 README 和文档索引；将仍适用的统一规则从本计划
   移入 `docs/implemented/`，保留旧 `plan-0011`、`plan-0014`、`plan-0015` 的历史记录而不回改其结论。

每步都以小提交或独立工作树核对，先通过一个应用和公共模板探针，再批量迁移；避免一次改变全部程序的
交互顺序和失败路径。

## 6. 验收

| 检查 | 通过条件 |
| --- | --- |
| 模板完整性 | 25 个目标都输出 banner、启动块、适用阶段的 `[<Stage>]` 顺序、适用的 `[Output]` 和结束块；`[Results]` 只在终端有结果表时出现。 |
| 排版 | 所有人类终端行不超过 80 显示列，包含 `Orbital updates` 表头、数据行和行首缩进；字段和输出路径按模板列对齐；块间空行一致；长路径由公共过程换行且不截断。 |
| 输出流 | 正常报告只在 stdout；告警/错误只在 stderr；交互提示刷新且应答后恰好一空行；交互问题和读取顺序不变。 |
| 输出内容 | 现有科学结果文件、表格和导出的能级表逐字节不变；旧关键行和解析器仍能读取；只有新增的模板结构、字段或输出清单变化。 |
| SCF 复杂输入 | 多块、多根日志的 `Blocks`/`Levels` 表能无歧义对应块、J/宇称和根号；初始化与第 1 轮分开；约束、轨道更新和加权能量位置明确；逐轮大表在默认模式受控，详细模式仍可恢复。 |
| 非收敛与失败 | 迭代上限、固定预算完成和失败分别有明确 `Status`、stderr 诊断和退出语义；`Calculation Completed` 不暗示已收敛。 |
| 输入问答 | 各程序状态、来源、块/根、轨道和参数问答位于 `[Input]` 前或阶段开始前，问题顺序、默认值、重试和 stdin 行为不变；确认后的摘要进入 `[Input]`。 |
| 进度与诊断 | 长任务进度按统一里程碑或间隔输出，逐项明细进入详细日志；重复调用、逐 rank 调试、浮点异常提示、Davidson/SCF 追踪不混入默认报告；worker 信息带 rank。 |
| 输出清单 | 每个正常结束的程序用 `[Output]` 列出实际写出的持久文件和角色；未写出的可选文件不列；旧 `Output files:` 或目录提示仅作兼容保留。 |
| MPI | 1、2、4 ranks 下共享块只写一次；rank 0 负责全局结束块；worker 私有诊断可见且带 rank；失败退出不挂起。 |
| 失败路径 | 输入 EOF、非法状态名、文件打开失败、无效应答重试和计算阶段失败都产生 `Error [<Stage>]`、非零状态和已输出的阶段内容。 |
| 工具兼容 | `energy-levels --output`、LSJ 标签、`wavefunction-quality` 退出码和文本解析回归通过；文档命令在鱼壳示例下可检查。 |

本计划的验收只验证报告模板、输出契约和既有计算结果的兼容性，不构成物理精度、SCF 收敛或大规模性能验收。

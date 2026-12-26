# Plan 0011 · Suite 终端输出格式化

2026-12-04 立项、实施并结项归档。源码盘点以 Suite `c147c194` 及当日工作树为依据。

## 结项

Suite `2ad32df` 实施了 24 个应用的启动说明、输入文件清单、起止时间、问答留白和计算进度。父仓库 `d1ae756` 更新了 Suite gitlink。
独立提交版沿用当时已提交的 `rlevels` 和 `fical` 目标名，构建及 10 项定向回归全部通过。后文保留工作树中的样例和实施证据。
MPI 中断续算的故障注入和历史 GNU Fortran 告警基线各自保留在实施记录中，供后续复核。

## 预期终端样例

下面是 `mcdhf_mpi` 的终端格式示例，图样来自源码中的 [`mcdhf_banner`](../../src/lib/core/program_banners.f90#L114-L122)。
交互部分演示无效应答后的重试，每次应答后留一空行。
`e1_cv_as1`、`maybe`、`y` 是终端回显。CSF 数、最终能量和第 13 轮停止取自 [Zn I 对照](../reviews/evidence-0041-zn-frozen-multiplier-potentials.md)。
时间和新增排版用于示意。

```text
    ███╗   ███╗    ██████╗   ██████╗    ██╗  ██╗   ███████╗
    ████╗ ████║   ██╔════╝   ██╔══██╗   ██║  ██║   ██╔════╝
    ██╔████╔██║   ██║        ██║  ██║   ███████║   █████╗
    ██║╚██╔╝██║   ██║        ██║  ██║   ██╔══██║   ██╔══╝
    ██║ ╚═╝ ██║   ╚██████╗   ██████╔╝   ██║  ██║   ██║
    ╚═╝     ╚═╝    ╚═════╝   ╚═════╝    ╚═╝  ╚═╝   ╚═╝

    Multiconfiguration Dirac–Hartree–Fock

Input files
  Nuclear data      nucleus.nml
  CSF descriptor    <state>_desc.parquet
  CSF header        <state>_header.toml
  Initial orbitals  <state>.initial.wfn
  Angular data      <scratch>/mpi_<rank>.spin-angular-index

Start Calculation : 2026-12-04 14:20:00.000 +0800
Participating nodes: hosts=1, MPI ranks=2

Name of state:
e1_cv_as1

Default settings? (y/n)
maybe

  Enter y or n.
Default settings? (y/n)
y

[Input]
  State            e1_cv_as1
  CSF descriptor   e1_cv_as1_desc.parquet
  CSF header       e1_cv_as1_header.toml
  Initial orbitals e1_cv_as1.initial.wfn

[MCP]
  Angular data     <scratch>/mpi_<rank>.spin-angular-index
  CSFs             75
  Symmetry blocks  1

[SCF]
 Iteration number  13
Level  1    Energy = -1.794673218288D+03    Weight =  1.00000D+00
Weighted average energy:  -1.7946732183D+03
  Status           Converged after 13 iterations

[Output]
  Orbitals         e1_cv_as1.wfn
  Mixing           e1_cv_as1.mix

Calculation Completed : 2026-12-04 14:20:08.000 +0800
Wall time: 8 seconds
RMCDHF_MPI: Execution complete.
```

达到迭代上限时，保留用于旧脚本匹配的那一行。若该分支仍会正常保存结果并退出，后续输出和计时照常打印。

```text
 Maximum iterations in SCF Exceeded.
```

若必填应答提前结束，报出当前问题后走失败退出路径。

```text
Error [Input] Unexpected end of input while reading default settings.
```

## 现状与范围

- [`program_banners`](../../src/lib/core/program_banners.f90) 保存主要应用的 banner。
  [`run_timer`](../../src/lib/core/run_timer.f90) 已负责程序开头和结尾的计时信息。
  MPI 的启动、结束、节点和目录信息由 [`mpi_utilities`](../../src/lib/mpi/mpi_utilities.f90) 和
  [`mpi_run_logging`](../../src/lib/mpi/mpi_run_logging.f90) 处理。
- 交互代码同时存在共享的 [`read_yes_no`](../../src/lib/core/yes_no_input.f90)、
  [`read_state_settings`](../../src/lib/core/calculation_state_files.f90) 和应用内直接写出再读取的问答。
  [`read_mpi_state_settings`](../../src/lib/mpi/mpi_calculation_state.f90) 已采用 rank 0 读取并广播应答的方式。
- [`energy-levels`](../../src/apps/energy-levels/energy_levels_main.f90) 把计时和问答写到 stderr，stdout 供重定向为能级文件。
  Kit 的 `energy_file_loader.py` 会按 `No Pos  J ` 表头读取该表，Tools 的 `generate_run_script.py` 已用重定向将其保存为 `.cilevel`。
  [`compare_frozen_multiplier_runs.py`](../../scripts/compare_frozen_multiplier_runs.py) 还依赖 SCF 轮次、加权平均能量、迭代上限和完成标记的原有文字。
- `Date and Time:` 和 `Finish Date and Time:` 来自 `run_timer`。现有 [能级回归](../../test/energy-levels/regression.py)、
  [MPI 输出回归](../../test/f2018/check_worker_output.py)、[路径回归](../../test/f2018/check_cpath_io.py) 和
  [首轮对照脚本](../../test/f2018/compare_first_sweep.py) 读取这些标签。

## 启动 banner、程序说明与输入文件

每个应用按 `banner → 英文说明 → Input files → Start Calculation :` 的顺序写出启动块，各部分间空一行。
说明按 `mcdhf_mpi` 样例缩进四格，输入项目缩进两格，分行标明用途和文件名。有现成图样的应用复用
`program_banners` 中的图样，目前以程序名启动的应用用现有单行程序名作 banner。

由 `program_banners` 统一维护图样和说明。串行和 MPI 版本共享同一物理功能的说明，MPI 只由 rank 0 写出启动块。
`transition_phase` 与 `transition` 共享图样，各用对应计算模式的说明。`jj2lsj_omp` 的 OpenMP 和串行后端共享说明。
说明和输入清单随现有启动输出流写出。`energy-levels` 的 stdout 用于保存可解析的能级表，启动块使用 stderr。

启动时，已由命令行确定的文件直接显示实际路径。状态名、MCDHF/CI 来源或续算模式须经问答确认时，先显示 `<state>` 等文件名模板，
在现有输入阶段确认后报告实际选择。显示清单沿用调用方已有参数和路径生成逻辑，保持问答、文件打开、MPI 初始化和计时的原有顺序。
条件输入在同一行注明适用模式，例如 `Restart state` 标为 `restart only`。MPI 分片用目录和 rank 文件名模板表示，由 rank 0 写一项。
对 `nucleus`，显示输入来源 `stdin (nuclear parameters)`，并在输出位置报告写出的 `nucleus.nml`。

下表覆盖当前全开普通构建的 24 个应用目标。CSF 文件对为各态的 `<state>_desc.parquet` 和 `<state>_header.toml`，
混合文件依计算来源取 `<state>.mix` 或 `<state>.cimix`。已用 CMake 目标及各程序的读取入口复核。
[状态路径与文件身份](../reviews/evidence-0033-output-file-formats.md#状态前缀与文件身份)

| CMake 应用目标 | banner 下方的英文说明 | 输入清单 | 启动输出流 |
| --- | --- | --- | --- |
| `nucleus` | Nuclear parameters for atomic structure calculations | `stdin` 提供核参数 | stdout |
| `wfn-estimator` | Initial radial orbitals for MCDHF | `nucleus.nml`、CSF header（支持 `--header`）；复用轨道时列原径向波函数 | stdout |
| `spin-angular`、`spin-angular_mpi` | Spin–angular coefficients for MCDHF | CSF 文件对；使用 `--lbl-reuse` 时列 LBL 输入目录 | stdout |
| `mcdhf`、`mcdhf_mpi` | Multiconfiguration Dirac–Hartree–Fock | `nucleus.nml`、CSF 文件对、`<state>.initial.wfn`；串行读取 `spin-angular.NN`，MPI 读取 `<scratch>/mpi_<rank>.spin-angular-index` | stdout |
| `ci-solver`、`ci-solver_mpi` | Relativistic configuration interaction | 新计算列 `nucleus.nml`、CSF 文件对、`<state>.wfn`；续算模式按实际读取列续算文件，串行 `<state>.rci.restart`，MPI `<state>.rci.rank<rank>.restart` | stdout |
| `biorthtransform`、`biorthtransform_mpi` | Biorthogonal orbital sets | `nucleus.nml`、两态各自的 CSF 文件对、径向波函数和混合文件；读取可复用角缓存时列所选缓存 | stdout |
| `transition`、`transition_mpi` | Radiative transition rates and line strengths | `nucleus.nml`、两态的 CSF 文件对、原始径向波函数和混合文件；异态另列双正交目录中的 `manifest`、两侧轨道与混合流 | stdout |
| `transition_phase` | Signed radiative transition matrix elements | 与 `transition` 共用输入规则 | stdout |
| `gj`、`gj_mpi` | Landé g factors for atomic levels | `nucleus.nml`、CSF 文件对、`<state>.wfn` 和混合文件 | 串行 stderr，MPI stdout |
| `hyperfine`、`hyperfine_mpi` | Relativistic hyperfine structure | `nucleus.nml`、CSF 文件对、`<state>.wfn` 和混合文件 | 串行 stderr，MPI stdout |
| `isotope`、`isotope_mpi` | Mass and field shift factors for atomic levels | `nucleus.nml`、CSF 文件对、`<state>.wfn` 和混合文件；复用角数据时列所选缓存 | 串行 stderr，MPI stdout |
| `isotope-line-shift` | Isotope shifts of spectral lines | `nucleus.nml`、上下态各自的同位素位移报告；按实际选用显示归档格式和可选 LSJ 标签 | stdout |
| `rdensity`、`rdensity_mpi` | Radial electron densities and natural orbitals | `nucleus.nml`、CSF 文件对、`<state>.wfn` 和混合文件 | stdout |
| `jj2lsj_omp` | jj-to-LSJ coupling transformation and level labels | `nucleus.nml`、CSF 文件对和混合文件 | stdout |
| `energy-levels` | Atomic energy levels and level intervals | 一个或多个混合文件及其可选 LSJ 标签 | stderr |

`rdensity` 使用单行 banner 时的启动样例。

```text
RDENSITY

    Radial electron densities and natural orbitals

Input files
  Nuclear data      nucleus.nml
  CSF descriptor    <state>_desc.parquet
  CSF header        <state>_header.toml
  Radial orbitals    <state>.wfn
  Mixing            <state>.mix or <state>.cimix

Start Calculation : 2026-12-04 14:20:00.000 +0800
```

## 交互问答

采用简洁的英文纯文本。是/否用 `(y/n)`，菜单按实际接受的值逐行列出，文件路径、数字、列表和单位写在对应问题里。
仅当当前读取逻辑接受空行并选用默认值时，才标明回车可选的默认值。
提示独占一行，以换行结束，再刷新写出提示的单元，使终端和交互驱动都能先收到完整问题。
每次应答后在提示流写一个空行，包括无效应答后进入重试的情况。多行菜单以整组问答为单位留空，段落交界处合用同一个空行。
面向人的提示、重试说明和问答间空行使用 stderr，已核定的脚本接口沿用原输出流。终端回显由终端负责。
stdin 继续接受现有的重定向、管道和 here-document 应答。

优先从状态名、默认设置和 SCF 权重三个入口试行。保留读入顺序、允许的写法、空行和默认值含义以及重试规则。
无效值给出本题接受的范围，并在现有读取逻辑重试时重显问题。按各入口定义处理 EOF。
例如 `energy-levels` 已收到有效输入后允许用 EOF 结束，MCDHF 缺少必填应答时则报告失败和问题上下文。
MPI 由现有输入拥有者读取和广播，输入失败时在广播前调用既有 MPI 终止路径，避免其余 ranks 等待输入。
MCDHF 的应答记录、重跑输入和写入专用文件单元的内容按原有格式保留。

## 计算阶段与运行诊断

| 内容 | 拟定格式与输出规则 |
| --- | --- |
| 起止与运行条件 | 由 `run_timer` 在启动输入清单后写 `Start Calculation :`，在正常结束时写 `Calculation Completed :`，日期时间均使用 `YYYY-MM-DD HH:MM:SS.mmm ±HHMM`，冒号两侧各一个空格。继续报告工作目录、进程/线程数、墙钟和已有自动化消费的完成标记。 |
| 阶段与进度 | `[Input]`、`[MCP]`、`[SCF]`、`[CI]`、`[Output]` 等标题各占一行，仅在进入相应阶段时写出。新增说明行用两个空格缩进，短标签按段对齐。列出已知的 block、CSF 数或轮次，沿用数值列的单位和有效位。纯日志程序的一般消息走 stdout，数据型 stdout 只写数据。 |
| SCF 结束原因 | 在现有收敛分支后写一条带轮次的状态。达到上限时使用已有告警行。失败时以错误诊断交代原因。`Execution complete.` 继续表示程序按正常路径退出。终止判据、迭代次数和退出码语义沿用现行逻辑。 |
| 应用告警与错误 | stderr 使用 `Warning [阶段]` 或 `Error [阶段]`，附适用的状态、文件、`iostat` 或 rank。接入已有 [`fail_input_io`](../../src/lib/relatom_base/input_error_handling.f90) 和 [MPI I/O 错误处理](../../src/lib/mpi/mpi_io_errors.f90)。失败诊断在退出前刷新。 |
| 并行输出 | 全局阶段、汇总与结束信息由 rank 0 或 OpenMP 串行控制层写出。保留独有的 worker 诊断并标明来源。沿用已有归并，格式化本身无需新增 MPI 集合通信或在并行内核逐项写出。 |

新增说明采用显式格式和普通换行。段间空一行，长路径完整写出。终端、重定向和 SLURM 日志使用同一份纯文本，
现有 Unicode banner 照常展示。分开的标准流按各自契约验收，合并日志的跨流行序可受缓冲和 launcher 影响。
逐轮能量、轮次标题、单根与多根的标签、乘子行及迭代上限标记按已核定的解析契约保留原有文字、缩进和输出流。
新增上下文使用独立行。如需改动已被消费的文本，先用归档和候选日志验证读取方对两种格式的兼容。
计时回归断言新标签，首轮对照器同时接受新旧归档的时间标签。`energy-levels` 的启动标题、输入清单、时间戳、提示及问答间空行均走 stderr。
科学结果和续算文件以 [现行格式清单](../reviews/evidence-0033-output-file-formats.md) 为准，按原有写出单元和布局保留。

## 实施顺序

1. **固定现状。** 选择同一版本的基准构建和夹具，分别保存退出码、stdin、stdout、stderr、合并日志和生成文件哈希。
   按应用、文件、输出流和并行拥有者登记消息及下游消费者，并记录相关 `WRITE` 的文件单元。
   清单覆盖工作流脚本、Kit 能级读取和 Suite 现有的日志匹配。
2. **补齐启动说明和输入清单。** 从 `mcdhf`、`mcdhf_mpi`、共享图样的 `transition_phase`、直接调用 banner 写出入口的 `nucleus`，
   以及使用 stderr 的 `energy-levels` 验证同一布局，再按表覆盖全部应用。由公共 banner 写出入口处理留白和说明行，
   将已有启动输入说明收进 `Input files` 块，例如 `start_mpi_application` 原先在开始时间后写出的输入行。
   各 MPI 入口由现有 rank 0 启动路径写出整块。
3. **试点交互和运行日志。** 先覆盖 `mcdhf`、`mcdhf_mpi` 和 `energy-levels`，依次验证普通日志、MPI 问答与独立数据流。
   优先复用 `run_timer`、`mpi_run_logging`、`standard_io_units` 和现有读取、错误入口。若需要共享消息写出入口，将其放在可由 `core` 和输入错误处理共同依赖的共享层，保持 MPI 依赖在现有包装内。
4. **推广到其余应用。** 逐批迁移 `spin-angular`、`ci-solver` 及其 MPI 入口，再处理双正交与跃迁、属性和预处理工具，最后核对 `jj2lsj_omp` 两种后端。
   每批同时检查共享库中可达的日志调用点及受影响的脚本。每个应用至少覆盖一个成功入口及其适用的失败路径。

## 验收

| 检查 | 通过条件 |
| --- | --- |
| 启动说明与输入清单 | 每个应用依次输出 banner、说明行、`Input files` 和开始时间，各出现一次。按真实读取行为核对显式路径、状态模板、MPI 分片、MCDHF/CI 来源、续算及其他条件输入。`nucleus` 显示 stdin。`transition_phase` 呈现带符号矩阵元说明，`jj2lsj_omp` 两种后端一致。 |
| 问答 | 真实终端或 PTY 在输入前能看到完整问题，每次应答后恰有一空行。用应答文件覆盖默认、定制、非法值重试、必填应答提前结束、允许 EOF 正常结束、带空格路径和非交互入口。检查重定向日志中的提示及应答记录，确认读入次序和退出码。 |
| 输出流与并行 | 对比 stdout、stderr 单独重定向和 SLURM 式合并收集。核对源码 banner 的行、起止时间标签及其空格、正常结束和失败分支。`energy-levels` 表逐字节一致并由现有 Kit 解析器成功读取。MPI 以 1/2/4 ranks 检查单次全局问答、进度及结束信息，证明非零 rank 的错误可见且失败退出无挂起。检查 `jj2lsj_omp` 两种后端。 |
| 计算与续算 | 以现有串行和 MPI 状态工作流及属性夹具做同布局前后对照。核对 SCF 每轮数值、停止原因、混合系数、波函数、MCP、属性报告和续算输入。对格式契约文件优先用字节对照，按已有回归准则处理本来有波动的字段。保留现有已归档及新日志的解析回归。 |

所有构建与运行夹具置于工作区 `temp/tests/`。实施记录应给出 Suite 修订、构建配置、输入和日志位置，以及已复验的消费者。
这些验证针对输出契约与既有计算行为。物理精度和模型收敛仍按各计算计划验收。

## 2026-12-04 实施记录

- GNU Fortran 16.2.1 下构建了启用 MPI 和 OpenMP 的 Release，以及关闭 OpenMP 的 Check。启动块随应用原有输出流写出，MPI 由 rank 0 负责。
- 实际运行了 Check 构建的 24 个可执行文件，逐一核对启动块顺序、所在输出流和失败退出。Check 的 8 项定向回归及 MPI worker 输出测试通过。
- 同一状态工作流的新旧版本产物对照中，串行 23 份、双进程 MPI 19 份科学输出逐字节一致，另核对了 `energy-levels` 的 stdout。
  这些对照使用工作区 `temp/tests/tui11`，文件摘要为 `compare-serial-sha256.json` 和 `compare-mpi-sha256.json`。
- PTY 检查确认 `nucleus` 在每次读入前发送问题并在应答后留一个空行。Open MPI 在 1、2、4 ranks 下关闭 stdin 时，
  各作业写出一次启动块并在收到 EOF 后非零退出。[问答与启动回归](../../test/test_state_workflow.py)
- Release 的 `ctest-release-final.log` 记录全量 154 项中的 152 项通过。MPI worker 输出测试将检查改为验证 rank 0 各行的顺序，
  允许 worker 的独立转发插入其间。最终 Release 重建后的 7 项定向复验全部通过，包括该测试。日志见 `temp/tests/tui11/ctest-verified.log`。
- 使用历史 GNU 16.2 告警预算核查 Check 时，预算报告现行源码覆盖与历史清单不同。
  MPI 中断续算测试在保留的基准版和候选版都复现了同一失败，以文件大小限制中断时未留下测试要求的 808 字节分片。

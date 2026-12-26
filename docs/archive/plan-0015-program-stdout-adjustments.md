# Plan 0015 · RelAtom 程序标准输出调整

**2026-12-13 结项归档。** 追加要求见 `e407966`，最后一次[格式复查](#2026-12-13-格式复查)见 `b8101ad`。
复查通过 44 项定向回归，40 对结果文件逐字节一致。

2026-12-11 登记，登记时 RelAtom 的已提交版本为 `c035186`。

2026-12-12 分四批实施，改动前基准为 [Plan 0014 · RelAtom 标准输出与诊断流](plan-0014-standard-output-routing.md)
的 `cf96d73d`。实施版本 `681cb0a` 已通过串行、OpenMP 和多进程 MPI 验收，首轮工作当日结项。

## 2026-12-13 格式复查

以 `f96151a` 为基准复查首轮和追加要求。本轮仅调整排版，保留各程序原有的输出进程、消息次数和文件格式。

- [混合文件摘要](../../src/lib/core/terminal_output.f90)按下方样例把四项计数的等号放在第 23 列。
  `jj2lsj_omp` 的 `block` 列宽 11，`gj`、`hyperfine`、`isotope`、`radial-density` 及 MPI 版的
  `stored_block` 列宽 12。两种表格分别按表头右边界对齐。
- [OpenMP 批次信息](../../src/apps/jj2lsj/jj2lsj_conversion.f90)和 [MPI 启动信息](../../src/lib/mpi/mpi_run_logging.f90)
  改成每项计数一行。仍按主机列出进程数，工作目录和分隔线的位置不变。
- [初始轨道输入摘要](../../src/apps/wfn-estimator/write_input_summary.f90)把光速数值放在第 37 列。
  自定义值 `100000` 在旧的 `F16.10` 字段中溢出，现在显示为 `100000.0000000000`。
  定点数超过剩余 44 列时改用科学计数法。[交互预览](../../src/apps/wfn-estimator/write_initial_wavefunction_summary.f90)
  按制表符展开后的列数折行，保留完整来源文件名。
- [SCF 标题](../../src/apps/mcdhf/common/scf_iteration_output.f90)保留一至三位迭代号的对齐方式。
  从第 1000 轮开始按实际位数显示，避免出现 `Iteration number ***`。

以下两组计数分别取自 OpenMP 转换和双进程 MPI 启动。

```text
 jj2lsj OpenMP:
  max threads       = 2
  LS rows per batch = 8

Participating nodes:
  hosts     = 1
  MPI ranks = 2
```

用 GNU Fortran 16.2.1、Open MPI 5.0.11 和 rcsfs 4.3.4 单独构建本轮补丁。
44 项定向 CTest 分批通过，包括 28 项串行与 OpenMP 测试和 16 项使用 MPI 启动器的测试。
[目录回归](../../test/f2018/check_cpath_io.py)核对主机与进程总数及各主机明细，
[转换回归](../../test/jj2lsj/check.py)核对混合表列边界和多线程批次信息。

[状态工作流](../../test/test_state_workflow.py)的 27 对输出和[属性工作流](../../test/test_descriptor_pipeline.py)的
9 对输出均与基准逐字节一致，覆盖轨道、混合系数、能级标签、计算摘要、属性和跃迁文件。
[初始轨道交互回归](../../test/rwfnestimate/header_input.py)另行核对三种光速和带制表符的输入文件名，
四对复用输出均与各自基准一致。制表符样例原先占 84 个显示列，现在最长 80 列。
极端值 `1e40` 仅用复用轨道验收科学计数法。基准和修改版在该值下均无法用 Thomas–Fermi 估算 1s。
[迭代号边界](../../test/terminal_output_probe.f90)直接调用输出过程检查 4、999、1000，不运行千轮 SCF。

## 追加要求

2026-12-12 重新开启计划。以下调整已在 RelAtom `4d2bfad` 基础上实施，按程序分别验证。

`wfn-estimator` 和 MCDHF 的轨道表统一用 `_` 连接同一列的表头文字和单位，列与列之间用空格分隔。

### `wfn-estimator` 输入摘要与轨道来源

1. `Nuclear charge` 的等号与下方核参数和网格参数统一放在第 34 列，适用于 Fermi 核和点核。

   ```text
   Nuclear charge                   =  48.000000 Fermi
   Speed of light (atomic units)    =  137.0359991390
   ```

2. 复用一个波函数文件时，在 `[Output]` 下一行用 `source_wfn` 标明实际输入文件名。
   正交化后轨道表的 `Source` 列对来自该文件的轨道统一写 `source_wfn`，其他来源保留原标签。
   若最终轨道来自多个文件，按表中首次出现的顺序编号为 `source_wfn_1`、`source_wfn_2` 等，
   声明中保留输入路径以区分同名文件。交互修订后不再使用的文件不列入最终摘要。
3. 轨道表改用单行短表头，与 MCDHF 统一使用 `Orb.`、`Origin_par.` 和 `Last`。保留七列、单位和显示精度。

### `spin-angular` 与 `spin-angular_mpi` 对称块输出

1. 每个新块的 `Block = n , csf_count = ...` 标题前留一行空行。串行和 MPI 主循环已有前置换行，避免重复添加。
2. 在稀疏矩阵分析提示和密度标签之间，将 `------ complete ------` 替换为恰好 80 列的分隔线。
   用当前对称块编号替换 `Block n completed` 中的 `n`。文字两侧各留一个空格，其余位置用 `-` 填满。
   按块号位数动态居中，左右无法等分时右侧多一个 `-`。MPI 版仅由 rank 0 输出。
3. 在 `Block n completed` 分隔线下方留一行空行，再开始输出该块的密度统计。

### `mcdhf` 与 `mcdhf_mpi` 的 SCF 输出

将 `Average energy` 的等号与 Davidson 统计对齐。每轮迭代标题上方打印 80 个 `=`，
去掉标题下方的短横线。轨道更新表改为每条记录一行，保留九列及原有精度。
MPI 版由 rank 0 报告试探能量下限重置。具体样例和验收要求见[每轮 SCF 输出](#每轮-scf-输出)。

### 追加要求验证记录

使用 GNU Fortran 16.2.1、Open MPI 5.0.11 和 `rcsfs` 4.3.4 验证。分批运行并复测后，154 项注册测试均有通过记录。
同步补齐了 MPI 稀疏矩阵空 rank 测试和旧版 Make 构建对 `native_lbl_reuse` 的依赖，更新了编译作用域清单和 MCDHF 源码快照。

- [初始轨道回归](../../test/rwfnestimate/default_grid.py)核对点核和有限核、全部或部分复用、无文件复用及两个同名输入文件。
  [交互回归](../../test/rwfnestimate/header_input.py)核对修订前后的来源、终端与摘要。对照样例的 `.initial.wfn` 逐字节一致。
- [状态工作流](../../test/test_state_workflow.py)检查连续对称块和每轮 SCF 的行距与分隔线。
  [MPI 回归](../../test/test_rmcdhf_mcp_paths.py)还以第 12 块检查居中规则和 64 位稀疏计数。
- [轨道表边界回归](../../test/terminal_output_probe.f90)使用 `10p-`、负能量、负原点参数和负范数差检查 80 列布局。
  类氢回退路径不做径向匹配，原先的匹配点索引未赋值。现在该路径在 `Match` 列显示 `0`。
- 为触发下限重置，回归将 Z = 28 的初始轨道用于 Z = 6 的测试输入，限制为两轮 SCF。
  双进程运行中共有 10 次独立重置，原先两个 rank 共报告 20 条，调整后 rank 0 报告 10 条，重置前能量序列相同。
  串行默认额外更新次数不同，本例共报告两次。普通输入和重置输入分别与各自版本修改前的结果对照，
  `.mix`、`.wfn` 均逐字节一致。两轮测试仅检验输出和文件兼容性，不评价收敛或物理精度。
  类氢回退等多 rank 输出的调整及验收见 [Plan 0014](plan-0014-standard-output-routing.md#mpi-输出调整与验收)。

## 首轮分批实施记录

| 批次 | 已实施内容 | 验收依据 |
| --- | --- | --- |
| 一 | 统一启动时间、输入模板、实际 CSF 路径和分隔线。保留结束时间与耗时，兼容旧日志。 | [共享终端输出](../../src/lib/core/terminal_output.f90)和[状态工作流](../../test/test_state_workflow.py)覆盖长状态名、结束状态和失败分支。 |
| 二 | 整理角系数统计和混合文件表。MCDHF 与 CI 的对称块总表只列一次，逐块读取 ASF。 | [选态过程](../../src/lib/core/block_level_selection.f90)与管道测试核对读前刷新、顺序和输入校验。[属性工作流](../../test/test_descriptor_pipeline.py)核对初末态标签。 |
| 三 | 调整核模型、网格、初始轨道摘要和每轮 SCF 更新表。保留实际求解和节点诊断。 | [初始轨道测试](../../test/rwfnestimate/default_grid.py)覆盖点核、有限核和复用波函数。[SCF 表](../../src/apps/mcdhf/common/scf_iteration_output.f90)已纳入[源码快照](../reference/rmcdhf_program_stdout_adjustments_snapshot.json)。 |
| 四 | 核对各入口的 80 列行宽、能级计数与文件导出。 | [能级测试](../../test/energy-levels/regression.py)覆盖单文件、多文件、宽字符路径、长构型和数值进位。 |

普通能级表的终端内容和导出文件逐字节相同。超长记录仅在终端使用 `  | ` 续行，去掉换行及续行前缀后与导出内容相同。
导出文件保持每个能级一条记录，现有逐行解析器可直接读取。用工作流的 CSV 转换脚本读取样例 `.level` 和 `.cilevel`，
分别得到 9 条和 1 条能级。

首次使用 GNU Fortran 16.2 构建串行、OpenMP 及 MPI 程序。154 项 CTest 中，无需 MPI 启动器的 99 项全部通过。
另外直接启动单进程 MPI 程序，核对状态工作流和六个属性程序。对照改动前后的状态工作流，串行和单进程 MPI 各有 27 个结果文件
逐字节一致，包含波函数、混合系数、能级标签和计算摘要。上述检查针对输出与文件兼容性，不评价物理收敛性。

首次验证时，沙箱限制了 Open MPI 启动器的本地通信，55 项依赖启动器的测试未能执行。
2026-12-12 使用 GNU Fortran 16.2.1 重新构建 `681cb0a`，在允许本地通信的环境中运行完整 CTest。
154 项全部通过，无失败或跳过，耗时 492.46 秒。此前未执行的 55 项均已通过，覆盖
[MPI 工作目录与计时](../../test/f2018/check_cpath_io.py)、[工作进程输出](../../test/f2018/check_worker_output.py)、
多进程状态工作流和属性程序的 rank 0 输出、交互广播及退出状态。

### 同类输出补查

按应用入口和共享写出过程复查了常规输出、非默认交互、缓存复用和调试分支。补查发现的改动及验证如下。

| 范围 | 补查结果 |
| --- | --- |
| `isotope-line-shift` | 按交互读取顺序修正 `[Input]` 中标反的上、下能级报告。统一显示实际输出文件，移除重复结束行。[回归](../../test/ris4/isotope_line_shift_units.py)覆盖两类混合文件和长状态名。 |
| `ci-solver` 及 MPI 版 | 全部对称块完成后只显示一次 `[Output]`，列出实际的 `.cimix` 和 `.cisum` 路径。[状态工作流](../../test/test_state_workflow.py)检查文件和日志。 |
| `mcdhf` 及 MPI 版 | 非默认菜单将默认光速与修改提示分行，按完整轨道标签换行，整理 Davidson 求解器计数及正交化顺序提示。[交互测试](../../test/test_serial_mcp_identity.py)用两种菜单路径选择相同参数，并逐字节比较波函数和混合文件。 |
| LBL 角系数与 RCI 矩阵复用 | 每个计数独占一行，并保留块号和 rank。[边界测试](../../test/check_terminal_output.py)覆盖 64 位计数、不同 rank 交错输出，以及轨道列表行尾只余 4 列的情况。 |
| `wfn-estimator`、`jj2lsj_omp` | 核对文件提示、轨道来源和可选导出路径。长路径换行后保留完整名称。 |
| `biorthtransform`、`transition` 及对应变体 | 整理调试向量、计数和跃迁贡献表。在临时串行构建中打开贡献明细，检查电、磁多极跃迁的数值列和表头。常规构建保持原调试设置。 |

串行复用样例另行检查了 LBL、CI 续算和中断重试。交错日志用于检查计数配对。多进程复验中，`spin-angular_lbl_reuse`、
`ci-solver_matrix_reuse` 和 `cross_basis_interrupted_retry` 均已通过。

## 全部程序的行宽

所有程序的标准输出统一采用 80 个显示列的行宽，覆盖串行、OpenMP 和 MPI 入口。短行按内容输出，
超过 80 列的内容换行排版。按终端显示列数验收，包含缩进和对齐空格。

## 其他程序的同类输出

按 [CMake 应用目标](../../CMakeLists.txt)逐个核对现有标准输出，覆盖串行、OpenMP 和 MPI 变体，
包括默认构建未启用的串行程序。下文指定的程序样例优先。同一输出由共享过程生成时，统一检查共享过程及其调用方。

| 输出内容 | 通用格式 |
| --- | --- |
| 启动区 | 较长的程序介绍按语义分行。已有的 `Start Calculation:` 紧接在介绍之后。MPI 版在 `Work Dir (Parallel I/O):` 信息之后输出 80 个 `=`，其他使用同类启动区的程序在启动区末尾输出同样的分隔线。 |
| CSF 输入 | `Input files` 和 `[Input]` 统一使用 `CSF file`、`CSF header`。成对输入分别标识初态和末态，长路径换行时保留完整文件名。 |
| 输入与计数摘要 | 同一组参数每行一项，等号对齐，整数去掉填充。保留现有字段含义、顺序、单位和数值精度。 |
| 对称块和混合文件表 | 每块一行，压缩表头和列间距。J/parity 与 CSF 数采用 `mcdhf` 总表的布局。混合文件表按列含义使用 `block` 或 `stored_block`、`block_csf`、`block_ASF`、`2J+1` 和 `parity`。重复的总表只显示一次，保留逐块交互提示。 |
| 正常结束 | 已有结束时间和耗时的程序移除重复的 `<program>: Execution complete.`，保留退出状态、错误诊断和 MPI 收尾。 |

已核对到的同类输出包括以下位置。

- `isotope`、`isotope_mpi`、`radial-density` 和 `radial-density_mpi` 的混合文件计数摘要和对称块表，沿用上表的计数对齐和短表头。
- `ci-solver` 的对称块表，以及串行和 MPI 版共用的 ASF 选择表与提示，按 `mcdhf` 的方式整理。
  `ci-solver_mpi` 的同义提示统一为 `Use zero-first partition from CSF header? (y/n)`。
- `gj`、`isotope`、`radial-density` 及对应 MPI 版的 `[Input]` 使用同一个输入报告过程。
  `biorthtransform`、`transition` 及其构建变体同时核对初态和末态的 CSF 输入标签。

实施和验收时核对交互读入前的提示刷新、MPI 输出 rank 和结束状态。已有测试和脚本若依赖旧结束行，
同步更新其判断。有进程状态时使用退出状态及现有结果检查。需要比较留存日志的工具兼容新旧两种结束格式，
例如 [MCDHF 对照脚本](../../scripts/compare_frozen_multiplier_runs.py)。用现有解析器验证结构化结果和文件导出，
包括 `energy-levels --output`。

## `spin-angular` 与 `spin-angular_mpi`

1. 程序介绍分成以下两行。

   ```text
       Generate spin-angular coefficients for a multiconfiguration
       Dirac-Hartree-Fock calculation.
   ```

2. 启动区的 `Input files` 和运行时的 `[Input]` 使用相同的 CSF 标签和对齐方式。

   ```text
     CSF file         <state>_desc.parquet
     CSF header       <state>_header.toml
   ```

   启动区显示文件名模板，`[Input]` 使用相同布局显示本次运行的文件名。

3. 将 `Start Calculation:` 紧接在程序介绍下面，作为介绍后的第一项。
4. MPI 版在 `Work Dir (Parallel I/O):` 信息之后另起一行，输出 80 个 `=` 作为分隔线。

   ```text
   Work Dir (Parallel I/O): /data/caltmp/mpi_tmp
   ================================================================================
   ```

5. MPI 版的交互提问改为 `Use zero-first partition from CSF header? (y/n)`。
6. `[Spin-angular coefficients]` 下每个对称块采用以下布局。块号、CSF 数量和统计值按实际计算输出。
   保留空行分组，数值使用紧凑格式。稀疏矩阵分析提示去掉原末尾的 `...` 和单元号，完成提示、密度标签、
   密度数值，以及排序后的单电子和双电子计数分别独占一行。

   ```text
   [Spin-angular coefficients]

   Block = 1 , csf_count = 3838

   Angular coefficients block 1: CSF 1/3838 (rank 0)
   Angular coefficients block 1: CSF 100/3838 (rank 0)

   Analysing sparse matrix array definition file
   ------------------------------ Block 1 completed -------------------------------

   density of non-zero elements of H(DC):
   841341 / 7367041

   Angular coefficients block 1 sorted
   one-electron coefficients = 6775
   two-electron coefficients = 2385790

   Block = 2 , csf_count = 17183

   Angular coefficients block 2: CSF 1/17183 (rank 0)
   Angular coefficients block 2: CSF 100/17183 (rank 0)

   Analysing sparse matrix array definition file
   ------------------------------ Block 2 completed -------------------------------

   density of non-zero elements of H(DC):
   6325238 / 147636336
   ```

   更新[状态工作流回归](../../test/test_state_workflow.py)中对旧完成行的断言。串行和 MPI 均检查新块标题前、
   完成分隔线与密度标签之间各有一行空行。每块只打印一次分隔线，块号与标题一致。
   用一位和多位块号核对居中位置及 80 列总长。

7. 移除 MPI 版末尾的 `RANGULAR_MPI: Execution complete.`。

## `wfn-estimator`

1. 程序介绍换成两行，紧接着显示 `Start Calculation:` 和程序启动时间。

   ```text
       Estimate initial radial orbitals for a multiconfiguration
       Dirac-Hartree-Fock calculation.
   ```

2. 启动区和 `[Input]` 中的 `Basis header` 改为 `CSF header`。下方输入摘要中的 `TOML header:` 也改为 `CSF header:`。
3. 输入摘要按下例分组。核模型和电荷同行，核参数、光速、径向网格点数和外半径分别单列，
   `radial_point_count` 由 `Radial grid` 一行表达。点核显示 `Point`，只在 Fermi 模型下列出半密度半径和弥散度。

   ```text
   State: ge_o_cv_as1
   CSF header: ge_o_cv_as1_header.toml

   Electrons: 32 | Orbitals: 19 | Closed-core subshells: 4

   Nuclear charge                   =  32.000000 Fermi
   Half-density radius (Bohr radii) =  8.686938333022E-005
   Diffuseness (Bohr radii)         =  9.890591370096E-006
   Speed of light (atomic units)    =  137.0359991390
   Radial grid                      =  590 points
   Outer radius (Bohr radii)        =  3.853474677154E+005
   radial_grid_scale                =  6.250000000000E-008 Bohr radii
   transformed_grid_step            =  5.000000000000E-002 (dimensionless)
   asymptotic_grid_step             =  0.000000000000E+000 Bohr radii
   ```

4. `Initial orbitals after orthogonalization` 使用单行表头，下一行直接显示第一条轨道记录。
   轨道标签和来源左对齐，数值及对应表头右对齐，列间留一个空格。

   ```text
   [Output]
   source_wfn = ge_o_cv_as0.wfn
   Initial orbitals after orthogonalization
   Orb.  Binding_(Eh)  Origin_par. Origin_exp.     <r>_(a0)  Last Source
   1s      314.123456     2.901234           1     0.042348   184 source_wfn
   2p-      27.123456     3.612345           1     0.206129   274 Thomas-Fermi
   ```

   前六列的常规宽度依次为 `5, 12, 12, 11, 12, 5`，`Source` 使用剩余空间。
   `Binding_(Eh)` 为结合能，单位为 hartree。`Origin_par.` 和 `Origin_exp.` 分别为原点参数和原点指数。
   `<r>_(a0)` 为平均半径，单位为玻尔半径。`Last` 为最后一个网格点的整数索引。

   表中数值仅用于说明排版。结合能、原点参数和平均半径通常显示小数点后六位。
   固定小数格式会把非零值显示为零或超出列宽时，使用保留六位尾数小数的科学计数法。
   `Origin_exp.` 整列均为整数时用整数格式。存在非整数值时保留小数，通常显示六位。
   有限核的指数为 $|\kappa|$，点核的指数为 $\sqrt{\kappa^2-(Z/c)^2}$。
   格式选择依据原始指数值，避免把接近整数的点核指数当作整数。

   `source_wfn` 只列出实际复用的输入文件名，未复用文件时省略此行。
   末尾的 `Wrote initial wavefunction` 仍显示新生成的 `.initial.wfn` 文件名。
   `Thomas-Fermi potential` 简写为 `Thomas-Fermi`，其他来源文字沿用现有写法，超宽时在续行显示完整内容。

   在[默认网格回归](../../test/rwfnestimate/default_grid.py)中核对两种核模型的等号列号，
   覆盖全部复用、部分复用和未复用三种情况，检查文件名只在 `[Output]` 的来源声明中出现一次。
   将轨道表解析器的首条数据位置改为表头下一行，按单行表头核对五个数值列的右边界和 `Source` 起始列。
   同步更新[摘要与终端输出测试](../../test/rwfnestimate/header_input.py)中的双行表头断言。

## `mcdhf` 与 `mcdhf_mpi`

1. 启动区沿用 `spin-angular` 的前四项布局。程序介绍分为两行，`Start Calculation:` 紧接其后，
   `Input files` 与 `[Input]` 使用相同的 `CSF file` 和 `CSF header` 标签。MPI 版在
   `Work Dir (Parallel I/O):` 后另起一行输出 80 个 `=`。

   ```text
       Optimize radial orbitals and configuration state function
       mixing coefficients.
   ```

   ```text
     CSF file         <state>_desc.parquet
     CSF header       <state>_header.toml
   ```

2. 在 `[Spin-angular coefficients]` 下左对齐角系数路径、CSF 总数和对称块总数。
   对称块表单独列出表头，每块一行，并用空格对齐三列。MPI 示例中的路径、计数和对称性标签取自实际输入。

   ```text
   [Spin-angular coefficients]
   Angular data      /data/caltmp/mpi_tmp/000/mpi_000.spin-angular-index
   Configuration state functions (csf_count) = 57741
   Symmetry blocks (symmetry_block_count)    = 5
   There are 5 symmetry blocks.

   Columns: block index,   J/parity,    CSF count.
                   1          0-            3838
                   2          1-           10507
                   3          2-           14533
                   4          3-           15356
                   5          4-           13507
   ```

3. 对称块信息的重复来自共享过程
   [`read_block_level_selection`](../../src/lib/core/block_level_selection.f90)。它在读取 ASF 前打印旧总表，
   随后在每次等待读入之前再次打印当前块的块号、J/parity 和可选 CSF 数。
   串行与 MPI 的 EOL 输入各调用该过程一次，MPI 由 rank 0 提问后广播选态结果。
   将一次总表统一放在第 2 项的位置，取消 `mcdhf` 与 `mcdhf_mpi` 在 ASF 输入前的旧总表。
   保留逐块输入提示、提示刷新、应答顺序和校验，并兼顾同一共享过程的 `ci-solver` 调用方。

4. 串行与 MPI 版共用下方的[每轮 SCF 输出](#每轮-scf-输出)布局。

5. 移除 MPI 版末尾的 `RMCDHF_MPI: Execution complete.`，保留结束时间、耗时和 MPI 正常收尾。

### 每轮 SCF 输出

**平均能量与 Davidson 统计**。沿用 Davidson 计数的第 32 列放置等号。保持原有能量精度、单位和求解器信息的输出条件。

```text
Average energy                 = -5.5884955564E+003 Hartrees
Davidson eigensolver
iteration_limit                = 400
requested_davidson_root_count  = 2
iteration_count                = 24
matrix_vector_product_count    = 26
```

**迭代标题**。每轮开始先打印一整行 80 个 `=`，下一行保留迭代编号。删除编号下方的短横线。

```text
================================================================================
 Iteration number   4
```

**轨道更新表**。在[共享 SCF 输出过程](../../src/apps/mcdhf/common/scf_iteration_output.f90)中使用单行表头。
每次轨道更新只占一行。轨道标签左对齐，数值右对齐。`Meth` 列左右各留两个空格，其余列间各留一个空格。

```text
Orb.      Energy_(Eh)  Meth  Origin_par.   SC_error   Norm_-_1  Damp Match  Last
4f     3.4264216E-001     3   1.919E+001  1.82E-002  9.57E-001 0.000   364   434
4f-    3.4242014E-001     3   4.699E-002  1.52E-002  9.42E-001 0.000   364   434
5p     1.0415367E+000     3   2.654E+002  2.28E-002 -5.15E-002 0.000   355   425
5p-    1.0946468E+000     3   6.242E-001  1.69E-002 -4.98E-002 0.000   354   424
6p     4.9071378E-001     3   1.777E+002  1.97E-002  4.67E-002 0.000   360   427
6p-    4.8358348E-001     3   4.451E-001  1.37E-002  3.44E-002 0.000   360   427
```

九列宽度依次为 `5, 15, 4, 11, 10, 10, 5, 5, 5`，加上十个列间空格共 80 列。
`Orb.` 为亚壳层标签，能量单位为 hartree。`Meth` 为径向求解方法编号。
`Origin_par.` 为原点参数，`SC_error` 为轨道自洽误差，
`Damp` 为阻尼因子。`Match` 和 `Last` 分别为匹配点和最后一个网格点的整数索引。直接返回类氢轨道时 `Match` 为 `0`。
能量、原点参数、自洽误差、`Norm_-_1` 依次保留 7、3、2、2 位尾数小数和三位指数，阻尼保留三位小数。

日常 SCF 表省略 `Sign reversals` 和 `Radial nodes`。前者统计径向求解和阻尼更新时对整条轨道的变号，
用于追踪相位选择。后者是试探轨道大分量的节点数，径向方法 1 和 2 用它与预期节点数的差更新试探能量。
保留求解中的相位处理和节点计数，以及径向调试和求解失败时的实际节点数与预期节点数输出。

**试探能量下限重置**。在 `4d2bfad` 中，各 rank 均从 [`improve_orbital_mpi`](../../src/apps/mcdhf/mpi/improve_orbital_mpi.f90)
调用 [`solve_radial_orbital`](../../src/apps/mcdhf/common/solve_radial_orbital.f90)。后者在重置分支直接向
`error_unit` 写入 `reset to lower_trial_energy_bound`，多个 rank 同时触发时会重复报告。
仅限制这条诊断的写出。串行照常报告，MPI 由 rank 0 保留轨道标签、重置前能量和原因。
所有 rank 照常重置能量并继续求解。后续迭代、额外轨道更新或重试再次触发时，分别报告。

**验收**。更新[串行 MCP 交接回归](../../test/test_serial_mcp_identity.py)中的双行表头和数据断言。
在[状态工作流](../../test/test_state_workflow.py)中分别核对启动区和每轮迭代的分隔线，取消对 MCDHF 全程仅有一条的假设。
核对串行和 MPI 的等号位置、九列精度、负值和带 `-` 的轨道标签，确保没有溢出星号或续行。
以多进程触发同一次下限重置，检查标准错误流只有 rank 0 的一条记录，并核对后续独立重置仍有记录。

## `jj2lsj_omp`

1. 串行和 OpenMP 转换路径共用启动布局，沿用 `spin-angular` 的前四项。程序介绍分为两行，
   `Start Calculation:` 紧接其后。`Input files` 和 `[Input]` 都使用以下 CSF 标签与对齐方式，
   `[Input]` 显示本次运行的文件名。此程序没有 `Work Dir (Parallel I/O):`，将 80 个 `=` 的分隔线放在
   启动信息末尾、首次交互提问之前。

   ```text
       Convert jj-coupled states to LSJ
       and assign level labels.
   ```

   ```text
     CSF file         <state>_desc.parquet
     CSF header       <state>_header.toml
   ```

2. 混合文件摘要的四个字段保留原名和顺序，等号纵向对齐。

   ```text
     electron_count      = 32
     total_csf_count     = 57741
     mix_orbital_count   = 19
     block_count         = 5
   ```

3. 混合文件的对称块表缩短为以下表头，五列数据按对应列对齐。
   `block_ASF` 表示该块在混合文件中保存的 ASF 数，`parity` 沿用现有的整数符号。

   ```text
         block   block_csf   block_ASF   2J+1 parity
   ```

   实施时更新 [`jj2lsj` 回归](../../test/jj2lsj/check.py)中的表头断言，并核对等号对齐和数据列。
4. 移除末尾的 `jj2lsj_omp: Execution complete.`，保留结束时间和耗时。

## `energy-levels`

每个混合文件的标准输出摘要保留原有四个字段及其顺序，每行显示一个字段，统一缩进四格，等号纵向对齐。

   ```text
       symmetry_block_count = 5
       csf_count            = 57741
       orbital_count        = 19
       electron_count       = 32
   ```

实施时更新[能级输出回归](../../test/energy-levels/regression.py)中的单文件和多文件摘要样例，
并核对 `--output` 导出的能级表仍与终端上的能级表一致。

## `hyperfine` 与 `hyperfine_mpi`

1. 启动区沿用 `spin-angular` 的前四项布局。程序介绍分为两行，`Start Calculation:` 紧接其后。
   `Input files` 和 `[Input]` 使用相同的 `CSF file` 与 `CSF header` 标签，`[Input]` 显示实际文件名。
   MPI 版在 `Work Dir (Parallel I/O):` 后另起一行输出 80 个 `=`。

   ```text
       Compute hyperfine constants
       and matrix elements.
   ```

   ```text
     CSF file         <state>_desc.parquet
     CSF header       <state>_header.toml
   ```

2. 串行和 MPI 共用的混合文件对称块表采用以下标题和表头。每块一行，五列数据与缩短后的表头对齐。
   `stored_block` 是混合文件中的块索引，`block_ASF` 是该块保存的 ASF 数，`parity` 沿用整数符号。

   ```text
   Mixing file blocks
   stored_block   block_csf   block_ASF   2J+1 parity
   ```

3. 移除 MPI 版末尾的 `HYPERFINE_MPI: Execution complete.`，保留结束时间、耗时和 MPI 正常收尾。

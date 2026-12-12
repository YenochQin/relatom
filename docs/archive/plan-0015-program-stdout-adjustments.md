# Plan 0015 · RelAtom 程序标准输出调整

2026-12-11，已登记。登记时 RelAtom 的已提交版本为 `c035186`。

2026-12-12 分四批实施，改动前基准为 [Plan 0014 · RelAtom 标准输出与诊断流](../plans/plan-0014-standard-output-routing.md)
的 `cf96d73d`。实施版本 `681cb0a` 已通过串行、OpenMP 和多进程 MPI 验收，当日结项。

## 分批实施记录

| 批次 | 已实施内容 | 验收依据 |
| --- | --- | --- |
| 一 | 统一启动时间、输入模板、实际 CSF 路径和分隔线。保留结束时间与耗时，兼容旧日志。 | [共享终端输出](../../src/lib/core/terminal_output.f90)和[状态工作流](../../test/test_state_workflow.py)覆盖长状态名、结束状态和失败分支。 |
| 二 | 整理角系数统计和混合文件表。MCDHF 与 CI 的对称块总表只列一次，逐块读取 ASF。 | [选态过程](../../src/lib/core/block_level_selection.f90)与管道测试核对读前刷新、顺序和输入校验。[属性工作流](../../test/test_descriptor_pipeline.py)核对初末态标签。 |
| 三 | 调整核模型、网格、初始轨道摘要和每轮 SCF 更新表。保留实际求解和节点诊断。 | [初始轨道测试](../../test/rwfnestimate/default_grid.py)覆盖点核、有限核和复用波函数。[SCF 表](../../src/lib/mcdhf_common/scf_iteration_output.f90)已纳入[源码快照](../reference/rmcdhf_program_stdout_adjustments_snapshot.json)。 |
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
   Block = 1 , csf_count = 3838

   Angular coefficients block 1: CSF 1/3838 (rank 0)
   Angular coefficients block 1: CSF 100/3838 (rank 0)

   Analysing sparse matrix array definition file
   ------ complete ------
   density of non-zero elements of H(DC):
   841341 / 7367041

   Angular coefficients block 1 sorted
   one-electron coefficients = 6775
   two-electron coefficients = 2385790
   ```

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

   Nuclear charge = 32.000000 Fermi
   Half-density radius (Bohr radii) =  8.686938333022E-005
   Diffuseness (Bohr radii)         =  9.890591370096E-006
   Speed of light (atomic units)    =  137.0359991390
   Radial             grid          =  590 points
   Outer radius (Bohr radii)        =  3.853474677154E+005
   radial_grid_scale                =  6.250000000000E-008 Bohr radii
   transformed_grid_step            =  5.000000000000E-002 (dimensionless)
   asymptotic_grid_step             =  0.000000000000E+000 Bohr radii
   ```

4. `Initial orbitals after orthogonalization` 保留七列，列名依次为 `Subshell`、`Binding energy`、
   `Origin parameter`、`Origin exponent`、`Mean radius (Bohr radii)`、`grid` 和 `Initial source`。
   将表头拆成两行以满足 80 列行宽。结合列宽对齐数字，`grid` 继续显示最后一个网格点的整数索引。

   ```text
   Subshell      Binding       Origin     Origin  Mean radius grid Initial source
                  energy    parameter   exponent (Bohr radii)
   1s         314.123456     2.901234          1     0.042348  184 ge_o_cv_as0.wfn
   2p-         27.123456     3.612345          1     0.206129  274 Thomas-Fermi
   ```

   表中数值仅用于说明排版。结合能仍以 hartree 为单位。结合能、原点参数和平均半径通常显示小数点后六位。
   固定小数格式会把非零值显示为零或超出列宽时，使用保留六位尾数小数的科学计数法。
   `Origin exponent` 整列均为整数时用整数格式。存在非整数值时保留小数，通常显示六位。
   有限核的指数为 $|\kappa|$，点核的指数为 $\sqrt{\kappa^2-(Z/c)^2}$。
   格式选择依据原始指数值，避免把接近整数的点核指数当作整数。

   `Initial source` 对复用轨道只显示 `.wfn` 文件名，例如 `ge_o_cv_as0.wfn`。
   `Thomas-Fermi potential` 简写为 `Thomas-Fermi`，其他来源文字沿用现有写法，超宽时在续行显示完整内容。

   验收时分别核对有限核、点核和复用 `.wfn` 的输出，并检查
   [现有输出测试](../../test/rwfnestimate/header_input.py)对摘要与终端中共享文本的断言。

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
   Symmetry blocks (symmetry_block_count) = 5
    There are            5  symmetry blocks.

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

4. 压缩每轮 SCF 的轨道更新表，去掉过宽的空格填充，按 80 列安排表头和数据。
   将 `matching_grid_index`、`last_grid_index` 的列名改为 `matching_grid`、`last_grid`，仍显示整数网格索引。
   保留其余数值的显示精度，必要时拆分表头或续行。

   日常 SCF 表省略 `Sign reversals` 和 `Radial nodes`。前者统计径向求解和阻尼更新时对整条轨道的变号，
   用于追踪相位选择。后者是试探轨道大分量的节点数，径向方法 1 和 2 用它与预期节点数的差更新试探能量。
   保留求解中的相位处理和节点计数，以及径向调试和求解失败时的实际节点数与预期节点数输出。
   更新[串行 MCP 交接回归](../../test/test_serial_mcp_identity.py)中对旧表头的断言。

5. 移除 MPI 版末尾的 `RMCDHF_MPI: Execution complete.`，保留结束时间、耗时和 MPI 正常收尾。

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

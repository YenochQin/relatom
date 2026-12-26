# 计算流程与文件交接

## 准备计算目录

1. 为计算建立工作目录。将匹配的 V3 CSF 描述符 `name_desc.parquet` 和 `name_header.toml`
   放入目录。已有 GRASP 文本 CSF 可用 RelAtom CSF 的 `rcsfs` 生成描述符。
   头文件和 Parquet 通过哈希绑定，请成对保留和替换。具体要求见[描述符格式及输入约束](../docs/implemented/design-0001-native-csf-descriptors.md)。
2. 在工作目录中用 [`nucleus`](nucleus.md) 生成 `nucleus.nml`，或放入已有的核参数文件。
3. 完成[构建与路径设置](build.md)，在计算目录中启动程序。在 `Name of state:` 提示输入
   `name`，例如 `Zn_odd_AS1`。状态名是非空文件前缀，最长 127 字符，允许连字符和下划线，
   禁止点号、目录分隔符、空白和控制字符。双态程序分别标出输入顺序。

## 原子结构计算

| 步骤 | 程序 | 主要交接文件 |
| --- | --- | --- |
| 1 | [`wfn-estimator`](wfn-estimator.md) | 读取核数据与 TOML 头文件，写 `name.initial.wfn`。 |
| 2 | [`spin-angular` 或 `spin-angular_mpi`](spin-angular.md) | 读取描述符文件对，写串行角系数文件或 MPI 分片。 |
| 3 | [`mcdhf` 或 `mcdhf_mpi`](mcdhf.md) | 读取前两步产物、描述符文件对和核数据，写 `name.wfn` 与 `name.mix`。 |
| 4 | 可选的 [`ci-solver` 或 `ci-solver_mpi`](ci-solver.md) | 读取 `name.wfn`、目标描述符文件对和核数据，写 `name.cimix`。 |

步骤 1 和 2 均使用目标状态的输入，可独立执行。步骤 2、3 使用配套的串行版本，
或使用进程数和分片布局一致的 MPI 版本。同一工作目录共用一套自旋角系数。
在该目录为下一个基组生成系数前，先完成这一套系数对应的 MCDHF。
并行计算不同基组时，每个作业使用独立的工作目录和 MPI 临时根目录。

## 性质计算与后处理

单态性质程序通常读取描述符文件对、`nucleus.nml`、`name.wfn` 和对应的混合系数。
交互提示询问是否使用 CI 混合系数时，`n` 读取 MCDHF 的 `name.mix`，`y` 读取 RCI 的
`name.cimix`。支持命令行的程序用 `--nonci` 或 `--ci` 选择来源。
可用 [`jj2lsj_omp`](jj2lsj.md) 生成供能级表、跃迁或谱线同位素位移使用的 LSJ 标签。

计算不同态间的跃迁时，用相同的初态、末态顺序和混合系数来源运行
[`biorthtransform`](biorthtransform.md) 和 [`transition`](transition.md) 的对应版本。
同态跃迁直接使用该态的原始径向与混合系数文件。
谱线同位素位移先用 [`isotope`](isotope.md) 生成上、下态的电子因子报告，再运行
[`isotope-line-shift`](isotope-line-shift.md)。

RelAtom 的径向文件使用 `RAD--WFN` 流，混合文件使用 `CSF--MIX` 流。
若已有的是 GRASP `G92RWF`、`G92MIX` 顺序记录，请重新生成对应的 RelAtom 流文件。
[文件格式及读取示例](file-formats.md)

## 终端输出与文件导出

25 个应用目标均已接入[统一运行输出](../docs/implemented/design-0046-unified-runtime-output.md)。下面的顺序适用于计时程序，按需省略无关阶段。
启动区列的是候选文件。核对本次产物时请看结束前的清单和实际文件。

1. 启动标题、用途说明、`Start Calculation` 和适用的 `Input files`。MPI 程序还会显示节点或工作目录。
2. 交互问题和选择所需的预览。确认后的输入放在 `[Input]`，依赖前一步结果的选项可在相应阶段询问。
3. 各计算或检查阶段。SCF 等专用表留在所属阶段。独立终端结果表可使用 `[Results]`。
4. `[Output]` 按角色列出本次写出的持久文件。没有新文件时可省略。只读复用的缓存属于输入。
5. 计时程序以 `Calculation Completed` 和 `Wall time` 结束。核对退出码和实际产物。
   对 [MCDHF](mcdhf.md) 还要读取停止原因，固定预算完成和迭代上限都可能正常退出。

公共模板在阶段前留一空行。普通字段缩进两格，标签区 18 列，值和续行从第 21 列开始。
标签占满或超过标签区时，值另起一行。默认报告按 80 显示列换行，保留长文件名。
CI 的 `Davidson profile=` 参数分两行显示，显式 SCF 诊断记录可超过 80 列。

交互、进度、结果和计时写标准输出。公共告警和错误在标准错误中以 `Warning [阶段]`、
`Error [阶段]` 标识。请保留两个流。MPI 共享报告只由 rank 0 输出，分片可用 `<rank>` 表示。
新接口为进程私有消息及其续行添加 `Rank N: ` 前缀。worker 静默时私有标准输出可能不可见，
标准错误仍保留。已有续算和异常转发沿用各程序的约定。

性质程序在 `[Input]` 列出已确认的状态、混合来源、光速、径向网格、微扰设置和混合块表。
表中 `stored_block` 为文件中的块号，`block_csf` 和 `block_ASF` 分别为该块的 CSF 数和能级数。
串行程序的非默认设置问答先于此摘要。交互运行 `gj_mpi`、`hyperfine_mpi`、`isotope_mpi` 时，
默认设置问题应回答 `y`。回答 `n` 会在标准错误提示限制并提前停止，退出码仍为 0，
没有 `Calculation Completed` 和 `[Output]`，不能据此视为计算成功。

双正交和跃迁的 MPI 缓存模板中，`<scratch>` 为各进程的临时根目录，`<rank>` 为编号子目录。
仅部分进程重建缓存时，`Shards written` 表示本次写出的分片数和总进程数。缓存全部命中或只用临时文件时，
对应缓存不会列入 `[Output]`。

结果表和轻量工具有以下约定。

- [`energy-levels`](energy-levels.md) 默认在 `[Results]` 显示能级，对长构型使用 `  | ` 续行，以 `Date and Time:` 结束。
  用 `--output FILE` 导出时，文件中每个能级保留一条完整记录，终端在 `[Output]` 列路径。
- [`isotope-line-shift`](isotope-line-shift.md) 将数值表写入 `.fi` 或 `.cifi`，终端只列输入摘要和输出路径。
- [`jj2lsj_omp`](jj2lsj.md) 在 `[LS coupling conversion]` 显示后端和逐块进度。
  `[Output]` 只列实际生成的标签、可选报告和新写出的缓存。
- [`wavefunction-quality inspect`](../src/apps/wavefunction-quality/README.md#退出码) 依次报告 `[Input]`、
  `[Checks]`、`[Results]` 和 `[Output]`，没有计时块。退出 2 或 3 也可能写出报告，需核对 `summary.json`。

## 路径长度

启动目录、`disks` 中每个目录、`MPI_TMP` 或回退得到的 `/scratch/$USER` 各允许 1024 字节。
手动填写的调试文件、初始轨道来源和波函数摘要文件路径也适用这个上限。中文按 UTF-8 编码后的
字节数计算，引号和 C 字符串终止符不占用路径容量。超过上限时程序报告输入来源、实际字节数和容量并退出。
状态名仍限 127 字节。

按实际长度读取的命令行路径和 `energy-levels` 交互路径保留原有容量。追加 rank 子目录、状态名或后缀
后可以超过 1024 字节。操作系统仍可能限制单个文件名或整条路径的长度。终端按 80 列换行，文件名保持完整。

## MPI 工作目录

从计算目录通过 `mpiexec` 启动程序，交互回答由 rank 0 读取。
`spin-angular_mpi`、`mcdhf_mpi`、`ci-solver_mpi`、`biorthtransform_mpi`
和 `transition_mpi` 使用 `disks` 或 `MPI_TMP` 配置 rank 工作目录。
下例从计算目录执行，并为当前算例设置临时根目录。

```fish
mkdir -p mpi_tmp
set -gx MPI_TMP (realpath mpi_tmp)
```

没有 `disks` 时，这些程序以启动目录为永久 I/O 目录，使用 `MPI_TMP` 作为临时根目录。
未设置 `MPI_TMP` 时会尝试 `/scratch/$USER`。需要分开设置时，在启动目录创建
`disks` 文本文件，第一行为永久 I/O 目录，后面每个 rank 一行临时根目录，从 rank 0 开始。
用单引号或双引号包住每个路径。永久目录建议写绝对路径，相对临时根目录以启动目录为基准。每个 rank 在其临时根下使用至少三位的编号子目录。
例如上述配置中 rank 0 的角系数分片在 `mpi_tmp/mpi_000.spin-angular`。
自旋角系数、MCDHF 和 RCI 程序从永久 I/O 目录读取状态输入。自旋角系数与 MCDHF 日志
写至启动目录。双正交和跃迁 MPI 程序从启动目录读取输入并把共享结果写回该目录。
[缓存和续算文件位置](../docs/implemented/design-0034-cache-restart-mcp-names.md)

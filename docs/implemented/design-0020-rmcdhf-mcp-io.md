# 普通 RMCDHF MPI 的自旋角系数读取与每轮收缩

> **现行接口**　计算参数从 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他单层配置。额外跟踪、计时和回放由[独立诊断程序](../../src/diagnostics/README.md)执行。下文涉及旧入口的说明保留对应版本的实现背景。

2026-11-22，基准源码为 Suite `c1377aa0`。`3.4dev1` 的 `rangular_mpi` 和
`rmcdhf_mpi` 使用相同的带目录格式。普通 MPI 的 EOL 生产验收已完成，冷／热缓存、峰值 RSS 和
最慢 rank 墙钟的结果见[Plan 0005 结项记录](../archive/plan-0005-rmcdhf-mcp-production-io.md)。
Zn I AS2 已完成目标 XFS 的矩阵分段及逐轮页驻留诊断。Cd I 已完成 A→C 和 C→A 两组生产冷态
一轮 EOL 对照，两组均复现势系数读盘和墙钟下降。C 版已用 48 ranks 完成 Cd I 的完整 EOL，
并在当前节点的 498.05 GiB 有效限额下核对了生成与求解作业层的峰值。扩展对照、串行链和更低
内存配额列为[按需验证](../archive/plan-0005-rmcdhf-mcp-production-io.md#后续按需验证)。
[Zn I 实测](../reviews/evidence-0025-rmcdhf-mcp-phase3-benchmark.md) · [Cd I 反序复跑](../reviews/evidence-0034-cd-rmcdhf-mcp-cold-repeat.md) · [Cd I 生成资源](../reviews/evidence-0035-cd-rangular-mcp-generation-resources.md) · [Cd I C 版完整收敛与作业内存](../reviews/evidence-0039-cd-rmcdhf-c-convergence.md)

## MPI 计算链

运行 `spin-angular_mpi`，各 rank 在配置的临时根目录下生成 `mpi_RRR.spin-angular`。
例如 rank 0 写 `mpi_tmp/mpi_000.spin-angular`。同一临时根目录的新计算写完后覆盖相应 rank 的分片。
随后以相同的 rank 数、进程布局和描述符基组运行 `mcdhf_mpi`。读取缺失、截断或身份不符的活动分片时通过 MPI 报错。
[当前 ANG-CSFS 文件布局](design-0034-cache-restart-mcp-names.md#ang-csfs)

现行普通 MPI 入口使用 EOL，每个对称块至少选择一个 ASF 根。求解器在首次构造势系数时收缩所需积分组，
每次混合系数、能级权重和广义占据数更新后重建收缩表。普通更新、追加更新和 Lagrange 乘子共用包含任一变分轨道的积分组。
乘子仅构造变分一侧的势，两侧均变分时构造两侧。打开直接势或交换势的调试列表时，乘子涉及的冻结轨道也加入筛选并构造势。
每个相关组按原贡献顺序求和，DA、YA、XA 保持原标签及累加顺序。径向势和矩阵
使用各调用时的径向函数。收缩阶段按各 rank 的最大稀疏块和目录组数分配工作区，EOL 在下次矩阵装配前释放。
任一 rank 的工作区分配失败时，MPI 作业报告相关分片和错误。

串行计算使用配套的 `spin-angular` 和 `mcdhf`。串行和 MPI 只接受分窗 ANG-CSFS。默认每窗最多 $2^{20}$ 个本地稀疏位置，
求解器从文件头识别窗宽。全局 CSC 的旧分片须全量重算。MCDHF 默认申请直接查找表和轨道位图，
内存不足时逐项回退。参数和 LBL 配置见[分窗迁移说明](../reviews/evidence-0131-angular-windowed-csc.md#12-默认值与迁移)。

## 计数与诊断

- `spin-angular_mpi_diag --timings timing.csv` 输出各 rank 的生成、分窗及写出时间和记录数。
  窗内按通道和标签稳定分组，块内稀疏位置使用有界的 32 位整数，到达上界时报告错误。
  全块非零数和三角容量按 64 位计算。
- `mcdhf_mpi_diag --spin-angular-trace` 在各 rank 工作目录写 `S.spin-angular.io.csv`。`epoch` 随 EOL 密度权重更新递增。
  结构行记录稀疏块读取、行号数及字节。通道行记录读过或跳过的组、贡献数、字节和最大窗内组长。
  `channel=0` 表示整个块的多通道扫描。按需回放按单个通道报告，实际读取的物理段按扫描计数。
  缓存行记录结构、收缩表、工作区估计和分配大小。阶段行记录矩阵装配、势系数构造、径向计算、
  归约、普通及追加更新、径向求解失败重试和每轮 SCF 墙钟。2026-12-17 为 Plan 0023-1 A 增加
  `source=<原source>_detail` 的目录、解码、有效载荷、累加和径向积分微阶段行，结构行补充墙钟。
- 物理段容量从分片头读取，生成端默认每段最多 65,536 条贡献。每条含 3 字节窗内位置与 8 字节系数，
  位置数组末尾补零至 8 字节边界。`[mcdhf]` 的 `spin_angular_read_batch` 限制段内单次循环的贡献数，
  默认 65,536，允许 1 到 262,144。改变它不会改变物理段大小或分窗宽度。
- `bytes_read` 计应用消费的逻辑记录或流内容，包括已消费的标签和目录，以字节表示。跳过的负载大小单列。设备和页缓存的流量需用目标系统计数器量测。
  矩阵已有的 barrier 和归约分别计时，归约耗时可包含等候较慢 rank 的时间。
- `mcdhf_mpi_diag --spin-angular-verify` 在各 rank 工作目录写 `S.spin-angular.bits`，记录收缩和、DA/YA/XA 的标签和值、
  矩阵、乘子及径向数组的 IEEE 64 位模式。性能对照时关闭此选项。

## 带目录格式第 1 版

以下为历史协议记录。[Plan 0036](../archive/plan-0036-shared-binary-stream-writer.md) 已移除该布局的读取路径。

无格式流，使用单字节文件存储单元与一基字节位置。头含 `GMCPIDX1`、版本、端序标记、字段宽度、
轨道标签基数、表示标记、生成批次、rank 及进程数、基组尺寸、相互作用标志和目录位置。
其 64 字符基组标识采用已验证的 V3 Parquet SHA-256，Parquet 元数据绑定轨道表和 CSF 块顺序对应的 TOML。
读取时核对各分片的元数据和生成批次，并与实际用于求解的描述符匹配。

块目录记录标签、CSF 数、零阶截止、稀疏块位置及本地列和行数。每通道还记录首组索引、组数与贡献总数。
数据顺序为块、紧凑列终点与稀疏行号、T/V 通道、升序标签组。组目录在数据尾部，每项四个 64 位字段，
依次为字节位置、字节长度、标签和贡献数。偏移和磁盘计数均为 64 位。每条 16 字节贡献含 32 位本地
稀疏位置、32 位 CSF 列和原始 IEEE binary64 系数，磁盘次序为列、位置、系数。稀疏列终点与行号也使用
32 位字段。生成器按最多 65,536 条贡献分段写入组负载，段在磁盘上连续。写完数据与目录后，所有 rank 到达
同步点才写完成尾标 `MCPDONE1`。读取验证文件长度、块及组目录边界、位宽和标签。矩阵装配和密度收缩
使用同一项位置校验。贡献记录的列须归当前 rank 所有，稀疏位置须大于上一局部列的终点并小于或等于本列终点，
首列的前一终点为零。

矩阵组件按目录装配每个块。收缩组件在块内首次命中积分组时装载该块的结构。组目录分批读取，标签筛选后按原排列读取
命中的负载。每次缓存建立只消费一次命中的积分组。

## 本地验收

历史版本 `0f356733` 的双 rank 算例只选第一块的一个根，冻结两个轨道，第二块的矩阵读取为零。
当时保存的 A/B/C 输出中，各组收缩、DA/YA/XA、矩阵、乘子、径向势及最终 `.mix`、`.wfn` 逐位相同。
历史版本还保留了固定权重的 EAL 收缩复用分支。自 `e7a6f7a9` 起，普通 MPI 入口要求每块选根。

| 路径 | 两轮势系数路径消费的逻辑字节，两 rank 合计 |
| --- | ---: |
| A · 旧自旋角系数、旧扫描 | 18,000 |
| B · 旧自旋角系数、收缩缓存 | 2,176 |
| C · 带目录自旋角系数、收缩缓存 | 1,088 |

现行回归使用 5 个 CSF，`0+`、`1−` 两块各取第一个根，等权运行两轮 EOL。两个块均装配矩阵。
独立参考值来自 `c1377aa0` 的旧 MPI 扫描路径在相同输入和两个 rank 下的求解。逐根核对初始与两轮末的能量，
再核对最终 `.mix` 的两根能量，绝对容差为 `1e-9` Hartree。对两个密度更新周期中仍需读入的 9 个 rank 局部积分组，
逐次核对占据数归一化前的收缩和，相对容差为 `1e-10`。同构建重复运行另作逐位核对。
旧格式两轮、两 rank 的收缩逻辑读量为 1,056 字节。分窗回归改按各分片的块目录核对读取和跳过的组数与贡献数。
常规与调试运行分别覆盖左侧冻结、右侧冻结和两侧均变分，逐位核对公式用到的势、乘子及最终输出。[Zn I 归档复现](../reviews/evidence-0041-zn-frozen-multiplier-potentials.md)
回归还覆盖空 rank、空通道、跨段组、超过 32 位的文件位置、64 位稀疏统计、基组和分片身份不匹配、
截断，以及同一 rank 内贡献位置落入相邻列时的拒绝行为。

复跑需要启用 MPI 和 `GRASP_BUILD_SERIAL_APPS=ON`（夹具用 `wfn-estimator` 生成初始轨道），并提供支持 V3 的
`RCSFS_TEST_CLI`。在已配置的构建中运行以下命令。[回归入口](../../test/test_rmcdhf_mcp_paths.py)

```fish
cmake --build ../temp/tests/suite-gf16-debug --target wfn-estimator spin-angular_mpi mcdhf_mpi test.indexed_mcp
ctest --test-dir ../temp/tests/suite-gf16-debug -R '^mcdhf_mcp_paths$' --output-on-failure --no-tests=error
```

# wavefunction-quality：只读评价已保存的 MCDHF 波函数

`wavefunction-quality` 独立检查已写出的 `RAD--WFN` 轨道文件和 `CSF--MIX` 混合文件，不调用 SCF，
不修改输入。当前只提供 [Plan 0019](../../../docs/plans/plan-0019-wavefunction-quality-and-orbital-damping.md)
P1 的 `inspect` 模式。对完整的 `RELATOM-EOL-1` 快照，串行和 MPI 的
[同轮保存态评价](../mcdhf/README.md#同轮保存态评价)通过 MCDHF 后端的 `RELATOM_SCF_ASSESS` 入口提供。
独立 `wavefunction-quality assess` 和 `compare` 子命令尚未实现。

`[Input]` 列状态名和目录，`[Checks]` 区分轨道、混合数据和配对状态，`[Results]` 给出结论及退出码。发布 `summary.json` 后，`[Output]` 列目录和五个文件。没有求解器计时块。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 用法

```fish
wavefunction-quality inspect --state 017 --input-dir "$snapshot_dir" --output-dir "$report_dir"
```

程序读取 `$snapshot_dir/017.wfn` 和 `$snapshot_dir/017.mix`，可只有其一。`--state` 是目录内的文件名主干，
不能含 `/`。`--output-dir` 必须尚不存在，程序新建该目录并只在其中写文件。输入目录只读时也能完成评价。
运行前后各计算一次输入文件的 SHA-256，不一致即判为输入错误。

## 检查内容

1. **轨道文件。** 由[生产读取器](../../lib/core/radial_wavefunction_format.f90)检查签名、头部计数和文件长度，
   再逐轨道检查元数据、$n>l$、能量和原点参数及有效末端内 P、Q 的有限性、有效末端后的零填充、重复的
   $(n,\kappa)$。公共半径须有限、首点为零且严格递增。半径、P、Q 的绝对值超过 $10^{50}$ 也判为无效，
   这类损坏值会让 $r^2P^2$ 溢出。单个轨道不合格时文件判为无效，其余轨道照常给出指标。
2. **网格识别。** 文件不保存网格参数。程序由 $r_2$ 推断整数核电荷，按生产默认的有限核网格
   （$r_0=2\times10^{-6}/Z$，$h=0.05$，590 点）和点核网格（$r_0=e^{-65/16}/Z$，$h=1/16$，220 点）重建网格，
   全部已存半径逐位一致才算识别成功。非默认网格或改动过一位的半径都只能得到“未验证”。
3. **轨道积分。** 网格识别成功时用[生产重叠](../../lib/core/weighted_radial_overlap.f90)和
   [径向求积](../../lib/core/radial_quadrature.f90)，否则用文件半径上的梯形积分作筛查。
   两种方法的误差量级不同，表中逐行标明方法，不能共用阈值。积分取两轨道有效末端的较小者。
   报告 $S_{ii}-1$、同 $\kappa$ 重叠、$\int(P^2+Q^2)r\,dr$ 和 $\int(P^2+Q^2)r^2\,dr$，后两者未除以范数。
4. **节点与相位。** 用[生产节点判定](../../lib/core/radial_node_count.f90)统计 P 的节点数和首个保留极值的符号，
   相对截止取生产默认的 0.05。类氢节点数 $n-l-1$ 只作参考，关联轨道不应以此判废。
5. **混合文件。** 由[生产读取器](../../lib/core/mixing_file_format.f90)检查头部、块目录、根号范围和能量有限性，
   另查块内重复根号，以及系数是否有限且绝对值不超过 $10^{50}$。逐块计算 $\max|C^TC-I|$ 及其位置，
   逐根给出系数范数和绝对值最大的 CSF 分量及其符号。一次只读入一个块的系数。
6. **两文件配对。** 两文件的轨道数不同属于身份错误。相同时仍标为 `unverified_pair`，
   因为没有快照清单就无法证明两文件来自同一轮 SCF。

## 输出

| 文件 | 内容 |
| --- | --- |
| `orbitals.csv` | 文件顺序的轨道键、状态与原因、有效末端及其半径、能量与原点参数、积分方法、$S_{ii}-1$、两个径向矩、节点数、类氢节点数、首极值符号 |
| `overlaps.csv` | 两个有效轨道的同 $\kappa$ 对、公共末端、积分方法、重叠及其绝对值 |
| `blocks.csv` | 块号、$2J$、宇称、CSF 数、根数、首个全局能级、系数偏移、状态、$\max\vert C^TC-I\vert$ 及其行列、能量是否不降 |
| `roots.csv` | 全局能级、块内序号、根号、状态、绝对能量（Eh）、系数范数及其偏差、主分量 CSF 行号和系数 |
| `summary.json` | 格式版本、模式、总状态与退出码、消息、输入名称与前后 SHA-256、配对状态、网格识别、积分方法、最大误差及位置、耗时与峰值内存 |

实数保留 17 位有效数字，可按 binary64 原值读回。不可用的数值在 CSV 中留空，在 JSON 中写 `null`，并配有状态。
即使缺少某个输入，四张表也都会写出，缺少的那一类只有表头。`summary.json` 先写入临时文件，再改名发布，
最后出现，作为完成记录。块平移、EOL 权重和冻结轨道不在这两种文件中，报告标为不可用。

## 退出码

| 代码 | 含义 |
| --- | --- |
| 0 | 请求的检查全部完成，输入格式有效 |
| 2 | 参数、路径、输入格式或身份错误，或输入在评价期间改变 |
| 3 | 某项检查因资源不足未能完成，例如无法分配一个混合块 |
| 1 | 无法写出报告 |

输入文件内容无效或检查未完成时，仍写出全部报告文件，`summary.json` 记录原因。
参数和路径错误发生在建立输出目录之前，不产生报告。

## 逐文件说明

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`wavefunction_quality_main.f90`](wavefunction_quality_main.f90) | 程序入口，执行命令并以评价结果的退出码结束。 |
| [`wavefunction_quality_command.f90`](wavefunction_quality_command.f90) | 解析参数，检查输入和输出路径，新建报告目录，前后计算输入摘要，调用库中的检查，汇总状态和退出码，最后发布 `summary.json`。 |
| [`inspect_report_tables.f90`](inspect_report_tables.f90) | 按文件顺序写出四张 CSV 表，不可用的值留空。 |
| [`../../lib/wavefunction_quality/radial_snapshot_inspection.f90`](../../lib/wavefunction_quality/radial_snapshot_inspection.f90) | 读取轨道文件，做逐轨道和网格检查，选择积分方法，计算范数、重叠、径向矩和节点。 |
| [`../../lib/wavefunction_quality/radial_grid_identification.f90`](../../lib/wavefunction_quality/radial_grid_identification.f90) | 推断核电荷，重建两种默认网格并逐位比较，成功时留下生产网格、导数和求积权重。 |
| [`../../lib/wavefunction_quality/mixing_snapshot_inspection.f90`](../../lib/wavefunction_quality/mixing_snapshot_inspection.f90) | 逐块读取根号、能量和系数，计算 Gram 误差、范数和主分量。 |
| [`../../lib/wavefunction_quality/quality_report_format.f90`](../../lib/wavefunction_quality/quality_report_format.f90) | 数值、字符串和 JSON 文档的格式化。 |

测试见 [`test/wavefunction_quality/test_inspect.py`](../../../test/wavefunction_quality/test_inspect.py)，
CTest 名称为 `wavefunction_quality_inspect`。

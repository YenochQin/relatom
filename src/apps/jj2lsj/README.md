# jj2lsj_omp：jj–LSJ 耦合变换

`jj2lsj_omp` 将 MCDHF 或 CI 得到的原子态函数从 jj 耦合基变换到 LSJ 耦合基，
用主要的 LSJ 组分标记能级。

程序读取 `nucleus.nml`、`name_desc.parquet`、`name_header.toml` 和 `name.mix` 或 `name.cimix`，
写出可供 `energy-levels` 和 `isotope-line-shift` 读取的 `name.mcdhf.lsj.labels` 或 `name.ci.lsj.labels`。

从[单层配置](../../../manual/config.md)读取选项后， `[configurations]` 列出混合来源、标记选择和适用的非默认选项。`[LS coupling conversion]` 只报告一次行变换后端，逐块报告实际处理行数。权重告警写入 stderr。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 可选输出

下表的 `source` 对应 `.mix` 的 `mcdhf` 或 `.cimix` 的 `ci`。

| 文件 | 内容 |
| --- | --- |
| `name.source.lsj.csf-list` | 按转换时的对称性块列出的 LS 耦合 CSF，包括轨道占据数、子壳层项和中间耦合项。 |
| `name.source.lsj.expansion` | 所选能级的能量及带符号的 LS 展开系数。每个向量的系数顺序对应同块的 CSF 列表。 |
| `name.source.lsj.unique-labels` | 为能级分配的唯一 LSJ 标签。 |
| `name.source.lsj.unique-labels.summary` | 唯一标签分配过程的摘要。 |
| `name.source.lsj.profile.csv` | `jj2lsj_omp_diag` 设置 `JJ2LSJ_PROFILE=1` 时写出的分阶段计时。 |

CSF 列表供检查变换时构造的 LS 基。Suite 求解器输入使用 jj 耦合的描述符文件对。
选用非默认设置且允许省略的组分比例为零时，程序写出 CSF 列表和展开。比例大于零时，可分别选择是否写出这两份文件。
选择唯一标签时，程序从已写出的标签文本按块读回舍入后的振幅和权重，逐块写出唯一标签及其摘要。
[唯一标签工作区](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#unique-workspace)仅在启用该选项时申请，每块最多 10,000 个能级，每级最多 9,999 个组分。

启用 OpenMP 后，程序并行计算 LS 系数行，线程数由 `OMP_NUM_THREADS` 控制。
单线程、关闭 OpenMP 的构建及 `[jj2lsj]` 的 `serial = true` 使用串行直算，逐行计算并立即提交。两种调度共用[行变换和顺序提交逻辑](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#shared-row-kernel)，统一按所有所选根判断停止。

同一对称性块内可复用[首个非闭核壳的变换系数](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#first-shell-reuse)。每个线程只在当前 LS 行内复用[通用 9j 数值](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#nine-j-acceptance)。复用表超出预算或分配失败时回退到直接计算。

每个对称性块保留全部输入能级的全局编号，仅为[本块所选根](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#selected-ls-vectors)分配 LS 向量。
向量在行变换前全部清零，提前停止后未提交的尾部保持正零。块输出完成后释放向量。

变换和 jj 报告按压紧后的轨道号、全局 jj-CSF 列号直接读取中间角动量。程序不再为所有列复制整表，
[分阶段计时](../../../docs/implemented/design-0029-jj2lsj-postprocessing.md)也不再输出 `jcoup`。

## 零省略量输入迁移

程序直接计算变换系数，原有 `.lsj.transform.cache`、`.lsj.T` 和暂存文件均留在原处，无需手动清理。
在 `[jj2lsj]` 中设置 `d_shell_label_convention`，0 为 seniority，1 为 Nielson–Koster。零省略量时保留打印权重阈值并强制输出 CSF 列表及 LS 展开。

[能级表程序](../energy-levels/README.md) · [构建与运行选项](../../../docs/implemented/design-0028-jj2lsj-openmp.md)

## 计算流程

1. 装入描述符中按对称性块排列的 jj 基组与对应混合向量。按所选根的混合系数绝对值之和筛选 jj CSF。按原顺序保存保留列的全局索引，供 LS 建基、jj 排名和行变换共用。报告中的 jj 编号仍是原块内位置。如果整块没有保留列，或某个所选根没有正权重主分量，程序报告块号并以非零状态退出。[基组转换控制](jj2lsj_conversion.f90)
2. 对每个允许的 LSJ–jj 对，从单壳层表取变换元素，并用 9j 重耦合递推组合各壳。对能级 $s$，逐项求 $a_{is}^{\mathrm{LS}}=\sum_j T_{ij}c_{js}^{\mathrm{jj}}$。OpenMP 路径分批计算独立的 LS 行，依原有行序提交结果、累计权重及执行截断。每个变换系数立即用于同块全部选定能级。[变换与并行顺序](jj2lsj_conversion.f90) · [OpenMP 实现说明](../../../docs/implemented/design-0028-jj2lsj-openmp.md)
3. 逐能级按 $a_{is}^2$ 稳定排序，保留并列组分原有顺序。[排名工作区](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#ranking-workspace)按 jj 插入上限和 LS 行数分配，保留 jj 原块内编号。按输出选项写 LS 与 jj 组分、主导标签，以及经重复标签处理的唯一标签。[组分排序](jj2lsj_postprocessing.f90) · [标签写出](jj2lsj_conversion.f90)

## 逐文件计算与数据流程

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`jj2lsj_main.f90`](jj2lsj_main.f90) | 初始化计时、物理常数和角动量所需的对数阶乘表，读取 `nucleus.nml`，调用 LSJ 转换控制器并输出计时汇总。 |
| [`jj2lsj_basis_blocks.f90`](jj2lsj_basis_blocks.f90) | 从已校验的目录计算各块的全局 CSF 和能级范围及 64 位元素偏移。每块在[紧凑数组](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#compact-mixing)中占用本块 CSF 数乘以文件内本块根数的连续空间。 |
| [`read_mixing_blocks.f90`](read_mixing_blocks.f90) | 验证 `CSF--MIX` 和电子数、CSF 数、块数。选根前按块加载全部根编号、能量和系数向量，保留经描述符压缩的轨道数。块内按全局 jj-CSF 号及文件向量序号访问，物理根号用于报告。能量恢复各块偏移后，以有已计算能级的各块按 CSF 数加权得到的平均能量作共同基准。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`jj2lsj_configurations.f90`](jj2lsj_configurations.f90) | 按总 J、宇称和非闭核壳层占据识别组态，保存首次出现的代表及其完整占据。LS 基计数和填充共同使用该向量。可选索引超出预算或分配失败时回退至逐列查找。按[第 4.3 节的等价条件](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#structural-zeros)选择行候选。只有能保证组外项为零的行才限制到组内，其他行仍扫描全部保留列。 |
| [`jj2lsj_conversion.f90`](jj2lsj_conversion.f90) | 逐块筛选 jj 组分并枚举与占据、宇称和 $J$ 相容的 LS CSF。递归结合单壳层系数与 9j 重耦合得到 $T_{ij}$，将 jj 向量变换为 $c_i^{LS}=\sum_j T_{ij}c_j^{jj}$。OpenMP 分批算 LS 行，按原行序累计权重和截断，随后写组分及标签。 |
| [`jj2lsj_f_index.f90`](jj2lsj_f_index.f90) | 串行建基时按需为 f⁵、f⁶、f⁷ 建立[只读范围索引](../../../docs/archive/plan-0023-6-jj2lsj-transformation-storage.md#f-table-index)。先二分查找 LSJ 前缀，再在原区间内按序匹配两个伙伴。过小的单壳块可推迟建表。目录校验或分配失败时报告原因，保留线性查找。 |
| [`ls_jj_coefficients_f6.f90`](ls_jj_coefficients_f6.f90) | 存放 $f^6$ 的 LS–jj 变换表。每条记录给出母项和两个 jj 子壳层项的编码以及系数的符号、分子和分母，由转换器查询。 |
| [`ls_jj_coefficients_f7.f90`](ls_jj_coefficients_f7.f90) | 存放 $f^7$ 半满壳的预计算变换表。查询按母项、子壳层占据与角动量编码选取相应系数。 |
| [`ls_jj_coefficients_low_j.f90`](ls_jj_coefficients_low_j.f90) | 按总 LSJ 项和两个相对论伙伴子壳层的量子数提供 p、d 及低占据 f 壳的预计算变换记录，供转换器匹配并还原系数。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`jj2lsj_postprocessing.f90`](jj2lsj_postprocessing.f90) | 在原 LS 顺序累计 $c_i^2$ 来计算范数，再用稳定的归并排序按权重降序返回索引。权重并列时保留输入次序。并行模式可按能级独立排序。 |
| [`jj2lsj_unique_labels.f90`](jj2lsj_unique_labels.f90) | 按块读回标签。按当前首项权重分配唯一标签，冲突时将下一可用组分移到首位，重新参与选择。标签、振幅和权重同步移动。 |
| [`jj2lsj_report.f90`](jj2lsj_report.f90) | 汇总转换选项、行变换后端、权重告警和实际生成的文件。 |
| [`jj2lsj_profile.f90`](../../diagnostics/apps/jj2lsj/jj2lsj_profile.f90) | 独立诊断程序根据环境设置开启性能记录，用 `system_clock` 度量各转换和写文件阶段，记录块、能级、项数或字节数并报告总耗时。 |
| [`pack_ls_subshell_label.f90`](pack_ls_subshell_label.f90) | 读取子壳层占据、父项和中间耦合，按开壳／满壳规则决定需保留的占据数与标签字段，输出用于能级标记的紧凑字符串。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`ascii_digit_value.f90`](ascii_digit_value.f90) | 比较字符与按 0–9 存放的十进制字符表，命中时返回该字符的整数下标。 |
| [`orbital_letter_to_l.f90`](orbital_letter_to_l.f90) | 在谱学轨道字母序列中定位字符并换算为零基轨道角动量 $l$，供 LS 标签与子壳层处理使用。 |

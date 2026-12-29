# Plan 0023-6 · jj–LSJ 直接变换优化与磁盘缓存移除

**2026-12-29 已冻结直接变换数值基线并移除 `jj2lsj_omp` 的变换系数磁盘缓存。** [本阶段验收](#direct-baseline)只覆盖第 3 节。第 4、5 节尚未实施。零省略量完整展开、非零省略量筛选与提前停止、串行参考、OpenMP 行计算及既有标签和展开输出继续支持。取消缓存格式迁移、并行读写和以读回计时决定去留的任务。

本次评审基线为 RelAtom `e7bfd38`，移除前源码行号固定到该版本。2026-12-19 初稿基于 `6017756` 及当日工作树。沿用[母计划第 8.1 节](plan-0023-fortran-performance-portability-and-angular-io.md#storage-batches)的配对验收和 [0023-1](../archive/plan-0023-1-spin-angular-mcdhf-sparse-storage.md) 分离枚举、运算顺序与内存策略的做法。各阶段独立对照，先完成移除，再评估每项直接变换优化。

## 1. 当前实现和必须保持的行为

对一个 $J^\pi$ 块，记原始 jj-CSF 数为 $N$，所选能级集合为 $S$，数量为 $K$。按输入选根顺序累计绝对值，保留 $M$ 个 jj-CSF，并据此枚举 $L$ 个 LS-CSF。对行 $i$ 和能级 $s$ 有

$$
m_j=\mathbf{1}\!\left[\sum_{s\in S}|c_{js}|\ge |\epsilon|\right],\qquad
a_{is}=\sum_{j:m_j=1}T_{ij}c_{js},\qquad
W_s(k)=\sum_{i\le k}a_{is}^2.
$$

- [输入选项](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L1484)默认选择全部能级，最大省略量 $p=1$（百分数），计算阈值 $\epsilon=0.005$，打印权重阈值 0.001。自定义 $p>0$ 时保留用户阈值及两项独立输出选择。$p=0$ 时关闭早停，计算阈值为 [angular_tolerance](../../src/lib/relatom_base/numeric_constants.f90#L21) 的平方，约 $10^{-16}$，强制写出 LS 基和带符号展开。零省略量仍有数值筛选。
- [块控制器](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L1909)跳过未选块，同块共用掩码。仅在[首个所选能级](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L1987)调用一次变换。[行内核](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L294)按原 jj 次序求出一个 $T_{ij}$ 后立即更新全部 $K$ 个振幅。保留这种复用，无需在内存或磁盘物化整张矩阵。
- [按行提交](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L250)时维持原 LS 枚举顺序。仅在启用早停且所有所选根均满足 $100W_s(k)+|p|>100$ 时停止，等号继续。保留原浮点表达式及比较方向。区分宇称不符的跳过行和有效的零振幅行。已算未提交的后续行不得改变累计权重、零尾部、停止行或标签。
- [稳定排序](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_postprocessing.f90#L42)保持原 LS 序范数、同权重次序和非有限数诊断。保留两种 d 壳标记约定、主成分、唯一标签及其摘要、MCDHF 与 CI 各自的[文件名与输出范围](../../src/apps/jj2lsj/README.md#可选输出)。不改变混合流基组校验、根编号、能量或物理模型。

## 2. 移除决策与证据边界

以下记录移除前的行为。

### 2.1 复用条件和工作流

固定角向基组、耦合约定和数值路径后，$T_{ij}$ 不直接依赖径向轨道、能量或核参数。不同混合向量可能共用角向系数。但评审版本按所选向量确定掩码和 LS 基，且把同一阈值用于壳层递乘。换轨道、改变选根或改变 CI 模型都可能改变实际枚举。

移除前仅自定义 $p=0$ 时询问缓存。模式 1 创建，模式 2 显式读取，二者均[强制串行行变换](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_report.f90#L64)。[文件头和目录](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L1688)核对基组摘要、d 壳约定、维数和各块元数据，包括混合文件每块能级数。[实际处理块](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L419)还要逐块核对顺序和完整掩码。模式 2 只省去重算角向系数，仍加载输入、建 LS 基、扫描候选对、验证索引、收缩向量、排序和输出。

2026-12-29 只读检查 Workflows `94a9e76` 的常规 MCDHF、CI 和 ML 入口，均回答使用默认设置。Kit `72f0cf2` 未发现该缓存的读者。工作区归档中能识别省略量的 209 份 jj2lsj 日志均为 1%。这只覆盖所查版本及留存日志，外部自定义问答仍需迁移。

### 2.2 已有混合文件的只读统计

按全部能级及 $\epsilon=(10^{-8})^2$ 逐块比较掩码。Zn、Cd 核对 `CSF--MIX` 基组摘要与块目录，Cd 另比描述符字节。Gd 为历史 GRASP 输入，核对两份 CSF 文本字节及混合块元数据。各行均为同一基组内对照。差异数按掩码异或计数，不能用两边保留数之差代替。

| 对照 | 保留位置差异数 | 对复用的含义 |
| --- | ---: | --- |
| Gd I AS4，ZF-MCDHF 与 RCI | 74,393 | 六块均不同 |
| Zn I 偶宇称 AS7，扩展关联空间的 MCDHF 与 CI | 2 | 仅第四块不同，仍会拒绝整次回读 |
| Zn I 偶宇称 AS7，同一扩展基组使用新旧轨道的两次 CI | 0 | 所查条件相容 |
| Cd I SrDT-SS 加入 4d⁸，¹¹¹Cd 与 ¹¹³Cd，偶 AS7、奇 AS6 | 两套分别为 0 | 对应宇称所查条件相容 |

以上没有运行缓存读回。相容只说明存在复用机会。两份同位素输入实际仅提供一次跨调用复用机会，首次创建还要承担串行化和写盘成本。

### 2.3 存储规模与已有性能证据

[串行双循环](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L345)在宇称、掩码和总 $J$ 通过后为每对写两个 int32 索引和一个 binary64 系数，含精确零。对规范的单一 $J^\pi$ 块，主体占 $16LM$ 字节。设总块数为 $B$，实际变换块集合为 $A$，按 [LSJ-TRAN 布局](../implemented/design-0034-cache-restart-mcp-names.md#angular-streams)计算总字节数

$$
100+16B+\sum_{b\in A}(8+4N_b+16L_bM_b).
$$

下表使用已有混合向量统计的 $M_b(0)$，以历史默认日志的 $L_b(1)$ 代替未知的完整行数。假设基组与枚举规则不变，放宽筛选只增加或保留原组态，因而 $16\sum_b L_b(1)M_b(0)$ 给出主体的条件下界。容量为十进制，未实际生成文件。

| 输入 | 原始 jj 数 | 零省略保留 jj 数 | 各块历史默认 LS 行数 | 主体下界 |
| --- | ---: | ---: | --- | ---: |
| Gd I RCI-AS4 | 11,299,739 | 11,299,738 | 21533、51160、48953、64746、75450、48420 | 9.972 TB |
| Cd I 4d⁸ 偶 AS7 | 2,275,946 | 2,275,946 | 625、2307、3024、1792 | 80.56 GB |
| Cd I 4d⁸ 奇 AS6 | 1,396,009 | 1,396,009 | 2384、7473、7359 | 151.63 GB |

Gd I 六块默认保留数为 221、468、444、485、545、95，合计 2,258，与历史分阶段计时中 `screen` 的计数一致。旧版[直接变换核单次观测](../reviews/evidence-0002-jj2lsj-gd-i-validation.md)在该 RCI-AS4 输入上串行、4、8 线程分别为 665.576、174.613、120.206 s。[后处理对照](../reviews/evidence-0003-jj2lsj-postprocessing-validation.md)另列读取、变换与排序。两次均为默认筛选，不能外推当前零省略量耗时或缓存加速比。

原方案以 $W+(n-1)R<nD_t$ 判断 $n$ 次变换能否回本，$W$ 含首次计算与保存，$R$ 为回读并完成变换，$D_t$ 为同设置下使用 $t$ 个线程的直接变换。没有三种模式的配对计时。移除依据是生产路径、复用限制和容量成本，不据此推断所有输入上回读都更慢。仅省去重复 LS 行号仍需约 12 字节每对，未解决结构零枚举。

## 3. 基线与移除步骤

### 3.1 冻结直接计算基线

- [x] 从评审版本保存模式 0 的串行和 OpenMP 参考，记录构建选项、运行库、输入身份、块与根顺序、两种阈值、打印选项、d 壳约定、实际线程及提交行数。默认、自定义非零省略、零省略三类分别配对。真实输入回放和性能采样另行授权。
- [x] 用小型夹具保存每块掩码、代表组态、LS 量子数和行序、每行候选 jj 全局索引、$T_{ij}$ 原始位、每级振幅与累计权重、首个停止行及文件。大输入采用分块统计和定位首差的独立对照，禁止为验收重建生产规模的磁盘矩阵。
- [x] 核对[系数驱动](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/test/jj2lsj/coefficients.f90#L31)与生产入口的覆盖差异。驱动自行筛选且固定宇称参考位置为 1，生产取首选根的主 jj 分量。测试两条路径，不能只比较共享同一新实现的两个后端。

### 3.2 取消缓存接口，保留直接计算

- [x] 从[转换模块](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L180)移除模式 1/2、模式参数、签名、文件单元、写入器实例、目录与掩码回读、逐对读写、结束标记及发布逻辑。保留计算用掩码、串行直算和 OpenMP 分派。首步不改筛选、重耦合、求和顺序或批大小。
- [x] 同步[程序入口](../../src/apps/jj2lsj/jj2lsj_main.f90)、[报告](../../src/apps/jj2lsj/jj2lsj_report.f90)、测试驱动和调用接口。去掉缓存提示、路径、清单字段和强制串行条件。保留 `JJ2LSJ_SERIAL`、`JJ2LSJ_POST_SERIAL`、`JJ2LSJ_PROFILE` 及行后端报告。
- [x] 默认问答与 $p>0$ 问答顺序不变。自定义设置仅接受有效的 d 壳约定 0 或 1。$p=0$ 时打印阈值后直接输入 d 壳约定 0 或 1。原创建脚本删去 `y`，原回读脚本删去 `n y`，原直算脚本也须删去 `n n`。随移除版本发布迁移说明，旧缓存回答进入约定字段时明确报输入错误，禁止错位后静默继续或自动猜测模式。
- [x] 旧 `<state>.lsj.transform.cache`、`.lsj.T` 与遗留暂存文件均留在原处。新程序不探测、不创建、不修改、不清理。用有旧文件、无文件和损坏旧文件三组验证输出相同，既有文件内容不变，无新增缓存或暂存文件。
- [x] 更新 [check.py](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/test/jj2lsj/check.py#L84)、[测试注册](../../test/jj2lsj/CMakeLists.txt)及[独立 C 读者](../../test/angular_stream.c)，取消仅服务 LSJ-TRAN 的参数、解码及缓存变异用例。保留跃迁流 C 验证、公共写入器和独占发布测试，以及混合流、错误输入、旧报告清单等无关覆盖。同步程序与测试说明，标注旧格式适用版本。

<a id="direct-baseline"></a>
### 3.3 直接变换冻结与移除验收（2026-12-29）

冻结版本 `4c17207` 的模式 0，随后在独立构建目录验证移除版本。两者均用 GNU Fortran 16.2.1、Release `-O2`、libgomp、OpenBLAS 单线程和相同预构建描述符读者。用 `rcsfs` 4.3.4 生成 V3 夹具，固定混合流、描述符和核输入。只删去零省略问答中打印阈值后的两行 `n`。未使用真实原子算例，未评估性能或物理精度。

- **直接对照。** 17 组输入分别运行 1、4 线程，关闭 OpenMP 动态线程调整。even、odd、f3 各覆盖默认、25% 省略、零省略完整变换和跳块反序选根。另有 even 的 CI 默认与完整变换、MCDHF 默认唯一标签，以及 d3、d5 的 seniority 完整变换。34 组的 8,448 个带符号双精度系数（含截断尾部）、各块停止位置及 94 份标签、展开等输出均与旧版一致。
- **独立诊断。** 两版分别在临时源码副本中记录生产入口的掩码、所选根、代表列、LS 量子数和行序。并行轨迹按块和行归并，保留行内原 jj 序和实际提交顺序。13,662 条候选对及系数记录（含投机计算）、7,052 组已提交振幅与累计权重逐位一致。插桩与未插桩的科学输出相同，系数驱动与生产入口已提交振幅逐位一致。两版汇总文件 SHA-256 均为 `1894d4fa0cf5c512b1e008054556ade8b264e3bb2ab1c2c96f88d39c3ab8f71a`。
- **可复核摘要。** [回归脚本](../../test/jj2lsj/README.md)按 even、odd、f3 顺序，各取 default、full、omitted、selected 的标量 `coefficients.raw` 原始字节串联，含块头和零尾部。旧版 SHA-256 为 `873b7e1c5961dc9b99caa4fc7064f4500c45c43a15d140a0573c46426776d3fa`。移除后 Release、Debug（`-fcheck=all`）和关闭 OpenMP 的 Release 均复现该值，各通过 6 项 jj2lsj CTest，含 48 组串并行比较。摘要用于匹配构建条件下的复核，跨工具链另行比较。
- **兼容性。** 三种旧缓存回答均在打开报告前失败。旧版生成的 19,988 字节有效缓存保持原样，另测无文件、遗留文件、损坏文件和暂存文件。对 28 组全选根输出用 `energy-levels` 读回 MCDHF 或 CI 标签，两版能级表字节相同。跳块选根的 6 组只比直接输出。公共写入器、源文件归属、应用风格、数值字面量及跃迁串行、相位、双进程 MPI 回归通过。未执行整套求解工作流或同位素位移回放。

后续每个优化阶段单独对照此基线。若性能或数值验收失败，回退至已移除磁盘缓存的直接变换。

## 4. 直接变换的局部改造

按 4.1 至 4.4 逐项实施。每步都与上一步和冻结的模式 0 比较。先消除无效扫描，再判断原程序算出的哪些系数确实可以省略。

### 4.1 压紧保留列，维持原求和顺序

- [ ] 在[筛选](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L1911)完成后，按 `first_csf_index:last_csf_index` 升序收集掩码为 1 的全局 jj 索引，得到块内只读列表。保留原阈值、跨根求和次序和比较式。最初并存旧掩码，逐项验证列表等于原扫描序列。
- [ ] 串行和 OpenMP 行内核只遍历这 $M$ 个索引，继续检查宇称和 $J$。混合列地址仍用全局 jj 索引加原全局列跨度，排名与报告所需的块内位置按原块起点换算。用 int64 计算跨度、前缀和和计数乘积，缩窄到数组索引前检查范围。
- [ ] 首先只改行扫描。随后分别验证 jj 排名和基生成能否共享该列表，避免重复扫整块。块结束释放列表，跳过块不得沿用上块索引。覆盖 $M=0,1,N$、稀疏长间隔、非首块和乱序选根，检查空掩码下参考位置有效性，发现旧越界另案处理。

完整遍历时掩码扫描由 $LN$ 降为一次 $N$ 扫描加 $LM$ 次候选访问。此步不减少原有重耦合调用。早停输入分别记录实际计算行和顺序提交行，不能按完整行数宣称已获得加速。额外常驻量为 $M$ 个索引，稠密掩码单独检查间接访问开销。

### 4.2 按壳层占据识别组态，复用代表组态的占据向量

对每个非相对论壳层构造

$$
q_{nl}=q_{nl,j=l-1/2}+q_{nl,j=l+1/2},\qquad
g=(2J,\pi,q_{n_1l_1},\ldots,q_{n_Hl_H}).
$$

下标中的两个伙伴表示同一 $nl$ 下的 $j=l\pm1/2$，不存在的伙伴贡献零。严格沿用[壳层顺序和父轨道映射](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L2483)，等价键按[原等价判据](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L2778)比较非闭核壳层，生成 LS 量子数时仍提供完整占据。覆盖 s 壳、缺伙伴、零占据、闭核和描述符压紧轨道。若父轨道映射无法复现原逐轨道求和，保留原求和并先定位差异。

- [ ] 替换[逐个回扫早先 jj-CSF](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L2545)的去重过程。预计算轨道到 LS 壳的映射，在原 jj 顺序中为每个保留列生成一次占据键。用散列定位候选组，碰撞时完整比较键。首次出现的列仍是代表，组号严格按首次出现顺序分配，禁止用散列表遍历顺序枚举 LS 基。
- [ ] 保存每组代表、完整占据与成员数。计数、前缀和后再按原 jj 顺序稳定填充成员列表。记录组起止偏移与各列所属组，验证每一保留列恰好出现一次，组内全局索引严格递增。可用单个工作向量生成键，避免为每列保存一份完整壳层数组。
- [ ] [LS 基计数与填充](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L2576)共用代表组态的占据向量，保留两遍递归、子壳层项次序和三角条件。记录每组 LS 行范围或每行组号，包含生成零行的组。逐组比较旧代表索引、计数、行跨度、占据、seniority、项号和中间耦合量。
- [ ] 本阶段变换仍使用 4.1 的全部保留列。先验证只更换去重与索引构建时所有 $T_{ij}$ 及输出一致，再使用组信息减少候选对。

若有 $G$ 个组、$H$ 个壳层，记录 $O(GH)$ 的组键、$O(M+G)$ 的成员与目录，以及可选 $O(L)$ 的行映射。对近乎每列一组和少数超大组分别测量探测次数、最大组长、峰值内存和生成时间。预算不足时保留原代表查找与 4.1 直算，不引入磁盘溢写。

### 4.3 验证结构零后限制候选对

角向重耦合只改变耦合方式，不能改变每个 $nl$ 的总占据。某壳层 $q_{nl}^{LS}(i)\ne q_{nl}^{jj}(j)$ 时，数学重叠为零。若组 $g$ 有 $L_g$ 行、$M_g$ 列，完整遍历的候选数可由

$$
LM=\left(\sum_g L_g\right)\left(\sum_g M_g\right)
\quad\longrightarrow\quad
\sum_g L_gM_g .
$$

例如 1,000 组各有 100 行、100 列时，候选数从 $10^{10}$ 降到 $10^7$。这是计数示例，不能作为耗时预测。组内仍可能因三角条件或相消得到零，保持原计算。

**数值风险。** [首壳与后续递乘](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L2868)的阈值语义不同。首壳未通过时显式置零，后续乘积降至阈值或以下时只跳过剩余乘法，已有的小非零值可能保留。若占据不符发生在更晚的壳层，[该壳的置零分支](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L2961)可能根本未执行。提前排除该对会改变当前程序的 $T_{ij}$。即使原值为零，也要检查正负零、非有限数传播与求和结果。

- [ ] 先做独立诊断，原内核仍计算所有候选。按组内外、首个不匹配壳、首次触及阈值的壳、精确零与非零分别计数。构造早期乘积小而非零、后续占据失配的夹具，覆盖默认、自定义和零省略阈值及等号边界。记录首个反例的量子数、逐壳乘积、系数原始位与每级贡献。
- [ ] 仅对可证明与原路径等价的组合跳过计算。能安全按组处理的行遍历对应成员列表，保留全局 jj 相对顺序。无法证明的行回退到 4.1 全保留列路径。不得仅凭样本未见差异启用全局剪枝，也不得用新的小量阈值截断或把组外非零项追加到行末。
- [ ] 若需把旧实现的小非零项修正为数学零，单列物理依据、受影响块和根、带符号展开、范数、停止行、排序及标签差异，另行决定数值语义。确认前保留旧结果。该问题不阻塞缓存移除、紧凑列或等价去重。

### 4.4 串行与 OpenMP 共享行内核

- [ ] 在 [jj2lsj_conversion](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/CMakeLists.txt#L21) 内统一每行的候选选择、系数调用、跨根乘加和行末提交规则。串行一次处理一行，不投机计算。并行按[已有行批](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L225)分配独立行，单行由一个线程按 jj 序完成。禁止按列并行归约、跨组重排 LS 行或在不同根间分别早停。
- [ ] 单线程、禁用 OpenMP 和强制串行均应可单独验证。保留[可重入内核与线程私有状态](../implemented/design-0028-jj2lsj-openmp.md)，共享只读索引。保持原批上限 256 行及约 8 MiB 振幅缓冲约束，另计组目录、工作区及线程开销。超长行仍用同一累加器，行末仅提交一次。
- [ ] 单独比较统一内核前后的代码生成与浮点结果。保留冻结版本的独立参考，防止串并行共享同一错误。后处理按[既有方案](../implemented/design-0029-jj2lsj-postprocessing.md)执行，不改变排序或唯一标签算法。

## 5. 按实测再决定的优化

| 方向 | 启动条件与做法 | 停止条件 |
| --- | --- | --- |
| 局部 6j、9j 和子壳层系数复用 | 完成候选缩减后仍由重耦合主导，且完整参数重复率有收益空间。先统计调用、唯一键、既有表与线程私有缓存命中。区分三角检查和求值、相位、参数顺序及输出状态，再试有界的线程私有内存表 | 键不完整、逐位差异、查找或线程内存抵消收益时停用。保留现有预计算表，不落盘 |
| 混合与 LS 工作区 | 分别量[全局混合列](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/read_mixing_blocks.f90#L59)、[按所有活动能级分配的块内展开](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/src/apps/jj2lsj/jj2lsj_conversion.f90#L1933)、排序和行批并存峰值。先试只为所选根分配 LS 向量，再独立评估块内紧凑混合列。保留全局根号、块内位置和输出映射 | 峰值未下降、复制或间接寻址导致回退时撤回该项。不得改变混合文件协议、默认阈值或 [0024](plan-0024-adaptive-memory-management.md) 授权规则 |
| 独立导出变换矩阵 | 仅在有明确研究消费者、精度与枚举契约、可承担容量及独立验证需求时另立方案 | 本计划不提供导出、兼容读者、CSR 磁盘格式或并行缓存队列 |

## 6. 验收与回退

- [ ] **输入和输出。** 覆盖默认、自定义正省略、零省略、选全部根、跳块、反序选根、两种 d 壳约定、唯一标签开关及错误输入。回放常规与 ML 默认问答，检查[状态工作流](../../test/test_state_workflow.py#L199)。MCDHF、CI 的标签、LS 列表、展开及唯一标签报告按选项逐字节核对。用 [energy-levels](../../src/apps/energy-levels/energy_levels_main.f90#L274) 和 [isotope-line-shift](../../src/apps/isotope/isotope_line_shift_main.f90#L205) 核对能级匹配。[跃迁 CSV](../../src/apps/transition/README.md#跃迁-csv)按上下能级身份核对对应关系，当前跃迁程序不消费此缓存。
- [ ] **数值。** 扩展[已有夹具](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/test/jj2lsj/check.py#L233)和[唯一标签测试](../../test/jj2lsj/check_unique_io.py)。完整小基用单位混合向量检查带符号变换和正交归一，再用非平凡混合向量验证相消、多根共享掩码、并列和近等权。覆盖精确零、正负零、非有限数、有效空行、首行和批边界停止、等号继续、跨批及非整批尾部。比较全部已提交行和停止后的零尾部。
- [ ] **并行与构建。** Release、带边界检查的 Debug、关闭 OpenMP、启用后 1/2/4 线程及重复运行，另测强制串行、独立关闭后处理并行。报告实际行后端与排序线程数。调度试验单列，现有显式 `schedule(dynamic,1)` 不能仅靠环境变量改成其他调度。
- [ ] **比较口径。** 同工具链同输入逐位比较掩码、组序、有效列序、保留系数、振幅、累计权重、首个停止行、范数、排名及标签。结构零优化另列省略项及其等价依据。首差定位到块、组、LS 行、jj 列、壳层和根。跨工具链另报绝对差、相对差、ULP 及近零符号。未测项留空，区分程序一致性、原求解收敛与物理精度。
- [ ] **性能。** 固定机器、输入、选根、阈值、绑核、线程额度和输出，交替重复旧新直算。用 [JJ2LSJ_PROFILE](../../src/apps/jj2lsj/jj2lsj_profile.f90) 分开输入、筛选、建基、变换、排序和输出。另采集分组耗时、实际扫描数、候选数、重耦合调用、投机行、最长组、峰值 RSS 和端到端墙钟。插桩与无插桩分列，报告原始值、中位数及离散度。分别比较稀疏筛选、近全保留和多根，不用候选数降幅代替时间收益。
- [ ] **回退。** 每阶段保留独立对照。出现未解释的数值差异、不可接受的资源消耗或可重复的性能退化，停用对应优化，回到最近通过验收的直接变换路径。接口迁移有问题时单独处理旧问答，保留用户原文件。仅修改 jj–LSJ 局部路径不触发 CI 续算或 spin-angular 重算。

## 7. 历史实现

2026-12-25 已完成 [LSJ-TRAN 无记录标记流及 C 读取验证](../implemented/design-0034-cache-restart-mcp-names.md#angular-streams)。[Plan 0036](../archive/plan-0036-shared-binary-stream-writer.md) 已接入公共写入和独占发布。这些记录描述移除前行为。旧版的创建冲突、损坏拒读及回放测试见[评审版本测试](https://github.com/YenochQin/relatom/blob/e7bfd38c9b0ca9e60d1d33857fa61f62a76ef77f/test/jj2lsj/check.py#L290-L342)。保留历史证据，移除范围限于 jj–LSJ 磁盘缓存。

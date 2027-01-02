# Plan 0023-3 · 跃迁角系数、带符号振幅与跃迁率

2026-12-19 制定，初次复核版本 `aa5029ad`。本次按 RelAtom `e7bfd38` 复核三个入口及共享库，核对 Workflows `94a9e76`、Kit `72f0cf2` 的消费路径。以下将现行格式、源码推导、待验证风险和拟实施方案分开记录。2026-12-29 按 `572a8c7` 完成[替代输入的原版冻结与数值复核](../reviews/evidence-0141-transition-baseline-bessel.md)。同日按 `1379f84` 加工作树补丁完成 [A1 修复与 A2 冻结](../reviews/evidence-0142-transition-bessel-a2.md)。[A3 分段计时](../reviews/evidence-0143-transition-a3-profile.md)已按冻结的 A2 完成 GNU 单节点测量。[B 稳定计数排序](../reviews/evidence-0144-transition-stable-sort.md)已完成同布局逐位验证与 A3 对照。[C1 发射时计数](../reviews/evidence-0145-transition-emission-counts.md)已完成，暂存仍按对写入，[C2 有界暂存](../reviews/evidence-0146-transition-pair-staging.md)已完成。[C3 等预算布局对照](../reviews/evidence-0147-transition-staging-layouts.md)后保留 C2 按对暂存。[D1 算符与块目录](../reviews/evidence-0149-transition-operator-directory.md)已接入逐多极路径。[E.1 单类型身份与消费前检查](../reviews/evidence-0150-transition-cache-identity.md)已完成。[E.2 MPI 分片发布](../reviews/evidence-0151-transition-shard-publication.md)已按逐多极路径验收。[D2 公共占据与耦合准备](../reviews/evidence-0152-transition-tensor-preparation.md)已通过单阶路径验证。[D3 联合生成和 D4 逐类型收缩](#joint-generation-results)已完成定向回归。E.3 和 E.4 尚未实施。

**已完成的范围。** 2026-12-25 完成[无 Fortran 记录标记的二进制流和 TRN--ANG 的 C 读取验证](../implemented/design-0034-cache-restart-mcp-names.md#angular-streams)。[Plan 0036](../archive/plan-0036-shared-binary-stream-writer.md#L61) 接入公共缓冲写入器、暂存按对分列、单文件发布和消费端边界检查。[C 读者](../../test/angular_stream.c#L52) 已支持按文件目录解码版本 2，并对指定单电子夹具额外核对已知权重。**排序前的暂存已完成结构对照，排序后的按标签缓存仍待 F 阶段评估。** C 可解码、写入有缓冲及文件能发布，均不能证明布局适合当前访问模式。

**目标。** 消除链尾搜索和计数回读，同一初末态一次指定全部多极，每个需要生成的块对只遍历一轮本 rank 的 CSF 对，共享占据检查与耦合准备。按类型分写报告，独立恢复缓存分片。两种二进制数据各自做结构对照，分别决定是否更换布局，保留数值次序。

2027-01-02 在 `de98e4c` 工作树完成[第 7 节确认项的修复与回归](#review-after-d2-results)。[原审查记录](#review-after-d2)保留当时的复现条件。该次修复保留逐多极生成和收缩，作为本次改造的直接对照。

## 1. 范围、顺序与数值约束

覆盖 [transition 和 transition_phase](../../src/apps/transition/serial/transition_serial_driver.f90#L7)、[transition_mpi](../../src/apps/transition/mpi/rtransition_mpi_main.f90#L83) 及[共享驱动](../../src/apps/transition/common/transition_strengths.f90#L79)。遵循[母计划第 8.1 节](plan-0023-fortran-performance-portability-and-angular-io.md#storage-batches)。仅做单节点验收，真实计算、采样和作业提交分别另行授权。A–I 为本页内部编号。

| 实施顺序 | 交付和比较对象 |
| --- | --- |
| A0 → A1 → A2/A3 | 保存原版，单独复核现有数值问题，冻结性能改造用的基线及轨迹 |
| B → C1 → C2 → C3 | 固定最终格式，依次验证稳定排序、发射计数、有界暂存、暂存布局。清理无消费者的工作区单独对照 |
| D1 → E.1 → E.2 | 先建立算符与块目录，再在逐多极路径验收缓存身份、分片恢复、预算同步及发布顺序 |
| D2 → D3 → D4 | 单阶包装通过后再联合生成，逐类型收缩，仍用合并报告比较有效类型 |
| E.3 → E.4 → I1 | 分类型报告、本轮清单、下游读取与必做路径独立验收 |
| F、G、H → I2 → I3 | 从 I1 分别评估最终缓存结构、径向与混合复用、通信。复验保留的组合，最后进行[完整规模 E1 联合验收](#joint-e1) |

每次只改变一个因素，比较上一已验收版本和 A2。回到 A0 时单列经确认的数值修复。不可把去重、禁戒跳过、缓存身份变更或文件拆分算作排序加速。结构分析与同轨迹对照必做，候选格式和可选优化按证据决定。沿用 core 工具，参考双正交的[暂存](../../src/apps/biorthtransform/common/biorthogonal_staging.f90)和[稳定散布](../../src/apps/biorthtransform/common/sort_biorthogonal_mcp.f90#L50)，不引入跨应用依赖或通用稀疏存储库。

### 数值比较对象

[现行收缩](../../src/apps/transition/common/transition_csf_contraction.f90#L69)按能级对、升序积分标签和组内发射顺序计算。每项先算混合乘积 $u=c_i c_f$，再累加 $M_g\gets M_g+(R^g_p(\omega)t)u$。不合并同键项，不分段预求和，不改变乘法结合和累加顺序。

| 环节 | 保持的判断和验收量 |
| --- | --- |
| 张量内部 | D2 冻结时同壳 W 和转移 CG、CFP 使用历史阈值。此后 `edd24e5` 接入 [Final](../../src/lib/relatom_base/angular_screening.f90)，中间阈值为 0。[同壳](../../src/lib/spin_angular/one_electron_tensor_same_subshell.f90#L47)与[转移](../../src/lib/spin_angular/one_electron_tensor_between_subshells.f90#L58)沿用当前判断和相位。第 7 节未改张量约定 |
| 角数据 | [生成器](../../src/apps/transition/common/transition_angular_generation.f90#L26)先拒绝非有限值，再保留绝对值大于 `1e-10` 的有限系数，对角按轨道顺序发射多项，非对角至多一项 |
| 径向及收缩 | 轨道宇称检查后，[单粒子电、磁分支](../../src/apps/transition/common/single_particle_transition_element.f90#L48)各自要求角前因子绝对值大于 `1e-10`。收缩独立要求 $\lvert u\rvert>10^{-10}$。不能用径向或混合筛选裁剪角缓存 |
| 能级与频率 | 保持[配对、能隙符号、同态去重和零频跳过](../../src/apps/transition/common/transition_level_pairs.f90#L36)。$\omega=-(E_f-E_i)$，用带符号频率构造 Bessel 函数，按上、下态报告发射方向 |
| 振幅与报告 | 电跃迁分别累加 Coulomb、Babushkin，磁跃迁只累加主振幅。先归约带符号 $M_g$，再算[线强、gf 和跃迁率](../../src/apps/transition/common/radiative_line_strengths.f90#L36)。[phase 列](../../src/apps/transition/common/transition_line_report.f90#L17)取 $\sqrt{S_g}$，仅在 $M_g<0$ 时取负。分别检查原始振幅、矩阵元、零和负零 |
| 输出阈值 | [跃迁率](../../src/apps/transition/common/transition_output_cutoff.f90#L11)按原统计权重及单位换算，包含等值，电跃迁两规范都要通过。正式入口默认零，非零阈值使用[测试驱动](../../test/transition_rate_cutoff.f90)覆盖单边通过、上下及等值 |

MPI 按初态块内行循环分派。初末行号均从本块的 1 开始，允许矩形块、初态行号大于末态行号、换初态行后末态行号递减。同态两侧也使用各自的合并空间 CSF 位置。空 rank 保持相同集合通信顺序。

<a id="streams"></a>
## 2. 两种二进制数据的结构与成本

以下按一种算符、一个 rank、一个有序块对计数。$P$ 为非空 CSF 对数，$N$ 为有效贡献数，$K$ 为不同积分标签数，$n_p$ 为标签 $p$ 的组长，$Q$ 为通过能级筛选并进入收缩的能级对数。字节公式按 int32 行号与标签、binary64 权重推导，不含分配器、运行库缓冲和系统调用开销。原生成器不发射零标签，合成零标签夹具另报原始条目数和跳过数。

### 2.1 排序前私有流 · 按 CSF 对追加，按发射顺序回放

[生成器](../../src/apps/transition/common/transition_angular_generation.f90#L178)按块对初始化暂存，首次溢写时才开无名 scratch，每个非空对写 `i,f,n`、连续 `p[1:n]`、连续 `t[1:n]`。仅对内分列，跨对仍是变长序列，无文件头尾。排序只需要顺序回放，寿命到该块稳定散布结束。[现行暂存](../../src/apps/transition/common/transition_pair_staging.f90)按完整对排空，过大的单对直接写出，不添加批头。

- C1 [每对三次 append](https://github.com/YenochQin/relatom/blob/c14a4e8fd0483b5a6586a8fb9caa2283f3bacc1b/src/apps/transition/common/sort_transition_angular_coefficients.f90#L65)，[每对两次有效 read](https://github.com/YenochQin/relatom/blob/c14a4e8fd0483b5a6586a8fb9caa2283f3bacc1b/src/apps/transition/common/sort_transition_angular_coefficients.f90#L211) 分别取对头和载荷。原版[建树](https://github.com/YenochQin/relatom/blob/e5f3f1f0e0965ffe1c00d87f9bfc055781e4db38/src/apps/transition/common/sort_transition_angular_coefficients.f90#L65)与[逆置换填充](https://github.com/YenochQin/relatom/blob/e5f3f1f0e0965ffe1c00d87f9bfc055781e4db38/src/apps/transition/common/sort_transition_angular_coefficients.f90#L174)各扫一次非空块。B 保留两遍读取，空块跳过第二遍。C1 在发射时按实际写入的标签计数，已知对数后只回放一遍，空块不读。定位、EOF、缓冲刷出与系统调用分别计数。
- 文件长 $S=12P+12N$ B，B 的正常非空块写一次、读两次共 $3S$。C1 保持同样的文件，写一次、读一次共 $2S$。C2 全驻留时磁盘载荷为零。若落盘前缀为 D 字节，逻辑磁盘载荷为 $2D$，其余 $S-D$ 字节从内存回放。逻辑字节下降不能直接换算成墙钟收益。

| C 的候选结构 | 未计批头的载荷 | 使用条件与代价 |
| --- | ---: | --- |
| 按对保留变长记录，批内连续存对头、标签和权重 | $12P+12N$ | 复用行号，适合同一对发射多项。C2 保持完整记录边界，单对超限直接落盘 |
| 按贡献建立 `i,f,p,t` 四列批缓冲 | $20N$ | 单项转移多时省去对头计数，便于连续散布。多项重复行号，须按原序恢复对边界 |

两者之差为 $8N-12P$ B。$P>0$ 时，平均每对超过 1.5 项就会使四列载荷更大。单项对分别为 24 和 20 B，双项对分别为 36 和 40 B。另计批头、尾批、续段及对边界开销。实测记录每对项数分布、单项比例、批次数和序列化成本，优先选一种可维护的表示。仅凭理论交点不引入逐块多格式切换。

[C3 实测](../reviews/evidence-0147-transition-staging-layouts.md)中，Ni M1/E2 平均每对 1.316 项，四列累计载荷少 5.28%。默认 192 KiB 下两者均无溢写，四列没有稳定的端到端收益。部分溢写时四列回放较快，同一按对字节流改为分页回读也能获得该收益。保留完整对边界和现有读取路径。若代表性大块频繁溢写，先单独评估按对分页回读。

### 2.2 排序后角流 · 按积分标签归组，供能级对复用

[写者](../../src/apps/transition/common/sort_transition_angular_coefficients.f90#L162)按初态块外循环、末态块内循环顺序写出。每组先写 `p,n_p`，再逐项交错写 `i,f,t`。[读者](../../src/apps/transition/common/transition_angular_cache.f90#L295)按组数预留标签和偏移，逐组读取初末行号及权重。已有片命中前全量检查一次，收缩时每块载入一次，留在内存供 $Q$ 个能级对重复遍历。关保存且未命中时，[最终角流](../../src/apps/transition/common/transition_angular_cache.f90#L148)仍需供后续收缩读取，和上一节的排序暂存分开核算。

现行 [`TRN--ANG` 版本 2](../implemented/design-0034-cache-restart-mcp-names.md#angular-streams) 含 192 B 固定头、合并轨道表、两侧分块表和 16 B 尾。令 $O$ 为合并轨道数，$B_i,B_f$ 为初末块数。串行及 MPI 的块头均为 12 B，单片总量为

$$
S_{\rm cache}=208+16O+12(B_i+B_f)+\sum_b(12+8K_b+16N_b).
$$

空块仍写块头。现行组头与载荷交错，取得整块 $N$ 需逐组解析。写端每项三次标量追加。E.1 探测与消费共用 16 KiB 有界读页，按组解析，记录每块位置、K 和 N。贡献数组容量仍从 1 倍增并跨块保留。后续 F 可评估精确预分配、组目录、批量写入及驻留策略。

| F 的对照 | 目录与载荷 | 要回答的问题 |
| --- | --- | --- |
| F0 交错组 | 每组 8 B 头和 $16n_p$ B 载荷 | 固定 E 的身份与校验后，逐组扩容、解码和重复扫描各占多少 |
| F1 同布局批量读回 | 复用 E.1 已记录的块位置、K、N，精确预分配并对照读页大小 | 消除倍增复制后是否仍需更换文件结构 |
| F2 分列块 | 标签 int32、零基组起点 int64、连续的初行 int32、末行 int32、权重 binary64 三列 | 直接切片读写能否减少封装和解码成本，能否支持跨窗口的长组 |

F2 每块目录和数据为 $4K+8(K+1)+16N$ B，另计新块头、文件头尾及可选定位信息。相对交错组增加 $4K+8$ B 目录，**每项主体仍为 16 B**。分列的潜在收益来自连续访问、预分配和按范围读取。按能级对重放整块窗口可能把一次 $16N$ B 载荷读取放大到 $16NQ$ B，须计入重读、定位及校验。F2 的目录比较与 E.1 的身份变更分别记账。

### 2.3 是否值得压缩行号或省去最终私有流

同一标签内按原序稳定散布后，初态行号单调不减，末态行号只在同一初态行内有序。可把每个标签看作一个稀疏矩形矩阵。先统计每个标签实际出现的初态行数及每行项数。若给每个标签都分配覆盖所有初态行的稠密行指针，目录随标签数乘以行数增长，可能远大于有效载荷。

另一候选只存非空行。设 $H$ 为块内不同 `(标签,初态行)` 的数量，每行存 int32 初态行号和 int64 贡献结束偏移，各项仅存 int32 末态行号和 binary64 权重。沿用 F2 的组起点，行段不得跨组，在共同目录以外约需 $12H+12N$ B，另计定位行段的元数据。相对 $16N$ B，仅当 $N>3H$ 才有节省主体字节的可能。若每行只有一项，反而增至 24 B/项。不得假设上三角、交换初末态或丢弃对角项。

暂存与最终角流也有不同的省盘条件。前者只需容纳当前块的发射数据。后者在 D 的“先联合生成、后逐类型收缩”顺序下，首个块可能一直存活到最后一个类型的收缩。关闭保存时，只有在所有保留块、生成及收缩工作区的共存峰值可控时，才考虑让已排序数组直接转交读者。超出预算则按块写私有流，保持块序和单次生成。首次保存和热复用仍按持久协议独立核对。

## 3. 基线与局部改造

<a id="stage-a"></a>
### A · 冻结、数值复核与分段计时（必做）

- [x] **A0 替代基线。** `572a8c7` 干净导出，GNU 16.2.1，单电子混合宇称夹具和内置 Ni 多电子输入。串行、phase、MPI 1/2 rank 各 16 次独立冷启动，另有 6 次合并请求诊断。冻结源码、构建、布局、输入、旧版重复段、失败样本、两种流、查尾轨迹和振幅，见[证据 0141](../reviews/evidence-0141-transition-baseline-bessel.md)。
- **历史输入。** 本轮未找回[作业 130](../reviews/evidence-0095-zn-biorthogonal-cols.md#L41) 的 `plan23-2-zn67-as2-frozen-130.tar.gz`。若恢复该包，先核对 15 项清单、原始与变换文件、合并轨道顺序、双侧 wfn、mix、根号和相位，不传递双正交私有缓存。历史 38 条 Zn E1 保持未复验状态。
- [x] **A1 复核。** 238 次原版库调用、80 位十进制参考、整数溢出检查、首次磁调用调试与 E1 渐近区隔离对照。已复现下表问题。原始能隙的两条合成 E1 报告在零阶对照中不变，放大能隙后 C 规范出现变化，仅用于验证传播路径。
- [x] **A1 修复。** 零阶相位、末点、双阶乘、磁列和原点逐项改动并各自回归。[首差与传播结果](../reviews/evidence-0142-transition-bessel-a2.md)记录人工边界上 C/B 带符号矩阵元和跃迁率的变化，常规夹具各入口报告未变。
- [x] **A2 数值基线。** 原版 `572a8c7` 与 `1379f84` 加修复补丁分别保存。冻结两组常规输入的 64 次冷启动、6 次诊断，以及边界夹具、发射与排序序列、径向输入与结果、局部及归约后未舍入振幅、最终报告。后续同布局数值比较使用 [A2 归档](../reviews/evidence-0142-transition-bessel-a2.md)，A0 仅用于追溯。已有 38 条 Zn E1 只作历史参照。
- [x] **A3 性能基线。** [证据 0143](../reviews/evidence-0143-transition-a3-profile.md)记录正式程序、分段诊断、固定轨迹回放和独立资源采样。Ni M1/E2 串行首次保存中位墙钟 341.57 ms，主体中生成及暂存约占 57%，含两遍回读的排序约占 36%。五种缓存状态的 phase 和双秩 MPI 诊断结果与 A2 逐字节一致。原排序器未改，暂无优化收益结论。

| [Bessel 内核](../../src/apps/transition/common/transition_bessel_table.f90#L9)的 A0 问题 | A2 处理与后续回归约束 |
| --- | --- |
| [E1 渐近区零阶](../../src/apps/transition/common/transition_bessel_table.f90#L73)曾落入错误相位 | 用 `modulo` 选择相位，按 $j_0(x)=\sin(x)/x$ 核验正负参数、多点切换、仅末点切换和两规范输出 |
| [E9 的双阶乘](../../src/apps/transition/common/transition_bessel_table.f90#L42)超出 int32 | 以 int64 累乘 $21!!$ 后转 real64。核对 E8、E9、M9，保留高 J 合成谱线回归 |
| [末点切换](../../src/apps/transition/common/transition_bessel_table.f90#L49)曾漏写 | 全程级数标记移至末点后一位，渐近分支包含末点。检查不同预填和调用历史、积分终点及正负参数的奇偶性 |
| [磁多极](../../src/apps/transition/common/transition_bessel_table.f90#L32)曾打印和缩放未用列 | 构造、调试、光速修正统一使用有效列。电多极使用 $L-1,L,L+1$，磁多极仅用 $L$。测首次磁调用、交替及非默认光速 |
| [原点首行](../../src/apps/transition/common/transition_bessel_table.f90#L50)曾对所有阶数写 1 | 仅 $j_0(0)=1$，高阶取 0。径向积分仍在首点显式置零 |

#### A3 计量口径与后续同机对照

按 rank 和块对记录理论配对数、实际访问、各选择条件的排除数、已读轨道、占据拒绝、公共准备、同占据与转移候选数。逐类型记录张量调用、P、N、K、最长链、$\sum_p n_p^2$ 及实际查尾步数。[原链尾搜索](https://github.com/YenochQin/relatom/blob/e5f3f1f0e0965ffe1c00d87f9bfc055781e4db38/src/apps/transition/common/sort_transition_angular_coefficients.f90#L105)对非空组的指针前进次数应为 $\sum_p(n_p-1)(n_p-2)/2$，另计树查找。对同一轨迹分别回放排序前写读、排序、最终写读及收缩，按[两种流的字节公式](#streams)对账。

分开计时基组合并、输入及摘要校验、轨道重叠、配对筛选、张量、暂存、排序、缓存探测与发布、混合向量读入与分配、Bessel、单粒子矩阵元、混合收缩、通信和报告。记录每轮墙钟、中位数、离散度、最慢 rank、用户态及内核态 CPU 时间、逻辑字节、调用数、峰值内存和临时盘量。实际系统调用单独采样。固定机器、盘和工具链，旧新交替运行，计入共同启动开销。

后续对照应重测 A2，保持相同输入、绑核和缓存起点。分别报告首次保存、不保存、全命中、命中但关闭保存、只缺最后一个 rank 的 E2 分片。不得把单片重建时其他 rank 在计数归约中的等待重复计入通信改进收益。

<a id="stage-b"></a>
### B · 稳定计数排序（已完成）

- [x] [B 版排序器](https://github.com/YenochQin/relatom/blob/50c148abf65a37acdf4f1928d746943a99734f40/src/apps/transition/common/sort_transition_angular_coefficients.f90#L26)使用合并轨道对的紧凑二维表，两个 int64 分别保存游标和组末偏移。首遍计数，按标签升序做前缀，第二遍按发射顺序稳定散布。检查每组终点和总数，保留原生成器、交错组格式和空块编码。
- [x] 校验基数、标签、[初末态方向映射和共同径向终点](../../src/apps/transition/common/map_merged_orbitals.f90#L39)。零标签跳过并计数，保留零权重与符号位。通过[排序边界夹具](../../test/transition_sort.f90)、三种入口及 MPI 单、双秩的 A2 复验。
- [x] 全表、命中跨度和紧凑表固定轨迹对照见[证据 0144](../reviews/evidence-0144-transition-stable-sort.md)。原树、链表、逆置换及相关扩容过程已移除。清理无消费者的六个矩阵元数组和两列轨道索引，[按 K 复用标签与 K+1 个偏移](../../src/apps/transition/common/transition_matrix_workspace.f90#L32)。单列清理前后峰值，核对 [CMake](../../src/apps/transition/common/CMakeLists.txt) 与[旧 Make 安装规则](../../src/apps/transition/common/legacy-transition.mk)。
- [x] 同机重测 A2 与 B，Ni 串行首次保存含读排序 121.48 → 58.59 ms，墙钟 340.91 → 280.51 ms。后续 C 应以 B 为直接对照，并继续与 A2 核对数值。上述结果只适用于已测算例。

<a id="stage-c1"></a>
### C · 生成时计数、有界暂存与统一内存预算（必做）

- [x] **C1** [发射时计数](../../src/apps/transition/common/transition_angular_generation.f90#L26)，沿用 B 的组前缀和与[单遍稳定散布](../../src/apps/transition/common/sort_transition_angular_coefficients.f90#L110)。检查暂存长度、对数、零标签、有效项总数和组末游标。Ni 原始对流的逻辑回读量从 5,522,232 B 降至 2,761,116 B，见[A2 逐位复核及 B 配对计时](../reviews/evidence-0145-transition-emission-counts.md)。C2 以 C1 为直接对照。

<a id="stage-c2"></a>

- [x] **C2** [有界按对暂存](../../src/apps/transition/README.md#pair-staging)默认 192 KiB/进程，保留完整对头、标签和权重。只在首次溢写时创建私有 scratch，先回放已落盘前缀，再回放内存尾批。核对 P、N、零标签、两段边界、精确长度和组末游标。[证据 0146](../reviews/evidence-0146-transition-pair-staging.md)记录 A2 逐位复核和 C1 配对计时。

<a id="stage-c3"></a>

- [x] **C3** 固定 A2 发射轨迹，在相同字节预算下对照按对和逐贡献四列布局。覆盖全驻留、部分及全部溢写、容量 1、恰好满批、多一项、末批不足、单对跨三批、矩形块与空 rank。独立解码私有流，逐对恢复边界、行号、标签和系数位。[证据 0147](../reviews/evidence-0147-transition-staging-layouts.md)记录批头、载荷、逻辑拷贝、回放、临时盘量与 C2 配对计时。保留 C2 单一布局和默认容量，试验版仅归档。

#### 容量和授权边界

[Plan 0024](plan-0024-adaptive-memory-management.md#L6) 的分阶段授权仍待实施。沿用[现行规则和 50% 预留](../implemented/design-0048-adaptive-memory-management.md#L91)。工作集报告按常驻量加生成、排序、收缩额外存活量的最大值，另列基组合并时输入池和合并池的共存峰值。共享池按节点只计一次。申请时只计已承诺但采样尚未反映的量和到下一安全释放点的新增峰值，避免重复扣减已计费的常驻基组和轨道。

| 阶段 | 同时驻留的额外数据 | 控制方式 |
| --- | --- | --- |
| 生成 | 所有待生成类型的计数表、批缓冲及当前 CSF 对工作区 | 共享总预算，内存紧张时按原序排空至私有 scratch |
| 排序 | 未释放的各类型缓冲、前缀、游标和当前类型的整块输出 | 逐类型复用一套排序工作区，必要时先排空缓冲 |
| 收缩 | 两侧混合向量、径向工作区、角数据和可选驻留副本 | 逐类型复用读取与径向工作区，F、G 的新增驻留量纳入同一预算 |

- [ ] 写者缓冲、未释放的读数组、新旧扩容副本与临时解码区按实际寿命计费。公共流[每个写者默认 1 MiB](../../src/lib/core/binary_stream_output.f90#L29)，若 18 类各开最终和暂存写者，缓冲上限示例为 36 MiB/rank。仅为待生成类型保留写者，按块对允许集合惰性分配计数表及暂存。登记文件句柄、每 rank 私有量、节点共享量、最慢 rank 和实测峰值。
- [ ] 配对数、标签乘积、容量、前缀、字节、文件位置及混合向量的[分配乘积](../../src/apps/transition/common/read_transition_mixing_coefficients.f90#L72)和[能级下标](../../src/apps/transition/common/transition_csf_contraction.f90#L85)从运算前提升至 int64，检查加乘溢出及窄化。旧格式的组长、读端累计偏移及数组容量分别预检。[从 1 倍增](../../src/apps/transition/common/resize_transition_integral_arrays.f90#L39)在 int32 下会拒绝 $2^{30}+1$ 项，改用受检需求容量或明确拒绝。维数不符不得依赖收缩中的 `cycle` 静默漏项。
- [ ] 批缓冲只限制暂存。稳定散布仍需当前类型整块输出，至少 $16N$ B 加标签和索引，一亿项仅主体约 1.49 GiB。排空后仍放不下最小工作区或整块输出时，报告 rank、块对、类型、所需和可用字节，按 E.2 协调退出。F 的读窗口只缓解收缩驻留。仅当实测排序工作集超限时再评估保序外排或分段散布，禁止以重新遍历 CSF 对或变更求和次序规避。

## 4. 联合生成和分片管理

### D · 一次遍历生成全部多极角系数（必做）

以 C 的逐多极冷启动为对照。先完成 D1，再在逐类型路径通过 E.1、E.2，之后实施 D2–D4。L 表示张量阶数，K 表示不同积分标签数。

<a id="stage-d1"></a>
#### D1 · 多极描述、请求去重与块级预判（已完成）

- [x] [串行](../../src/apps/transition/serial/read_multipole_options.f90)和 [MPI](../../src/apps/transition/mpi/read_multipole_options.f90)共用[多极解析](../../src/apps/transition/common/transition_multipoles.f90#L17)。D1 原交互输入在 `21573c3` 切换为 [TOML 数组](../../rust/src/application_config.rs#L524)。只接受 E/M 加单个 1–9 数字，按首次出现顺序去重。M1、E2 的异 J 限制分别取自配置。MPI 由 rank 0 广播代码和选项。内部解析仍接受空格、逗号和分号，非法记录返回零项并清空所有代码。
- [x] 算符描述存 L、电磁类型、宇称、带符号代码、异 J 选项和名称。按去重顺序关联[运行状态](../../src/apps/transition/common/transition_basis_blocks.f90#L33)，区分选择结果、块对允许表、本地命中、句柄、计数与缓存路径。D1 当时保留合并 CSV 和块头请求数。E.1 已移除块头请求数。
- [x] 在打开角缓存和 CSV 前[一次打开两侧混合文件](../../src/apps/transition/common/transition_strengths.f90#L79)。[逐侧检查](../../src/apps/transition/common/transition_basis_blocks.f90#L60)摘要、电子数、原轨道数、块数、分区及每条合并 CSF 的对称性。使用 [next_mixing_block](../../src/lib/core/mixing_file_format.f90#L433) 取块号、$2J+1$、宇称、CSF 和能级数。块内 1 至 CSF 数对应合并空间的闭区间，末态偏移为初态 CSF 总数。
- [x] 保持[基组加载](../../src/apps/transition/mpi/load_final_transition_basis.f90#L32)取得的分块，两侧各限 10 块，[公共表](../../src/lib/relatom_base/csf_basis_blocks.f90#L5)容量 20。拒绝零 CSF 或零能级。预检只读目录，逐多极复位位置游标，同态共享单元并保持独立游标。
- [x] [允许表](../../src/apps/transition/common/transition_basis_blocks.f90#L108)先判断总 J 三角条件及宇称积，再检查本类型异 J 选项。电多极宇称为 $(-1)^L$，磁多极为 $(-1)^{L+1}$。目录冲突即报错。逐多极路径中禁戒块不进入张量循环，仍写空块并保留读序。能隙、同态去重及阈值沿用原规则。
- [x] [探测缓存前核对各 rank 的选择结果](../../src/apps/transition/mpi/transition_collectives.f90#L23)。按下表正常跳过的类型仅在串行或 rank 0 报告一次初末态、类型和原因，不触碰该类型缓存，不进入收缩或逐类型归约。全部跳过时不打开 CSV，关闭混合单元后返回原入口释放共享池和读锁并完成 MPI 收尾。[证据 0149](../reviews/evidence-0149-transition-operator-directory.md)记录 A2 逐位验证、边界和 C3 配对计时。

| 判定 | 处理 | 本次 CSV |
| --- | --- | --- |
| 所有能级对都被宇称或 J 三角条件排除 | 报告选择定则禁戒 | 无 |
| 存在允许对，但用户异 J 限制排除全部 | 报告选项筛空，区别于物理禁戒 | 无 |
| 仅部分块禁戒或某 rank 没有行 | 全局保留，空块写空目录，空 rank 参与通信 | 正常写出 |
| 有允许对，但同态去重或零能隙使可报告对为空 | 保留原能级筛选，不把零频送入径向计算 | 仅表头 |
| 角系数或总振幅为零 | 仍按[原有包含等值的跃迁率阈值](../../src/apps/transition/common/transition_output_cutoff.f90#L24)判断 | 按规则写行或仅表头 |
| 全部谱线低于输出阈值 | 正常结束 | 仅表头 |

以上正常跳过规则只适用于合法请求。非法输入按原输入流程处理，真实读写错误按 E 处理。

<a id="stage-d2"></a>
#### D2 · 公共占据与耦合准备（已完成）

- [x] [单电子检查](../../src/lib/core/one_electron_csf_filter.f90#L19)在每个访问的轨道同时保存两侧占据。单壳差绝对值超过 1 或发现第三个差异壳时立即返回。只接受无差异或恰好一处 +1 和一处 −1。等占据但耦合不同的 CSF 仍求值。
- [x] [公共成对查询](../../src/lib/core/csf_quantum_queries.f90#L49)统一串行和 MPI 共享描述符读取。[量子数准备](../../src/lib/core/csf_pair_quantum_numbers.f90#L42)复用已读占据，按轨道顺序形成活跃链和转移位置。仅一侧满壳保留在活跃链。等占据求值用已有占据分类，不再通过分类函数重读。
- [x] [单阶和多阶入口](../../src/lib/spin_angular/one_electron_tensor_coefficients.f90#L25)共用求值过程，保留零算符宇称语义。多阶入口在首个通过总 J 和宇称选择的阶数处准备一次，各阶独立做子壳三角、重耦合和相位处理。[D2 跃迁生成器](https://github.com/YenochQin/relatom/blob/13c0bb212f42bbfdec9fb4df67fabf9948930470/src/apps/transition/common/transition_angular_generation.f90#L172)当时逐多极调用单阶接口，保留发射阈值及原序。
- [x] [闭壳插入与恢复](../../src/lib/spin_angular/one_electron_tensor_coefficients.f90#L117)仅移动必要区间。[同壳路径](../../src/lib/spin_angular/one_electron_tensor_same_subshell.f90#L33)仍比较全局 CSF 编号。覆盖空链、单壳、首中尾插入、三角及重耦合拒绝、零值、反序重复请求与工作区恢复，见[成对测试](../../test/tensor_pair.f90)和[单壳测试](../../test/single_subshell_tensor.f90)。
- [x] 保留[通用量子数准备入口](../../src/lib/core/csf_pair_quantum_numbers.f90#L13)，双电子转移不走单电子拒绝规则。复核 [gj](../../src/apps/gj/serial/compute_gj_only.f90#L86)、[gj MPI](../../src/apps/gj/mpi/compute_gj_only_mpi.f90#L90)、[hyperfine](../../src/apps/hyperfine/serial/calculate_hyperfine_matrix_elements.f90#L141)、[hyperfine MPI](../../src/apps/hyperfine/mpi/calculate_hyperfine_matrix_elements_mpi.f90#L211) 及 spin-angular 的单、双电子系数。
- [x] [证据 0152](../reviews/evidence-0152-transition-tensor-preparation.md)记录 A2 数值、E.2 配对计时和独立多阶对照。Ni M1/E2 串行占据读取减少 21.57%，首次保存中位墙钟下降 16.71%。当时逐多极路径的张量调用和耦合准备次数不变。

#### D3 · 单次遍历与多阶联合生成（已完成）

[生成器](../../src/apps/transition/common/transition_angular_generation.f90#L147)使用 D1 已逐行校验的块目录。在本 rank 缺片集合内筛选允许类型。没有本地行或禁戒时直接写空块，明确清空探测失败可能留下的部分目录。其余类型使用[已预选的多阶入口](../../src/lib/spin_angular/one_electron_tensor_coefficients.f90#L55)，只在占据通过后初始化结果列，沿用 D2 的子壳和重耦合内核。通用接口继续检查总 J、宇称与零宇称通配符。

```text
每个初末块对
    取块对允许类型与本 rank 待生成类型的交集
    对禁戒但须写目录的类型记录空块
    若交集非空，按原顺序遍历本 rank 的 CSF 对一次
        读取占据并检查单电子转移条件，不通过则提前退出本对
        准备一次公共耦合信息
        对各允许阶数分别求值并发射
            L=1 → E1 或 M1
            L=2 → E2 或 M2
            L=3 → E3 或 M3
            更高阶沿用相同规则
    按类型稳定排序并写出本块，释放本块工作区
```

- [x] 各类型独立计数和暂存，保持原 rank 行分派、末态遍历顺序和同键发射次序。按 C 的总预算排空缓冲，禁止按多极分批重新扫描 CSF 对。全命中时跳过生成。局部命中与未命中可并存，有效文件不改写。
- [x] 小夹具以 rank、初末块号及两侧局部 CSF 行号为键，和独立枚举的预期访问集合逐对比较。应遍历的对每对恰好一次，整块跳过的对零次。记录已读轨道、单电子检查及耦合准备次数，拒绝对不得准备耦合，通过者恰好准备一次。逐对核对允许类型、实际求值类型和发射序列，区分求值后为零与漏算。每个允许阶数只进入一次，允许对角多项发射。
- [x] 生产规模只保留汇总。实际遍历和公共准备按块对、rank 各计一次，逐类型另报张量调用、发射量和排序时间。若无效配对仍主导，再独立评估占据候选索引，计入构建成本并核对完整非零序列。
- [x] 逐块记录实际可联合的类型数及候选集合重叠。固定宇称积时同一 L 至多允许 E、M 中的一种。公共检查和准备按候选并集计费，各阶独立求值成本保留。分别测逐阶总成本、联合分派开销与净收益，不能按请求数推算加速倍数。

#### D4 · 逐类型切换算符与收缩（已完成）

- [x] 将[角数据制备](../../src/apps/transition/common/transition_strengths.f90#L117)移出收缩循环。按全局有效列表依次绑定该类型的角数据、阶数、宇称、电磁类型和异 J 选项。角数据按目录绝对位置读取，宇称和异 J 限制由允许表绑定。径向及报告过程沿用[D1 的逐类型绑定](../../src/apps/transition/common/transition_strengths.f90#L122)，不能依赖联合生成结束时的残留状态，缓存命中也执行同一步骤。
- [x] 每个类型复位初末混合文件游标及角数据读位置，同态保留同一文件上的独立游标。保持原能级顺序、能隙符号和去重规则。核对 [Bessel 阶次](../../src/apps/transition/common/transition_bessel_table.f90#L41)、径向矩阵元、局部振幅、归约后振幅、[辐射参数](../../src/apps/transition/common/radiative_line_strengths.f90#L36)及 CSV 类型标签。用反序、同阶电磁交替和部分命中验证状态切换。

<a id="joint-generation-results"></a>
#### D3–D4 联合回归（2027-01-02）

直接对照为第 7 节修复后的 `13c0bb2`。候选版在该提交的独立导出上仅叠加本次 D3、D4 和配套 E.2 改动。两阶段接通后才开始测试。复用上一轮同配置的 Rust 读者归档。对照版沿用第 7 节构建，跃迁、单电子张量和读者源码与该提交一致。此前工作树另有未进入跃迁求值的稀疏 Hamiltonian 存储改动。以下数据不外推到完整规模或其他编译器。

**遍历与预算。** [联合预算](../../src/apps/transition/common/transition_coordination.f90#L102)每进程按缺片数量预留最终写缓冲，按单块最大并存类型数计入直写缓冲、计数表和张量列，排序只预留一个类型的整块散布。每块均分获批的总暂存槽，余数按请求顺序分配，槽数可为零。单次生成请求使用代码 0。全命中 rank 参与零请求，空 rank 只需生成空片。第 3 节完整寿命计费、超大偏移及外排问题仍独立保留。

- [混合宇称夹具](../../test/test_transition_joint.py)采用三个单 CSF 块，分别为奇 3/2、偶 3/2、偶 5/2。六种 E/M 请求在九个块对上各允许三种。独立临时探针按 CSF 编号核对占据检查、耦合准备和实际逐阶调用。D2 的 27 次访问与准备各降到 9 次，成对轨道读取从 81 降至 27，逐阶求值仍为 27 次。双秩时 rank 1 访问零次。串行全命中零访问，仅缺 E1 和 E3 时恰好访问四个异宇称块对，各准备一次、求值两次。正序、反序、重复请求、强制落盘、容量 1 和关闭保存均与独立单阶报告核对。
- [Ni 同态夹具](../../test/test_transition_cache.py)请求 M1、E2、M3。25 个块对中 8 个仅需一种，5 个需两种，9 个需三种，3 个跳过。CSF 对访问 2,452,441 → 1,038,055，公共准备 496,649 → 208,407，成对轨道查询 31,149,862 → 13,166,184。M1、E2、M3 分别求值 129,047、177,677、189,925 次，发射 41,522、89,242、101,360 项。双秩访问数分别为 519,902 和 518,153。拒绝对仍多，占据候选索引留待独立评估。
- [诊断版](../../src/diagnostics/apps/transition/common/transition_group_output.f90)设置 `RELATOM_TRANSITION_WORK=1` 后报告各 rank 的块级访问、准备、类型数及逐类型求值、发射和排序写出计时。生产版检查遍历和项数边界，不输出逐对轨迹。按 [Ni 失败用例](../../test/test_transition_cache.py)先生成可成功封存的 E8，再让 E2 超出写入限额。串行及双秩失败均保留旧片、旧 CSV 和无关文件，重跑恢复。

**数值。** 在 Audit 下对六类型混合宇称、Ni M1/E2/M3 和 Ni E2/M1 反序三组请求，分别用串行、phase、MPI 单秩和双秩比较，共 12 组同布局对照。临时探针按类型保留原始发射次序，核对块号、行号、标签和权重位。Bessel 有效列、带符号频率、单粒子矩阵元、归约前后未舍入振幅、角缓存及合并 CSV 均逐字节一致。另有异态双正交、部分命中、空 rank、异 J 限制和禁戒回归。未复验历史 A2 全轨迹，当前 Final 张量约定与 A2 不同。

**性能。** GNU 16.2.1 Audit，单节点，单线程，串行固定同一逻辑核。每配置先预热一对，再交替运行，串行 12 对、MPI 双秩 6 对。首次保存指每次移除测试副本的角缓存，保留系统文件缓存。墙钟包含进程启动、读取和输出，每次检查结果文件。另用临时计时副本对 Ni 三类型做 8 对测量，D2 遍历及发射合计中位 331.26 ms，联合循环 227.30 ms。块级筛选与工作区初始化中位合计 0.022 ms，逐对分派包含在联合循环内。

| 请求与缓存状态 | D2 中位 ms | D3–D4 中位 ms | 配对中候选版更快 |
| --- | ---: | ---: | ---: |
| Ni M1/E2/M3 首次保存 | 364.59 | 272.77 | 12/12 |
| Ni M1/E2 首次保存 | 259.96 | 210.18 | 12/12 |
| Ni E2 首次保存 | 143.18 | 128.41 | 12/12 |
| Ni M1/E2/M3 关闭保存且未命中 | 362.68 | 271.63 | 12/12 |
| Ni M1/E2/M3 全命中 | 23.62 | 24.02 | 7/12 |
| 小夹具 E1 首次保存 | 4.130 | 4.136 | 7/12 |
| 双秩 Ni M1/E2/M3 首次保存 | 1,919.70 | 1,896.15 | 4/6 |
| 双秩 Ni M1/E2 首次保存 | 1,962.38 | 1,936.07 | 4/6 |

初版联合循环仍逐对做总 J 与宇称检查，Ni 单 E2 曾从 141.64 ms 增至 145.26 ms。最终入口使用逐行验证后的选择表，跳过无效对结果列初始化，并重跑回归。五次单独采样的 Ni 三类型串行首次保存峰值 RSS 中位为 18,580 → 20,216 KiB。全命中、小夹具 E1 与双秩耗时范围有重叠，未证实稳定加速。资源采样和其他本机活动可能影响计时。

**范围。** GNU Fortran / MPI 16.2.1 的 F2018 Check 和 Audit 各通过 52 项非 MPI 与 10 项 MPI 定向 CTest，共 62/62。含 [预选与通用张量对照](../../test/tensor_pair.f90)、[预算边界](../../test/transition_boundaries.f90)、缓存、故障恢复、普通和相位跃迁、多电子、双电子与超精细回归。两套构建分别核对必测清单及编译选项，每套 15 个相关编译单元追加 `-Werror` 通过。没有进行全仓严格认证、E.3 分文件报告或 I3 完整规模 Zn 联合验收。

### E · 缓存、通信和报告（必做）

<a id="stage-e1"></a>
#### E.1 · 单类型身份与消费前检查（已完成）

保留默认保存与显式关闭选项，沿用[有序状态对路径](../implemented/design-0034-cache-restart-mcp-names.md#angular-streams)、初态名字节数前缀、E/M 阶数和 MPI 私有目录。跨请求复用属于可靠性验收，不设加速目标。

- [x] [版本 2 身份](../../src/apps/transition/common/transition_angular_cache.f90#L26)包含有序基组摘要、单个算符、该类型异 J 选项、进程布局、轨道标签基数、合并轨道映射、初末分块、发射和张量阈值及张量约定版本。区分串行与 MPI 单秩。旧片不能证明兼容时按保存选项重建，保留原交错组载荷。
- [x] 块头只写初末块号和组数。请求数量、次序、其他选项及本地待生成集合均不参与身份。没有根据能隙、混合向量、径向参数或报告阈值裁剪角数据。
- [x] [完整探测](../../src/apps/transition/common/transition_angular_cache.f90#L189)和[收缩读块](../../src/apps/transition/common/transition_angular_cache.f90#L239)共用受检解析器，检查两侧维数、块序、禁止块、标签顺序和方向映射、组长与累计偏移、行对原序、MPI 行归属、有限性、精确终点和尾标。探测不分配整块贡献数组。结构损坏按片重建，访问与资源错误独立报告。
- [x] [证据 0150](../reviews/evidence-0150-transition-cache-identity.md)列出探测读量、耗时及有限权重改位反例。合法位模式仍可能通过结构检查，不增加全片摘要扫描。
- [x] 冻结 D1 字段偏移、空块、尾部和旧读者结果。更新[小端协议说明](../implemented/design-0034-cache-restart-mcp-names.md#angular-streams)和[独立 C 读者](../../test/angular_stream.c)。[单片故障测试](../../test/test_transition_cache.py)覆盖请求组合、不同保存模式、身份变化、缺片、中间块、非有限值、错序、MPI 分派和尾部损坏。E.1 保留逐多极生成，后续 E.2 调整了发布时机。

<a id="stage-e2"></a>
#### E.2 · MPI 与分片发布顺序（已扩展到联合生成）

[证据 0151](../reviews/evidence-0151-transition-shard-publication.md)记录版本、故障注入、A2 验证及 E.1 同机计时。原 D1 路径按单个多极准备、发布和收缩。D3–D4 使用以下顺序。

1. 全体校验输入与有效列表。每个 rank 在本地探测全部有效类型的片。在[公共同步点](../../src/apps/transition/common/transition_angular_generation.f90#L101)确认探测状态，协调本轮生成与排序预算。全命中者不请求生成工作区，仍参与调用。块内与各 rank 不等长的生成循环不调用[集合预算协调器](../../src/lib/mpi/mpi_memory_budget.f90#L33)。
2. 各 rank 按块联合生成缺失片。[封存并取得读取句柄](../../src/lib/core/binary_stream_output.f90#L596)时，持久文件先关闭写者并核对长度，再打开暂存文件，无名流刷新后转交。所有 rank 确认全部读取句柄就绪，再按全局有效顺序逐类型[归约计数并发布](../../src/apps/transition/common/transition_angular_generation.f90#L107)。命中者贡献零重建数，空片新建仍计一次。
3. 只有需保存的新片执行发布。全体确认所有类型发布结果后，[按实际块目录协调收缩预算](../../src/apps/transition/common/transition_strengths.f90#L127)并使用原句柄，禁止按目标路径重新打开。已完整发布的独立片可重跑复用。空 rank 按同一能级对顺序归约带符号振幅，无贡献时传零。
4. 串行或根进程暂存本轮合并 CSV，全体完成收缩并检查输入关闭状态后，[封存并发布单份报告](../../src/apps/transition/common/transition_line_report.f90#L63)，所有 rank 确认结果。全部跳过时沿用 D1 的无报告路径，正常[释放共享池、MPI 与读锁](../../src/apps/transition/mpi/rtransition_mpi_main.f90#L90)。

- [x] [安全汇合的失败](../../src/apps/transition/common/transition_coordination.f90#L42)统一清理后终止。无法安全汇合的错误走[已注册的 MPI 文件中止路径](../../src/lib/mpi/mpi_runtime.f90#L46)或中止回调。核查输入、径向文件、mix 分配、分块、目录创建、合并 CSV 和相关集合操作。验证写者限额、模拟盘满、分配和关闭失败、短文件、发布失败、目标受阻、单秩中断与重跑。只清理能确认所有权的私有文件。
- [x] [统一检查点](../../src/apps/transition/common/transition_coordination.f90#L56)在可汇合失败时关闭全部读者并撤销仍由本轮拥有的暂存文件。E.3 的分类型 CSV、本轮清单与多文件恢复规则另行实施。

#### E.3 · 分类型 CSV 与本轮结果清单

- [ ] 将[当前合并报告](../../src/apps/transition/common/transition_line_report.f90#L38)改为逐类型写出。拟用大写多极标识，单项请求同样带类型。一次请求 E1、M2、E3 时，普通串行和 MPI 的 CI 结果如下。

```text
even.odd.ci.transition.E1.csv
even.odd.ci.transition.M2.csv
even.odd.ci.transition.E3.csv
```

- [ ] MCDHF 使用 `.mcdhf.`，相位入口使用如 `even.odd.ci.transition.E1.phase.csv`。同一类型的两个电规范仍在同一行，磁跃迁只填 B 列。保留原 18 列或相位版 20 列、`transition_type`、发射方向和类型内行序。全局禁戒类型只报告，不生成空 CSV。有允许的能级对但无谱线通过输出阈值时仍写表头。按 D1 去重，每种类型只发布一次，每条通过筛选的谱线只写一次。
- [ ] 同步更新[路径构造及长文件名处理](../../src/lib/core/calculation_state_files.f90#L174)、[启动提示](../../src/apps/transition/serial/transition_serial_driver.f90#L54)、三个入口说明、测试和依赖合并文件名的读取流程。默认只生成分类型报告，不删除历史合并文件及未请求类型的文件。按本次请求列表列出实际输出路径、谱线行数和跳过原因。读取端按本次发布的路径读取，避免混入历史合并文件或上次运行的分类型结果。
- [ ] [路径分流](../../src/lib/core/calculation_state_files.f90#L145)目前只看最终文件名的 255 B 限制。[公共二进制暂存](../../src/lib/core/binary_stream_publish.f90#L99)还会追加 PID 和随机后缀。缓存、CSV 与清单均检查最终和临时路径，优先同目录短临时名。覆盖临界长度和 `state-pairs/` 子目录。
- [ ] 按有序状态对、混合来源和普通/phase 分别发布清单。记录版本、本轮标识、请求顺序、有效类型、跳过原因、每份 CSV 的相对路径、谱线行数和文件摘要。全部跳过时发布零输出清单，不创建角缓存或 CSV。旧 CSV 保持原样。
- [ ] 串行进程或 MPI 根进程先写同目录临时文件，所有类型计算和关闭成功后才开始替换。相同输出集的发布互斥，先标记发布进行中，逐文件替换，最后原子替换完成清单并解除标记。计算中断保留原结果。发布中断列出已替换及未完成文件，读者遇到进行中、清单变化或摘要不符时拒绝混用，不回退到旧报告。重跑在取得发布权后恢复。分别验证中断和并发读取，不宣称多文件原子更新。

#### E.4 · 结果发现、收集与物理量汇总

- [ ] 当前 Workflows 的 `pyscript/read_transition_data.py` 在目录模式下按状态对只选一份报告，`relatom_script_generator/collect_results.py` 只收既有后缀。Kit 的 `TransitionLoader` 负责传统文本。按所属仓库更新实际消费者和测试，保持显式单文件输入、历史合并报告及 LSJ 读取，避免复制 CSV 发现逻辑。
- [ ] 目录模式优先使用完整清单，校验路径范围、类型、列数、行数、摘要与重复项。普通与 phase 只选一种完整表示。无新协议痕迹时才走旧发现逻辑。收集时连同清单保留相对路径和长名目录。覆盖缩小请求、零输出、仅表头、旧报告共存和发布中断。
- [ ] 对照旧版相同有效类型集合，按原下游规则取电跃迁 C 列，磁跃迁取新 CSV 的 B 列并兼容旧文本 C 列。分别核对逐条率、上能级总率 $A_u=\sum_l A_{ul}$、分支比 $A_{ul}/A_u$ 和寿命 $1/A_u$，检查零总率和缺失值处理，防止漏读或两种表示重复计入。

## 5. 独立优化试验

### F · 最终角流的目录、载荷和读取窗口

- [ ] **F0/F1** 在 I1 后固定 E.1 身份协议、排序结果及收缩顺序。按第 2.2 节回放相同块，比较原交错组、利用校验目录精确分配、批量解交错，分开统计校验、定位、扩容、复制、写出和读取。新生成片直接保留生成时的块位置与计数，避免为分配再扫一遍。
- [ ] **F2** 若 F1 后仍受缓存读写或整块读取内存限制，单独验证分列块。块头含初末块号、两侧维数、K、N。标签严格升序，K+1 个零基起点从 0 到 N，非空组严格递增，空块只有一个 0。N、偏移和文件位置用 int64，磁盘零基转 Fortran `pos` 前检查加一。固定顺序消费时可按块长推导下一块位置，仅在确需跳读时另评估持久块索引。同步切换写者、读者、探测器和 C 夹具，布局不符则重建。
- [ ] **窗口** 先按整块读取核对 F2 解码，再在选定布局对比小块驻留和大块按贡献区间读取。跨窗口保留当前能级对、频率、标签和径向矩阵元，逐项延续振幅。测容量 1、跨组、跨段、长组和末窗。按 Q 分布报告实际读取放大、定位、最慢 rank、峰值内存与冷、热总耗时。无可重复收益且未改善容量可行性时保留较简单的已验收方案。
- [ ] **暂缓项** A3 沿用[已统计的 H](../reviews/evidence-0142-transition-bessel-a2.md)并记录现行逐类型的逻辑峰值。D 完成后另核对联合生成时的已排序块并存量。只有扣除目录及定位成本后行号压缩仍有空间收益，且容量或带宽确实受限时，才单独测试非空行表示。只有关闭保存的最终私有流读写占时显著且预算允许时，才评估直接转交。分别检查解码还原、窗口从行中间开始、混合驻留与溢写、每组顺序和未舍入振幅。

### G · 径向计算与混合向量复用（按实测决定）

- [ ] [当前收缩](../../src/apps/transition/common/transition_csf_contraction.f90#L79)先求单粒子矩阵元，再筛混合乘积。统计每个能级对通过宇称筛选的组数、实际贡献组数和整组无有效乘积的径向调用数。若无效调用耗时显著且可重复，试验首次通过乘积筛选时才计算一次[径向矩阵元](../../src/apps/transition/common/single_particle_transition_element.f90)，不跨频率复用。核对 Bessel 输入、调试输出与逐项振幅。
- [ ] 单独统计[静态角前因子](../../src/apps/transition/common/single_particle_transition_element.f90#L58)与[相对论 3-j](../../src/lib/core/relativistic_three_j.f90#L9)重复求值。若占时显著，按算符和实际标签复用解码、侧向映射、宇称、有效终点及角因子。轨道、算符或相关设置变化时失效。Bessel 和频率相关积分仍按能级对计算。
- [ ] 仅在径向乘积构造重复且与预算相容时，评估高复用标签的 $P_a Q_b\pm Q_a P_b$ 和 $P_aP_b+(c/c_0)^2Q_aQ_b$。固定轨道、网格、光速和原运算次序。三列 binary64 在 590 点需 14,160 B/轨道对，1 万对约 135 MiB/rank，不默认全量缓存。
- [ ] [共享驱动](../../src/apps/transition/common/transition_strengths.f90#L120)每个初态块重置末态游标，每个有效多极重置初态游标，两侧混合单元在 D1 中已改为复用。统计重复读取字节和分配次数。若耗时可重复且内存允许，单独试验末态块复用，保留[同态双游标](../../src/apps/transition/common/read_transition_mixing_coefficients.f90#L24)语义和根顺序。

### H · MPI 振幅归约（独立试验）

- [ ] H0 冻结[每个能级对两次 Allreduce](../../src/apps/transition/mpi/transition_collectives.f90#L47)。H1 试验电跃迁一次归约两个 real64，磁跃迁一次归约一个。当前[仅根进程形成辐射参数](../../src/apps/transition/common/transition_level_pairs.f90#L47)，H2 单独对比同长度 Reduce，明确根与非根的诊断语义。仍有通信瓶颈时才试 H3 同序批量归约多个能级对，计入缓冲和尾批，所有 rank 使用相同批边界。
- [ ] 角系数计数归约保持独立。比较调用数、等待、负载偏差和墙钟。消息长度及集合算法可能改变归约顺序，先查局部振幅位，再查归约首差、绝对差、相对差及 ULP。单列近零、变号、阈值跨越及行集合变化，无法解释时回退。

<a id="joint-e1"></a>
## 6. 阶段 I · 独立验收与完整规模 E1 联合验收（必做）

### I1 · 必做路径独立验收

- [ ] 完成下列回归和 A0 替代输入对照。保留异态双正交及矩形块测试，两套同态夹具不能覆盖这部分。[作业 130 历史证据](../reviews/evidence-0095-zn-biorthogonal-cols.md#L16)只作参照，若找回原包再单列复验。完整规模 Zn 联合验收仍按 I3 执行。
- [ ] 同构建、同布局、算法不变时逐项对照索引、顺序、系数位和未舍入下游量。格式未变另比文件字节，协议变化独立解码并单列元数据。完全跳过的类型用旧版能级选择记录证明无允许对，列出省略的目录、缓存和报告。旧版重复请求只在选项等价时取首次请求段，禁止按谱线数值去重。旧版重复 M1、E2 共享末次回答，回答矛盾时记录差异并用等价单阶输入重建参照。
- [ ] GNU、ifx、AOCC 分别做同机配对及跨工具链读回，未测项目明确留空。跨编译器、跨布局与归约变序分别报告。基线自身不稳定时先定位重复性范围。任何未解释的贡献缺失、相位、振幅或输出行变化均阻断切换。GNU 出现可重复退化时暂停默认切换。

### 单阶与多阶对照

用 A0 两组输入和具有所需 J、宇称的补充夹具比较 A2、C 与联合生成版本。先核对各类型独立运行，再比较同一请求集合的逐类型总成本与联合成本。报告访问量、准备次数、逐阶求值、墙钟、最慢 rank、临时盘量和内存峰值。不得从单阶 Zn E1 的耗时推断多阶收益。

| 请求 | 主要检查 |
| --- | --- |
| `E1` | 单阶性能回退、两规范、零阶相位和末点对照 |
| `E1,M2,E3` | 异宇称块对共享一次准备 |
| `M1,E2,M3` | 同宇称块对共享一次准备，分别切换 M1、E2 的异 J 选项 |
| `E1,M1,E2,M2,E3,M3` | 混合宇称基组的块级分流，以及单一宇称组合的全局跳过 |
| `E3,M2,E1` | 与正序逐类型对照，排查阶数、宇称和耦合状态残留 |
| `E1,M1,E1,E2` | 与去重后的请求对照，核对询问次数、生成次数和输出行数 |
| `M1,E2,M1,E2` | 选项去重、询问顺序、旧版末次覆盖、后续网格输入不移位 |
| `E8,E9,M9` | 用允许的高 J 夹具或独立径向驱动实际进入高阶求值，区分仅解析通过与数值通过 |

### 回归与失败验收

| 验收维度 | 覆盖范围 |
| --- | --- |
| 全局禁戒 | 异宇称态对混合请求 E1、M1，另测 J 三角禁戒、全部禁戒、重复请求、仅部分块禁戒和阈值排空。核对每个禁戒类型只报告一次、无警告或错误、退出码为零、无新缓存或 CSV、历史 CSV 和缓存不变，清单反映本轮结果，其余类型与单独运行一致。另测异 J 筛空、零能隙、零振幅、阈值等值和非法 E0、M0。同步调整[现有 E3 测试](../../test/test_radiative_transitions.py#L438) |
| 分类型 CSV | 按 `transition_type` 拆分旧版基线，逐文件核对列名、行序、数值和符号。检查单项、混合、反序、重复请求、空表、长状态名及 CI、MCDHF、phase 路径。核对各文件记录合计与去重请求对应的旧版结果一致 |
| 多极联合生成 | 用同宇称及异宇称夹具分别对照 E1、M1、E2、M2、E3、M3 的独立运行、联合运行和反序运行。逐类型核对发射序列、组边界、权重位、振幅和 CSV 行。旧块头的历史请求数单列比较 |
| 分片与性能 | 覆盖不同 rank 分别缺不同类型、全命中 rank、禁戒空块、单片损坏和分批溢写。以 C 为基线，对照 D 的实际配对访问数、公共准备次数、逐阶求值次数、峰值内存与墙钟 |
| 入口与布局 | 串行、相位、MPI 单 rank 及多 rank，含空 rank。同一布局比较局部与归约后振幅，跨布局另列归约差异 |
| 输入与选择规则 | E1、M1、E2 单独及混合请求，同态、异态、相同与不同 J、禁戒块、空块、强线和抵消弱线 |
| 数值与输出 | 逐组首差、频率、未舍入振幅、线强、振子强度、跃迁率、阈值上下及等值、发射方向和最终 CSV 行集合 |
| 回归与构建 | 扩展[普通及相位回归](../../test/test_radiative_transitions.py)、[多电子回归](../../test/test_multielectron_transition.py)和[阈值测试](../../test/transition_rate_cutoff.f90)，更新[缓存命中计数](../../test/test_radiative_transitions.py#L385)、[多电子报告路径](../../test/test_multielectron_transition.py#L212)和文件数量断言。检查[串行与 MPI 测试注册](../../test/CMakeLists.txt#L739)及[安装测试](../../test/test_transition_install.py) |
| 输入边界 | 行末第 256 字符、超长行、非法后重输、空行与 EOF，10 块与超限，错目录、双侧轨道集合不同、方向映射为零。模拟超过 $2^{30}$ 的容量、超过 int32 的偏移和 int64 溢出，不实际分配超大数组 |
| 独立读回 | [C 读者](../../test/angular_stream.c#L52)已解除固定两块、请求数 2 和 MPI 两 rank 假设，后续仍分别验证排序前测试导出和最终缓存。更新[描述符流水线](../../test/test_descriptor_pipeline.py#L86)及[旧 Make 回归](../../test/test_legacy_make.py) |
| 有序输出与下游 | [现有字典比较](../../test/test_radiative_transitions.py#L159)之外逐行核对原始顺序、重复键和空字段。再按状态、块、根、J、宇称、多极和规范匹配数值。增加 E.4 收集、清单发现和寿命回归 |

### I2 · 保留方案与回退

- [ ] 分别记录 C3、F、G、H 各候选的输入规模、触发条件、数值首差、净收益、内存与临时盘量。未触发或收益不可重复时保留上一已验收方案，记录重新评估条件并清理试验分支。对最终组合重做 I1，确认冷启动、热复用、单片恢复和报告发布。保留基线构建、独立比较器、格式说明和回退方法。旧新文件隔离，回退时使用对应版本的私有缓存和报告发现规则。

### I3 · 完整规模 E1 联合验收

- [ ] **仅在 transition 改造完成并通过独立验收后**，与 [0023-2](../archive/plan-0023-2-biorthogonal-angular-storage.md) 联合验证[作业 132](../reviews/evidence-0095-zn-biorthogonal-cols.md) 的 Zn SrDT-SS 2p 偶 AS7、奇 AS6。作业 132 的 48 rank 双正交记录没有 E1、逐项轨迹或冻结包。先核对服务器冷启动快照的输入、基组和两版双侧 wfn、mix 摘要。匹配时复用，缺失或不符时列出需补齐的产物。
- [ ] 双正交交错流版与分列版分别配 A0 原版和 I2 新版 transition，登记四种组合及各自产物摘要。若两套实际输入逐字节一致，同一 transition 版本可只执行一次，记录等价依据与复用关系。两个 transition 版本独立生成私有缓存。逐条按上下态和多极配对，比较 Coulomb、Babushkin 带符号矩阵元和跃迁率，单列近零绝对差、变号、缺行与新增行。若 A1 修复影响该输入，另用 A2 分离数值修正与存储改造的影响。MPI 使用诊断取得原始振幅和相位矩阵元，不改变正式 CSV。软件一致性与物理精度分别报告。

<a id="review-after-d2"></a>
## 7. D2 后的外部审查复核

2026-12-29，核对 `6db17c2` 加[未提交的 D2 改动](../reviews/evidence-0152-transition-tensor-preparation.md)。当时只记录复核结论和验收条件。第 7.1 节的源码链接固定到 D2 提交 `8419250`，当前处理结果见[第 7.2 节](#review-after-d2-results)。下列编号对应外部清单。复核用 GNU Fortran 16.2.1 在独立目录运行最小探针，链接的 D2 构建中相关模块源码与本轮工作树逐文件一致。没有重跑完整计算、MPI 故障矩阵或跨编译器验收。

**原审查优先级为第 7 项的静默丢弃风险和第 4 项的合法输入失败。** 第 2 项有明确的接口缺陷，但正常调用链会在首错处退出。第 1 项所称只读单元必然删除失败与标准条文和本机结果均不符。第 3 项涉及必测范围。其余建议按下列触发条件处理，不据此撤销已有数值验收。

### 7.1 原审查逐项判断与验收条件（2026-12-29）

**1 · E.2 封存文件清理，部分成立。** [封存后读句柄](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/core/binary_stream_writer.f90#L629)确实以 `ACTION="READ"` 打开。[Fortran 2018 工作草案 J3/18-007r1](https://j3-fortran.org/doc/year/18/18-007r1.pdf) §12.5.6.4 限制的是 WRITE、PRINT 和 ENDFILE，§12.5.7.1 与 §12.5.7.3 未规定这种连接禁止 `CLOSE(STATUS="DELETE")`。本机直接关闭返回 0，调用 `seal_for_read → track_staging → discard_staging` 也成功删除私有文件，单元不再连接，未报错。保留[现有连接和单元号核对](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/relatom_base/input_error_handling.f90#L79)。不建议默认按路径重新以读写方式打开，既需要额外权限，也可能在两次打开之间误删被替换的文件。

[封存失败顺序](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_angular_cache.f90#L212)值得加固。登记失败或封装检查返回不匹配时，`output%fail` 会经 [abort](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/core/binary_stream_writer.f90#L231) 和 [discard](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/core/binary_stream_publish.f90#L169) 先解除路径。用错误期望头复现了路径已消失而读单元仍连接。[Linux 允许删除打开文件的路径](https://man7.org/linux/man-pages/man2/unlink.2.html)，后续[准备检查点](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_coordination.f90#L27)还会注销并关闭读单元，不能由此推断存在永久泄漏。建议在两条失败路径先注销已登记的单元，检查关闭结果并使句柄失效，再交由写者清理其拥有的路径，保留首错。补测正常只读清理、登记失败、错误头尾和无关文件保护。仅错误头路径做了本轮故障复现。

**2 · C2 暂存首错，成立，需区分直接调用与生产路径。** [追加逻辑](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_pair_staging.f90#L53)在旧错误已关闭单元时可重新打开 scratch，[初始化](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/core/binary_stream_writer.f90#L90)会清空旧错误。容量 0 时先直写 NaN，再追加合法项，首错从 1 变为 0，原消息丢失。超大记录直写失败仍推进 `on_disk` 也与实际写入状态不符。[生成器](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_angular_generation.f90#L26)每对追加后立即检查并退出，未发现正常流程吞错后继续计算。建议在重开和修改缓冲前先检查首错，直写全部成功才推进落盘计数。回归应同时断言错误码、消息、句柄和计数。容量 1 下依次写入 1、3、1 项的三对，实测 72 B 落盘、24 B 驻留，原序回放成功。这一项是[固定步长夹具](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/test/transition_sort.f90#L81)的覆盖缺口。

**3 · A1/A2 球 Bessel 必测清单，成立。** [CMake](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/test/CMakeLists.txt#L112)已注册 `test.transition_bessel` 和 `transition_bessel`，现有测试程序本轮直接运行返回 0。[required.json](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/test/f2018/required.json) 可解析，但各组均未列这两个名字。[严格清单检查](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/test/f2018/check.py#L19)因此不能保证发现该目标或测试被移除。后续在 common 的 targets 和 tests 分别加入对应名字，核对清单检查、实际构建和执行三项。未发现新的 Bessel 数值问题。

**4 · D1 无尾换行和无效前缀，部分成立。** [公共读取器](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/relatom_base/input_error_handling.f90#L165)每次取 256 个字符。[请求读取](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_multipoles.f90#L48)遇到任意非零状态先报错。以空格填充后接 `E1`，测试同一记录有无尾换行，得到下表。普通短行无尾换行可以成功，不能把问题泛化到所有末行。

| 记录长度，不计换行 | 无尾换行 | 有尾换行 |
| --- | --- | --- |
| 2、255、257、511、513 | 状态 0，接受 | 接受 |
| 256、512、768 | 已读完整记录，状态为 EOF，当前入口拒绝 | 接受 |
| 空输入 | EOF 且记录为空，应报缺少输入 | 空白记录仍按原规则重输 |

建议按[状态名读取](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/core/calculation_state_files.f90#L415)处理非空 EOF。若已到 EOF 且末行非法，应直接报告无效末行，不依赖再次读取。256 字符非法末行第二次读取在本机返回 5001，并非再次得到空 EOF。M1、E2 后续仍需异 J 回答。[解析器](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_multipoles.f90#L17)对 `E1,M0` 返回 `n=0`，但首个代码仍为 −1。当前调用者不使用该前缀，建议无效时统一清零并补测三种分隔符、分块边界和空 EOF。

**5 · D1/E.2 MPI 诊断，成立，属错误路径加固。** [预算拒绝和集合调用](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/mpi/transition_mpi_coordination.f90#L59)在汇合前缺少显式刷新。建议输出诊断后立即 `flush(error_unit)`。三个集合返回码可经 [check_mpi_status](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/mpi/mpi_io_errors.f90#L14) 处理，选择结果不一致时用 −1 表示没有文件单元。[输入错误处理](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/relatom_base/input_error_handling.f90#L244)会查询非 −1 的单元，0 在部分运行库对应标准错误，可能附带无关文件信息。未复现诊断丢失或通信挂起。后续验证错误流、非零退出及无超时。

**6 · B/C1/D1/E.2 防御边界，部分成立。**

- [排序器](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/sort_transition_angular_coefficients.f90#L99)在散布授权不足时会早于 `group_count` 初始化返回，建议在取得总项数后立即置零。散布数组分配失败发生在已统计组数之后，不属于未定义输出。应明确失败时组数是否可用，不能把前移初始化当作所有失败都返回 0 的保证。
- [收缩预算](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_coordination.f90#L100)在提供授权回调、至少一项贡献且容量为 0 时，倍增不能前进。最小探针容量 1 正常进入回调，容量 0 在 1 秒超时。正常[共享驱动](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_strengths.f90#L108)先以模式 1 分配并把容量设为 1。建议明确校验工作区已初始化，或保证预算从至少 1 起算，同时防止实际读端继续使用零容量。保留第 3 节单列的 $2^{30}$ 上限议题。
- [目录构造](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_basis_blocks.f90#L50)应在数组切片前按各自 `size` 检查块数，拒绝非正 CSF 数及空目录。对合法整数，现有正块长和差值相等已隐含端点严格递增。显式先比较端点再做减法可防异常输入溢出。[混合读取器](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/core/mixing_file_format.f90#L430)在游标归零、块数一致的正常循环中不会提前耗尽，建议仍传入并检查状态，异常走统一失败路径。补测 0、10、11 块、非递增端点及读失败。

**7 · A2/C 非有限角系数，成立，优先修复。** [生成筛选](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_angular_generation.f90#L162)对安静 NaN 的两个有序比较都为假。对角项不会被跳过，非对角项却不会发射。前者可能先被[直写检查](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/lib/core/binary_stream_writer.f90#L560)拒绝，也可能在[回放](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/sort_transition_angular_coefficients.f90#L140)被拦截。建议两种分支都在阈值判断和发射计数前显式拒绝非有限值，沿现有失败汇合路径报告类型、块对和行号。对有限值仍仅保留绝对值严格大于阈值的项。补测两种分支的 NaN、正负无穷、阈值等值及相邻值，覆盖驻留和溢写。[已有 NaN 测试](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/test/transition_sort.f90#L112)从排序层开始，不能证明发射点已覆盖。本轮核实了比较行为，未在真实物理输入中观察到 NaN。

**8 · E.1 测试与可移植性，成立，清理项另计。** [生产解析器](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_angular_cache.f90#L289)已拒绝禁戒块的非零组数。[损坏注入](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/test/test_transition_cache.py#L44)缺少仅违反此条件的样例。应选择有本地行的禁戒块，插入方向映射、行号、组长及有限权重均合法的一组，同步修正尾部长度。确认仅该片重建，避免先因截断等其他条件失败。[独立 C 读者](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/test/angular_stream.c#L147)把未经失败检查的 `ftell` 结果转换为无符号值。建议按实际读取累计 uint64 字节数，或使用启用大文件支持的 `ftello` 并检查返回值，兼顾固定头位置与诊断。未在本机复现大文件溢出。

[工作区](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/common/transition_matrix_workspace.f90#L16)中的两个 mixing 单元号在库、应用和测试中仅有声明。`transition_option_flags` 仅见[串行](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/serial/read_transition_options.f90#L70)和 [MPI](https://github.com/YenochQin/relatom/blob/8419250636821ba7207ce9caf274841426f2e2de/src/apps/transition/mpi/read_transition_options.f90#L78) 写入假值，未见读取。模块符号默认公开，移除前须考虑外部使用者及同步删除导入、赋值。历史快照保留。

<a id="review-after-d2-results"></a>
### 7.2 确认项修复与回归（2027-01-02）

基于 RelAtom `de98e4c` 加本次工作树改动。第 7 节独立于 A–I。以下结论对应修复提交 `13c0bb2`，先于 D3–D4。保留 D2 单阶接口、`TRN--ANG` V2、当前缓存身份、稳定散布、收缩累加顺序、合并 CSV 和现有容量上限。没有实施 D3、多阶联合发布或新的内存授权规则。

| 原编号 | 处理与验证 |
| --- | --- |
| 1 | [封存](../../src/apps/transition/common/transition_angular_cache.f90#L212)登记失败或头尾不符时先[注销、关闭并使读句柄失效](../../src/apps/transition/common/transition_coordination.f90#L26)，再由写者清理路径。关闭错误单独报告。保留只读连接和原所有权检查。[边界测试](../../test/transition_boundaries.f90)检查只读清理、持久及匿名流错误头、无关单元保护。另以临时链接包装器注入登记失败和错误尾标，分别保留首错 123 和 1，句柄返回 −1，暂存路径消失。 |
| 2 | [追加](../../src/apps/transition/common/transition_pair_staging.f90#L42)和[计数入口](../../src/apps/transition/common/sort_transition_angular_coefficients.f90#L44)先查首错。完整直写成功才推进落盘对数。容量 0 直写 NaN 后再写合法项，首错、消息和关闭状态不变，空前缀回放通过。容量 1 的 1、3、1 项混合记录保持 72 B 落盘、24 B 驻留，逐对核对标签和权重位。 |
| 3 | [严格清单](../../test/f2018/required.json)的 common 分别加入 `test.transition_bessel` 和 `transition_bessel`，并登记新增边界回归。两套构建分别在测试用的目标集合或测试集合中去掉对应项，`check_roster` 均报告对应缺项。实际构建和执行均通过。 |
| 4 | [解析器](../../src/apps/transition/common/transition_multipoles.f90#L17)只在整条记录有效时交付代码。验证三种分隔符、非法后缀和末字符边界。原交互 EOF 路径已经退出跃迁程序，未改公共 `read_input_record`。以[当前配置入口](../../test/test_radiative_transitions.py)验证无尾换行且末行恰为 256、512、768 字符的 TOML 和非法多极。 |
| 5 | [集合状态](../../src/apps/transition/mpi/transition_collectives.f90#L23)统一走 `check_mpi_status`，选择不一致用单元 −1。正式与诊断版在预算拒绝时先刷新错误流。独立双秩探针分别制造选择不一致和强制需求超过可用预算，两种构建均以 1 退出，无超时，前者不附带文件名，后者报告 rank 和缺额。未模拟 MPI 库内部故障。 |
| 6 | [排序器](../../src/apps/transition/common/sort_transition_angular_coefficients.f90#L96)在授权前将组数置零，前缀完成后的分配失败仍保留已统计组数。[收缩预算](../../src/apps/transition/common/transition_coordination.f90#L107)和[实际扩容](../../src/apps/transition/common/resize_transition_integral_arrays.f90)拒绝未初始化的零容量，释放后容量归零。独立扩容探针核对 1 → 2 → 0，再请求倍增时立即报错退出。保留第 3 节的倍增上限议题。[目录](../../src/apps/transition/common/transition_basis_blocks.f90#L43)在切片和差分前检查块数、两侧 CSF 数、目录形状和端点，检查读块状态。[目录测试](../../test/transition_directory.f90)覆盖 0、10、11 块及截短目录等异常。 |
| 7 | [发射入口](../../src/apps/transition/common/transition_angular_generation.f90#L26)对同占据和转移两条路径先查有限性，整对通过才计数和暂存。沿既有准备检查点报告多极、初末块及块内行号。[排序测试](../../test/transition_sort.f90)覆盖两种路径、驻留与直写配置、安静 NaN、正负无穷、正负阈值及两侧相邻值，有限项仍严格要求绝对值大于 `1e-10`。 |
| 8 | [缓存损坏测试](../../test/test_transition_cache.py)在 Ni 的禁戒 E2 块（J=0 到 J=0）插入有效标签、本秩行、有限权重及正确尾长，检查只重建损坏片并恢复原字节。[独立 C 读者](../../test/angular_stream.c)按成功读取的字节累计 `uint64_t`，用于诊断、固定头和尾长校验。未做超大文件实测。公开但未使用的工作区符号留待独立清理。 |

**修复前后对照。** 新增回归在修复前复现非法后缀残留、暂存首错丢失、封存失败仍保留读句柄及容量 0 超时。用临时链接包装器在单阶张量返回处注入非对角安静 NaN，修复前 Check 触发浮点异常，Audit 错误地报告成功且 M1、E2 各 0 项。修复后两版均在 M1 的块 1 → 2、行 1 → 1 报错并以 1 退出，未发布缓存或 CSV。双秩再单独向 rank 1 注入同样的异常，均报告块 1 → 2、行 2 → 1，两片旧缓存和旧 CSV 保持原样，无残留暂存文件。该注入仅验证错误路径。

**有限输入。** 使用仓库 `data/test` 的 Ni 同态 MCDHF 输入，串行冷启动请求 M1、E2。分别对照同一构建配置下修复前后的两片缓存和 39 行谱线 CSV，三份文件均逐字节一致。跨配置对照中，修复前 Check 与 Audit 的 M1 有 331/41,522 项、E2 有 479/89,242 项权重位不同，行号与组结构一致，CSV 有 37/39 行字节不同。修复后保持各自结果。未将跨优化级别差异归因于本次修复，未复验历史 A2 全轨迹或完整规模 Zn E1。

**构建与回归范围。** GNU Fortran 和 MPI 包装器均为 16.2.1。F2018 Check（`-O0`、运行时检查及浮点陷阱）和 Audit（`-O2`）均完成构建与目标、测试、编译选项清单核验。每套配置的 15 个相关 Fortran 文件按实际目标分别追加 `-Werror` 复编，27 次均通过。独立 C 读者通过 C11 严格告警编译。

| 配置 | 非 MPI | MPI 相关 | 合计 |
| --- | ---: | ---: | ---: |
| Check | 46/46 | 8/8 | 54/54 |
| Audit | 46/46 | 8/8 | 54/54 |

两套配置执行同一组定向 CTest，覆盖公共二进制写者、球 Bessel、目录和排序正反例、单壳与成对张量、角筛选、双电子系数、缓存与发布失败、普通及相位跃迁、多电子回归、描述符合并、安装和旧 Make。额外故障注入单列，不计入 CTest 数量。本轮未做全仓严格认证、跨编译器或物理精度验收。

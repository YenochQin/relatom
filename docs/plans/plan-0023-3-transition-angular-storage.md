# Plan 0023-3 · 跃迁角系数、带符号振幅与跃迁率

2026-12-19，待实施。源码基线为 RelAtom `6017756` 及当日工作树。执行[母计划第 8.1 节](plan-0023-fortran-performance-portability-and-angular-io.md#storage-batches)的共同验收，沿用 [0023-1](plan-0023-1-spin-angular-mcdhf-sparse-storage.md) 分离存储、运算顺序和内存策略的方法。

## 1. 隔离计算目标

`transition`、[transition_phase](../../src/apps/transition_phase/rtransition_phase_main.f90#L5) 和 [transition_mpi](../../src/apps/transition_mpi/rtransition_mpi_main.f90) 通过[共享驱动](../../src/lib/transition_common/transition_strengths.f90#L93)制备并按初末块对读取角数据。
第一轮只用冻结的同一套双正交轨道、合并基组和混合文件。最终再接 [0023-2](plan-0023-2-biorthogonal-angular-storage.md)，用旧旧、新旧、旧新、新新四种程序组合定位误差来源。传递的是双正交产物，各程序私有缓存独立生成。

按[现行收缩](../../src/lib/transition_common/transition_csf_contraction.f90#L69)，对每个能级对和规范 $g$，按积分标签 $p$ 及其组内顺序累计
$M_g=\sum_p\sum_{(i,f,t)\in p} R^g_p(\omega)t c_i c_f$。
所有项保留原乘法结合顺序和混合乘积筛选。电跃迁分别累计 Coulomb 与 Babushkin，磁跃迁保留一个振幅。
MPI 在形成线强前归约带符号振幅。只比 $|M|^2$ 会漏掉相位错误。

## 2. 基线与修复

本批直接使用冻结的双正交产物，遵循[母计划第 8.1 节](plan-0023-fortran-performance-portability-and-angular-io.md#storage-batches)。在 [transition_common](../../src/lib/transition_common/CMakeLists.txt#L22) 内同时覆盖三个入口。[MPI 入口](../../src/apps/transition_mpi/rtransition_mpi_main.f90#L112)继续负责计数与振幅归约。

- [ ] 保存原始对头、标签与系数位、排序后各组和每个能级对的局部振幅。记录非空对数 P、贡献数 N、积分数 K、最长链和链尾搜索步数。以同一轨迹分开回放纯 I/O 和纯排序。
- [ ] [原写入](../../src/lib/transition_common/transition_angular_generation.f90#L155)每对有两条记录。[首遍](../../src/lib/transition_common/sort_transition_angular_coefficients.f90#L73)建树与链，构造逆置换后[再读一遍](../../src/lib/transition_common/sort_transition_angular_coefficients.f90#L200)。非空且进入第二遍的块对预计写 2P 条、每遍读 2P 条。单列 EOF、定位、[按积分输出](../../src/lib/transition_common/sort_transition_angular_coefficients.f90#L222)和最终读块，区分逻辑记录与系统调用。
- [ ] 单独计时角张量生成、建树与链尾遍历、逆置换、两遍 I/O、[单粒子径向矩阵元](../../src/lib/transition_common/transition_csf_contraction.f90#L79)、混合收缩和归约。先保存旧版逐项序列及最终结果。
- [ ] 直接修复[同键追加](../../src/lib/transition_common/sort_transition_angular_coefficients.f90#L131)。现有长度 L 的链反复从头查尾，累计开销为二次量级。每个树节点增设尾索引，首节点及后续新键同时初始化首尾，扩容时与[标签数组](../../src/lib/transition_common/resize_transition_label_arrays.f90)一起复制。已有键连接旧尾、更新尾并将新尾后继置零。保持原树遍历、文件格式、发射与求和顺序，单次同键追加降为常数时间，树本身仍可能退化。
- [ ] 用全同键、交错键、连续扩容、递增和逆序标签、空块验证无断链或环。旧新文件、组内索引及系数位、两规范振幅逐项相同。以修复后版本重测。

## 3. 收益判断与改造选择

**先判定是否继续。** 若径向计算主导且排序或读写优化没有可重复的总收益，保留已验证的链尾修复，停止下列迁移。若剩余成本集中在退化树，先试内存计数排序。若集中在临时 I/O，先试本地顺序批。两项各自与链尾修复版对照，均不依赖双正交重构。

### 局部改造 · 按块对保持发射顺序

[生成器](../../src/lib/transition_common/transition_angular_generation.f90#L113)按初态块内行循环分派 rank，每行遍历末态块。令 $i,f$ 为分别减去本侧块首下标再加一的索引，$p$ 为现有轨道对标签，$t$ 为系数。每项按 $(i,f,p,t)$ 追加。初末维数分别为 $n_i,n_f$，允许 $i>f$，末态索引可在换行后回到 1。不得使用下三角位置表或要求同标签的末态索引单调。

每个非空对在跃迁侧记录项数或起止偏移，跨批延续同一个对。计数表仅接收有效正标签。[旧排序器](../../src/lib/transition_common/sort_transition_angular_coefficients.f90#L210)跳过的零标签在跃迁模块识别并单独计数，禁止将零标签作为有效积分或将零系数等同于零标签。保留[现有阈值](../../src/lib/transition_common/transition_angular_generation.f90#L53)及对角多项和非对角单项的发射顺序。

- [ ] 排序试验采用计数、前缀和、稳定散布。检查正标签小于构建基数平方，默认上界 46225。按[旧树](../../src/lib/transition_common/sort_transition_angular_coefficients.f90#L133)的升序标签和同键发射序输出。先固定输入、两遍扫描和文件布局，逐项比较 K、N、组边界和浮点位。内存允许时另测直接从驻留数组散布，取消第二遍文件读回。计入输出副本和计数表，无需预建外排。
- [ ] 在生成器与旧排序器之间接入本地有界数组，超预算保留原 scratch。内存与溢写走同一读批接口，封存后还原完整对，两遍读取之间重置游标。保留旧树、链表、逆置换及最终文件，逐对比较两遍的索引、项序和浮点位。
- [ ] 批容量一、末批不足、单对跨三批、空块、空 rank、矩形块、同标签下末态索引递减都必须通过。计入对边界、整块置换数组、适用路径的树与链、批缓冲及增长副本。此时仍有整块排序空间，不能据此宣称内存已受批容量限制。

### 可选迁移 · 同步切换多极缓存写者、探测器和读者

- [ ] 维持原状态对路径、初态名长度前缀、E/M 阶数与私有 rank 目录。[探测器](../../src/lib/transition_common/transition_angular_cache.f90#L57)逐项检查有序基组对、多极代码、不同 J 选项、轨道数、请求多极数和布局。区分真正串行与 MPI 单 rank，新增筛选约定和版本判定。
- [ ] 每个初末块对记录两侧维数、K、N 和段范围。存升序标签、K+1 个零基起点、初末局部索引和权重列。首起点为零、末起点为 N，空块也有目录。关闭保存时复用同一逻辑视图和私有暂存。[读块](../../src/lib/transition_common/transition_angular_generation.f90#L247)先重建原数组，保持原排序和收缩不变。

### 可选迁移 · 只改变消费粒度

- [ ] 固定已验证的缓存文件和[能级配对](../../src/lib/transition_common/transition_level_pairs.f90)。按[原积分循环](../../src/lib/transition_common/transition_csf_contraction.f90#L69)消费。一个组跨段时沿用本能级对和频率下的单粒子矩阵元，不能重置振幅或按段先求和。空 rank 仍参加相同归约。
- [ ] 计入初末混合向量、径向工作区、目录与读段。比较驻留块和分段重放的重读量、最大 rank 耗时及局部振幅，允许驻留时避免按能级对反复读盘。
### 验收与回退 · 发布与联合验收

- [ ] 多极文件完整后才可复用。注入初末态互换、错多极、错 rank、选项变化、缺块、重复块、截尾及单分片失败。[命中与重算](../../src/lib/transition_common/transition_angular_generation.f90#L81)都需进入相同的计数归约，失败不得留下可误用的缓存或部分 CSV。
- [ ] 单独验收通过后，若双正交也有新版本，再执行第 1 节的四种组合。没有上游变更时只做冻结输入对照。

## 4. 验收矩阵

| 试验 | 对照与交付 |
| --- | --- |
| 固定输入、单多极与混合多极 | E1、M1、E2 分开，含同态、异态、相同与不同 J、空块、强线和抵消弱线。记录每个积分组首个不同的贡献 |
| 不保存、首次保存、热复用 | 各自比较串行、相位入口和 MPI。核对局部与归约后振幅、频率、线强、振子强度、跃迁率、输出阈值两侧及发射方向。比较未舍入数据与最终 CSV 行集合 |
| 联合验收 | 扩展[普通及相位回归](../../test/test_radiative_transitions.py)、[多电子回归](../../test/test_multielectron_transition.py)和[阈值测试](../../test/transition_rate_cutoff.f90)。保留近零振幅绝对差和符号，双规范差异只与基线比较 |

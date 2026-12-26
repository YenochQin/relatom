# Plan 0023-5 · 同位素位移的一体与二体角系数

**后续格式。** [Plan 0025 阶段 G](../plans/plan-0025-isotope-mpi-direct-calculation.md#isotope-stream) 和 [Plan 0036](plan-0036-shared-binary-stream-writer.md) 先后更新了同位素角缓存。当前布局见 [`ISO-1ANG` 和 `ISO-2ANG`](../implemented/design-0034-cache-restart-mcp-names.md#isotope-stream)。

**2026-12-20 归档。** `fd8ea36` 已移除旧名回退，串行与双进程 MPI 缓存探测回归通过。保留当时的 `RISANG01` 格式及计算分工，暂停第 3 节的性能迁移。下文未勾选项仅记录原方案，未进行完整性能或物理验收。

Workflows `17dff73` 的标准 CI 流程仅在最高层运行一次，默认不保存角系数。本地 Ge I 和 Zn I 共 16 份含探测结果的日志均未命中一体和二体缓存。样本不能代表所有服务器作业。若同一有序基组出现重复复用需求，再按首次保存与多次回读的总耗时评估。无缓存直接计算的优化见 [Plan 0025](../plans/plan-0025-isotope-mpi-direct-calculation.md)。

原计划日期为 2026-12-19。源码基线为 RelAtom `6017756` 及当日工作树。执行[母计划第 8.1 节](../plans/plan-0023-fortran-performance-portability-and-angular-io.md#storage-batches)的共同验收，沿用 [0023-1](../plans/plan-0023-1-spin-angular-mcdhf-sparse-storage.md) 分离存储、运算顺序和内存策略的方法。

## 1. 计算目标和实际执行分支

`isotope` 与 `isotope_mpi` 对相同 CSF 和混合向量计算电子因子。保留原径向积分、核参数、单位和能级选择。
缓存只保存角数据。对每级 $s$ 分别核对 $K_{\rm NMS}$、$K_{\rm SMS}$、接触密度、径向矩和场位移因子。
再让 [isotope-line-shift](../../src/apps/isotope/isotope_line_shift_main.f90) 按同一上下能级、质量及核矩输入对照各项差和总位移。

| 模式 | 源码行为 | 计量重点 |
| --- | --- | --- |
| [串行](../../src/apps/isotope/serial/calculate_isotope_shifts.f90#L211) | 两类缓存独立判断，未命中且不保存可直接计算 | 固定模型比较直算、保存、回读，单列命中的算符 |
| [MPI 需写任一缓存](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90#L269) | rank 0 对两类算符调用串行计算或串行读回，其余 rank 等待。此分支跳过分布式归约 | 根进程计算、编码、写入与其余进程等待分列 |
| [MPI 无需写缓存](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90#L327) | 未命中按列分工，命中时各进程扫描同一文件再按列取用，最后按级归约 | 分开报告各 rank 读取量、实际消费量、归约和文件系统物理流量 |

[一体](../../src/apps/isotope/mpi/read_field_shift_factors_mpi.f90#L54)、[Seltzer](../../src/apps/isotope/mpi/read_seltzer_field_shift_factors_mpi.f90#L61)与[二体](../../src/apps/isotope/mpi/read_specific_mass_shift_mpi.f90#L48)都按 `mod(column-1,P)` 判断归属。不能从 MPI 子程序中的写语句推断现有主流程在并行保存缓存。

## 2. 基线与修复

**缓存性能迁移为低优先级。** Workflows `684c1eb` 的 `relatom_script_generator/cal_standard.toml` 第 210 行默认 `save_angular_cache = false`。该设置控制保存，已有缓存仍需单独核实是否命中。无缓存且不保存的直算不承担新缓冲分配。按[母计划第 8.1 节](../plans/plan-0023-fortran-performance-portability-and-angular-io.md#storage-batches)独立推进。

- [x] 在 `812a363` 工作树上移除旧名回退。[探测器](../../src/apps/isotope/common/open_isotope_shift_angular_cache.f90#L61)、串行保存和 MPI 重开统一使用 `isotope_shift_cache_path`。仅有旧名时按缺失处理，各算符独立判断。保留 RISANG01 身份校验和原计算分工。
- [x] [缓存探测回归](../../test/ris4/check_cache_io.py)对两种算符分别验证现名有效时命中，移至旧名后连续两次未命中，原文件内容不变且未创建现名文件。MPI 测试覆盖根进程探测与广播。
- [ ] 普通场位移与 Seltzer 分开保存串行、MPI 根写、MPI 分布式的原序贡献、各级部分和与最终报告。冷算、仅一体命中、仅二体命中、全命中分别建参照。记录每列对数、项数、扫描量、实际消费量、根进程耗时及等待，列出原有乘法结合、零项处理和归约差异。
- [ ] 单列缓存发射和数值收缩两个位置。[串行 SMS](../../src/apps/isotope/common/calculate_specific_mass_shift.f90#L83)在径向乘积进入收缩前写出角数据。[MPI SMS](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/isotope/calculate_specific_mass_shift_mpi.f90#L103)在潜在写入前已跳过两种径向乘积均为零的项。现行根写走串行例程，后续并行生成不能直接打开 MPI 例程的写开关。

## 3. 收益判断与改造选择

按实际工作流统计无缓存直算、首次保存、重复命中和根等待。若很少保存或复用，或总成本无改善，完成基线回归后停止。仅在缓存使用和开销有证据时进入后续步骤。

### 局部改造 · 原序批与目录

[串行](../../src/apps/isotope/CMakeLists.txt#L6)和 [MPI](../../src/apps/isotope/CMakeLists.txt#L36)共编的 isotope 模块维护两种算符的读写，核对[独立测试目标](../../test/CMakeLists.txt#L136)。直接按列、行、项序处理，不引入标签排序、通用 CSR 或外排。两类算符共享进程额度，计入目录、实际标签宽度、径向表、混合向量、Seltzer 剖面与并行窗口。

- 保留 `.isotope.one-body.angular.cache` 和 `.isotope.two-body.angular.cache` 两份独立文件。统一操作为探测、打开、开始列、追加一对或其后续项、结束列、按列取批、完成或放弃。暂存索引依次为全局列、行，满足 $1\le c\le r\le N_{\rm CSF}$。不得重用 spin-angular 的下三角位置编号。
- 持久目录用列起点定位对区间，再用行号与对起点定位贡献区间。两级起点均为 int64，含末端哨兵，首项为零，末项分别为对数与贡献数。空列、空对允许相邻起点相等。跨段保留当前列、行、已消费项数与累加状态，只有对结束才提交一体结果。二体重复贡献仍逐项消费。
- 一体标签为轨道对。二体沿用[串行打包次序](../../src/apps/isotope/common/calculate_specific_mass_shift.f90#L85)与[解包次序](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/isotope/read_specific_mass_shift.f90#L53)，令 $R$ 为[当前构建基数](../../src/lib/relatom_base/cal_constants.f90#L17)，标签为 $((aR+c)R+b)R+d$。每个轨道索引须在有效范围且小于 R。按构建上界逐步检查乘加后再窄化，不能先在默认整数中溢出再转换。放不下时直接从四个轨道索引写专用定宽列，文件头显式标记编码，预算按实际宽度重算。一个文件禁止混用编码。
- [ ] 在两类算符的生成端捕获原序批，隔离测试中逐对重放给旧算法，先不改变最终格式、任务划分或归约。验证单项批、末批不足、对跨三批、空列、零项对、重复标签、增长失败和批边界。对比索引、标签、系数及边界，不能只比贡献总数。

### 可选迁移 · 一体缓存

- [ ] 同步切换[普通生成](../../src/apps/isotope/common/calculate_field_shift_factors.f90#L115)、[高阶生成](../../src/apps/isotope/common/calculate_seltzer_field_shift_factors.f90#L129)及串行和 MPI 读者。对角记录保留发射的项数，包括可能的零项头，非对角保留原 κ 和阈值判断。目录保存对边界，不能仅凭四列中的相邻索引重建空对。
- [ ] 保持[逐对清零](../../src/apps/isotope/common/read_field_shift_factors.f90#L63)、径向表或剖面累加和混合权作用顺序。验证普通与 Seltzer 互读时角贡献相同。若原发射条件存在差异，先定位并阻止错误复用。二体仍由原路径处理。

### 可选迁移 · 二体缓存

- [ ] 仅保留[原阈值及秩一筛选](../../src/apps/isotope/common/calculate_specific_mass_shift.f90#L63)通过的角项。沿用一体目录，保持 a,c,b,d 次序及项序。逐项核对 $V_{ac}V_{bd}$、反冲修正对称组合、负号、对角权 1 和非对角权 2。禁止先把同对贡献相加再乘径向因子。
- [ ] 一体与二体 各自保留根写与原全扫描回读，先完成同模式逐位对照。固定基组及角筛选，替换合法径向输入，分别对比新输入下的重放和直算，覆盖原来两种径向乘积为零、替换后非零的项。不可将不同径向输入的最终物理量直接互比。

### 可选迁移 · 只改变 MPI 读入范围

- [ ] 固定已验证的缓存文件。rank $r$ 按 $r+1+kP$ 读取所属列。先核对全扫描过滤与目录直读得到的本地有序序列，再比较逐列定位和连续窗口预读的额外字节、系统调用与耗时。预读的非本地列不得参与收缩。
- [ ] 验证空列、单列超预算、进程数大于列数和换布局读回。保持[现有各级与剖面归约](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90#L365)的顺序，空 rank 也参与。输出文件不绑定生成时的进程数。

### 可选迁移 · 单独评估并行生成

- [ ] 只有根写仍占主导才进入。先检查[一体](../../src/apps/isotope/mpi/calculate_field_shift_factors_mpi.f90#L78)、[高阶](../../src/apps/isotope/mpi/calculate_seltzer_field_shift_factors_mpi.f90#L80)和[二体](../../src/apps/isotope/mpi/calculate_specific_mass_shift_mpi.f90#L60)的并行预筛是否与串行角发射等价。缓存取项必须在依赖径向值的跳过条件之前完成。若项序或内容不一致，保留根写并报告首个差异。
- [ ] 先由各 rank 按列发射，私有暂存后按全局列号有界拼接。逐列核对唯一归属、空列和完整性，由根进程按原序重放。再试分布式收缩和归约，分别对比旧分布式直算与根写。合并盘量、通信和重放全部计入总成本。

### 验收与回退 · 发布和失败恢复
- [ ] 保留[身份字段](../../src/apps/isotope/common/open_isotope_shift_angular_cache.f90#L27)中的基组、算符、轨道基数和筛选阈值位。若后续确需新格式，各算符独立检查目录与完成状态后发布。读者按签名分派，仅在现行 `.isotope` 路径下继续只读有效 RISANG01，新写入仅用新格式。未知签名拒绝复用并提示重算。缺失或不完整与权限、设备错误分别处理，后者全体报错。验证一个算符失败不破坏另一个有效文件。

## 4. 验收

扩展[缓存读写](../../test/ris4/check_cache_io.py)、[复用](../../test/ris4/cache_reuse.py)和[单位回归](../../test/ris4/isotope_line_shift_units.py)。两算符逐一覆盖缺失不保存、缺失保存、有效复用、身份错、截断，交叉加入一个有效一个失效及只有旧名的情况。检查冷写后串读、MPI 读和不同布局读。

逐级报告领先与完整 NMS、SMS，接触密度和 $r,r^2,r^{-1},r^{-2}$ 矩。Seltzer 另核对近核剖面每个采样点、[拟合](../../src/apps/isotope/common/fit_electron_density.f90)系数及各阶电子因子。给出上下能级分别的差，再报同位素对和跃迁差，禁止靠相消掩盖误差。CSF 生成、基组或态身份不同的样本不进入性能与数值配对。

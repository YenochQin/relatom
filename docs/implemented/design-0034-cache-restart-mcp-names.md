# 角缓存、RCI 重启和自旋角系数文件命名

依据 [Suite 文件依赖核查](../reviews/evidence-0033-output-file-formats.md#后续迁移顺序) 的第 3 项实施。
下表中 `S` 是状态名，`A`、`B` 是按输入顺序排列的初末态。`RRR` 是至少三位的全局 MPI rank 编号。

| 用途 | 原文件名 | 现行文件名 | 复用和恢复条件 |
| --- | --- | --- | --- |
| 双正交一体角系数 | `S.TB` | `S.biorth.angular.cache` | 校验该侧的描述符摘要、基组尺寸、κ 分组、J 筛选和 rank 布局。 |
| 辐射跃迁角系数 | `A.B.±nT` | `L.A.B.rtransition.eN.angular.cache` 或 `L.A.B.rtransition.mN.angular.cache` | 保留原路径中的初态名字节数 `L`，例如 `4.left.right.rtransition.e1.angular.cache`。校验有序的基组摘要、电或磁多极算符、J 筛选、现有块头及 rank 布局。 |
| 同位素位移角系数 | `S.IOB`、`S.ITB` | `S.isotope.one-body.angular.cache`、`S.isotope.two-body.angular.cache` | 校验基组摘要、一体或二体算符、轨道标签基数和筛选阈值。串行和 MPI 共用完整缓存。 |
| jj–LSJ 变换 | `S.lsj.T` | `S.lsj.transform.cache` | 顺序回读，校验 V3 描述符 SHA-256、d 壳层约定、块元数据、每块实际保留的 jj-CSF 行和完成记录。重新生成旧缓存。 |
| 串行 RCI 重启 | — | `S.rci.restart` | 核对 `CI-RST-S` 签名及 V3 基组身份，恢复原自能截止、核模型、哈密顿量选项、网格、径向轨道和稀疏矩阵。 |
| MPI RCI 重启 | — | `S.rci.rankRRR.restart` | 校验每个分片的 `CI-RST-M` 签名、基组、共同运行标识、自能截止及 rank 布局。 |
| 串行自旋角系数 | `S.spin-angular.NN`、`S.mcp.NN` | `spin-angular.30`、`spin-angular.31`、`spin-angular.(32+k)` | 每个工作目录复用同一组文件。`spin-angular` 写出稀疏结构及 T/V 通道，`mcdhf` 核对基组后读取整组通道。 |
| MPI 自旋角系数 | `RRR/S.mpi.spin-angular-index`、`RRR/S.mpi.mcpidx`、`mpi_RRR.spin-angular-index` | `mpi_tmp/RRR/mpi_RRR.spin-angular-index` | 各 rank 在自己的工作目录发布完成分片。`mcdhf_mpi` 核对分片的基组摘要、写出批次和 rank 布局。 |

自旋角系数（spin-angular coefficients）是组态态函数之间用于构造哈密顿矩阵的一体和二体角系数。旧版 GRASP 使用程序名 `MCP` 指代这组数据。串行求解器读取工作目录中 `spin-angular.30` 所属的整套通道。MPI 求解器从各 rank 的编号子目录读取 `mpi_RRR.spin-angular-index`。缺少必需通道或分片时计算终止。

在同一目录接着计算另一个基组时，先运行对应的角系数生成器。并行运行的作业各自使用独立的工作目录和 MPI 临时根目录。MPI 编号子目录同时存放索引、排序临时文件、诊断日志和 RCI 续算文件。诊断选项为 `--spin-angular-trace`、`--spin-angular-verify` 和 `--spin-angular-read-batch=`。

旧角缓存缺席时，双正交、跃迁和 RIS4 走原有重算路径。基于相同记录格式、匹配输入和运行条件的缓存，
也可按表复制到新路径，让现有校验决定能否复用。旧跃迁名中，符号是算符宇称，
电多极为 `(-1)^N`，磁多极为 `(-1)^(N+1)`。

续算需要与入口匹配的检查点（串行 `CI-RST-S`，MPI `CI-RST-M`）、原 V3 描述符、相同的字节序及字段宽度和完整的 MPI 分片集合。签名不符时请用原始输入冷启动并重新生成所需的复用包。[RCI 续算记录](../../src/lib/ci-solver_common/rci_restart_records.f90)

串行自旋角系数的每个通道均使用 `MC2` 公共头，记录自身通道号和已验证的 V3 Parquet SHA-256。
旧 `MCP` 公共头缺少身份字段，升级后须用原描述符和相互作用选项运行 `spin-angular` 重新生成整套通道。
已有平铺 `mpi_RRR.spin-angular-index` 可以继续整套读取。手工迁移时，把每个分片及其可选的 `.lbl-source` 完成记录一起放入对应的 `RRR/`。只要任一参与 rank 已有新版位置的分片，求解器就要求所有分片都在新版位置。更早的带状态名前缀的 `GMCPIDX1` 文件按原进程布局整套改名迁移；旧 MPI 顺序通道由当前 `spin-angular_mpi` 重新生成。
比较时为每套数据指定独立的通道或分片目录。 [自旋角系数比较工具](design-0024-mcp-compare.md)

JJ2LSJ 的 `LSJTRN02` 文件先写基组身份和块头，再按计算顺序写块编号、保留行掩码及原有
`(jj 行, LS 行, 系数)` 记录，末尾写 `LSJDONE1`。回读要求相同的块序列和保留行。
变换系数可用于同一基组中满足这些条件的混合向量。带目录的随机读取仍由 MPI 自旋角系数提供。

`mcdhf_mpi --spin-angular-trace` 和 `--spin-angular-verify` 分别写出 `S.spin-angular.io.csv`、`S.spin-angular.bits`。
[MPI 自旋角系数格式和诊断](design-0020-rmcdhf-mcp-io.md)

## RCI 重启文件的记录布局与取舍

Suite 串行和 MPI 共用以下布局。采用无标记 Stream，下表各字段连续排列，长度由固定宽度、轨道数、径向点数及行内项数决定。文件的前 8 字节直接为签名。MPI 即使只有一个进程也使用 MPI 标签，rank 编号仍放在块头。带标记和无标记的旧 `ci-restart` 均拒绝读入。小端布局中，除运行标识的两个 int64 外，整数和文件内的逻辑值各占 4 字节，实数为 binary64。C 读取器应显式解码各字段，尤其是稀疏行中从偏移 4 开始的实数。

| 记录 | 载荷 | 在续算中的作用 |
| --- | --- | --- |
| 1 · 签名 | 8 个 ASCII 字节，串行 `CI-RST-S`，MPI `CI-RST-M`，无 NUL 或填充 | 读回前核对完整签名。仅计算跨轮物理头摘要时将签名规范为 `CI-RST-S` 并把零基字节范围 `[28,44)` 的运行标识归零，完成记录绑定原始分片 |
| 2 · 身份 | 电子数、总 CSF 数、轨道数、块数（16 B），自能截止（4 B），运行标识（16 B），基组 SHA-256 的十六进制 ASCII（64 B），共 **100 B** | 基组摘要绑定 V3 描述符的内容和次序。串行运行标识为零，MPI 冷启动生成同批共享的 128 位值，防止混用同一基组的不同作业分片。 |
| 3–5 · 核输入 | 核电荷与质量；核模型参数个数及有效参数；径向点数、各点的 `−rV(r)` 及有限核索引 | 恢复算符和实际使用的核势 |
| 6 · 哈密顿量设置 | 光速、一级微扰开关、每块 CSF 截断数、Breit 开关与横向光子频率因子、真空极化及正常/比质量位移开关 | 保留物理算符和矩阵装配范围。这里的 CSF 截断与记录 2 的自能主量子数截止彼此独立 |
| 7 · 径向网格 | 三个网格参数及带填充的三组数组：半径、网格导数、导数与半径之比 | 读回实际积分网格，按步长恢复工作精度并重建差分权重 |
| 每轨道 2 条 | 三个实数（能量参数、原点指数、原点参数）与末端索引；随后为截至该索引的 P、Q 数组 | 以相同的径向输入补算缺行。文件只写有效区间，读回时清零未保存的尾部 |
| 每对称块 1 条块头 | 本块 CSF 数、相互作用截止、rank、rank 总数（16 B） | 确定下三角行的循环分配。普通续算需要原 rank 布局；跨基组准备可按目标布局重排 |
| 每个本地行 1 条 | 项数 `k`、闭壳层 Breit 位移、`k` 个矩阵元、`k` 个从 1 起算的列号。载荷 `12 + 12k` B | 行号由块和 rank 推出。列号严格递增，对角项居末。已完成的行可直接用于求解，在完整记录边界中断时从下一行补算 |

自能截止 `−1` 表示不把自能加入哈密顿量，`0…8` 表示启用并只计入主量子数不超过截止值的轨道。对于 CSF `i`，写出的对角元已包含各轨道自能积分乘以该 CSF 占据数之和。完整矩阵重新对角化时直接使用这些值；从部分矩阵恢复时，组装器需要同一截止来生成余下行。普通续算恢复文件内的数值并检查用户选择的自能开关，MPI 还检查各分片的数值一致。跨基组复用检查目标作业的截止及实际轨道积分；改变设置会触发重算。[自能积分](../../src/lib/ci-solver_common/self_energy_integral_tabulation.f90) · [按 CSF 加权](../../src/apps/ci-solver_mpi/solve_hamiltonian_blocks.f90) · [稀疏行写出](../../src/apps/ci-solver_mpi/assemble_hamiltonian_block.f90)

在 Suite 的 Ni I 六行、两根全量 RCI 夹具中，固定同一描述符、轨道、核输入以及 Breit 和真空极化设置，将截止从 3 提高到 5。重新读取两个冷启动文件，非对角元差为 0，最大对角元差为 `2.608 × 10⁻⁴ Ha`。按态重叠对应的两根能量分别增加约 `2.548 × 10⁻⁴` 和 `1.213 × 10⁻⁴ Ha`。两种截止之间若没有对目标 CSF 有贡献的新增轨道，修正可以恰好相同。[夹具与对照配置](../../test/test_rci_matrix_reuse.py)

**容量与访问方式。** 下三角稀疏行适合顺序写入、断点补行和磁盘矩阵向量乘。旧格式 Ni I 第 3 轮的归档样本有 279,631,323 个存储项，8 份分片合计 3,362,049,280 B。仅矩阵值与列号就占 **99.81%**。即使把每行的 Breit 位移移至块头，160,215 行至多节省约 1.28 MB（0.038%）；删除自能截止在 8 个分片上总共只能省 32 B。新格式每条稀疏行减少 8 字节并保留 Breit 位移。每个 MPI 分片保存一份核、网格和轨道数据，使各 rank 可以独立读回；很多小矩阵分片的固定开销占比应按该算例单独统计。[归档样本](../archive/plan-0008-cross-basis-csf-pair-reuse.md)

**块定位。** 每个进程在组装或扫描时保存当前块头的 64 位位置。磁盘乘法通过 `POS=` 重读块头，再按原稀疏行顺序读取。只有位于完整边界的 EOF 才能续写。无标记格式没有旧的首尾长度交叉检查，仍校验行项数、列序、对角位置和数值有限性。[文件定位](../../src/lib/ci-solver_common/rci_matrix_file_position.f90) · [磁盘矩阵向量乘](../../src/lib/ci-solver_common/rci_disk_product.f90)

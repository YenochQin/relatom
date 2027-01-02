# 文档索引

2026-11-23 核对 Suite `0f35673` 的实现、验证记录和剩余计划。
“已实施”表示代码/接口存在，不表示所有体系的精度、收敛和性能已验收。

## 阅读入口

MCDHF 的生产设置和验收范围见[径向求解与同轮双收敛](implemented/design-0044-mcdhf-radial-scf.md)。
[Plan 0019](plans/plan-0019-wavefunction-quality-and-orbital-damping.md) 当前阶段已结项。后续研究按[分项计划](plans/plan-0019-wavefunction-quality-and-orbital-damping.md#后续研究)推进。
旧 [Plan 0022](plans/plan-0022-scf-radial-quality-and-orbital-scheduling.md)、[Plan 0028](plans/plan-0028-mcdhf-orbital-relaxation-and-targeted-optimization.md) 和 [合并全文](archive/design-0045-plan-0019-research-record.md)保留原章节及证据关系。
准备实验前核对[构建与运行环境复现规范](reference/design-0043-experiment-reproducibility.md)。

- 构建与运行：[使用手册](../manual/README.md)、[构建策略](implemented/design-0002-fortran-build-profiles.md)、
  [Rust 原生 CSF 输入](implemented/design-0001-native-csf-descriptors.md)、[脚本说明](../scripts/README.md)。
- 容量与网格：[共同参数](implemented/design-0003-shared-grid-parameters.md)；参数容量与运行时网格点数分别核定。
- 普通计算链：[rangular 流程](implemented/design-0017-rangular-flow-and-state.md) →
  [rmcdhf 流程](implemented/design-0019-rmcdhf-flow-and-state.md)、[MPI 自旋角系数生产验收](archive/plan-0005-rmcdhf-mcp-production-io.md)。
- 后续验收：[径向网格](plans/plan-0001-radial-grid-validation.md)。

`implemented/` 保留功能契约，`plans/` 保留未完成工作，`reviews/` 保留独立分析和验证证据，
`reference/` 保存理论及机器可读来源，`archive/` 保存仍有参考价值的历史背景。
旧输入说明和退役程序记录按其标注版本阅读，不能据此恢复旧生产入口。

## 现行功能说明与保留的实现背景

| 文档 | 范围与状态 |
| --- | --- |
| [Linux 单节点自适应内存管理](implemented/design-0048-adaptive-memory-management.md) | I1–I6 的采集、共享域注水、SLURM 保守基线、块内复核、求解器预检与诊断。 |
| [应用目录与 Fortran 模块迁移](implemented/design-0047-application-layout.md) | 9 组应用的公共、串行和 MPI 目录，`relatom_base` 及专用库的安装、接口和退役对照。 |
| [统一运行输出](implemented/design-0046-unified-runtime-output.md) | 25 个目标的阶段、终端结果表、输出清单、停止与退出语义。[验收记录](reviews/evidence-0123-runtime-output-acceptance.md)。 |
| [MCDHF 径向求解与同轮双收敛](implemented/design-0044-mcdhf-radial-scf.md) | 八阶 DEFCOR、T6、原点分块解、默认 `joint`、关联轨道 `overlap` 及失败处理边界。 |
| [MCDHF 同轮评价与停止策略](implemented/design-0039-mcdhf-scf-contract.md) | 生产默认值、回放与离线分析的能力边界。 |
| [design-0034-cache-restart-mcp-names.md](implemented/design-0034-cache-restart-mcp-names.md) | 现行角缓存、RCI 重启和自旋角系数的路径、字段布局、发布及旧文件重建条件。 |
| [design-0036-angular-io-migration-inventory.md](implemented/design-0036-angular-io-migration-inventory.md) | Plan 0023-1 A 的迁移清单：生成器、求解器、LBL/对照脚本和状态工作流的旧文件名、路径发现、暂存、权限与失败恢复。 |
| [design-0037-angular-presort-record-check.md](implemented/design-0037-angular-presort-record-check.md) | Plan 0023-1 A：排序前配对循环发射记录格式、独立标签/位置检查器、重复键与位模式比较及回归。 |
| [design-0038-angular-baseline-and-timing.md](implemented/design-0038-angular-baseline-and-timing.md) | Plan 0023-1 A：可重放基线清单、生成/求解阶段计时、I/O 报告分析和独立 B3 I/O 回放夹具。 |
| [design-0016-inline-output-formats.md](implemented/design-0016-inline-output-formats.md) | 数字标签 `FORMAT` 内联，覆盖共享库和应用的 903 处 `WRITE`、2 处 `PRINT`；源码、预处理和字节对照已验证。 |
| [design-0006-shared-library-naming.md](implemented/design-0006-shared-library-naming.md) | 共享状态与基础接口库的命名约定、Fortran 调用方迁移和完整模块对照。 |
| [design-0007-shared-library-procedure-names.md](implemented/design-0007-shared-library-procedure-names.md) | 共享库过程名称迁移表与现行 Fortran 调用入口。 |
| [design-0001-native-csf-descriptors.md](implemented/design-0001-native-csf-descriptors.md) | 现行 V3 生产 CSF 输入、ABI、MPI、双基组、低内存、错误传播和数值回归。接入设计与验收用例见 [plan-0006 归档](archive/plan-0006-csf-descriptor-v3-integration.md)。 |
| [design-0018-rangular-angular-reuse.md](implemented/design-0018-rangular-angular-reuse.md) | 已实施，串行专项回归通过；默认关闭的有界 CSF 对缓存；保留顺序、占据/耦合及轨道共享关系，复用原始 T/V 系数，普通自旋角系数写出不变；包含命中率、缓存容量与 RSS 测量，MPI 未接入；rangular OpenMP 已移除。 |
| [design-0023-rwfnestimate-header-input.md](implemented/design-0023-rwfnestimate-header-input.md) | header 输入说明；保留 header 轨道表、电子数和初猜检查背景；当前仅 header 输入，无旧文本回退。 |
| [adr-0002-retire-strict-and-diagnostic-rmcdhf.md](implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md) | 已移除被否决变体；删除 strict/diag 两个独立求解器、专用测试、构建/安装入口及当前二进制；现行开发和验收覆盖 `rmcdhf`、`rmcdhf_mpi`。 |
| [design-0005-program-naming.md](implemented/design-0005-program-naming.md) | 普通 GRASP 应用目录和可执行文件的命名及迁移对照。共享库及上游来源命名保留。 |
| [design-0002-fortran-build-profiles.md](implemented/design-0002-fortran-build-profiles.md) | 生产默认 `-O2`，OpenMP 用于 jj2lsj。Check/Audit 用于标准、接口和运行时诊断。串行程序、MPI 和 jj2lsj OpenMP 组成 24 个配置，其中 16 个诊断配置沿用关闭 rangular OpenMP 时的告警预算 ID。当前告警验收须以候选版本实测为准。 |
| [rangular 对照工具](../scripts/README.md) | 原生描述符默认和显式输入、历史文本 oracle、阶段计时与自旋角系数对照。 |
| [design-0024-mcp-compare.md](implemented/design-0024-mcp-compare.md) | 已实施，解析器回归通过；2026-11-10，普通 rangular 串行/MPI 自旋角系数解析、结构校验、按 CSF 对比较和 JSON 导出；合成回归与现有文件读回通过，不代表候选 rangular 或物理计算验收。 |
| [design-0017-rangular-flow-and-state.md](implemented/design-0017-rangular-flow-and-state.md) | 现行流程，静态核查完成；2026-11-10，基准 d181bf4；普通串行 rangular 的 block/CSF 对遍历、角系数缓冲与排序、共享工作区和文件状态。未实施 OpenMP，未运行性能或物理验证。 |
| [design-0019-rmcdhf-flow-and-state.md](implemented/design-0019-rmcdhf-flow-and-state.md) | 现行流程，静态核查完成；2026-11-10，基准 d181bf4；普通串行 rmcdhf 的矩阵/混合系数、径向积分、轨道改善、停止条件及共享状态；标出 EAL 定义路径待复核。未实施 OpenMP，未运行性能或物理验证。 |
| [design-0021-rmcdhf-mpi-diagnostics.md](implemented/design-0021-rmcdhf-mpi-diagnostics.md) | 外部采样首版已实现，服务器验证待进行；2026-11-15，普通 MPI 原版流程与兼容修复核查；Linux PID 树、D/R 线程、I/O、缺页、PSI 和 cgroup 只读采样。模拟回归通过；真实开销及停顿根因未验证。 |
| [adr-0001-retire-rmcdhf-orbopt.md](implemented/adr-0001-retire-rmcdhf-orbopt.md) | 已移除旧程序；2026-11-08 删除四个 rmcdhf_orbopt 目标/源码和专用驱动，记录 2026-11-08 的 orbopt 退役；strict/diag 后续也已移除，当前网格范围以共同参数说明为准。 |
| [design-0004-f2018-compatibility.md](implemented/design-0004-f2018-compatibility.md) | 标准 kind、共享库接口、MPI 重导出例外和输入与数值修复。[日常 MCDHF 来源与结构验收](implemented/design-0004-f2018-compatibility.md#来源校验)覆盖原始导入记录与现行构建。 |
| [design-0008-core-library-naming.md](implemented/design-0008-core-library-naming.md) | 公共基础库的目录、静态库、Fortran 文件与模块命名对照。 |
| [Core 计算公式](../src/lib/core/readme.md) | 公共基础库中的径向网格、求积、轨道、核势、角动量和矩阵运算公式。 |
| [design-0009-core-variable-migration.md](implemented/design-0009-core-variable-migration.md) | `libcore` 变量与常量的逐作用域对应表，包含形参、保留名称与共享状态别名。 |
| [design-0015-breit-angular-support-migration.md](implemented/design-0015-breit-angular-support-migration.md) | Breit 角系数支持库的命名迁移、共享径向积分系数过程和角系数收集接口。 |
| [design-0012-spin-angular-library-naming.md](implemented/design-0012-spin-angular-library-naming.md) | 自旋–角向库的目录、库目标、89 个源文件和 Fortran 模块命名对照。 |
| [design-0013-spin-angular-variable-migration.md](implemented/design-0013-spin-angular-variable-migration.md) | `spin_angular` 变量与常量的逐过程对照，涵盖子壳层位置、角动量编码、张量矩阵元和 Breit 角向系数。 |
| [design-0025-rlevels.md](implemented/design-0025-rlevels.md) | Suite `energy-levels`（原 `rlevels`）的混合文件输入、LSJ 标签匹配和输出规则。 |
| [design-0029-jj2lsj-postprocessing.md](implemented/design-0029-jj2lsj-postprocessing.md) | 已实施；2026-11-04 分阶段计时、稳定归并排序及 ASF 排序并行；唯一标签和输出按序执行，跨 block 流水线经计时评估暂缓。 |
| [design-0028-jj2lsj-openmp.md](implemented/design-0028-jj2lsj-openmp.md) | 已实施；2026-11-02 `jj2lsj_omp` 普通 CSF 的 OpenMP LS 行转换，保留默认提前停止和完整直接变换。2026-12-29 已移除磁盘缓存，通过合成回归。Gd I 兼容性和计时为移除前的历史记录。 |
| [design-0026-radial-density.md](implemented/design-0026-radial-density.md) | 已实施；2026-10-09 新增串行/MPI 自然轨道程序；CSF 分工、矩阵归约、解析小模型及 Ni 对照测试。大规模性能与物理收敛仍待验证。 |
| [design-0003-shared-grid-parameters.md](implemented/design-0003-shared-grid-parameters.md) | `cal_constants` 经 `grasp_parameters` 转导语义容量名称。网格脚本覆盖 15 个普通网格入口和 2 个 RCI 续算入口，默认径向容量为 590/600。 |
| [design-0014-davidson-eigensolver-migration.md](implemented/design-0014-davidson-eigensolver-migration.md) | Davidson 求解库的目录、静态库、Fortran 文件、模块和变量命名对照。 |
| [design-0010-mpi-library-naming.md](implemented/design-0010-mpi-library-naming.md) | MPI 支持库的目录、静态库、Fortran 文件和模块命名对照。 |
| [design-0011-mpi-variable-migration.md](implemented/design-0011-mpi-variable-migration.md) | MPI 支持库的作用域级变量与常量对应表，含通信、输入、目录管理和稀疏矩阵例程。 |
| [design-0027-rhfs-lande-g.md](implemented/design-0027-rhfs-lande-g.md) | 已实施；串行 RHFS 的加载、矩阵元、ASF 投影及输出链仍存在。仅覆盖该路径，不是 gj/MPI 完整说明。 |
| [design-0020-rmcdhf-mcp-io.md](implemented/design-0020-rmcdhf-mcp-io.md) | MPI 计算链统一使用目录格式。`rmcdhf_mpi` 使用每轮 EOL 收缩。生产 A/C 的 SCF 数值和墙钟对照已完成。 |

## 实施计划与清单

| 文档 | 范围与状态 |
| --- | --- |
| [Plan 0043 · 径向网格复用、Breit 核缓存与固定分母优化](plans/plan-0043-radial-kernels-and-reciprocals.md) | [S0 已验收](plans/plan-0043-radial-kernels-and-reciprocals.md#boundary)。修正 Hartree 正阶补点读取，完成满支撑、网格切换和下游回归。[阶段 6 基础设施已验收](plans/plan-0043-radial-kernels-and-reciprocals.md#stage-6)。[阶段 7.1](plans/plan-0043-radial-kernels-and-reciprocals.md#stage-7-1) 和[阶段 7.2](plans/plan-0043-radial-kernels-and-reciprocals.md#stage-7-2) 已完成实验。[7.3 有界 Bessel 核](plans/plan-0043-radial-kernels-and-reciprocals.md#stage-7-3) 已验收，Bessel 扩展缓存默认关闭。[7.4 已冻结 B2](plans/plan-0043-radial-kernels-and-reciprocals.md#stage-7-4)，保留独立幂表。[联合阶段 8 已验收并冻结 B3](plans/plan-0043-radial-kernels-and-reciprocals.md#stage-8-acceptance)。CI 矩阵标志 7，旧检查点需冷启动重建。[M1–M6 缓存策略待评审](plans/plan-0043-radial-kernels-and-reciprocals.md#radial-policy)。 |
| [Plan 0042 · 物理常数、单位换算与相对论派生量统一管理](plans/plan-0042-physical-constants.md) | [阶段 5 共享公式已验收，B1 已冻结](plans/plan-0042-physical-constants.md#stage-5)。5.1–5.3 各自相对修正版 B0 和阶段 4 均为 0 ULP。[阶段 7.4](plans/plan-0042-physical-constants.md#stage-7-4) 已通过三个基准的逐位对照，B2 已冻结。[联合阶段 8 已验收并冻结 B3](plans/plan-0042-physical-constants.md#stage-8-acceptance)。CI 矩阵标志 7，旧检查点需冷启动重建。 |
| [Plan 0039 · wfn-merge 径向轨道重标号与正交合并](plans/plan-0039-wfn-merge.md) | [wfn-merge](../src/apps/wfn-merge/README.md) 已实现选择、预检、受保护合并和 V3 交接核验。Cd I 已完成 F、V 四模型小空间检验，完整 AS7 对照待服务器运行。 |
| [Plan 0038 · CI 跨同位素复用、MCDHF 角系数导入与单 J 共同前缀](plans/plan-0038-ci-isotope-restart.md) | [A11 第四版验收](plans/plan-0038-ci-isotope-restart.md#a11-results)通过两套 Ni I 和单 J 专项，586 份对照为 0 ULP。[A12 主包](plans/plan-0038-ci-isotope-restart.md#a12-results)完成 56 份同输入对照，AS3 pairs 第二次回本，角源读放大及 AS6 压力项待跟进。[A9 径向预算交接待实施](plans/plan-0038-ci-isotope-restart.md#radial-handoff)。 |
| [Plan 0029 · 离散能量变分、动能求积与 Slater 互易性](plans/plan-0029-scf-discrete-variation.md) | P2、P3b。分解固定 CI 的方向导数，检验同一离散泛函的方程一致性。 |
| [Plan 0030 · 径向边界、高 κ 稳定性与正交约束](plans/plan-0030-scf-radial-boundaries.md) | P2、P3b。复核 5d 试解尺度、同 κ 旋转和高 κ 的起始与匹配。 |
| [Plan 0031 · 停止后漂移、候选判据与在线复验](plans/plan-0031-scf-stopping-validation.md) | P1、P3a–P3c。区分首次双通过与后续失守，验证独立探针、重启和留出样本。 |
| [Plan 0032 · LBL 父层传递与谱学轨道选择性弛豫](plans/plan-0032-mcdhf-lbl-relaxation.md) | P5。先验证父层文件实际传递，再固定 CSF 比较弛豫范围。 |
| [Plan 0033 · 自然轨道与针对性关联轨道](plans/plan-0033-mcdhf-targeted-orbitals.md) | P6。分开检验自然轨道、极化、分组态和分区轨道集。 |
| [Plan 0034 · SCF 阻尼、加速与轨道调度](plans/plan-0034-scf-acceleration-scheduling.md) | P4、P7。[稳定性开发已结项](plans/plan-0034-scf-acceleration-scheduling.md#稳定性开发结项)。[默认阻尼已切换为 adaptive](plans/plan-0034-scf-acceleration-scheduling.md#默认阻尼切换)，保留 relative 对照。[Cd 双宇称生产验证](plans/plan-0034-scf-acceleration-scheduling.md#cd-双宇称完整生产验证)通过，[Job 162 详细诊断验证](plans/plan-0034-scf-acceleration-scheduling.md#job-162--cd-偶-as5-详细诊断验证结项)已结项。[Job 167 Zn 奇 AS3 尾端失败](plans/plan-0034-scf-acceleration-scheduling.md#job-167--zn-奇-as3-有源尾端失败)已复现。[Job 164 Zn 共同末点对照](plans/plan-0034-scf-acceleration-scheduling.md#job-164--zn-奇-as3-共同末点对照)和[Job 165 Cd 共同末点对照](plans/plan-0034-scf-acceleration-scheduling.md#job-165--cd-偶-as5-共同末点对照)通过。[独立 TF 起点的 Zn AS1–AS3](plans/plan-0034-scf-acceleration-scheduling.md#zn-独立-tf-起点的三层对照)复现 A 失败，B 三层双通过。[方法 3 共同末点已正式接入](plans/plan-0034-scf-acceleration-scheduling.md#方法-3-共同末点正式接入)，新构建的完整分层计算和物理量待验。 |
| [Plan 0035 · 跨体系数值与物理性质验收](plans/plan-0035-mcdhf-observable-validation.md) | P8。分开评估能级、HFS、同位素位移和跃迁，报告适用范围。 |
| [Plan 0027 · 暂缓的 SCF 数值方法与调度试验](plans/plan-0027-deferred-scf-methods.md) | 仅保存 D3、D4、容差、约束 Newton 与轨道跳过的重启条件和试验设计。 |
| [Plan 0025 · isotope_mpi 直接计算优化与同位素角缓存的 C 可读格式](plans/plan-0025-isotope-mpi-direct-calculation.md) | 阶段 G 已切换[一体与二体缓存](implemented/design-0034-cache-restart-mcp-names.md#isotope-stream)，通过独立 C 和串行、MPI 合成 I/O 回归。真实算例采用 Ge I VV2 多根验证和 P3 CV+VV AS5 偶宇称 e-RCI 性能测试。 |
| [Plan 0024 · 按程序与阶段管理内存和 I/O](plans/plan-0024-adaptive-memory-management.md) | 分窗 CSC 已投产。[公共预算旁路对照](implemented/design-0048-adaptive-memory-management.md#budget-comparison)和[逐 rank 台账](implemented/design-0048-adaptive-memory-management.md#rank-ledger)已在 Cd AS6 单块核对，保留原授权。跨块、受限资源与选窗待验。见[历史实验去向](plans/plan-0024-adaptive-memory-management.md#8-排序与归并改进计划)。[径向缓存 M1–M6 待实施](plans/plan-0024-adaptive-memory-management.md#radial-memory)。 |
| [Plan 0023 · Fortran 跨编译器性能可移植性与 MPI 角系数 I/O](plans/plan-0023-fortran-performance-portability-and-angular-io.md) | 待实施。以 Ni I 六份回传结果为基线，先验证 ifx 输出缓冲和 AOCC 写入行为，再评估临时通道批量读写、计算热点及下游数值一致性。 |
| [Cd AS6 作业 176 的补算与分段读取核验](reviews/evidence-0133-cd-as6-scf-recovery.md) | 34 轮双收敛、收缩预算、读段覆盖率及与历史混合向量和径向轨道的逐位比较。 |
| [Plan 0023-3 · 跃迁角系数、带符号振幅与跃迁率](plans/plan-0023-3-transition-angular-storage.md) | 已完成 D3 联合生成和 D4 逐类型收缩，保留合并 CSV。分类型报告、下游适配和独立验收待做。 |
| [Plan 0021 · 运行时正确性与大规模原子结构计算联合审计](plans/plan-0021-runtime-correctness-and-scaling.md) | 实施中。D1–D4 已修复，GNU、oneAPI、AOCC 的本机 Release 定向回归各通过 76 项。D5–D9 已完成本机合成回归和 Zn I 奇宇称 AS2 对照，直接解与初猜上限改为 2000。完整轨道自洽性、大体系和跨节点仍待验。 |
| [Plan 0020 · 修复 MPI Davidson 基向量分叉](plans/plan-0020-mpi-davidson-consistency.md) | CI 三种存储路径与 MCDHF 已接入共用驱动。本机完成 1、2、4 rank 回归、跨库回放与 Zn I 对照，Ge I 的 48 rank 续算待验。 |
| [Plan 0017 · 在 MCDHF 轨道优化中实现二阶微扰](plans/plan-0017-rsmbpt-csf-selection.md) | 草案。用当前轨道估计二阶关联贡献，动态选择 CSF 并反馈到 EOL 混合系数、轨道势与下一轮轨道优化。串行和 MPI 均待实现与验证。 |
| [plan-0003-rmcdhf-mpi-stall-diagnostics.md](plans/plan-0003-rmcdhf-mpi-stall-diagnostics.md) | 复用同服务器作业 47，作业 54 候选版完整收敛耗时减少 32.63%，最终文件哈希相同。作业 53 的 48 个 rank 仍均采到 D，矩阵组装与收缩扫描是后续目标。 |
| [plan-0001-radial-grid-validation.md](plans/plan-0001-radial-grid-validation.md) | 待执行；修改脚本已实现，文档配置已核查；D/L/O/ACCY 和生产模型物理验收仍待执行。 |

## 分析与验证证据

| 文档 | 范围与状态 |
| --- | --- |
| [Plan 0038 · A12 单节点生产大例验收](reviews/evidence-0170-plan-0038-a12.md) | Cd 两核与 12 组稀疏遍历计时，区分缓存回本、角源读放大、SCF 与下游数值、Ni 事务及待验压力项。 |
| [Plan 0038 · A11 单 J 与多来源验收](reviews/evidence-0169-plan-0038-a11.md) | 26 组逐对与稀疏遍历对照，核对方向、筛零与分源覆盖，分别报告装配、墙钟、内存和 I/O。 |
| [Plan 0038 · A8–A10 第三版统一回归](reviews/evidence-0168-plan-0038-a8-a10.md) | 有效 P/Q 探针、资源预算和分页校验，192 次换核计时与第二版同布局对照。 |
| [Plan 0038 · 第二版 Ni I 回归与开销](reviews/evidence-0167-plan-0038-followup.md) | CTest 20/20，Davidson 4/4。[八组汇总](reviews/evidence-0167-plan-0038-followup.md#finish-53)记录有效 Q 失效、192 次计时、建库和回放取舍。 |
| [Plan 0038 · Ni I 两轮回归](reviews/evidence-0166-plan-0038-ni-reuse.md) | 两轮主回归各 8/8，32 组换核对照，缓存占用和计时。[LBL 补跑](reviews/evidence-0166-plan-0038-ni-reuse.md#lbl-retry)后附加 CTest 合计 20/20 通过。 |
| [Plan 0038 · A1 容量计量](reviews/evidence-0165-ci-capacity-audit.md) | 64 位统计、合成分片和已有 Ni I 数据的候选容量及可恢复率。 |
| [Plan 0038 · N3 数值身份迁移](reviews/evidence-0164-final-numerical-identity.md) | 角缓存与 CI 新旧隔离、8 组冷算、16 次续算和工作流验证。 |
| [Plan 0038 · Final 接入与 Ni I 回归](reviews/evidence-0163-final-angular-integration.md) | 1042 和 53 CSF 的串行及双 rank MPI 对照、逐项差异和缓存边界。 |
| [Plan 0038 · 非对角 T 与阈值敏感项](reviews/evidence-0162-ni-transfer-screening.md) | 53 CSF 的 Ni I 数值算例。独立核对 406 个非零 T、5278 个直接单极项及下游差异。 |
| [Plan 0038 · CI 角筛选数值对照](reviews/evidence-0161-ci-angular-screening.md) | N0 流式比较、N1 旧行为回归和 N2 五块 Ni I 的阈值、下游性质及资源差异。 |
| [应用入口与诊断分离的阶段证据](reviews/evidence-0158-application-separation.md) | Plan 0040。Check、Release 和纯串行三组完整回归，14 组数值对照、发布边界、性能与历史失败。 |
| [spin-angular 原生源码分离与计算复核](reviews/evidence-0157-spin-angular-native-sources.md) | [Plan 0040-1](archive/plan-0040-application-separation-completed.md#plan-0040-1)。独立入口、编译隔离、48 次端到端对照、Ni I 接口、分窗复用、性能与既有配置失败。 |
| [spin-angular 收集器与预算接口清理](reviews/evidence-0156-spin-angular-interfaces.md) | [Plan 0040-1](archive/plan-0040-application-separation-completed.md#plan-0040-1)。16 条目标告警清零，复核完整库与生成器的接口、内存授权和固定布局逐位结果。 |
| [spin-angular 正式与诊断程序对照](reviews/evidence-0155-spin-angular-separation.md) | [Plan 0040-1](archive/plan-0040-application-separation-completed.md#plan-0040-1)。Ge I 偶 AS0 和 Zn I 奇 AS1 在各自布局内四路逐位一致。记录跨布局差异、计时、资源和验证范围。 |
| [Cd I 四模型闭合对照](reviews/evidence-0154-cd-four-model-closure.md) | Plan 0039 第四阶段。两套母集、两核素、12 条精确补项及 138 条极化扩展的小型分组验证和交互项。 |
| [Cd I 独立芯极化轨道局部检验](reviews/evidence-0153-cd-independent-polarization-orbitals.md) | Plan 0039 第四阶段。小空间联合停止、36 组投影、受保护重读、12 条闭合缺项与大规模验收边界。 |
| [跃迁单电子张量的公共准备](reviews/evidence-0152-transition-tensor-preparation.md) | Plan 0023-3 D2。占据和耦合复用、单阶与多阶逐位对照、A2 复核及 E.2 计时。 |
| [跃迁 MPI 分片发布与故障恢复](reviews/evidence-0151-transition-shard-publication.md) | Plan 0023-3 E.2。逐多极同步、预算、同一文件句柄、失败重跑及 E.1 对照。 |
| [跃迁角缓存身份与消费前检查](reviews/evidence-0150-transition-cache-identity.md) | Plan 0023-3 E.1。版本 2 协议、损坏注入、A2 载荷逐位对照与 D1 探测计时。 |
| [跃迁算符与块目录](reviews/evidence-0149-transition-operator-directory.md) | Plan 0023-3 D1。请求去重、块级选择、A2 数值回归和 C3 配对计时。 |
| [jj2lsj 的 f⁶ 重复项与 f⁸ 粒子–空穴对应](reviews/evidence-0148-jj2lsj-f6-f8-term-audit.md) | Plan 0023-6 §5.0。75 个合成块逐位一致。[Gd I 归档回放](reviews/evidence-0148-jj2lsj-f6-f8-term-audit.md#gd973-replay)中 34/40 个能级实例的展开有变化，主标签及唯一标签指派不变。 |
| [跃迁暂存布局与固定轨迹对照](reviews/evidence-0147-transition-staging-layouts.md) | Plan 0023-3 C3。按对和逐贡献四列的等预算对照、A2 逐位复核、C2 计时与分页回读对照。 |
| [跃迁有界暂存与按需溢写](reviews/evidence-0146-transition-pair-staging.md) | Plan 0023-3 C2。不同容量下的落盘前缀、内存尾批、A2 逐位复核及 C1 性能对照。 |
| [跃迁发射计数与单遍回读](reviews/evidence-0145-transition-emission-counts.md) | Plan 0023-3 C1。保持暂存格式，按 A2 逐位验证并与 B 交替计时。 |
| [跃迁稳定计数排序](reviews/evidence-0144-transition-stable-sort.md) | Plan 0023-3 B。Ni 串行首次保存含读排序缩短 51.77%，端到端缩短 17.72%。 |
| [跃迁分段计时与瓶颈](reviews/evidence-0143-transition-a3-profile.md) | Plan 0023-3 A3。A2 的五种缓存状态、配对筛选、两遍暂存回读、查尾和 MPI 等待对照。 |
| [跃迁 Bessel 修复与 A2 数值基线](reviews/evidence-0142-transition-bessel-a2.md) | 五步回归、独立 Bessel 表及带符号矩阵元与跃迁率对照，记录同布局逐位结果及边界差异。 |
| [跃迁原版冻结与球 Bessel 复核](reviews/evidence-0141-transition-baseline-bessel.md) | Plan 0023-3 A0/A1。64 次冷启动、6 次轨迹对照及独立径向复核，区分 MPI 跨布局差异与数值缺陷。 |
| [SCF 实验 112–124 索引](reviews/evidence-0093-scf-experiment-register.md) | 按原 Plan 0022 §1.1–1.13 追溯作业与证据。 |
| [Zn 与 Cd 径向对照](reviews/evidence-0094-scf-radial-controls.md) | 原 Plan 0022 §5 的历史平台、父层、方法与网格。 |
| [Cd I 偶 AS1 作业 110](reviews/evidence-0073-cd-i-as1-slater.md) | 两个不同交换伙伴被合并为第一项的两倍。逐槽重建解释三态三个方向的双电子差额。 |
| [Cd I 偶 AS1 交换源修复](reviews/evidence-0074-cd-i-as1-exchange.md) | 复验作业 110 三态，双电子差额降至 1.23e−12 Eh/rad 以内。重算后原始误差仍超限，七根间隔最多改变 99.17 cm⁻¹。 |
| [Cd I 偶 AS1 修复后的平台](reviews/evidence-0075-cd-i-as1-exchange-plateau.md) | 5p− 峰值主要来自冻结投影，5d− 主要来自尺度偏差。离线比较第 12 和 36 轮的后续漂移。 |
| [Cd I 偶 AS1 作业 111](reviews/evidence-0076-cd-i-as1-exchange-pair.md) | 自身 η 平台主要来自裁尾，跨方法差异仍在。p4 连续两轮无混合后 5d− 重新混合。 |
| [Cd I 偶 AS1 作业 112](reviews/evidence-0077-cd-i-as1-eta-replay.md) | 逐轮 η 分解。4f− 尾部主导三组全域平台，旧参考线下增加 η 未改变首次确认轮。 |
| [Cd I 偶 AS1 的 P1 停止对照](reviews/evidence-0078-cd-i-as1-stop-screens.md) | 作业 111、112 的三条轨迹、四档预算与两级 η 复验。A 加单根和间隔检查在 12 个开发情景均通过。 |
| [作业 114：Cd、Zn、Ni 强阻尼与同 κ 验证](reviews/evidence-0079-scf-strong-damping-transfer.md) | 113 实验包的 48 rank 回传。R5 在三个强阻尼组四档均提前确认，Zn 三档受根残差阻断，独立 η 待测。 |
| [作业 115 的 η 分解与 Ni 旋转导数](reviews/evidence-0080-scf-eta-and-ni-rotation.md) | 独立回放 256 态。区分强阻尼压步与裁尾平台，复核 R6/R7 和 3s–4s 允许旋转。 |
| [P2.1 历史窗口与剩余漂移](reviews/evidence-0081-scf-history-and-drift.md) | 114、115 的固定根对外推、等长后验窗口与连续预算复核。Cd 0.95 发现确认后第 59 轮才超限的反例。 |
| [作业 116 的两次裁尾与正交化](reviews/evidence-0082-scf-tail-stages.md) | 364 个固定场快照。分离阻尼、三次归一化、伙伴投影及裁尾交互，核对 P2.1 迟发超限。 |
| [实验 121 的交换积分、动能与求积起点](reviews/evidence-0089-scf-exchange-kinetic.md) | SLURM 129。交换次序差和动能反对称部分解释整周平均偏差。统一起点抑制二次谐波，Cd 737 点的平均偏差却增大。 |
| [实验 122 的共同内积与离散伴随](reviews/evidence-0090-scf-discrete-adjoint.md) | SLURM 142。联合修正降低整周平均偏差与峰值，剩余二次谐波受 H 重建差和抽样限制。 |
| [实验 123 的 Hamiltonian 累加精度](reviews/evidence-0091-scf-hamiltonian-precision.md) | SLURM 143。对角累加主导剩余二次谐波，实际平移减法精确。平移后合并补偿降低全部 36 组的 96 点谐波与峰值。 |
| [实验 124 的对角补偿与轨道传播](reviews/evidence-0092-scf-neumaier-downstream.md) | SLURM 144。平移后合并补偿与宽精度在本批矩阵和保存轨迹一致。原算法差异从第 0 轮 CI 传到第 1 轮 P/Q，未见换根。 |
| [实验 125 的大块 Davidson 与 MPI 对照](reviews/evidence-0096-scf-davidson-mpi.md) | SLURM 146。部分选根、块内非等权与 48 rank 下，late 和 wide 的保存轨迹一致。Cd 跨权重阻尼分叉已核查。 |
| [MPI 逐层优化的双收敛平台](reviews/evidence-0097-mpi-lbl-constraint-screen.md) | Cd AS1 的 5p− 冻结投影与 5d− 尺度偏差可分离。0.95 强阻尼下，投影峰值仍会早于迟发漂移通过。 |
| [同态响应、历史保护和实验 126 补点](reviews/evidence-0098-scf-constraint-history.md) | 已对齐 Cd 相对阻尼第 12、13 轮与独立响应。保留 0.95 的迟发漂移反例。 |
| [实验 126 的 Cd 强阻尼补点](reviews/evidence-0099-scf-constraint-supplement.md) | SLURM 133。未阻尼主体响应与接受步相差约 20 倍，后续小步持续同向。两轮最大 η 无法同时保留 Zn 正常确认和排除 Cd 早停。 |
| [MPI 约束峰值与因果余程估计](reviews/evidence-0100-scf-causal-drift.md) | 开发回归保留 Zn 第 19 轮、拦截 Cd 0.95 第 360 轮且允许第 449 轮。近平台失稳和独立留出仍待核验。 |
| [Grant 匹配与同 κ 投影](reviews/evidence-0101-scf-origin-projection.md) | 作业 112、116、133 的 3970 条振幅重建。原点稳定仍可有径向主体响应。 |
| [Cd AS0 三档网格复核](reviews/evidence-0102-cd-as0-projected-grid.md) | 区分投影前近六阶平台、投影后数值分辨率和跨网格离散差异。 |
| [P3a 二维容差扫描](reviews/evidence-0103-scf-orbital-tolerance-scan.md) | 256 组开发对照，九条生产估计与一条完整独立探针。记录候选确认、漂移及缺测。 |
| [P3a 第一批锚点核验](reviews/evidence-0104-p3a-anchor-replay.md) | 作业 135 与本机 AS0。直接振幅核验、两处生产估计分叉及 Cd 5p 尾段归因。 |
| [P3a 第二批临界状态](reviews/evidence-0105-p3a-critical-replay.md) | 作业 136 与本机 AS0。61 个补点、主体与尾段、相邻确认、余程及早期缺口。 |
| [P3a 第三批首次确认](reviews/evidence-0106-p3a-prefix-confirmation.md) | 作业 137 交错回放 176 个状态，排除 342 个更早相邻对，复核十条轨迹的全部可见余程。 |
| [Cd AS1 强阻尼长期后验](reviews/evidence-0107-cd-as1-long-drift.md) | 作业 138 复现 114 的 0–500 轮快照，476 确认后间隔、原点和单根依次迟发越界。 |
| [P3a adapt10 首次确认](reviews/evidence-0108-p3a-adapt10.md) | 作业 139 补齐 21 点。十条开发轨迹余程均在比较线内，Zn 原点余量和预测低估仍需独立复核。 |
| [Zn 奇 AS2 长期后验](reviews/evidence-0109-zn-as2-long-drift.md) | 作业 140 延至 1000 轮，32 轮确认后 6s 原点余量 1.74%，预测低估约 814 倍。 |
| [Zn 奇 AS2 Davidson 对照启动故障](reviews/evidence-0110-zn-as2-ci-startup.md) | 作业 141 在保存初态前中止，13 条分支均无结果。原包失败记录。 |
| [Zn 奇 AS2 Davidson 精度对照](reviews/evidence-0111-zn-as2-ci-response.md) | 作业 142 复现 140，B3 更新与 6s 峰值联动，全程收紧改善余程，早期成本需单列。 |
| [Cd 偶 AS0 驻定性与恢复](reviews/evidence-0112-cd-as0-stationarity.md) | 三档网格的固定 CI 导数、原始峰值分解和九组恢复。 |
| [Cd 偶 AS0 离散一阶变分](reviews/evidence-0113-cd-as0-discrete-variation.md) | 区间传播、DEFCOR、动能伴随差和 Slater 互易差的逐项核对。 |
| [Cd 偶 AS0 八阶 DEFCOR](reviews/evidence-0114-cd-as0-defcor.md) | 七阶区间项消去、延迟迭代稳定性、两种边界与三档网格。 |
| [Cd 偶 AS0 显式 ACCY=H⁶](reviews/evidence-0115-cd-as0-defcor-accy.md) | 八阶 DEFCOR 的 joint、joint2 实际停止与严格轨迹对照。 |
| [G0 的 1s 原点与能量求积](reviews/evidence-0116-cd-as0-1s-origin.md) | 原点容差、径向能量估计、匹配、裁尾和正交对照。 |
| [Cd 偶 AS0 原点局部精度](reviews/evidence-0117-cd-as0-local-origin.md) | 高 κ 原迭代稳定性、分块误差界、直接解和三档实跑。 |
| [Cd 偶 AS0 六点积分与传播交界](reviews/evidence-0118-cd-as0-origin-join.md) | 规则首项的误差传递、首区间归因和三档交界点对照。 |
| [高 κ 向外传播起点](reviews/evidence-0119-high-kappa-outward-start.md) | 首步矩阵、延迟反馈、Cd 偶 AS1 全 SCF 与 AS1–AS3 冻结场。 |
| [Cd 偶 AS0、AS1 起点配对](reviews/evidence-0120-cd-even-outward-pair.md) | 统一 T6 与按 κ 选择的 100 轮轨迹、原点系数和联合确认后漂移。 |
| [SCF 稳定性结项审查](reviews/evidence-0121-scf-stability-closeout.md) | Plan 0034 的边界修正、合成回归、历史结果回放和生产验证范围。 |
| [分窗角系数、串行预读和连续 LBL 核对](reviews/evidence-0132-angular-storage-closeout.md) | Plan 0023-1 结项证据。保留中间量、Ge 跨布局、大文件、故障重建、告警及失败记录。[作业 214](reviews/evidence-0132-angular-storage-closeout.md#job-214)两路均第 33 轮联合收敛，8 根和 39 条轨道逐位一致。 |
| [角系数分窗与离线统计](reviews/evidence-0131-angular-windowed-csc.md) | AS6 八种窗宽对比。作业 177 无外排，179 复用分片后 SCF 耗时缩短 35.54%，均在第 34 轮双收敛。含[默认值与迁移](reviews/evidence-0131-angular-windowed-csc.md#12-默认值与迁移)、[181 单层验收](reviews/evidence-0131-angular-windowed-csc.md#13-作业-181-默认值验收与-lbl-生产范围)和[182 的 Zn-67 相邻层复用与全算对照](reviews/evidence-0131-angular-windowed-csc.md#14-作业-182-zn-67-相邻层复用与全算对照)。 |
| [Hamiltonian 首次写入与跨轮复用评估](reviews/evidence-0139-hamiltonian-first-write.md) | Plan 0024 P0-2。记录行号借还与窗口复用的本地回归，区分作业 209 的清零实测和跨轮保留的容量估算。后续测试暂缓。 |
| [Cd AS6 作业 209 对照 203](reviews/evidence-0138-cd-as6-j3-reuse.md) | Plan 0024 P0-2。行号借还使 SCF 登记峰值减少 32.381 GiB。分窗复用减少分配，同时提高节点登记峰值。核对页驻留、缺页、实际读取、用时和终态字节。 |
| [Cd AS6 作业 203 匿名页与缺页](reviews/evidence-0137-cd-as6-j3-pages.md) | Plan 0024 P0-2。作业 189 的 11 个目标 rank 首次热启动正残差未复现。核对缓存释放、行号复制与矩阵清零，区分进程、数组和全机交换证据。 |
| [Cd AS6 作业 189 单块共存峰值](reviews/evidence-0136-cd-as6-j3-ledger.md) | Plan 0024 P0-2。3⁺ 块 48 rank，修正外部采样单位后核对窗口、缓存与求解器残差，区分首次和重复装配。两轮到上限。 |
| [逐 rank 对象台账](reviews/evidence-0135-rank-memory-ledger.md) | Plan 0024 P0-2。分窗、预读、组表与 Davidson 合成检查，分开核对共存容量、扩容、映射、失败和待写入量。 |
| [公共预算旁路与作业 176 回放](reviews/evidence-0134-budget-comparison.md) | Plan 0024 P0-2。串行与 MPI 约束对照、历史申报量与分阶段模型、实测数组和未标定边界。 |
| [按矩阵位置直接写出角系数](reviews/evidence-0130-angular-position-order.md) | Plan 0024 的替代布局分析。作业 175 容量模型、两种求和的顺序和合成访存对照。 |
| [Cd AS6 作业 175 与收缩预检复算](reviews/evidence-0129-cd-as6-hybrid-replay.md) | Plan 0024 四块混合封池实测、遍历写回、初始对角化后的误拒和隔离恢复条件。 |
| [I12 临时排序流本机对照](reviews/evidence-0128-i12-local-io.md) | Plan 0024 生成期 A–F 和两组对齐对照，区分突发写入、排序后立即归并和强制写回。 |
| [CI、同位素和双正交变换的内存试验](reviews/evidence-0127-ci-isotope-biorth-memory.md) | CI 存储与重启计量、共享索引和缓存重建试验、合成检查及离线分析。 |
| [角系数封池和 MCDHF 内存观测](reviews/evidence-0126-angular-memory-redesign.md) | Plan 0024 第二轮尾部试验、分阶段对账、SCF 缓存与矩阵旁路模型，限合成验收。 |
| [Cd I AS6 外排、写回与内存预算](reviews/evidence-0125-cd-as6-memory.md) | Plan 0024 实施沿革、作业 168–171 和 [174 的现场复核](reviews/evidence-0125-cd-as6-memory.md#作业-174-正式页池的阶段复核)，含第 3 块逐 rank 尾部回放。早期算例见[证据 0057](reviews/evidence-0057-cd-i-angular-memory.md)。 |
| [统一运行输出验收](reviews/evidence-0123-runtime-output-acceptance.md) | Plan 0026 §5.6。25 个目标，121 条运行记录，含三种 MPI 布局和迁移前后同布局文件对照。 |
| [运行输出基线与消费者清单](reviews/evidence-0122-runtime-output-baseline.md) | Plan 0026 §5.1。两份冻结快照各 61 条夹具记录，覆盖成功、预期失败、续算、导出和 SCF 停止分支。 |
| [实验 120 的冻结轨道重采样与直接单极积分次序](reviews/evidence-0087-scf-monopole-reciprocity.md) | SLURM 126。变分密度在外时对角 F⁰ 的导数差降至分辨限，整体仍有余差。供体回插重现 1179 点偏差，737 点存在伙伴间抵消。 |
| [实验 119 的旋转能量导数和求积互易性](reviews/evidence-0086-scf-rotation-grid.md) | SLURM 125。原网格 Cd 非零斜率获能量验证。1179 点上 Ge、Zn 的场和能量导数异号，冻结满占据直接单极项解释了差异中的主要二次谐波。 |
| [⁶⁷Zn I 分列流验收与冻结交付](reviews/evidence-0095-zn-biorthogonal-cols.md) | 作业 130、132。两版产物逐字节一致，AS2 已冻结。完整规模含读写排序缩短，总耗时未见稳定改善。 |
| [⁶⁷Zn I 双正交堆排序与稳定计数排序](reviews/evidence-0088-zn-biorthogonal-stable-sort.md) | 作业 127、128。完整规模含读写排序耗时下降 24.30%，未观察到端到端加速。AS2 首差已复现。 |
| [⁶⁷Zn I 双正交占据切换与缓存恢复](reviews/evidence-0085-zn-biorthogonal-acceptance.md) | 作业 123、124。AS2 发现同键变序，完整规模未证实加速。两版轨道相同，CI 存在位差。 |
| [实验 118 的 Ge、Cd、Zn 乘子回归](reviews/evidence-0084-scf-multiplier-pairs.md) | SLURM 122。Ge 补齐冻结约束后两组旋转导数显著下降。Cd 在 48 进程下曾漏掉四项，分摊前筛选恢复径向一致性，旋转平台仍在。 |
| [作业 117 的 Ni I 联合驻定性](reviews/evidence-0083-ni-rotation-stationarity.md) | 原顺序下 3s–2s 冻结约束主导旋转平台。正交反序可使导数抵消，补齐两项同时降低径向缺陷。B90 的提前确认仍存在。 |
| [Cd I 偶 AS1 作业 109](reviews/evidence-0072-cd-i-as1-gradient.md) | 固定 CI 差分与同方向投影对照。5p−、5d−、6s 的主要差异集中在双电子余量。 |
| [Cd I 偶 AS1 作业 108](reviews/evidence-0071-cd-i-as1-probe.md) | 三份保存态同场试解及固定 CI 差分。自身 η 很小，5p−、5d− 仍有能量下降方向。 |
| [Cd I 偶 AS1 作业 107](reviews/evidence-0070-cd-i-as1-method34.md) | 分别切换 5p−、5d− 到方法 4。5p− 冻结投影仍在，5d− 达标但中期漂移增大。 |
| [Cd I 偶 AS0 加权迹与变分方向](reviews/evidence-0069-cd-i-as0-trace-directions.md) | 两份保存态、六个方向、八档步长。方法 1 在四个外空间方向上的导数绝对值较小，核对残差投影符号。 |
| [Cd I 偶 AS0 同场交叉试解](reviews/evidence-0068-cd-i-as0-cross-probe.md) | 两份末轮保存态的自身与交叉 η 相差四至六个数量级，正逆序一致。仅限临时串行回放。 |
| [Cd I 偶 AS0 三档网格复核](reviews/evidence-0067-cd-i-as0-grid-order.md) | 统一容量 983。18 条轨道的末轮原始误差均呈近六阶趋势，3p− 的 S/H⁶ 约为 15。 |
| [Cd I 偶 AS0 网格对照](reviews/evidence-0066-cd-i-as0-grid-pair.md) | G0 扩容复现历史轨迹，G1 的 3p− 原始误差降至 G0 的 26.43%。两档不足以确定收敛阶。 |
| [Cd I 偶 AS0 谱学方法配对](reviews/evidence-0065-cd-i-as0-radial-methods.md) | 方法 1、2 各 100 轮。方法 2 消除 3p−、4p− 平台，末轮 6s 仍超限。记录阻尼分支、七根间隔差与保存态漂移。 |
| [SCF 停止规则离线对照](reviews/evidence-0064-scf-offline-stopping.md) | Plan 0019 与 0022。复核 400 轮生产记录和 229 次同轮评价。严格阻尼守卫将 Cd AS1 确认点从 12 推迟到 36，未标定用途预算。 |
| [Cd I 偶 AS0 全谱学轨道重启](reviews/evidence-0063-cd-i-as0-joint2-restart.md) | Plan 0019 与 0022。500 轮轨道判据均超限，记录原始尺度偏差、保存态漂移与非默认回放缺口。 |
| [Cd I、Zn I 回传与 AS0 来源](reviews/evidence-0062-scf-cd-zn-return-and-parent-orbitals.md) | 作业 105、106。AS1 超限机制、逐轮漂移、冻结轨道传递和判据迁移。 |
| [Zn I 停止点漂移和 Cd I 复验准备](reviews/evidence-0061-scf-drift-and-calibration-inputs.md) | Plan 0022 D。复读历史数据，记录门槛敏感性和手动服务器输入。独立残差尚未标定。 |
| [同轮保存态评价微型回归](reviews/evidence-0060-scf-snapshot-assessment.md) | Plan 0019 P3–P4 与 Plan 0022 C。串行和 MPI 重建 Hamiltonian，复核逐根残差、无阻尼固定点、两类方程残差和边界。 |
| [EOL 同轮快照与场重建微型回归](reviews/evidence-0059-scf-snapshot-replay.md) | Plan 0019 P2 与 Plan 0022 A、B。串行及 MPI 1、2、4 进程同布局采集开关和场重建对照，另列跨布局位差。 |
| [Cd I 偶 AS1 的 SCF 误差平台](reviews/evidence-0058-cd-i-as1-scf-plateau.md) | Plan 0019 与 0022。AS1 第 100 轮能量通过，5p− 和 5d− 超限。三层末态文件检查及后续诊断边界。 |
| [Cd I 角系数与自适应内存联合验收](reviews/evidence-0057-cd-i-angular-memory.md) | Plan 0023-1 与 0024。作业 101 记录旧序位差和 AS3 外排收益。作业 103 定位预算开销，104 的 AS2 复核通过 21 组，修复后配对耗时相对 H 为 +0.253%。 |
| [Zn I 轨道误差平台与独立径向残差](reviews/evidence-0056-zn-i-as2-radial-defects.md) | Plan 0021 E4 首阶段。分解范数和正交约束的影响，检查离散区间与导数残差，说明临时跳过轨道的风险。 |
| [Zn I 奇宇称 AS2 联合停止与逐轮诊断](reviews/evidence-0055-zn-i-as2-scf-stopping.md) | Plan 0021 E1–E3。复现第 9 轮能量停止，比较第 18、19 轮联合停止与 100 轮固定轨迹的能量、混合和径向变化。 |
| [Zn I 奇宇称 AS2 完整 MCDHF](reviews/evidence-0054-zn-i-as2-mcdhf-davidson.md) | Plan 0021 D8/E。分离冷启动、热启动与直接解耗时，比较能量、混合向量和径向 P、Q，记录能量先达标的停止路径。 |
| [Zn I 奇宇称 AS2 固定 CI 矩阵重放](reviews/evidence-0053-zn-i-as2-ci-rediagonalization.md) | Plan 0021 D8。四组参数下的求解耗时、内存、逐根残差与向量差异，支持 2000 阶默认边界。 |
| [CI 与 MCDHF 统一 Davidson 配置](reviews/evidence-0052-unified-davidson-options.md) | Plan 0021 D8 初版。保留当时的 4000 阶配置、四位根号输出及合成对照。现行阶数上限见证据 0053、0054。 |
| [Davidson 重入与 SCF 工作区释放](reviews/evidence-0051-davidson-reentry-and-scf-cleanup.md) | Plan 0021 D5–D9。回调失败、对角元保护、同参数与生产默认值对照、SCF 多次进入。 |
| [关联轨道方法 3 与 4 的局部切换](reviews/evidence-0050-correlation-orbital-method-switch.md) | Plan 0021 E/F。高频反馈、变分归一化、候选回退和阻尼相消。串行与 MPI 可选保护默认关闭。 |
| [原点求积与共用 SCF 策略](reviews/evidence-0049-scf-policy-and-origin-quadrature.md) | Plan 0021 E。积分适用域、离散弱形式试验、统一默认值及 Ni I、Ge I、Zn I 的三套工具链对照。 |
| [有向径向积分、乘子与同阻尼对照](reviews/evidence-0048-mcdhf-multiplier-controls.md) | Plan 0021 E。分解离散积分差，比较 Ni I 的两种乘子公式、额外轨道更新次数和双进程结果。 |
| [Davidson 选根、初猜与阻尼反例](reviews/evidence-0047-davidson-root-selection-and-damping.md) | Plan 0021 D1–D4。记录错根、Ritz 列不足、初猜失败传播和阻尼失正交的修复，含 201 次对照及 75 组串行与 MPI 结果比较。 |
| [三套工具链的 Release 回归与 I/O 修复](reviews/evidence-0046-runtime-cross-compiler-regression.md) | Plan 0021 A–C。记录 69 项清单、AOCC 退出死锁、ifx 报告格式、Workflows 跨行识别和二进制对照。 |
| [高 l 角动量与 Breit 积分](reviews/evidence-0045-breit-angular-limits.md) | Plan 0021 C。区分空通道、径向核相消、缓存键溢出与预制表容量，记录 Ni I 小块的能量和混合系数对照。 |
| [CI 工作区与 MCDHF 跨块偏移](reviews/evidence-0044-solver-dimensions.md) | Plan 0021 B。给出尺寸溢出边界、选根预检、MPI 分段传输和混合文件保护证据。 |
| [高 n 氢样轨道的归一化、级数与截尾](reviews/evidence-0043-hydrogenic-orbitals.md) | Plan 0021 A。对照原始 GRASP 与 RelAtom，区分整数阶乘、级数相消和网格范围误差。 |
| [串行 MCDHF 跳号选根与失败处理](reviews/evidence-0042-mcdhf-davidson-warm-start.md) | 4001 行合成块复现未初始化列导致的错根和超限结果继续传播。记录串行、MPI 回归与数学库差异。 |
| [Cd I 的 48-rank D 状态与 SCF 耗时](reviews/evidence-0040-cd-rmcdhf-d-state.md) | 作业 50/53 的 D 事件与整盘队列、I/O 压力及分阶段读量，作业 47/54 的完整墙钟、12 轮数值轨迹与最终文件对照。 |
| [Zn I 冻结侧势与收缩筛选](reviews/evidence-0041-zn-frozen-multiplier-potentials.md) | 75-CSF 算例的 13 轮 SCF 与归档及改动前 Suite 对照，覆盖乘子分支、调试输出和逐 rank 逻辑读取。 |
| [Cd I 的 C 版完整 EOL 收敛与作业内存](reviews/evidence-0039-cd-rmcdhf-c-convergence.md) | 作业 46、47 用 48 ranks 生成并复用 C 分片，第 12 轮正常收敛。记录完整能量、最终输出、作业及 step 峰值和有效限额。 |
| [候选版 Linux 24 配置与严格构建告警](reviews/evidence-0038-candidate-matrix.md) | 三轮 Linux 结果逐组对照。最新候选 `2224205d` 的 28 项边界告警全部消除，2,364 项次 CTest 通过。8 组 Release 通过原矩阵，8 组 Check 和 8 组 Audit 通过已审查预算的定向复验。 |
| [候选版共享库与 Linux 部署回归](reviews/evidence-0037-shared-library-deployment.md) | MPI 1/2/4 ranks 的空分区、分块与计数故障验证，以及 jj2lsj 的 1/2/4 线程和串行回退。三组定向 CTest 共 72/72。 |
| [类氦 Ni XXVII 的多电子双正交与 E1 跃迁](reviews/evidence-0036-multielectron-biorthogonal-e1.md) | 独立优化初末态的交叉重叠、两电子态重建和两规范带符号矩阵元；Check、Release 的串行与 2-rank MPI 对照。 |
| [Cd I 的 rangular_mpi 分段耗时与资源峰值](reviews/evidence-0035-cd-rangular-mcp-generation-resources.md) | 作业 44、45 用 48 ranks 完成 C、A 生成。A/C 的目录空间峰值为 1.702 / 1.772 TiB，逐 rank RSS 最大值同为约 3.132 GiB，记录了 step 内核峰值和采样边界。 |
| [Cd I 的 RMCDHF 自旋角系数冷态反序复跑](reviews/evidence-0034-cd-rmcdhf-mcp-cold-repeat.md) | 48 ranks 重生成 A/C 分片，再跑冷态 C→A。势系数读盘减少 98.60%，全 SCF 最慢 rank 墙钟缩短 87.12%，一轮 EOL 数值输出一致。 |
| [Suite 生成文件的命名、结构与读写关系](reviews/evidence-0033-output-file-formats.md) | 核对 25 个应用目标的输出，详列双正交轨道、混合系数、角缓存和重启文件，以及命名迁移建议。 |
| [辐射跃迁的选择定则、弱线与相位](reviews/evidence-0028-radiative-transition-lines.md) | 单电子 E1/M1、E3 两规范及 M2 非零谱线、禁戒和相消弱线、能差与相位，以及 Ni I 九根的 M1/E2 谱线。 |
| [Landé 因子与混合态身份](reviews/evidence-0029-lande-g-factors.md) | 三个单电子 LS 态、Ni I 九根的 MCDHF 与固定轨道 CI 匹配，以及两个算符在各 rank 的局部矩阵元和归约。 |
| [密度矩阵、自然轨道与性质输入身份](reviews/evidence-0032-density-natural-orbitals.md) | 单电子统计权重与简并投影、Ni I 九根的串行和 MPI 1/2/4-rank 对照，以及 RIS4 错 J、FICAL 点核回归。 |
| [同位素质量位移、场位移和两态差](reviews/evidence-0031-isotope-shifts.md) | 单电子解析对照，Ni I 九根 MCDHF 与 CI 的逐线核对，以及角缓存身份、交换同位素和截断报告回归。 |
| [超精细常数与非对角元相位](reviews/evidence-0030-hyperfine-constants.md) | 单电子 A、B 与 F 分辨能移的解析对照，Ni I 九根 MCDHF 与 CI 的态匹配、符号翻转及五路张量归约。 |
| [双正交轨道、态向量和角缓存](reviews/evidence-0027-biorthogonal-states-and-cache.md) | 串行与 2-rank MPI 的正逆序及不等维解析对照，错误基组缓存的波函数偏差和重算验证。 |
| [Zn I 多根 RMCDHF 收敛与逐 rank 内存](reviews/evidence-0026-rmcdhf-zn-multiroot.md) | 串行与双 rank 求解器的七根能量、混合系数、径向轨迹和峰值 RSS 对照。 |
| [RMCDHF 自旋角系数阶段 3 实测与续跑](reviews/evidence-0025-rmcdhf-mcp-phase3-benchmark.md) | Zn I AS2 在服务器 XFS 和本机同盘 Btrfs、XFS 的 A/C 实测，以及页驻留诊断与外部 Rust 静态库复用。[复跑入口与归档位置](reviews/evidence-0025-rmcdhf-mcp-phase3-benchmark.md#换机与继续测量) |
| [多 J 块自旋角系数容量与读写成本](reviews/evidence-0017-rangular-mcp-io.md) | 串行与双进程文件字节对照，48-rank 历史作业的容量和读写核算，以及面向 RMCDHF 的分块积分目录、每次密度更新后的流式收缩和验收方法。 |
| [evidence-0016-fortran-source-and-readme-review.md](reviews/evidence-0016-fortran-source-and-readme-review.md) | 已修复审查列出的 Fortran 命名、注释及 README 问题，记录串行和 MPI 回归。 |
| [evidence-0015-fortran-alias-audit.md](reviews/evidence-0015-fortran-alias-audit.md) | Fortran 导入重命名与旧命名兼容入口已清除，含迁移对照、旧接口拒绝验证及运行结果比较。 |
| [evidence-0014-native-csf-descriptor-validation.md](reviews/evidence-0014-native-csf-descriptor-validation.md) | 原生 CSF 输入迁移的功能回归、构建矩阵及告警门禁边界。2026-11-28 在 Suite `5e5cfe6d` 上完成 [V3 专项验收](reviews/evidence-0014-native-csf-descriptor-validation.md#v3-专项验收2026-11-28)，40/40 项 CTest 通过。 |
| [evidence-0012-fortls-fortitude-audit.md](reviews/evidence-0012-fortls-fortitude-audit.md) | 迁移前工具审查；基准 5806884；保留原静态扫描及解析边界。之后生产 CSF reader 已替换，不能将旧风险与计数当作当前状态。 |
| [evidence-0013-fortls-fortitude-rescan.md](reviews/evidence-0013-fortls-fortitude-rescan.md) | 工具对照证据；保留 S1–S4 后的解析器/编译器对照与检查边界；旧计数和 CSF 输入风险已由后续修改覆盖，不能直接作为当前执行清单。 |
| [evidence-0011-rmcdhf-mcp-precontraction.md](reviews/evidence-0011-rmcdhf-mcp-precontraction.md) | 已完成依赖与预收缩分析；普通 RMCDHF 的矩阵/势两条自旋角系数消费路径；EOL 动态密度限制、全冻结积分收缩为 H_fixed、角向模板和迭代期收缩缓存。数学可行性与现行支持分开，未改代码或运行收缩/SCF 实验。 |
| [evidence-0010-rangular-mpi-mcp-storage.md](reviews/evidence-0010-rangular-mpi-mcp-storage.md) | 已完成源码分析与文件压缩实验；普通自旋角系数的 rank/通道拆分、记录布局、临时峰值及 RMCDHF 读取约束；已有串行样本 Zstd 无损缩减 49.6%–64.5%，逐文件 SHA-256 一致。容器、分块压缩和冗余列号消除均未实施，生产 MPI/SCF 性能待测。 |
| [evidence-0009-rangular-reuse-benchmark.md](reviews/evidence-0009-rangular-reuse-benchmark.md) | 已完成输出与性能对照；独立构建修改前基准，两组数据各三轮，文本/描述符自旋角系数零容差及字节一致；合成样本命中 99.93%、整程 1.21×，现有 14,551-CSF 样本几乎不命中、慢约 37%；默认保持关闭。 |
| [evidence-0008-rwfnestimate-nan-diagnosis.md](reviews/evidence-0008-rwfnestimate-nan-diagnosis.md) | 根因已复现并修复，物理优化待验证；Ni/Zn 首次 h/i 的搜索上界变负，导致 SETPOT/TAIL 警告及 NaN 误报成功；记录数值链、suite 迁移、上游恢复；同步命名迁移及退役更新后，Release 全量 66/66 通过。 |
| [evidence-0005-rangular-mpi-openmp-benchmark.md](reviews/evidence-0005-rangular-mpi-openmp-benchmark.md) | 已完成单机性能与输出对照；基于 c5f36d2，M4 上 14,551 CSFs、33 次 Release 运行；8 并发 MPI 4.06 秒、OpenMP 10.56 秒；描述符主要加快输入，整程收益较小；串行/线程字节一致，MPI 零容差等价。 |
| [evidence-0006-rangular-mpi-openmp-x86-diagnosis.md](reviews/evidence-0006-rangular-mpi-openmp-x86-diagnosis.md) | 已完成 x86 性能诊断；基于 c47f4d4，23,459 CSFs 三轮：OMP 8 线程中位数 27.06 秒、MPI 8 进程 13.49 秒；38,461,197 项贡献零差异。隔离阶段探针确认并行范围、逐列批次等待和串行结果处理的限制；未修改生产计算代码。 |
| [evidence-0004-rangular-mpi-descriptor-benchmark.md](reviews/evidence-0004-rangular-mpi-descriptor-benchmark.md) | 已完成 MPI 描述符测量；同一 8-rank 程序、23,459 CSFs 复核三轮：输入含广播中位数 0.411→0.061 秒，整程 12.565→12.162 秒，约减少 3.2%；96 个自旋角系数文件与原 MPI 输出一致。 |
| [evidence-0003-jj2lsj-postprocessing-validation.md](reviews/evidence-0003-jj2lsj-postprocessing-validation.md) | 已完成验证；AS4 稳定排序及整理约 9.60→0.045 s，总耗时单次约减少 2.1%；AS4/AS1 输出一致，标签异步化经计时评估暂缓。 |
| [evidence-0002-jj2lsj-gd-i-validation.md](reviews/evidence-0002-jj2lsj-gd-i-validation.md) | 已完成验证；六套 Gd I 输入的 18 个输出文件一致；两个代表案例的 994,894 个 LS 系数在 4/8 线程下与串行逐位一致，包含真实提前停止路径。 |
| [evidence-0001-radial-grid-methodology-review.md](reviews/evidence-0001-radial-grid-methodology-review.md) | 已完成审查；源码审查和最小例程诊断已完成，文档建议已落实。旧 P 配置等问题描述有指定历史版本。 |

## 参考资料

| 文档 | 范围与状态 |
| --- | --- |
| [实验构建与运行环境复现规范](reference/design-0043-experiment-reproducibility.md) | R0–R2 对照、来源清单、首差定位和精度链。 |
| [SCF 质量指标与快照核验](reference/design-0040-scf-quality-metrics.md) | 数学定义、扩展验收清单和物理对照。 |
| [同 κ 轨道的非对角拉格朗日乘子](reference/design-0035-mcdhf-orbital-multipliers.md) | Plan 0021 E。推导差式与和式，核对冻结分支、旋转导数与相对占据差 0.1 附近的首轮不连续。 |
| [GNU 16.2 现行逐文件警告基线](reference/f2018/evidence-0160-gnu16-debug-removal.md) | 移除旧调试菜单后，16 个 Check/Audit 组合共 25,436 项编译。 |
| [GNU 16.2 计算与诊断分离基线](reference/f2018/evidence-0159-gnu16-application-separation.md) | 程序分离后的 16 个 Check/Audit 组合，含正式程序、诊断实现与测试。 |
| [GNU 16.2 分窗版本的逐文件警告基线](reference/f2018/evidence-0140-gnu16-windowed-angular.md) | 分窗版本的 16 个 Check/Audit 配置，844 个输入、12,632 项编译记录。见[诊断差异](reviews/evidence-0132-angular-storage-closeout.md#gnu-window-budget)。 |
| [GNU 16.2 目录迁移时的逐文件警告基线](reference/f2018/evidence-0124-gnu16-application-layout.md) | Plan 0037 的 16 个 Check/Audit 配置共 12,400 项编译记录，含生成源码。前后诊断按目标、源码位置和消息复核。 |
| [evidence-0019-gnu16-warning-baseline.md](reference/f2018/evidence-0019-gnu16-warning-baseline.md) | Plan 0016 在 Linux x86_64、GNU Fortran 16.2.1 上复核 16 个 Check/Audit 配置，涵盖 715 个源文件，保留同一源文件和目标的一条历史 MPI Audit 诊断。 |
| [evidence-0018-gnu15-warning-baseline.md](reference/f2018/evidence-0018-gnu15-warning-baseline.md) | GNU Fortran 15.3.0 的历史告警记录，包含当时 24 个配置的编译覆盖与诊断。 |
| [design-0032-lande-g-theory.md](reference/design-0032-lande-g-theory.md) | 理论参考；概念、ASF 与 LS 近似的参考草稿，不能划为功能实施计划。算符规范与系数尚未完整独立核对。 |

## 历史背景

| 文档 | 范围与状态 |
| --- | --- |
| [Plan 0041 · 单层 relatom.toml 参数与读取规范](archive/plan-0041-relatom-toml-input.md) | 2027-01-01 结项。[输入与续算](archive/plan-0041-relatom-toml-input.md#input-acceptance)和[完整 SCF 对照](archive/plan-0041-relatom-toml-input.md#scf-acceptance)通过，保留两组非收敛对照。现行用法见[配置手册](../manual/config.md)。 |
| [Plan 0040 · 计算入口与诊断分离实施归档](archive/plan-0040-application-separation-completed.md) | 合并 0040-1 至 0040-17 已完成的改动，保留各程序的输入约定、源码和测试入口。[S7 联合验收](archive/plan-0040-application-separation.md)于 2027-01-01 通过，见[三组回归与数值证据](reviews/evidence-0158-application-separation.md#s7-恢复验收)。 |
| [Plan 0038 原草案 · 固定轨道 CI 跨同位素重启](archive/plan-0038-ci-isotope-restart-original.md) | 已由[现行计划](plans/plan-0038-ci-isotope-restart.md)取代，保留原格式取舍、容量敏感性和验证方法。 |
| [Plan 0037 · RelAtom 源码目录、基础库改名与应用模块归属](archive/plan-0037-grasp-shared-module-ownership.md) | 2026-12-26 结项。9 组应用完成迁移，基础库现有 28 个模块。[实施记录](archive/plan-0037-grasp-shared-module-ownership.md#results)保留 24 个配置共 4,296 项次的跨运行核验。见[结项范围](archive/plan-0037-grasp-shared-module-ownership.md#closeout)、[依赖基线](archive/plan-0037-grasp-shared-module-ownership.md#dependencies)和[现行接口](implemented/design-0047-application-layout.md)。 |
| [Plan 0026 · RelAtom 统一运行输出模板](archive/plan-0026-unified-runtime-output-template.md) | 2026-12-26 结项。[稳定规范](implemented/design-0046-unified-runtime-output.md)、[迁移前基线](reviews/evidence-0122-runtime-output-baseline.md)和[验收证据](reviews/evidence-0123-runtime-output-acceptance.md)。 |
| [Plan 0036 · C 可读二进制流的公共写入基础设施与角系数迁移](archive/plan-0036-shared-binary-stream-writer.md) | 2026-12-26 结项。四阶段 12 项完成，独立提交 `b4916c8` 的 [GNU Release 验收](archive/plan-0036-shared-binary-stream-writer.md#standalone-acceptance)通过 243/243。文件布局与复用条件见[现行规范](implemented/design-0034-cache-restart-mcp-names.md)。 |
| [Plan 0019 · 当前阶段结项与旧章节导航](plans/plan-0019-wavefunction-quality-and-orbital-damping.md) | 原 P0–P8 对应的交付、后续计划与暂缓条件。 |
| [Plan 0019 结项前完整研究记录](archive/design-0045-plan-0019-research-record.md) | 冻结 a4289cb 版本的公式、历史进度、候选判据、作业与参考文献。 |
| [SCF 评价实施沿革](archive/design-0041-scf-implementation-history.md) | 原 Plan 0019 的阶段表、历史算例与实验结论。 |
| [SCF 报告与配对清单草案](archive/design-0042-scf-report-proposals.md) | 保留旧接口设计，当前验收不依赖统一驱动。 |
| [Plan 0023-6 · jj–LSJ 直接变换优化与磁盘缓存移除](archive/plan-0023-6-jj2lsj-transformation-storage.md) | 2027-01-02 结项。[首壳](archive/plan-0023-6-jj2lsj-transformation-storage.md#first-shell-acceptance)与 [9j](archive/plan-0023-6-jj2lsj-transformation-storage.md#nine-j-acceptance) 复用已完成。[非连续根号复验](archive/plan-0023-6-jj2lsj-transformation-storage.md#sparse-root-mismatch)通过，[四套 Gd I 的 f⁶ 回放](archive/plan-0023-6-jj2lsj-transformation-storage.md#gd973-replay)已完成。 |
| [Plan 0023-1 · 串行与 MPI 自旋角系数生成、存储和 MCDHF 读取](archive/plan-0023-1-spin-angular-mcdhf-sparse-storage.md) | 2026-12-29 GNU 单节点结项。Cd I AS6 性能、Zn-67 [同层恢复 3/3](archive/plan-0023-1-spin-angular-mcdhf-sparse-storage.md#slurm-results)和 [AS3 全算与复用求解](reviews/evidence-0132-angular-storage-closeout.md#job-214)通过。保留[厂商工具链暂缓条件](archive/plan-0023-1-spin-angular-mcdhf-sparse-storage.md#vendor-hold)与历史排序裁决。 |
| [Plan 0023-5 · 同位素位移的一体与二体角系数](archive/plan-0023-5-isotope-angular-storage.md) | 已归档。当时移除旧名回退，保留 `RISANG01` 格式，暂缓性能迁移。现行格式见[一体与二体缓存](implemented/design-0034-cache-restart-mcp-names.md#isotope-stream)。 |
| [Plan 0023-4 · CI 稀疏 Hamiltonian、断点续算与磁盘 Davidson](archive/plan-0023-4-ci-restart-matrix-storage.md) | 已归档。带标记 Stream 通过 Zn 串行及 Zn、Cd MPI 续算和 Ge 大规模冷算。归档时的无标记流完成构建与合成验证。现行格式见[RCI 重启](implemented/design-0034-cache-restart-mcp-names.md#rci-restart)。CSR 暂缓。 |
| [Plan 0023-2 · 双正交轨道与 CI 向量补偿变换](archive/plan-0023-2-biorthogonal-angular-storage.md) | 已完成并归档。当时的 `BIO-TRAN` 分列缓存通过[两套 Zn 逐位对照和单节点恢复验收](reviews/evidence-0095-zn-biorthogonal-cols.md)，已交付 AS2 冻结包。现行格式见 [BIO-COL2](implemented/design-0034-cache-restart-mcp-names.md#bio-tran)。 |
| [Plan 0018 · F2018 源码合规与可移植性收尾](archive/plan-0018-f2018-source-portability.md) | 2026-12-14 结项。修复 JJ2LSJ 续行超限，统一实数转换、文件错误处理和 SCF 状态管理，核对串行与 MPI 新旧文件互读。 |
| [Plan 0016 · RelAtom 路径容量与长路径支持](archive/plan-0016-path-length-capacity.md) | 2026-12-13 结项。定长路径入口支持 1024 字节。[Linux 补验](archive/plan-0016-path-length-capacity.md#linux-补验)通过 154 项严格 Check 测试和 16 组告警预算核对。 |
| [Plan 0015 · RelAtom 程序标准输出调整](archive/plan-0015-program-stdout-adjustments.md) | 2026-12-13 结项。统一 80 列终端输出、输入摘要与表格。[格式复查](archive/plan-0015-program-stdout-adjustments.md#2026-12-13-格式复查)通过 44 项定向回归，40 对结果文件逐字节一致。 |
| [Plan 0014 · RelAtom 标准输出与诊断流](archive/plan-0014-standard-output-routing.md) | 2026-12-13 结项。完成输出分流、能级导出和 [MPI 输出调整](archive/plan-0014-standard-output-routing.md#mpi-输出调整与验收)。共享进度按事件报告，续算和缓存保留各 rank 明细。 |
| [Plan 0013 · Fortran 接口、数组与共享状态迁移](archive/plan-0013-fortran-modernization-follow-up.md) | 2026-12-05 结项。接口声明、径向插值、Davidson 数组和轨道集迁移完成，四项评审修复均有回归。Check 和 Release 各通过 150/150 项。 |
| [Plan 0012 · grasp_shared 角矩阵元旧字段核定](archive/plan-0012-grasp-shared-legacy-fields.md) | 2026-12-05 结项。模块已退役，下游使用范围、安装和调用方迁移均已核查。`inumb_int1` 和 `inumb_int2` 的历史语义待考。 |
| [Plan 0011 · Suite 终端输出格式化](archive/plan-0011-terminal-output-formatting.md) | 2026-12-04 结项。覆盖 24 个应用的启动块、起止时间、问答留白和计算进度。独立提交版通过 10 项定向回归。 |
| [Plan 0010 · Suite 应用与共享库源码注释清理](archive/plan-0010-application-comment-cleanup.md) | 2026-12-04 归档。已覆盖 19 个应用目录和 13 个共享库目录。完整警告配置矩阵待复核。 |
| [Fortran 历史验收脚本](../test/archive/README.md) | 2026-12-26 将全库逐作用域核对和两项 MCDHF 迁移检查转入历史验收。分别在 `7a53c5b`、`1e87f38` 上复现。 |
| [Plan 0009 · 普通 Fortran 变量语义重命名](archive/plan-0009-fortran-variable-naming.md) | 2026-12-05 命名核定与六项修复结项，覆盖 654 份源码、1,618 个作用域和 11,970 个实体。Check 和 Release 在 macOS arm64 + Netlib、Linux x86_64 + OpenBLAS（Open MPI 使用 `sysv`）均各通过 152/152 项。[Linux 复验结果](archive/plan-0009-fortran-variable-naming.md#linux-生产环境复验) |
| [Plan 0008 · LBL 角系数与 ML 筛选 RCI 矩阵元复用](archive/plan-0008-cross-basis-csf-pair-reuse.md) | 2026-12-02 结项。串行/MPI 的中断、重试和后续消费已验证。Ni I 相邻 ML 轮次在本机 XFS 的单次目标端耗时缩短 7.97%，Zn I 小型 LBL 层的准备开销超过生成收益。 |
| [应用共用 Fortran 过程迁库计划](archive/plan-0007-shared-application-procedures.md) | 五步迁移已完成。覆盖 126 组应用副本，以及跨家族的径向网格、轨道重叠、混合块、调试输出与文件服务。第五步通过 25 项串行和 MPI 回归以及 Rust CTest。 |
| [CSF 描述符 V3 接入计划](archive/plan-0006-csf-descriptor-v3-integration.md) | 四步接入已完成，2026-11-28 归档。保留逐轨道累计耦合码设计及验收用例。 |
| [Plan 0005 · RMCDHF MPI 的自旋角系数生产验收](archive/plan-0005-rmcdhf-mcp-production-io.md) | 普通 MPI 的 EOL 路径已完成生产验收，2026-11-30 结项。Cd I 在 48 ranks 上完成 12 轮收敛，生成和求解均在实测 498.05 GiB 限额内。扩展对照、串行链和更低内存配额按需验证。 |
| [Plan 0004 · F2018 现代化实施与验收](archive/plan-0004-f2018-follow-up-validation.md) | 2026-12-01 结项。P0、P1 及保留的 P2 项已完成，双正交变换采用顺序写入。各候选版的 Linux 验收范围和后续发布条件见[验收记录](archive/plan-0004-f2018-follow-up-validation.md#验收记录与复验条件)。 |
| [普通 GRASP 导入](archive/2026-11-08-plan-0002-standard-grasp-integration.md) | 保存原始程序来源、接入范围及历史构建记录。 |
| [GNU 15 迁移方案](archive/plan-0002-f2018-migration-gnu15.md) | 保留数值夹具与验收协议，旧构建和目标按原版本阅读。 |
| [jj2lsj 后处理方案](archive/design-0030-jj2lsj-postprocessing-pipeline.md) | 稳定排序、计时和 ASF 排序已实施，跨块流水线经计时后暂缓。 |
| [design-0031-gj-program-blueprint.md](archive/design-0031-gj-program-blueprint.md) | 历史蓝图；阶段 A/C 主体已实现，B 有历史样例对比记录；阶段 D 的 OpenMP/线程重构未见实现。不再是当前开发清单。 |
| [evidence-0023-rhfs-mpi-hfsgg-optimization.md](archive/evidence-0023-rhfs-mpi-hfsgg-optimization.md) | 历史阶段报告；前置筛选仍在；诊断计数、直接 ICHKQ1 调用和“当前瓶颈”描述已被后续代码覆盖。 |
| [evidence-0021-v1-0-1-dev-1-optimization-summary.md](archive/evidence-0021-v1-0-1-dev-1-optimization-summary.md) | 历史分支总结；HFSGG 与 DIAGA3/4 保留。RECOP2 独立快速预检查未保留，已修正原文误记；旧计时未复测。 |
| [evidence-0022-v1-1-1-dev-1-optimization-summary.md](archive/evidence-0022-v1-1-1-dev-1-optimization-summary.md) | 历史分支总结；RIS 主要优化仍存在；历史耗时、测试名称和测试覆盖不代表当前数值验收。 |

另见 [orbopt 实验结果](archive/orbopt/evidence-0024-orbopt-as2-diagnostics.md)。

## 验证边界与维护

网格及活性空间收敛、真实多根/完整性质计算、RIS 数值对照、服务器 MPI 性能及理论算符约定，
按各自计划与说明中的未完成范围继续核定。历史测试数不代表当前自动回归覆盖。
现有 gj 回归脚本缺口及 RIS 专项数值覆盖问题不能靠旧优化报告关闭；测试入口见
[test/CMakeLists.txt](../test/CMakeLists.txt)和[求解器测试说明](../test/rmcdhf/README.md)。

已完成的 USE ONLY、格式整理、大小写/首批改名、模块化、输入/数值修复和 F2018 分批报告可从 Git 历史追溯。现行契约见
[兼容性说明](implemented/design-0004-f2018-compatibility.md)和[原生输入说明](implemented/design-0001-native-csf-descriptors.md)。
保留历史来源快照和逐作用域清单。日常验收使用[现行必测清单](../test/f2018/required.json)，Check 与 Audit 继续执行告警预算检查。

后续计划完成时，将仍适用的接口、操作方式及验证限制并入现行说明，删除重复的过程记录并同步引用。
仅当报告包含独立数值证据、未解决事项或必要历史背景时继续保留；写明日期和源码基准。
保留已退役文档的编号 `evidence-0020`、`design-0022` 和 `design-0033`。
本机日志、大型输入/输出和环境不纳入文档提交。

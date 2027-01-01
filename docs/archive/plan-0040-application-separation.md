# Plan 0040 · 计算入口与诊断分离联合验收

**状态**　2027-01-01，S7 本地联合验收通过并归档。GNU Check 全开、Release 全开、GNU Check 纯串行分别通过 349/349、349/349、229/229。工作流 1,201/1,201，14 组同布局数值对照一致。范围限于本次候选和已列配置，未发布二进制或标签。见[恢复验收记录](../reviews/evidence-0158-application-separation.md#s7-恢复验收)。原 17 个子计划中已完成的工作见[合并归档](plan-0040-application-separation-completed.md)，暂停前的数值结果、失败和中断批次见[证据 0158](../reviews/evidence-0158-application-separation.md#回归进度)。

**恢复验收时的变更（0040-1）**　`spin-angular` 的诊断源码已从 `src/apps/spin-angular/diagnostics/` 迁至 [src/diagnostics/apps/spin-angular/](../../src/diagnostics/apps/spin-angular/)，按 `common/`、`serial/`、`mpi/` 分组。[正式程序](../../src/apps/spin-angular/)仍在原目录。与 `4504895` 逐文件比较，18 个 Fortran 文件和 `angular_heap.c` 内容未变。迁移后的构建归属和数值对照见[发布边界](../reviews/evidence-0158-application-separation.md#构建与发布边界)和[最终候选数值对照](../reviews/evidence-0158-application-separation.md#最终候选数值对照)。

下列清单保留原验收要求。具体版本、测试范围、历史失败和复现入口以[证据 0158](../reviews/evidence-0158-application-separation.md#s7-恢复验收)为准。

## 1. 修正告警基线测试的旧路径

- [x] 修改 [test_reviewed_baseline_covers_every_diagnostic_configuration](../../test/f2018/test_matrix_warnings.py#L36)。该用例的[文件清单](../../test/f2018/test_matrix_warnings.py#L73)原先要求 `src/lib/core/memory_ledger.f90`。现核对[诊断实现](../../src/diagnostics/lib/core/memory_ledger.f90)在 `source_files` 和各配置的 `files` 中存在，检查原正式路径不再被编译。
- [x] 核对 `spin-angular` 诊断源码在告警基线中的路径和摘要。`source_files` 应列出迁移后的 18 个 Fortran 文件。每组 `files` 均应包含 12 个共用文件，启用串行或 MPI 时分别增加对应的 3 个文件。两处均不得残留旧诊断路径。`angular_heap.c` 的归属由[诊断目标清单](../../src/diagnostics/apps/spin-angular/CMakeLists.txt)核对。
- [x] 对照[现行基线](../reference/f2018/gfortran16-application-separation.json)核验全部 16 组，保留对正式目标、测试探针、编译覆盖和告警增量的约束。复跑 `f2018_matrix_warnings_driver`，记录每个子用例的结果。无需为路径迁移恢复正式台账模块或提高预算。

**退出条件**　单项测试通过，16 组路径断言都命中当前源码，检查器仍能拒绝缺失、过期和新增的告警记录。

## 2. 在同一候选版本上完成回归

- [x] 从 RelAtom `21573c3`、Workflows `75255e3`、工作区 `b791e81` 确认起点。记录第 1 项修正及后续实际源码版本，核对编译器、MPI、数学库、Rust 读库与输入摘要。各配置使用独立构建和测试目录。计算测试仍按工作区授权执行。
- [x] 核对[必测清单](../../test/f2018/required.json)，通过[验收驱动](../../test/f2018/check.py)重新完成下列配置。两份中断的 Release 日志对应同一功能组合，在相同配置下完成一次可追溯的全量验收即可。
- [x] 逐项核对[各程序专项记录](../reviews/evidence-0158-application-separation.md#逐程序专项记录)与当前的 CTest 注册名。对照[目标开关](../../CMakeLists.txt#L245)，分别确认 `BUILD_TESTING`、`RELATOM_BUILD_DIAGNOSTICS` 和 `RELATOM_BUILD_ANGULAR_DIAGNOSTICS` 的组合对程序、测试和探针的影响。核对串行单独启用、MPI 单独启用和同时启用时的构建归属。
- [x] 复验 `spin-angular` 迁移后的[源码归属测试](../../test/rangular/test_producer_interfaces.py)（`angular_producer_interfaces`）和 [MPI 内存预算探针](../../test/CMakeLists.txt#L265)。确认 `rangular_diagnostics`、`spin-angular_diag` 和 `spin-angular_mpi_diag` 从新目录选取诊断实现，探针使用新目录的 `mpi/angular_sort_budget_mpi.f90`。正式目标不得编译诊断源码，删除整个 `src/diagnostics/` 的发布副本仍须通过第 3 项构建和安装检查。
- [x] 在同一候选上复验工作流逐层发布、跨目录 `-c FILE`、CI 重启、常规和 ML 的文件交接。覆盖最后新增的窗宽上下限、错误类型、索引和 Davidson 选项传递。核对仅恢复训练的路径不重写计算配置。

| 需要完整结果的配置 | 暂停时注册数 | 重点检查 |
| --- | ---: | --- |
| GNU Check，串行、MPI、OpenMP 全开 | 349 | MPI 跃迁的标准错误、角系数输出冲突、SCF 逐轮与回放、Davidson 真实残差和迭代上限、安装升级 |
| Release，串行、MPI、OpenMP 全开 | 349 | 正式与诊断程序的输入及数值一致性、CI 矩阵复用、旧 Make 构建和安装升级 |
| GNU Check，串行开启，MPI 和 OpenMP 关闭 | 229 | 第 1 项的完整回归、jj2lsj 单能级和串行排序分支 |

**退出条件**　各配置均有同一版本的注册清单、编译记录、完整 JUnit 和退出状态。核对实测测试名及数量，任何失败、跳过或未运行项单列。Check/Audit 的 `--stage build` 只证明构建与告警采集。若需声明全配置矩阵通过，须另用[矩阵驱动](../../test/f2018/matrix.py)完成 Check、Audit、Release 全部 24 组的 `validate` 阶段。

## 3. 补齐最终版本的数值与发布证据

- [x] **按改动核对复测范围。** 对照[已有数值批次](../reviews/evidence-0158-application-separation.md#数值对照)的二进制和输入摘要。优先核对最后调整的 jj2lsj 单能级、跳过空块、重复及逆序选根，双正交非配对 κ 组和全非活动组，SCF 对角项的精确零筛选，Davidson 的基变换与 MPI 交换。已有证据可追溯且程序和输入未变时直接引用，无法确认的分支按原布局补测。
- [x] **复核角系数和资源。** 用[原有对照工具](plan-0040-application-separation-completed.md#原始代码定位与验收工具)核对零阶截断、重复项、缓存命中、父层整窗与尾窗、空 rank、损坏分片和部分发布失败。有复用时同时核对父层前缀与新增列。同布局先验证全部分片的头尾、长度和代次，再仅排除两处运行代次做字节比较。跨布局按逻辑列重建标签、顺序和系数位模式。用相同的资源快照核对内存授权、拒绝、回退和诊断台账。
- [x] **核对下游结果。** 对受影响的 Ge、Zn 和 Ni 对照，按算例分别核对迭代轨迹、停止原因、目标根、混合向量、径向 P/Q 和各性质报告。对受影响的双状态路径核对变换文件、强线、弱线与相位翻转。发现差异时保留首个不一致的块、根、轨道或系数位置。跨布局比较单列。
- [x] **核对发布边界。** 关闭测试与诊断目标，验证只含正式依赖的发布副本能在干净目录构建和安装。复查干净构建和增量切换的模块搜索路径、未优化对象的符号与重定位、文件访问及安装清单。核对诊断开关单独和组合启用时的旧记录兼容性、rank 后缀展开后的路径冲突与失败清理。确认正式程序不启动额外观测或测试采样，保留物理检查、内存授权和失败恢复。对 `RELATOM_MEMORY_REPORT` 等诊断设置，核对[正式入口的拒绝行为](../../src/lib/core/memory_settings.f90#L13)。
- [x] **补齐性能说明。** [证据 0157 的耗时对照](../reviews/evidence-0157-spin-angular-native-sources.md#5-性能和复现条件)只覆盖较早版本。对最终候选尚无同条件证据的性能结论，按原方案交错比较基准、正式和关闭额外输出的诊断程序。分开记录墙钟离散程度、峰值内存、I/O 和必要通信。其他编译器、服务器规模和多节点未验证时注明范围，不据本地结果外推。

## 4. 结项

- [x] 更新[阶段证据](../reviews/evidence-0158-application-separation.md)和[文档索引](../README.md)，列明实际版本、输入标识、复现命令、通过与未覆盖范围，保留此前失败及复测记录。所有必需对照通过且差异均有解释后，再确认发布并归档本计划。若验收失败，保留最小复现输入、此前通过的程序和配套库，不混用不同版本的模块或分片。原 17 个子编号继续作为[归档导航](plan-0040-application-separation-completed.md#按程序查阅)。

# F2018 兼容性与共享接口

更新：2026-11-20，移除旧 kind 接口。文档整理核对基准为 `80f6e76`。本页汇总已实施约束；
逐批审查、编译探查和修改报告由 Git 历史保存。当前构建以
[构建策略](design-0002-fortran-build-profiles.md)及 [Rust 原生输入构建说明](design-0001-native-csf-descriptors.md)为准。
数值、状态与平台验收记录见 [Plan 0004 归档](../archive/plan-0004-f2018-follow-up-validation.md)。

## 2026-12-14 源码约定

[Plan 0018](../archive/plan-0018-f2018-source-portability.md) 在 `69945677496c` 基础上补齐以下约定。
实现和验收边界以该计划的实施记录为准。

- 自由格式每行至多 132 字符，每条语句至多 255 个续行。JJ2LSJ 大表用私有分段常量拼接。
- 工作实数转换使用 `real(value, kind=real64)` 和泛型内在函数。DSYEV 与其他 LP64 入口共用
  [数学库接口](../../src/lib/relatom_base/blas_lapack_interfaces.f90)。
- 必需文件和可选缓存分开处理。MPI 初始化时注册文件失败终止回调。复用完成记录关闭后通过
  [POSIX 服务](../../src/lib/core/posix_services.f90)重命名发布。文件名与二进制布局不变。
- SCF 入口重置首次调用标志和 MPI 阻尼历史。径向网格通过 `initialize_radial_grid` 重建时
  自动清除 Hartree 幂缓存。直接改写网格的独立调用方须调用 `invalidate_hartree_powers`。
- Davidson 的反向通信保留具名工作区偏移和选择计数。JJ2LSJ 的临时数组以单次调用为界。

## 标准、存储与平台接口

- 严格验收使用 GNU Fortran 16，默认告警基线覆盖 16.2 系列。默认生产配置为 `f2018-release`。
  `f2018-check` 和 `f2018-audit` 分别用于运行时及优化后诊断。
  所有配置已移除 legacy、隐式 SAVE 和参数不匹配放行选项。
- 显式数值 kind 直接从 `iso_fortran_env` 导入，例如 `real64`、`int64` 和 `int8`。
  套件已移除 `vast_kind_param` 和其他共享模块重导出的旧 kind 名。
  外部 Fortran 调用方需改用标准名，再重新编译。`grasp_parameters` 导出六个语义容量常量。
- 默认整数保持原有宽度。先以默认整数相乘再转换为 `int64` 仍可能溢出，大计数需单独核查。
- `posix_services` 使用 C 互操作执行 shell 命令、查询和切换当前目录，并创建工作目录。[POSIX 服务](../../src/lib/core/posix_services.f90)
- orbopt 和 strict/diag 变体已退役；历史修复或验收记录不授权恢复这些目标。
  现行范围见[退役说明](adr-0002-retire-strict-and-diagnostic-rmcdhf.md)。

## 共享库过程与导入约束

`3e02e0f` 将共享库原 188 份独立接口中的 200 个具体过程迁入实现模块：
`9290` 74 个、`dvd90` 11 个、当时的 `mcp90` 2 个、`rang90` 89 个、`mpiu90` 24 个。
`mcp90` 后续更名为 [`breit_angular_support`](design-0015-breit-angular-support-migration.md)。

- 实现默认 private，显式公开原 `*_i` 模块 API；已删除的共享库 `*_I.f90` 不再维护副本。
  使用关键字的调用方按当前过程声明传参。原接口中 `itjj::kg1`、`cpath` 路径参数的 INTENT
  已按实际写入行为改为 OUT。
- `count_radial_nodes` 支持过程指针、过程实参和关键字调用。[径向节点计数](../../src/lib/core/radial_node_count.f90)
- [mpi_runtime](../../src/lib/mpi/mpi_runtime.f90) 提供无套件状态依赖的
  `initialize_mpi_runtime` 和 `finalize_mpi_runtime`。`mpi_utilities` 重导出这两个过程。
- `davidson_eigensolver::davidson_matrix_vector_operator` 和 `calculate_two_electron_angular_coefficients` 的回调接口仍是契约的一部分；
  测试替身使用相同模块 API，不能通过另一个外部符号替换模块过程。
- Davidson 求解库的现行模块和关键字形参见[命名对照](design-0014-davidson-eigensolver-migration.md)。
- 这次模块化改变 Fortran 链接符号。依赖旧静态库的外部项目需要重新编译和链接，
  不能将保留源码 API 理解为保留旧二进制 ABI。

`0cb432b`、`5806884` 已完成分批显式导入。`mpi_state` 现转发 `mpi_f08` 的类型化接口。
外部 MPI 消费者应使用对应的 `MPI_Comm`、`MPI_Datatype` 与 `MPI_Status` 声明，并重新编译。
后续调整 ONLY 列表仍须检查重命名、重导出、泛型、回调和条件编译分支。
[MPI 状态模块](../../src/lib/mpi/mpi_state.f90) · [MPI 绑定验收](../archive/plan-0004-f2018-follow-up-validation.md#p1-mpi-绑定计数及分块)

现行过程名见[共享库过程对照](design-0007-shared-library-procedure-names.md)。

两个 Biotransform 实现通过 `invert_banded_matrix` 接收 `matrix`、`inverse_workspace`、
`matrix_order`、`determinant`、`singularity_tolerance`、`inversion_status` 和 `leading_dimension`。
矩阵与工作区的显式形状均为 `(leading_dimension, leading_dimension)`。

### 径向插值接口

`interpolate_radial_orbital`、`interpolate_initial_orbital` 和 `interpolate_final_orbital`
前五个形参为 `(source_large_component, source_small_component, source_radial_grid, orbital_index, original_norm_squared)`。
前三个形参为一维假定形状数组。传入三个等长的有效切片，至少包含两个源网格点。插值过程从
`size(source_radial_grid)` 获取源长度，并返回插值后、归一化前的范数平方。

第六个形参 `abort_handler` 是可选的无参数错误回调。原有五实参调用可直接重新编译。原先使用
`*_orbital_checked` 的调用方改用对应的 `*_orbital` 名称，并继续传入回调。
三个入口可赋给 `procedure(interpolate_radial_orbital), pointer`。自行声明过程指针或过程形参的调用方，
需要在显式接口中加入 `procedure(abort_input), optional :: abort_handler`，其中 `abort_input` 来自 `input_error_handling`。

使用已安装模块的外部调用方需删除原 `source_grid_size` 实参，使用新版 `.mod` 和库重新编译链接。
三个数组现在通过 Fortran 数组描述符传递。文件记录长度和 MPI 广播计数仍从文件元数据取得。
[普通径向插值](../../src/lib/core/radial_orbital_interpolation.f90) · [Plan 0013](../archive/plan-0013-fortran-modernization-follow-up.md)

### 径向波函数存储

`radial_wavefunctions` 使用三个独立的 `radial_orbital_set` 实例。各实例分量以网格点为第一维、
轨道为第二维。第一维为 `max_radial_points`，第二维和两个元数据数组的长度均为该实例的实际轨道数。
`last_grid_index` 记录每条轨道的有效末端，`origin_parameters` 保存原点系数。
双正交读入时，原点系数与径向分量使用同一归一化因子。同一 `kappa` 组内旋转时，原点系数取与分量相同的线性组合，
有效末端取所有非零贡献轨道的最远点。普通、初态和末态插值均要求源数据有限、源网格严格递增、
至少覆盖三个目标点，且积分所得范数平方有限且为正。

| 原字段所属轨道集 | 新实例 |
| --- | --- |
| 当前态，无状态前缀 | `current_radial_orbitals` |
| 初态，原 `initial_` 前缀 | `initial_radial_orbitals` |
| 末态，原 `final_` 前缀 | `final_radial_orbitals` |

原来的 `radial_large_components`、`radial_small_components`、`orbital_origin_parameters` 和
`orbital_last_grid_index` 分别改为对应实例的 `large_components`、`small_components`、
`origin_parameters`、`last_grid_index`。直接访问旧字段的外部调用方须更新导入和字段访问，
使用新版 `.mod` 和库重新编译链接。手动分配波函数的调用方使用
`allocate_radial_orbital_set(orbitals, orbital_count, status)`，检查 `status`，并在使用结束时释放实例。
[存储实现](../../src/lib/relatom_base/radial_wavefunctions.f90)

## 已实施的输入、数值及接口修复

- `80992a9` 修复 GETALDWT 的读取长度、RCI 积分统计、Davidson 接口/状态和 INTERP 边界。
  GETALDWT 使用接口规定的 NCF 读取权重，不能把未定义的旧 NCMIN 随意置零来消除诊断。
  DGEMVMPI 的非单位步长分支在入口已被拒绝；删除它属于不可达代码清理，
  不代表修复了有效输入上的数值错误或新增通用步长支持。
- `9d6ee31` 增加自旋角系数读取状态即时检查、MPI 故障终止及 CPATH 分配保护。
- `bea6655` 的 S1/S2 使 RIS4 缺失/不完整缓存安全降级，读取失败按串行/MPI 协议报告；
  JJ2LSJ 唯一标签读取拒绝损坏记录，保留正常输出和选择算法。
- 同批 S3/S4 将限定的 20 个非精确实常量改为 real64，修正两份 BNDINV 接口边界，
  为 JJ2LSJ 指针成员设默认空关联，并报告 MPI worker 输出重定向失败。
  `SLAMCH` 的单精度返回 ABI 保留，不能批量提升所有常量或接口。
- `8cf6b1d`、`80f6e76` 已替换生产 CSF 文本读取入口；
  当前文件、错误传播及低内存契约见[原生描述符说明](design-0001-native-csf-descriptors.md)。

“未初始化”诊断需要结合赋值路径、有效输入和可达性判断；
诊断条数不等于变量数或已复现缺陷数，不能以统一补零或屏蔽告警代替修复。

## 验证入口与边界

[test/f2018/README.md](../../test/f2018/README.md) 说明强制清单、矩阵、
警告采集和数值回归。配置好独立构建目录后，按改动范围选择已有测试：

```fish
ctest --test-dir build --output-on-failure
../relatom-workflows/.venv/bin/python scripts/check_explicit_contexts.py build \
    --output build/explicit-contexts.json
```

2026-11-17 文档整理未运行新的构建、静态工具扫描或科学计算。
此前模块化的串行/MPI/OpenMP 回归、S1–S4 的 Release/Check 回归及显式导入验证
只证明各自提交和夹具范围；当前原生输入的验收见[独立记录](../reviews/evidence-0014-native-csf-descriptor-validation.md)。

S3 数值对照中，普通 RMCDHF 小夹具两边均执行 6 轮，科学输出一致；
Ni/Zn 初始轨道有浮点末位变化，不能据此宣称所有输出逐字节不变或物理精度提高。
当时 memory 完整 SCF 对照因 macOS 缺少 `/proc/meminfo` 未进入迭代，
该对照需在支持环境补做；也未新增完整 RIS4 物理结果或 MPI SCF 收敛对照。
原实验输入、输出和日志在当时忽略目录 `build-static-numeric-20261117/`，
其中 `numerical-comparison.json` 汇总结果；这些本地产物不是仓库可移植依赖。

历史告警预算覆盖缺口仍单列，不能以 CTest 通过代替告警门禁或物理验收。
逐项复核结果见[归档的静态诊断记录](../archive/plan-0004-f2018-follow-up-validation.md)。
[警告基线](../reference/f2018/evidence-0124-gnu16-application-layout.md)登记风险，不将已有诊断视为安全豁免。

## 来源校验

2026-12-26 起，日常验收把原始导入记录与现行工程结构分开检查。所有构建配置都在
[必测清单](../../test/f2018/required.json)中的 `application_source_ownership` 核对各应用的源码提供方，`base_library_upgrade` 验证升级安装与外部链接。MCDHF 还保留以下两项专项检查。

1. [`f2018_mcdhf_source_layout`](../../test/rmcdhf/check_source_layout.py) 核对
   [原始 RMCDHF 清单](../reference/rmcdhf_upstream_snapshot.json)与
   [F2018 兼容性清单](../reference/rmcdhf_f2018_compatibility.json)的 SHA-256。
   摘要取自[最初的迁移记录](../reference/rmcdhf_lowercase_snapshot.json)。
   同时检查退役变体、共享文件及模块归属、实际编译的 Fortran 文件和配置开关。
2. [`f2018_mcdhf_source_rejections`](../../test/rmcdhf/test_source_layout.py) 在一次性夹具中
   确认合法修改能通过，并按具体错误原因验证拒绝路径。串行与 MPI 各自的源文件允许同名。
   `APP_VARIANTS` 列出已有独立实现的 9 个同名模块。共享库的文件或模块复制回应用目录时拒绝，
   删除共享副本后再引入两份未经登记的同名模块也会被检出。

| 目标 | 源码归属 | 启用条件 |
| --- | --- | --- |
| `rmcdhf_common` | `src/apps/mcdhf/common/`，含 `solve_radial_orbital.f90` | 始终启用 |
| `mcdhf` | `src/apps/mcdhf/serial/`，入口为 `rmcdhf_main.f90` | 启用串行应用 |
| `mcdhf_mpi` | `src/apps/mcdhf/mpi/`，入口为 `rmcdhf_mpi_main.f90` | 已配置 MPI 模块 |

源码范围按上述目标的编译记录核对。其他目标生成的源文件、测试驱动对求解器源文件的复用不参与集合比较。
[运行方法](../../test/rmcdhf/README.md#source-checks)及[三项归档测试的复现步骤](../../test/archive/README.md)分别维护。

Plan 0009 逐作用域索引和 MCDHF 逐文件迁移链按历史版本保存。190 份受 kind 清理影响的源文件仍登记在
[kind 清理快照](../reference/rmcdhf_kind_alias_cleanup_snapshot.json)。日常代码修改不再追加迁移摘要，
也不覆盖原始记录。再次导入上游代码时单独记录来源版本、文件范围和差异。若更改程序入口或共享归属，
同步评审检查规则和对应负例。数值正确性继续由受影响的求解器与输出回归验证。

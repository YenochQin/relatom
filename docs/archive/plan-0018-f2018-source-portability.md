# Plan 0018 · F2018 源码合规与可移植性收尾

2026-12-14 实施归档。起点为 RelAtom `69945677496c`，候选为本次未提交的工作树。
P0、P1a～P1c、P2a 已实施，P2b 已完成逐格式决策，保留现有磁盘布局。
下文保留计划和基线统计，实际结果见[实施与验证记录](#实施与验证记录)。

## 范围与优先级

本计划延续 [F2018 兼容性约定](../implemented/design-0004-f2018-compatibility.md)、
[Plan 0004](../archive/plan-0004-f2018-follow-up-validation.md) 和
[Plan 0013](../archive/plan-0013-fortran-modernization-follow-up.md)。
工作区 `temp/suggest.md` 的 §1、§2、§6、§7 是本轮审查依据。下文列出全部任务和验收条件，实施时无需该临时文件。
本轮只处理源码及其回归检查。编译器适配、编译选项、能力探测和多编译器 CI 另行评估。

| 批次 | 工作 | 完成条件 |
| --- | --- | --- |
| P0 | 修复 JJ2LSJ 续行超限，补齐源码检查 | 基线复现 21 条，修改后无超限，四张表逐项一致 |
| P1a | 统一实数常量、转换和数学内在函数 | 分批核对表达式精度、调用接口和数值结果 |
| P1b | 完善文件操作和错误传播 | 有效输入输出不变，异常路径可定位且按约定退出或恢复 |
| P1c | 集中 LAPACK 接口，检查平台依赖 | DSYEV 只有一个接口定义，保留现有 ABI 和平台行为 |
| P2a | 整理 DATA、SAVE 和缓存生命周期 | 每项持久状态均有保存依据、失效条件和重复调用验证 |
| P2b | 按读写链确定二进制兼容范围 | 明确各格式的保留或迁移决策，需迁移者另列格式设计和验收记录 |

基线包含 `src/apps` 的 239 个和 `src/lib` 的 416 个 Fortran 文件。下文统计按生产源码计，
测试夹具及配置探测程序单列。实施时记录实际起点和增量，避免把基线数量写成永久允许的例外。
P0 是已确认的标准超限。其余项目按实际用途处理，不能从语句出现次数推断缺陷数量。

保留现有 `iso_fortran_env` 标准名、`implicit none (type, external)`、模块过程和
[Breit 收集器的共享显式接口](../../src/lib/breit_angular_support/breit_angular_coefficient_buffer.f90)。
保留 `mpi_f08`、[MPI 状态重导出](../../src/lib/mpi/mpi_state.f90)及 JJ2LSJ 的 OpenMP 数据共享约定。
不引入全局精度别名，不改变默认整数宽度、科学模型、计算顺序或文件命名。

## P0 · 拆分系数表并检查自由格式语句

[F2018 工作草案 §6.3.2.6 第 2 段](https://j3-fortran.org/doc/year/18/18-007r1.pdf#page=66)
规定一条自由格式语句最多有 255 个续行，首行不计。基线物理行均不超过 132 字符，但下列声明超限。
三个文件都属于 [jj2lsj_conversion](../../src/apps/jj2lsj/CMakeLists.txt)。

| 源文件 | 超限声明起始行 | 条数 | 最多续行 | 最终数组及元素数 |
| --- | --- | ---: | ---: | --- |
| [ls_jj_coefficients_low_j.f90](../../src/apps/jj2lsj/ls_jj_coefficients_low_j.f90) | 968、2181、3183、4185、5187 | 5 | 1211 | `ls_jj_f_4` 1210，`ls_jj_f_5` 3799 |
| [ls_jj_coefficients_f6.f90](../../src/apps/jj2lsj/ls_jj_coefficients_f6.f90) | 21、1023、2025、3027、4029、5031、6033、7035 | 8 | 1001 | `ls_jj_f_6` 7313 |
| [ls_jj_coefficients_f7.f90](../../src/apps/jj2lsj/ls_jj_coefficients_f7.f90) | 21、1023、2025、3027、4029、5031、6033、7035 | 8 | 1004 | `ls_jj_f_7` 8003 |

1. 先扩展 [源码检查器](../../test/f2018/check_fortran_source_style.py) 与
   [检查器测试](../../test/f2018/test_fortran_source_style.py)。按原始物理行检查 132 字符上限，
   在拼接逻辑语句前统计实际续行。处理空行、注释、字符常量内的 `!` 和 `&`、跨行字符串、
   分号分隔的多条语句和 OpenMP 条件行。报告文件、起始行和实测长度或续行数。
2. 用 132/133 字符、255/256 个续行的成对夹具验证边界。新检查器对旧源码应只报上表的 21 条续行超限。
   现有缩进、标签、跳转和接口体检查继续生效。
3. 将长声明按原顺序拆为私有 `parameter` 子数组，建议每组最多 200 个构造器，给声明和排版留出余量。
   用短数组构造器拼接。保留四张最终表的名称、类型、上下界及
   [查表逻辑](../../src/apps/jj2lsj/jj2lsj_conversion.f90)。已有分段名若对外可见，先核对调用方，
   可用新子数组重建原分段。不得重排、去重、约分或改写整数 KIND。
4. 对照基线按最终拼接顺序比较四张表全部 **20,325** 条记录的每个整数字段，包括量子数、
   符号、分子和分母。检查各段交界和末项，差异报告表名、下标、字段和前后值。
   运行 [JJ2LSJ 回归](../../test/jj2lsj/CMakeLists.txt)，比较串行和 OpenMP 的有符号系数及标签。
   现有小体系夹具不能替代四张表的全量核对。

**验收**　两个生产目录均无超长物理行和超限续行。检查器边界夹具、全表对照及适用的
`jj2lsj_parallel_regression`、`jj2lsj_stable_ranking` 通过。保留
[旧基线](../reference/f2018/evidence-0019-gnu16-warning-baseline.md) 的历史证据。

## P1a · 明确实数表达式的目标精度

| 基线 | 处理与限制 |
| --- | --- |
| 7 个文件共 9 个无后缀实常量，均为 `0.0` | 核对赋值目标后补 `_real64`。覆盖 CI 求解和 MCDHF 迭代的串行与 MPI 版本、同位素线移、JJ2LSJ、稀疏点积。 |
| 2 处 `float(transfer_order)` | 同步修改[串行](../../src/apps/biorthtransform/serial/transform_ci_coefficients.f90)和 [MPI](../../src/apps/biorthtransform/mpi/transform_ci_coefficients.f90) 的逆阶乘更新，使用 `real(transfer_order, kind=real64)`。 |
| 112 个文件中 448 次 `dble` 调用 | 按共享库、应用及对应并行路径分批核对，目标为 `real64` 时改用显式 KIND 转换。核查转换发生在乘法、除法或求和之前还是之后，另记可能的整数溢出。 |
| `dsqrt`、`dabs`、`dlog` 等专用内在函数及 11 个 `_real32` 常量 | 核对实参类型、结果 KIND、泛型解析和中间表达式。等价时用泛型函数，有意使用的精度保留并说明。 |

保留 [SLAMCH 的 real32 返回接口](../../src/lib/relatom_base/blas_lapack_interfaces.f90)、
DLAMCH 的 real64 接口和[默认类型探测](../../test/f2018/storage_bytes.f90)。
不要借精度整理改变运算次序、阈值、累加顺序或数值算法。确需改变中间精度时单列数值变更与对照。

**验收**　扩展 [常量边界检查](../../test/f2018/check_numeric_literals.py)，覆盖阈值本身及相邻可表示值。
逐批记录剩余调用和保留理由。对照双正交变换前后的混合系数、轨道和原点参数，涉及求解器时执行文末数值对照。

## P1b · 统一文件错误处理

生产源码共 100 条 `OPEN`，其中 99 条使用 `newunit`。39 条缺少 `iostat`、86 条缺少 `iomsg`、
58 条未指定 `action`，各组有重叠。保留 [MPI worker 重定向](../../src/lib/mpi/mpi_utilities.f90)
对 `output_unit` 的显式连接。

1. 按必需输入、正式输出、可重建缓存和临时文件列出打开、读写、定位、关闭及发布路径。
   结合后续读写确定 `action`，保留追加、回绕、覆盖和续算语义。先处理
   [CI 摘要](../../src/apps/ci-solver/serial/open_summary_file.f90)和
   [串行稀疏结构追加](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/apps/spin-angular/write_mcp_sparsity.f90)。
2. 补齐需要捕获的 `iostat`、`iomsg` 和即时状态检查。仅失败时使用错误消息，报告操作、路径、
   块或通道以及适用的 rank。检查延迟到关闭时才暴露的写入失败，避免发布不完整文件。
3. 复用[输入错误处理](../../src/lib/relatom_base/input_error_handling.f90)和
   [MPI I/O 错误处理](../../src/lib/mpi/mpi_io_errors.f90)。把致命错误分支中的普通 `stop`
   改为可识别的失败退出。保留正常退出、预期 EOF 和可选缓存失效后的重算路径。

**验收**　使用可丢弃夹具覆盖缺失、截断、不可写、写入或关闭失败和单 rank 失败。
核对退出状态、诊断上下文、无残留成功标记和无 MPI 等待挂起。有效输入的文件内容和读回结果保持一致。
覆盖 `mcdhf_mcp_paths`、串行与 MPI 状态工作流和 CI 续算。

## P1c · 集中外部接口与平台操作

- 将[自然轨道模块](../../src/apps/radial-density/common/natural_orbitals.f90)的 `DSYEV` 接口移入
  [blas_lapack_interfaces](../../src/lib/relatom_base/blas_lapack_interfaces.f90)，调用方用 `only` 导入。
  保留 LP64 默认整数、实数精度、数组形状、参数属性和工作区查询。检查串行与 MPI 共同调用路径。
- 对照 [posix_services](../../src/lib/core/posix_services.f90) 盘点
  [运行标识的随机源](../../src/apps/ci-solver/mpi/read_ci_options.f90)、worker 的空输出设备和
  [MPI 初始化](../../src/lib/mpi/mpi_runtime.f90)的条件分支。将散落的设备路径依赖收敛到平台或 MPI 服务层，
  保留运行标识生成方式、重定向和启动器显式设置。核心数值过程不引入厂商宏。

**验收**　运行 `f2018_linear_algebra_contracts`、`radial_density_natural_orbitals` 及串行、MPI 密度回归。
核对自然占据数、旋转矩阵正交性及变换后的径向轨道。验证随机源失败、worker 重定向失败和原有环境设置保留。

## P2a · 明确跨调用状态的所有权和有效期

过程内有 159 条 `DATA`，分布在 30 个文件中。另有 17 条无变量列表的 `SAVE`。
两者都符合 F2018，`DATA` 初始化的局部变量可以跨调用保留。先按变量记录初始化点、后续写入、
使用者、重置条件和并发访问，再逐类处理。

| 对象 | 计划与验证 |
| --- | --- |
| [径向差分权重](../../src/lib/core/radial_stencil_weights.f90)、[约化系数表](../../src/lib/spin_angular/jj_reduced_cfp_j_nine_halves.f90) | 确认无后续写入和可写别名后改为 `parameter`。核对形状、列主序、下界和逐项值。首次调用会修改的表单独处理。 |
| [串行拉格朗日乘子](../../src/apps/mcdhf/serial/calculate_lagrange_multipliers.f90)及 [MPI 实现](../../src/apps/mcdhf/mpi/calculate_lagrange_multipliers_mpi.f90) | 明确首次调用标志和约束轨道对的共同生命周期。核对轨道阻尼历史、延迟修正初始化及新模型重置。保留各版本既有更新逻辑。 |
| [Davidson 控制过程](../../src/lib/davidson_eigensolver/davidson_solver_control.f90)的 1 条整过程 `SAVE` | 追踪每个返回点和恢复入口，列出跨调用仍需读取的工作区索引及迭代量。改用具名保存列表或求解实例状态。覆盖首次、继续、提前返回后重启和连续独立求解。 |
| [JJ2LSJ 控制过程](../../src/apps/jj2lsj/jj2lsj_conversion.f90)的 16 条整过程 `SAVE` | 分离串行控制状态和每次调用的临时量。核对 OpenMP 调用链、线程私有缓存、连续换块和重复变换。 |
| [Hartree 径向幂缓存](../../src/lib/core/hartree_yz_functions.f90) | 当前仅以张量阶数索引，依赖固定网格。核实网格重建入口，切换网格时显式失效或绑定网格实例。用同阶不同网格及切回原网格的结果对照独立冷启动。 |

**验收**　禁止批量移除 `SAVE` 或统一补零。逐项核对首次、重复和切换输入三条路径。
覆盖 `f2018_davidson_contracts`、`f2018_davidson_early`、`f2018_davidson_cluster`、JJ2LSJ 并行回归
及 MCDHF 串行和 MPI 迭代。对当前入口不支持的同进程重入，使用独立过程夹具并说明测试边界。

## P2b · 按文件用途确定兼容范围

先依据[现行文件与复用约定](../implemented/design-0034-cache-restart-mcp-names.md)登记每种文件的
写入方、读取方、校验工具、使用期限和旧文件处理方式。区分以下路径。

| 文件 | 现状与后续工作 |
| --- | --- |
| [Mixing](../../src/lib/core/mixing_file_format.f90) 和[波函数](../../src/lib/core/radial_wavefunction_format.f90) | 已使用 Stream。分别核对宽度、字节序、长度和截断检测，保留现有布局。 |
| [串行自旋角通道](../../src/apps/mcdhf/serial/connect_mcp_files.f90) | 顺序无格式记录。若需要跨环境传递，设计版本化布局，协调 `spin-angular` 写入、`mcdhf` 读取和比较工具。保留通道号及基组摘要。 |
| [MPI 自旋角索引](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/mpi/mpi_indexed_mcp.f90) | 已使用 `GMCPIDX1` Stream。保留分片目录、偏移、批次、rank 布局和完成标记，排序临时文件单独评估。 |
| [CI 续算](../../src/apps/ci-solver/common/rci_restart_records.f90) | 串行和 MPI 仍依赖顺序记录 ABI。明确跨环境恢复需求，保留签名、基组、运行标识、核模型、轨道、矩阵及分片一致性检查。 |
| 角向缓存和临时文件 | 可重建缓存明确拒绝或重算条件。同次运行内部的临时文件可保留现有顺序布局。 |

**交付与验收**　先形成逐格式决策表。需要改变磁盘布局时，另写设计，约定版本、字段宽度、
字节序、偏移单位、完整性、旧文件读回或重建规则，再同步修改生产者、消费者及工具。
验证新旧样本、截断、跨批次混用和分片缺失。使用[自旋角系数比较工具](../implemented/design-0024-mcp-compare.md)
核对系数，并由实际求解器读回。仅完成格式盘点时，迁移状态仍记为待实施。

## 分批验收与结项

1. 每批记录起点与候选提交、改动文件、受影响目标、测试输入、输出、日志及未覆盖路径。
   复用 [F2018 检查](../../test/f2018/CMakeLists.txt)、[应用回归](../../test/CMakeLists.txt) 和
   [JJ2LSJ 测试](../../test/jj2lsj/CMakeLists.txt)。涉及来源校验的文件按
   [当时的校验链](../../test/archive/check_upstream.py)追加记录，保留旧清单。后续维护见[现行来源校验](../implemented/design-0004-f2018-compatibility.md#来源校验)。
2. 构建、临时副本和测试产物均放在工作区 `temp/tests/`。科学计算和作业提交分别取得授权后执行。
   数值对照固定输入、基组、初始轨道、求解选项、进程和线程布局，各运行模式分别与自身基线比较。
3. 对声明或存储整理，先逐位比较。若出现差异，报告首个差异位置、数量、最大偏差和原因。
   求解器对照覆盖停止原因、迭代次数、匹配能级、残差、正交性、混合向量和径向 P/Q。
   先保留原始差异，再处理本征向量符号及近简并子空间。沿用既有验收标准，新增容差须事先说明依据。
4. 分开记录源码合规、功能回归、数值一致性和物理收敛。每批注明已完成、保留理由或未验证项。
   全部任务有可追溯结论后更新兼容性说明和文档索引，归档本计划，列明仍由独立设计跟踪的格式迁移。


## 实施与验证记录

### P0 与 P1a

- [源码检查器](../../test/f2018/check_fortran_source_style.py)在原版复现 21 处超限。
  现有 655 个生产文件均满足行长和续行限制。分段仍导出原有中间数组和最终数组，新增片段为私有常量。
  独立展开四张表后，20,325 条记录的 13 个整数字段逐项相同。even、odd、f3 各跑 default、full、
  omitted、selected 四种模式，原版和候选版的强制串行与四线程有符号系数及标签逐字节相同。
- 9 个默认零值、11 个可精确表示的单精度常量、448 次 `dble`、2 次 `float` 和
  `dsqrt`、`dabs`、`dmax1`、`idnint` 已按目标表达式转换。生产实常量均带 `_real64`，
  `SLAMCH` 仍返回 `real32`。20 个生产常量通过本值、相邻值和不同尺度下的比较检查。
- 保留原有整数运算边界。例如[双壳层重耦合](../../src/lib/spin_angular/two_subshell_recoupling.f90)
  和 [Breit 径向积分](../../src/apps/ci-solver/common/transverse_radial_integral.f90)
  先计算角量子数的整数乘积，再转换为实数。若将来扩大角动量上限，须重新核定乘积范围。
  本次未将默认整数整体提升为 64 位。

### P1b 与 P1c

- 所有生产 `OPEN` 均有 `action` 和 `iostat`。共享必需文件入口在失败时报告操作、路径和 `iomsg`。
  已有可选探测、返回状态的低层接口和自有错误处理保留各自策略。未给每条报表输出都添加状态参数。
  串行 MCP 追加、临时通道读写与定位、波函数写入、报告关闭、复用完成记录等路径增加失败检查。
  串行致命错误以失败退出，MPI 初始化时向公共文件服务注册当前 rank 和终止回调。
  worker 输出重定向失败仍按原约定给出警告。
- RCI 和自旋角复用的完成记录使用同目录暂存文件，成功关闭后才重命名发布。
  [故障夹具](../../test/f2018/check_required_file_errors.py)覆盖随机源缺失、不可创建路径、只读单元写失败、
  模拟关闭失败及未发布完成记录。[MPI 夹具](../../test/f2018/check_worker_output.py)
  验证单个 worker 的必需文件失败可终止整个作业。模拟关闭失败不代表已复现实际磁盘耗尽。
- DSYEV 的 LP64 声明集中到共享接口，保留工作区查询。自然轨道与串行、MPI 密度回归通过。
  系统随机源位于 POSIX 服务层，空输出设备和 Open MPI 初始化保留在 MPI 服务层。
  `setenv` 的覆盖参数仍为零，未单独覆盖各启动器的环境变量组合。

### P2a

- 159 条过程内 `DATA` 和 17 条整过程 `SAVE` 均已消除。保留共享模块的 18 条数据初始化。
  核对了 98 组数值表共 1,974 个元素的展开顺序。径向导数模板按行填充，积分模板按列填充。
  Wigner 6j 符号的小参数缓存保留显式保存和 OpenMP 线程私有属性。
- JJ2LSJ 将大工作数组改为过程内动态分配，复用一份轨道字母表。Davidson 按反向通信协议
  仅保留选择计数和工作区偏移。早停后再次求解、连续独立求解和近简并子空间回归通过。
  同一进程并发交错多个 Davidson 实例仍不在已验证范围内。
- SCF 入口重置首次求解、乘子初始化与 MPI 阻尼历史。串行阻尼继续读取每个轨道的历史。
  延迟修正每次重设边界，重建径向网格时使所有阶的 Hartree 幂缓存失效。
  [生命周期测试](../../test/f2018/scf_state_lifecycle.f90)覆盖 A→B→A 网格切换、同阶冷缓存对照和重复绘图。
  修正了绘图模板第二次调用可能未定义以及少于 60 个采样点时行数组过小的问题。
  该夹具覆盖过程级重入，完整求解器的连续多模型重入未验证。

### P2b 文件决策

| 文件与读写链 | 保留决定和兼容性验证 |
| --- | --- |
| MCDHF、CI、双正交写出，后续求解及性质程序读入的波函数与 Mixing | 保留 `RAD--WFN` 和 `CSF--MIX` Stream。按既有小端、IEEE 和字段宽度契约读回，拒绝无效长度。串行双正交夹具中 30 份混合与轨道文件逐字节相同。 |
| `spin-angular` → `mcdhf` | 保留带 MC2 头的顺序无格式通道。仅承诺相同记录 ABI，换环境可从描述符重建，通道号、基组校验和比较工具不变。 |
| `spin-angular_mpi` → `mcdhf_mpi` | 保留 `GMCPIDX1` 和原分片目录。核对批次、进程布局、校验字段和完成标记，缺失或混批拒绝使用。 |
| `ci-solver` 及 MPI 对应程序的自写自读 | 保留 `ci-restart` 顺序记录及原分片身份。续算需要相同记录 ABI 与匹配输入。跨 ABI 传输需求出现时另立版本化设计。 |
| 同位素、跃迁、双正交、JJ2LSJ 缓存和排序工作文件 | 保留现有布局。可选缓存按各自校验规则拒绝或重建，显式请求读取的损坏缓存继续报错。单次运行的临时文件不承诺跨环境复用。 |

本轮没有新增跨 ABI 交换需求，不迁移磁盘格式。零容差比较串行通道和 MPI 分片均未发现角系数差异。
在相同运行环境中，原版与候选版互读对方的自旋角输出和 CI 重启记录，各自再生成的
`.wfn`、`.mix`、`.cimix` 均与来源逐字节相同。缺失、截断、错误基组及混用分片由现有回归覆盖。

### 验收范围和历史失败

GNU Fortran 16.2.1，`f2018-release`，串行、MPI 和 JJ2LSJ OpenMP。在实施过程中分批运行，
按测试名去重后，当前注册的 156 项 CTest 均有通过记录。最后一轮复跑了 41 个相关用例。
这组结果未覆盖多编译器矩阵、完整 Check/Audit 告警预算或生产规模物理收敛。

- [状态工作流](../../test/test_state_workflow.py)的 N 夹具使用仓库 `data/nucleus.nml`、`1s²/2s²` 两个
  CSF、一个 `0+` 根、优化 `1s`、单轮 SCF。N 是状态文件前缀。两版均到达迭代上限，未收敛。
  串行和双进程分别对照自身基线，初猜、最终 P/Q、混合向量和 CI 文件逐字节相同。
  两种布局间有浮点末位差异。残差和正交性由独立 Davidson 夹具检查。
- 归档前的第一次矩阵复用回归发现带修正项的完成记录误用普通签名，恢复 `GRASP-RCI-CORR-2` 后
  原用例通过。一次 LBL 用例与重新链接重叠导致执行权限失败，构建结束后已复跑通过。
  MPI 首次受限于沙箱套接字，独立对照另遇默认临时根不可写，调整本机运行环境后通过。
- [MCDHF 来源校验](../../test/archive/check_upstream.py)追加
  [本轮快照](../reference/rmcdhf_f2018_source_portability_snapshot.json)，保留旧清单。
  编译作用域核查同时复现了原版缺少两处 MPI CI `is_restart` 说明，已补齐语义记录并更新索引。

### 正式算例复核与后续修正

2026-12-14，四进程多块计算暴露了最初回归未覆盖的条件写入问题。某个 rank 遇到的第一对
非对角 CSF 可以没有保留贡献。原来的单行 IF 跳过了临时通道 30 的写入，随后仍读取未定义的
`record_status`，会误报 I/O 失败。[串行](../../src/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90)
和 [MPI](../../src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90)
现将写入和状态检查放在同一个 IF 块内。保留原有对角项和非零贡献筛选条件。

修正后用相同的基组、AS0 种子和进程布局对照 `69945677496c`。奇偶宇称各两层的四进程计算
以及奇宇称第一层串行计算均收敛。各自与同布局基线的波函数、MCDHF 与 CI 混合文件、
超精细报告逐字节相同。补充[条件写入检查](../../test/f2018/test_fortran_source_style.py)，
复跑 9 项相关 CTest 均通过。前文的 156 项分批记录属于此次修正前的工作树。

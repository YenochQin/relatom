# Plan 0016 · RelAtom 路径容量与长路径支持

**2026-12-13 结项归档。** [Linux 补验](#linux-补验)和角系数读取修复见 `7ee35bd`。
严格 Check 配置通过 154 项注册测试，16 组 Check 和 Audit 配置通过告警预算核对。
平台差异和未运行的配置见[中断与重试](#中断与重试)及[严格验收范围](#严格验收范围)。

2026-12-12 登记，2026-12-13 在 RelAtom `e4079665` 基础上实施（`1b7dc99`），包含
[Plan 0015](plan-0015-program-stdout-adjustments.md) 的追加修改。范围覆盖 RelAtom 全部应用和共享库。
[实施与验收记录](#实施与验收记录)列出适用范围和平台限制。

## 目标与触发用例

将接收外部路径的短定长缓冲区统一扩展到 1024。已经动态分配的路径继续按实际长度分配，
目录、rank 子目录、状态名及文件后缀拼接后允许超过 1024。任何环节都不能静默截断路径。

在 [MCDHF 双进程回归](../../test/test_rmcdhf_mcp_paths.py) 的 `check_multiplier_sides` 中，
深层测试目录令 `mcdhf_mpi` 在启动阶段报告 `Could not read the current working directory`。
缩短测试根目录后该用例通过。实施时保留长目录作为回归输入，不能依赖缩短工作目录绕过问题。

实施前存在两个独立的限制。

1. [MCDHF MPI 入口](../../src/apps/mcdhf/mpi/rmcdhf_mpi_main.f90)原先为启动目录分配 128 个字符。
   [MPI 当前目录查询](../../src/lib/mpi/mpi_current_directory.f90)将该缓冲区传给
   [POSIX 包装过程](../../src/lib/core/posix_services.f90)，后者只为 C 字符串另留一个终止字节。
   即使 `MPI_TMP` 很短，过长的启动目录仍会失败。
2. [MPI 工作目录管理](../../src/lib/mpi/mpi_work_paths.f90)原先另设 `scratch_path_capacity = 128`，
   用于检查 `MPI_TMP` 和向各 rank 收发临时根目录。`disks` 直接读入定长变量，超长值有被截断的风险。

## 统一约定

- 在 [cal_constants.f90](../../src/lib/relatom_base/cal_constants.f90) 唯一定义并公开
  `integer, parameter :: max_path_length = 1024`，由
  [grasp_parameters.f90](../../src/lib/relatom_base/grasp_parameters.f90) 原名导出。
  应用使用 `character(len=max_path_length)`，接收调用方路径的过程优先使用 `character(*)`。
- 1024 表示定长入口能保存的有效路径长度。当前 GNU Fortran 环境按字节核对，C 端结尾的空字符另计。
  对 UTF-8 路径按编码后长度验收。终端的 80 列换行只影响显示。
- 读取命令行、环境变量、交互记录和配置文件时先取得完整值或检测超长，再赋给定长变量。
  不得先截断再用 `len_trim` 判断。超过定长入口容量时，明确报告来源、容量及可取得的实际长度，
  以非零状态退出。不得打开、创建、覆盖或删除截断后指向的文件。
- 使用 `character(:), allocatable` 保存派生路径，或按各组成部分长度计算容量。
  已支持更长输入的接口保留原有能力。文件系统拒绝路径时保留实际 I/O 错误，区分目录查询失败与容量不足。
- 保持 [状态名上限](../../src/lib/core/calculation_state_files.f90) 127、文件命名规则、二进制记录、
  CSF 描述符格式及计算参数不变。不要批量替换所有 `128`、`256`。区分路径、输入分块、提示文本和固定格式字段。

## 分批实施

以 [CMake 应用清单](../../CMakeLists.txt) 及各应用的构建文件为准。基准版本共 24 个目标。
逐项记录路径入口、传递过程、最终读写位置和验证结果。没有路径容量问题的目标也登记核查结论。

| 批次 | 覆盖范围 | 检查与修改 |
| --- | --- | --- |
| 一 | 共享常量、POSIX 接口、MPI 初始化与日志 | 统一容量。核对 `getcwd`、目录创建和切换、`disks`、`MPI_TMP`、`/scratch/$USER`。发送、接收和[日志汇集](../../src/lib/mpi/mpi_run_logging.f90)均按实际约定的缓冲区长度传递。任一 rank 失败时确保整体退出，无进程阻塞。 |
| 二 | `spin-angular`、`mcdhf`、`ci-solver` 及各自 MPI 版 | 追踪启动目录、永久 I/O 目录和临时根目录，检查角系数分片、LBL 复用、矩阵缓存、重启文件及输出。保留[按 rank 分目录及旧平铺布局读取规则](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/mpi/mpi_indexed_mcp.f90)。 |
| 三 | `biorthtransform`、`transition` 及各自 MPI 版、`transition_phase` | 检查双态路径、临时文件和报告。同步处理双正交 MCP [读端](../../src/apps/biorthtransform/mpi/read_biorthogonal_mcp.f90)和[写端](../../src/apps/biorthtransform/mpi/write_biorthogonal_mcp.f90)的固定 128 字符形参。 |
| 四 | `wfn-estimator`、`nucleus`、`jj2lsj_omp`、`energy-levels` | 检查交互输入、文件选项、导出、摘要和调试文件。同步检查[波函数输入路径](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90)及[来源记录](../../src/apps/wfn-estimator/initial_orbital_source.f90)，保证多文件同名时仍能完整区分路径。 |
| 五 | `gj`、`hyperfine`、`isotope`、`radial-density` 及各自 MPI 版、`isotope-line-shift` | 逐项核对混合文件、属性报告、共享调试输出和失败诊断，清除下游仍会截短路径的局部变量。 |

实施后同步[工作目录说明](../../manual/workflow.md)、[MPI 变量说明](../implemented/design-0011-mpi-variable-migration.md)、
受影响的源码快照和编译作用域清单。保持既有相对路径解析基准、`disks` 引号规则和目录选择优先级。

## 验收

所有构建、临时目录和运行结果放在工作区 `temp/tests/` 下，使用可丢弃的短路径和长路径副本。
用多级目录精确构造边界，避免把单个文件名过长误判为完整路径过长。

1. **输入边界**。覆盖 127、128、129、255、256、257、1023、1024、1025 字节。
   在文件系统允许的前提下，定长入口到 1024 均成功，1025 明确拒绝。增加空格、中文、相对路径、
   相同长前缀但末尾不同的两个文件。检查原有动态输入和拼接后超过 1024 的完整路径仍能正确读写。
2. **MPI 目录**。更新 [Fortran 探针](../../test/f2018/cpath_io.f90) 和
   [目录回归](../../test/f2018/check_cpath_io.py)，将原有 129 字节失败断言改为成功用例，
   另测超限失败。分别拉长启动目录、永久目录和临时根目录，覆盖双进程共享根、四进程独立根、
   某个 worker 的 `disks` 路径超限、rank 子目录和启动目录恢复。核对每个 rank 真实所在目录及日志中的完整路径。
3. **实际工作流**。复跑原始长目录下的 `mcdhf_mcp_paths`，并用[串行和 MPI 状态工作流](../../test/test_state_workflow.py)
   核对文件落点、重启、复用及后续读取。以相同输入和相同进程数对照短路径结果，逐字节比较确定性的
   `.initial.wfn`、`.wfn` 和 `.mix` 文件。含路径或时间的报告单独比对数值和记录数。
4. **构建与回归**。覆盖串行、OpenMP、MPI 及仍维护的 Make 构建。逐批执行定向回归，最终核对所有注册测试，
   分别记录失败、跳过和未执行项。验收限于路径处理、文件兼容性和输出一致性，不评价物理收敛或精度。

## 实施与验收记录

统一容量由 `cal_constants` 定义，`grasp_parameters` 导出。网格脚本校验该名称的唯一定义和公开导出。
[共享输入过程](../../src/lib/relatom_base/input_error_handling.f90)读取完整记录，区分用户填写的文件名和程序生成的默认路径。
MPI 启动时取得完整工作目录，先检查长度再复制。配置记录先按整行长度分配解码空间，保留单引号和双引号，
拒绝可能被列表输入当作分隔符的未加引号路径。配置错误通过 MPI 中止处理，目录创建失败报告完整路径和等待状态。

下表覆盖 24 个构建目标。除专门列出的长路径对照外，其他目标按源码调用链核查，并使用原有功能测试验证兼容性。

| 目标 | 从输入到文件落点 | 对应验证 |
| --- | --- | --- |
| `spin-angular`、`spin-angular_mpi` | 描述符、头文件、LBL 与计时选项保留动态长度。MPI 从永久目录读状态文件，在启动目录写日志，在 rank 目录写分片，仍可读取旧平铺布局。 | 状态工作流、LBL 复用、旧分片及中断重试 |
| `mcdhf`、`mcdhf_mpi` | 状态名派生轨道和混合文件。MPI 从临时根读取角系数，在永久目录写结果。自定义调试文件不再受默认名长度限制。 | 串行及双进程长短目录对照、深目录 `mcdhf_mcp_paths` |
| `ci-solver`、`ci-solver_mpi` | 输入和报告由状态前缀生成。矩阵复用目录保留动态长度，MPI 重启文件留在 rank 目录。 | 状态工作流、串行及 1/2/4 rank 重启、矩阵复用 |
| `biorthtransform`、`biorthtransform_mpi` | 双态输入和变换结果使用状态路径。MPI 读写 MCP 的目录参数都改为假定长度，共享结果仍写回启动目录。 | 双态及多电子回归 |
| `transition`、`transition_mpi`、`transition_phase` | 串行与相位版共用驱动，MPI 前缀按启动目录和状态名计算长度。双态报告、CSV 与临时文件沿用既有命名。 | 辐射跃迁、相位和双基组流程 |
| `wfn-estimator` | 头文件选项按实长分配。保存轨道输入、调试和摘要先检查完整回答，来源表保留完整有效路径。 | 默认网格、相同长前缀的同名文件、超限保护 |
| `nucleus` | 固定写入当前目录的 `nucleus.nml`，无外部文件名入口。 | 核数据读写回归 |
| `jj2lsj_omp` | 混合输入按状态名和后缀分配。既有标签、展开和缓存路径按实际长度生成。 | 状态工作流、并行和唯一标签回归 |
| `energy-levels` | 命令行、交互混合文件与导出路径保留动态长度，按完整名称查找配套标签。 | 深目录命令行和交互读入、导出结果对照 |
| `gj`、`gj_mpi` | 共享超精细程序的混合文件读取和调试路径输入，按状态生成 Landé 报告。 | 串行及 MPI Landé 因子 |
| `hyperfine`、`hyperfine_mpi` | 动态生成混合输入与对角、非对角报告路径。 | 串行及 MPI 超精细常数 |
| `isotope`、`isotope_mpi` | 按状态生成混合输入与位移报告，调试路径走共享检查。 | 位移与角缓存回归 |
| `radial-density`、`radial-density_mpi` | 混合输入、密度文件存在性检查及最终写入均使用动态路径。 | 串行及 1/2/4 rank 密度回归 |
| `isotope-line-shift` | 两态位移报告和线移输出已按实际长度生成，保留长文件名的分目录规则。 | 混合质量位移单位回归 |

[目录探针](../../test/f2018/check_cpath_io.py)核对 rank 实际目录、还原启动目录、日志路径和失败状态。
[状态工作流](../../test/test_state_workflow.py)使用相同的 N 态输入，在串行和双进程各自对照中，
三类二进制文件共六对逐字节一致，迭代、轨道及平均能量记录一致。
[波函数回归](../../test/rwfnestimate/default_grid.py)验证 1024 字节的文件名完整到达查询，
1025 字节在查询或打开前拒绝，原 256 字节前缀指向的文件未被改写。

同步了 [MCDHF 源码快照](../reference/rmcdhf_path_length_snapshot.json)和
[编译作用域清单](../reference/plan_0009_compiled_scopes.tsv)。为通过 F2018 编译，
另将串行和 MPI 的两处超长提示语句分行，并补齐共享径向求解器格式字符串的续行符。

### macOS 首轮验证

2026-12-13，macOS arm64，GNU Fortran 16.2.0，`f2018-check` 开启串行、OpenMP、MPI 和运行时检查。
测试夹具使用工作区 `relatom-csf` 的 `d5e373f` 构建的 `rcsfs` 4.3.4。
4.3.3 生成的 LBL 前缀清单与当前原生复用测试契约不符。7 个维护中的 Make 构建均通过。

- Open MPI 使用 `mmap` 和本机 TCP 回环接口 `lo0`。FlexiBLAS 选择 `OPENBLASOPENMP` 时全量 CTest
  通过 153 项，失败 1 项，跳过和未执行均为 0。`cross_basis_interrupted_retry` 未观察到预期的
  802 字节中断文件。改用 `NETLIB` 单独复测，串行和 MPI 的 LBL、CI 中断与重试均通过。
- 127、128、129、255、256、257 字节的相对临时根实际建目录并验证了工作位置。1023、1024 字节
  的永久目录字段通过配置读入和日志核对。1025 字节的环境变量、回退路径、永久目录、rank 0 和
  worker 配置均按来源和长度报错。macOS 拒绝在 1023、1024 字节的临时根下创建 rank 子目录，
  也拒绝超过 1024 字节的能级文件路径。派生路径的内存长度检查通过，完整的超长文件读写随后在
  [Linux 上复测](#长路径读写)。
- 独立的 GNU 16 告警预算比对未通过。现行编译清单中的 `native_lbl_reuse.f90`、`terminal_output.f90`、
  `scf_iteration_output.f90` 和 `terminal_output_probe.f90` 均已存在于 `e4079665`，
  但未纳入旧预算。本次没有修改这四个文件或重录告警基线。
- 本次验证限于路径处理和文件兼容性，未评估物理精度或收敛性。

### Linux 补验

2026-12-13，Linux x86_64，GNU Fortran 16.2.1，Open MPI 5.0.11，`rcsfs` 4.3.4。
先固定 `f96151a` 核对路径和中断行为，再纳入同期的 Plan 0015、0014 输出调整
（`b8101ad`、`527e4bb`）和下述角系数修复。最终核对了工作区与验收副本的 715 个编译源文件哈希。

#### 长路径读写

[MPI 目录测试](../../test/f2018/check_cpath_io.py)逐项输出成功记录。双进程在 127、128、129、
255、256、257、1023、1024 字节的相对临时根下分别进入 `000` 和 `001`，再恢复启动目录。
另固定短临时根，将启动目录拉长到 1024 字节时两进程都能返回，1025 字节时报出实际长度和容量，
没有创建临时根。四进程独立根、共享根和 worker 超限检查均通过。

[能级文件测试](../../test/energy-levels/regression.py)记录了混合文件、配套标签和导出文件的实际路径长度。
固定版本的一次运行分别为 1192、1205 和 1196 字节。命令行与交互读入均得到短路径对照的 9 行带标签能级，
导出文件逐字节一致。两项详细日志中均无 `Filesystem rejected`。在路径上限较短的系统上仍需检查这条提示。

#### 中断与重试

[中断重试测试](../../test/test_cross_basis_retry.py)在覆盖残留文件前将首轮中断输出复制到
`--work` 下各用例的 `interrupted/`，与重试输入隔离。固定同一组二进制、单线程 BLAS/OpenMP、
本机 TCP 回环和双进程 MPI，分别使用 OpenBLAS 0.3.34（OpenMP）与 Netlib BLAS/LAPACK 3.12.1。
通过独立的动态库搜索目录切换后端，核对可执行文件哈希和实际加载的库。

两组串行 LBL 均留下 802 字节的 `spin-angular.34`，内容相同。MPI LBL、串行 CI 和 MPI CI
分别留下 676、121404 和 121260 字节的中断文件。两个后端各自的重试与下一层复用均通过，
LBL 系数最大绝对差为零，CI 矩阵和能量与各自独立计算一致。Linux 未复现 macOS 的缺失文件，
仍无法据此判定原失败与 FlexiBLAS 或某个后端有关。

#### 全量回归发现的角系数读取问题

四进程 `descriptor_input_mcdhf_mpi` 在筛选单电子贡献时触发浮点异常。
[标量系数过程](../../src/lib/spin_angular/one_electron_scalar_coefficients.f90)拒绝一对 CSF 时，
可能只定义第一个轨道索引并令其为零。Fortran 的 `.and.` 允许求值其余条件。
[串行](../../src/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90)和
[MPI](../../src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90)
现在先单独检查该索引，再读取另一索引和系数。双电子分支、阈值和 MCP 格式不变。
仅对两个调用方分别加 `-finit-real=snan` 并链接原 Check 构建的其他对象，
[描述符夹具](../../test/test_rmcdhf_descriptors.py)在修复前串行和 MPI 都复现异常，
修复后串行及 1、2、4 进程全部通过。常规构建未加该选项。

#### GNU 16 告警基线

按 [F2018 验收说明](../../test/f2018/README.md)先采集 `f96151a` 的完整候选基线，再重新编译工作树中
受影响的目标，逐配置比较文件、目标、位置、选项、消息和次数。更新后的
[告警预算](../reference/f2018/gfortran16-warning-baseline.json)及[逐文件索引](../reference/f2018/evidence-0019-gnu16-warning-baseline.md)
覆盖 8 组 Check、8 组 Audit，共 715 个源文件、10,200 次编译。16 组预算复核均通过。

- 新纳入的 `terminal_output.f90`、`scf_iteration_output.f90`、`terminal_output_probe.f90`
  各编译 16 次。`native_lbl_reuse.f90` 在 8 组 MPI 配置中分别编入 `spin-angular_mpi` 和
  `test.f2018_sparse_empty_rank`。这 64 次编译均无告警。
- 相对旧预算，520 项次仅位置变化。新增的 32 项次来自 6 条诊断。
  串行及 MPI 的 `improve_orbital` 在 `681cb0a` 将轨道行输出移到 `write_orbital_update` 后，
  仍导入未使用的 `current_radial_orbitals`，共 16 项次。
  [串行](../../src/apps/biorthtransform/serial/transform_orbital_sets.f90)及
  [MPI](../../src/apps/biorthtransform/mpi/transform_orbital_sets.f90)的 Audit 编译对
  `initial_rotation_offset`、`final_rotation_offset` 发出可能未初始化的告警，共 16 项次。
  两处循环都从第 1 组开始，首轮将两个偏移量设为 1，后续才累加前一组的轨道数平方。
  本次未发现先读后写的路径，保留这些诊断供后续审查。
- 本次没有观察到 `test.f2018_ci_mcdhf_mpi` 的 `column_ends` 诊断。该文件的哈希及目标均未变，
  四组 MPI Audit 各保留原有的一次预算。16 组实测合计 6,200 项次，含 2,224 项次
  `correctness-review`。通过预算检查不代表这些告警已消除。

#### 严格验收范围

`check-s1-m1-c0-o1-a0` 使用 [check.py](../../test/f2018/check.py) 和更新后的预算完成严格验收。
154 项注册测试全部通过，失败、跳过和未执行均为 0，包含 7 项 Make 构建、串行和双进程状态文件对照、
深目录 `mcdhf_mcp_paths` 及中断重试。其余 15 组诊断配置完成构建与告警比对，
未在每组重复运行 CTest。本次未执行 8 组 Release，也未评估物理精度或收敛性。

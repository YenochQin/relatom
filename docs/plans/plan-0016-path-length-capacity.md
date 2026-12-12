# Plan 0016 · RelAtom 路径容量与长路径支持

2026-12-12 登记，待实施。基准为 RelAtom `4d2bfad` 加上工作区内已完成的
[Plan 0015](plan-0015-program-stdout-adjustments.md) 追加修改。范围覆盖 RelAtom 全部应用和共享库。

## 目标与触发用例

将接收外部路径的短定长缓冲区统一扩展到 1024。已经动态分配的路径继续按实际长度分配，
目录、rank 子目录、状态名及文件后缀拼接后允许超过 1024。任何环节都不能静默截断路径。

在 [MCDHF 双进程回归](../../test/test_rmcdhf_mcp_paths.py) 的 `check_multiplier_sides` 中，
深层测试目录令 `mcdhf_mpi` 在启动阶段报告 `Could not read the current working directory`。
缩短测试根目录后该用例通过。实施时保留长目录作为回归输入，不能依赖缩短工作目录绕过问题。

当前有两个独立的限制。

1. [MCDHF MPI 入口](../../src/apps/mcdhf_mpi/rmcdhf_mpi_main.f90)为启动目录分配 128 个字符。
   [MPI 当前目录查询](../../src/lib/mpi/mpi_current_directory.f90)将该缓冲区传给
   [POSIX 包装过程](../../src/lib/core/posix_services.f90)，后者只为 C 字符串另留一个终止字节。
   即使 `MPI_TMP` 很短，过长的启动目录仍会失败。
2. [MPI 工作目录管理](../../src/lib/mpi/mpi_work_paths.f90)另设 `scratch_path_capacity = 128`，
   用于检查 `MPI_TMP` 和向各 rank 收发临时根目录。`disks` 直接读入定长变量，超长值有被截断的风险。

## 统一约定

- 在 [cal_constants.f90](../../src/lib/grasp_shared/cal_constants.f90) 唯一定义并公开
  `integer, parameter :: max_path_length = 1024`，由
  [grasp_parameters.f90](../../src/lib/grasp_shared/grasp_parameters.f90) 原名导出。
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
| 二 | `spin-angular`、`mcdhf`、`ci-solver` 及各自 MPI 版 | 追踪启动目录、永久 I/O 目录和临时根目录，检查角系数分片、LBL 复用、矩阵缓存、重启文件及输出。保留[按 rank 分目录及旧平铺布局读取规则](../../src/lib/mpi/mpi_indexed_mcp.f90)。 |
| 三 | `biorthtransform`、`transition` 及各自 MPI 版、`transition_phase` | 检查双态路径、临时文件和报告。同步处理双正交 MCP [读端](../../src/apps/biorthtransform_mpi/read_biorthogonal_mcp.f90)和[写端](../../src/apps/biorthtransform_mpi/write_biorthogonal_mcp.f90)的固定 128 字符形参。 |
| 四 | `wfn-estimator`、`nucleus`、`jj2lsj_omp`、`energy-levels` | 检查交互输入、文件选项、导出、摘要和调试文件。同步检查[波函数输入路径](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90)及[来源记录](../../src/lib/grasp_shared/initial_orbital_source.f90)，保证多文件同名时仍能完整区分路径。 |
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

# Suite F2018 现代化实施与验收计划

**2026-12-01 结项归档。** P0、P1 及保留的 P2 实施项已完成。三个跃迁入口已共享计算与输出，`jj2lsj_omp` 的并行工作区与缓存已通过部署回归，`rangular_omp` 已退役。双正交变换按顺序写初态和末态混合系数，写入器多实例提案已关闭。各版本的验证范围和后续发布的复验条件见下文。[跃迁去重](#p2--三个跃迁入口的计算与输出) · [验收记录与复验条件](#验收记录与复验条件)

2026-11-26 首轮按 Suite `3.4dev1` 的 `f211a0a35a957fab85c65a8a514d779183d0d59e` 复核。P0 提交 `88cb04a` 完成 RCI 续算边界、单 rank 失败传播及 V3 首轮对照。P1 的 MPI 绑定提交为 `5d77d93`，LP64 配置提交 `f493c99` 是稀疏矩阵批次的改造前基准。后续批次已实施基组与活动系数所有权、混合流写端、Davidson 残差判定和 Breit 故障传播，并取得串行和 MPI RMCDHF 的小型多根基准对照。2026-11-27 在 `ce342df0` 上继续验证了固定轨道 Ni I 的 RCI 存储分支，修复了 MPI 稠密内存路径的初猜及 Davidson 批量扩展的线性相关问题。同日完成串行和 MPI RMCDHF 在 Zn I AS1 上的七根收敛及逐 rank 峰值 RSS 对照，随后完成双正交变换的单电子解析验收，以及三个跃迁入口的单电子与 Ni I 谱线对照。Landé 因子已完成单电子 LS 极限、Ni I 九根态匹配和各 rank 矩阵元归约验证。RHFS 已完成 A、B 和相位对齐后的非对角矩阵元验收。RIS4 和 FICAL 已完成单电子及 Ni I 的质量位移、场位移和两态差验收。[同位素位移实测](../reviews/evidence-0031-isotope-shifts.md) · [超精细结构实测](../reviews/evidence-0030-hyperfine-constants.md) · [Landé 因子实测](../reviews/evidence-0029-lande-g-factors.md) · [辐射跃迁实测](../reviews/evidence-0028-radiative-transition-lines.md) · [双正交实测](../reviews/evidence-0027-biorthogonal-states-and-cache.md) · [Zn I 生产多根实测](../reviews/evidence-0026-rmcdhf-zn-multiroot.md)

范围覆盖 `src/apps` 中的构建目标及其 `src/lib` 依赖，含 Rust 描述符静态库及其 Fortran 调用端。RMCDHF 的开发和验收只覆盖 `rmcdhf`、`rmcdhf_mpi`，分别与自身基线对照。历史运行记录按当时版本解读。[CMake 入口](../../CMakeLists.txt#L158) · [RMCDHF 退役范围](../implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md)

**`rangular_omp` 已退役。** 2026-11-16 的提交 `6f962227` 移除了实现、构建开关和测试。本计划维护串行 `rangular` 与 `rangular_mpi`，角系数生成的并行入口为 MPI。旧实现的单机整程对照中，Apple M4 上 8 ranks 为 4.06 秒、8 线程为 10.56 秒，Linux x86_64 上分别为 13.49 秒和 27.06 秒。现行构建矩阵的 OpenMP 轴对应 `jj2lsj_omp`。[构建配置](../implemented/design-0002-fortran-build-profiles.md#L55) · [M4 实测](../reviews/evidence-0005-rangular-mpi-openmp-benchmark.md) · [x86 实测](../reviews/evidence-0006-rangular-mpi-openmp-x86-diagnosis.md) · [jj2lsj 构建定义](../../src/apps/jj2lsj/CMakeLists.txt)

2026-11-29，Suite `17ac3842` 的 P1 生产规模 RCI 验收完成。最后一项在单节点 8 ranks 验证了默认 Davidson 磁盘分支，并与 4-rank 独立冷启动对照矩阵、能量、系数和逐根残差。同日完成串行自旋角系数基组身份验收，并在 Suite `ec4e727fe79a` 上完成两套独立优化的多电子轨道从双正交到 E1 跃迁的端到端对照。[多电子 E1 实测](../reviews/evidence-0036-multielectron-biorthogonal-e1.md) · [串行自旋角系数实测](#p1--串行自旋角系数基组身份) · [目标布局实测](#p1--zn-i-as6-8-rank-mpi-磁盘运行) · [验收记录与复验条件](#验收记录与复验条件)

2026-11-30，含 isodata 修复的候选 `db419139` 在 Linux 目标机完成 24 配置复验，CTest 通过 2,286/2,286 项次。逐组对照首轮 `ec4e727f`，16 个 Check/Audit 配置的生产读取例程各消除一条 `path_length` 告警，其余告警身份和次数一致。8 组 Release 通过原矩阵验证。16 组严格配置仍在历史告警基线的源文件覆盖检查退出，随后各自补跑完整 CTest 并通过。首轮候选的共享库与部署定向回归已通过 72/72 项。[Linux 逐组结果](../reviews/evidence-0038-candidate-matrix.md#db419139-linux-复验) · [isodata 修复验收](#p1--isodata-打开失败路径) · [部署验收记录](../reviews/evidence-0037-shared-library-deployment.md)

2026-11-30，后续固定候选 `2224205d` 在同机通过 2,364/2,364 项次 CTest。16 个严格配置中，上轮 28 个边界告警身份合计 260 次，本轮为零，isodata 的 `path_length` 继续为零。同日在原构建目录按已审查预算定向复验，8 组 Check 和 8 组 Audit 全部通过。[Linux 复采逐组结果](../reviews/evidence-0038-candidate-matrix.md#2224205d-linux-复采) · [告警预算复验](../reviews/evidence-0038-candidate-matrix.md#2224205d-严格告警预算定向复验)

`3.4dev1` 已保留 Linux 验收使用的两笔原始提交。`32195a7f` 基于 `145d0a05` 汇总严格告警边界修复和回归，`2224205d` 随后修正了边界测试目标的 OpenMP 编译选项检查。上述 24 配置结果对应 `2224205d`。

开发分支在 `f9bf389f` 采用已签收的 `2224205d` 快照作为默认告警预算，并纳入 MPI 自旋角系数批量读取改动。3 个受影响的源文件已在 macOS 完成定向复验，8 个严格配置的告警符合预算，12 个 MPI 配置共通过 96/96 项次 CTest。本轮 Linux 增量验收集中在一个 Audit 配置。[批量读取与整合复验](#p1--默认告警预算与-mpi-自旋角系数批量读取复验)

2026-11-30，`b4ca4e49` 的生产程序在本机通过单电子 E3、M2 非零矩阵元和 `rlevels` 多文件能级对照。Check、Release 各通过 4 项定向 CTest。同一提交在 Linux x86_64 通过了一个 Audit 配置的默认告警预算和两项 MPI 自旋角系数回归。[高多极实测](../reviews/evidence-0028-radiative-transition-lines.md#单电子-e3-和-m2-非零谱线) · [多文件能级](#p2--rlevels-多文件能级与标签) · [整合版复验范围](../reviews/evidence-0038-candidate-matrix.md#b4ca4e49-整合版-linux-定向验收)

## 当前基线和优先级

| 已核对的事实 | 对实施的影响 |
| --- | --- |
| 现有代码已采用显式过程接口、标准 kind 和严格构建配置。生产 `f2018-release` 默认用 `-O2`，Check/Audit 开启 `-std=f2018 -pedantic-errors` 和隐式接口诊断。GNU 16.2.1 下已有 `0f35673` 的 24 配置通过记录。 | 在基准和候选提交各记录实际编译命令、依赖库和测试清单。标准符合性、运行时检查、警告变化及数值回归各有验收结果。[构建配置](../../cmake/FortranProfiles.cmake) · [验收矩阵](../../test/f2018/README.md) |
| 当前 CSF 输入是 V3 Parquet 描述符及 TOML 头文件。波函数和混合系数分别要求 `RAD--WFN` 和 `CSF--MIX`，双正交输出也使用当前流格式。RCI 的 `.restart` 使用带基组摘要、自能截止和运行标识的 `ci-restart` 顺序记录。 | 固定输入的顺序、块身份和摘要。比较跨格式历史数据时按物理字段解码，比较本次同格式、同运算顺序的改造时可加字节对照。[文件契约](../../README_ZH.md) · [RCI 续算写端](../../src/apps/ci-solver/common/rci_restart_records.f90#L40) |
| 必需测试已覆盖 BLAS 调用、Davidson 小矩阵、MPI 消息、部分缓存和错误路径。`state_workflow` 已要求在两个对称块选根，检查根编号、缺根失败及已有输出。 | 在现有测试上扩展真实多根轨迹、态匹配与性质对照。历史上的 Zn I 三轮、Cd I 一轮自旋角系数对照用于核验指定迭代和 I/O 行为，Zn I AS1 的独立正常收敛轨迹见本次生产多根实测。[已注册清单](../../test/f2018/required.json) · [选根用例](../../test/test_state_workflow.py#L197) · [自旋角系数对照](plan-0005-rmcdhf-mcp-production-io.md) |

本文的 **P0** 表示已定位且影响正常生产入口的错误处理缺口，以及验证修复所需的最小基线。**P1** 表示按调用链推进的绑定、接口和科学数值验收。**P2** 表示有实际消费者、所有权冲突或重复维护成本时再实施的设计改进。历史 GNU 15 方案的 P0–P9 是当时的阶段编号。F2018 允许模块状态、显式 `SAVE`、`POINTER` 和 assumed-size 形参，是否重构要结合有效输入、别名、生存期、并发及可检验性判断。[兼容性实施记录](../implemented/design-0004-f2018-compatibility.md) · [历史方案](plan-0002-f2018-migration-gnu15.md)

## 第一批实施

### P0 · 在当前入口建立首轮对照

**原有缺口。** 独立首轮比较器原先只准备 `isodata` 和 `rcsf.inp`。当前初猜从 header 取轨道表，角系数和 SCF 从 V3 文件对取基组。更新后的比较器生成一次输入，两套构建使用相同字节，分别保存输入、输出及摘要。`f2018_first_sweep_driver` 覆盖比较器本身，实际二进制对照使用独立入口。[比较器](../../test/f2018/compare_first_sweep.py) · [CTest 注册](../../test/f2018/CMakeLists.txt#L83) · [V3 夹具生成器](../../test/native_fixture.py)

**实施。** 用现有夹具生成器在独立目录生成配对的描述符和 header，给两侧提供相同的输入字节、状态名和交互应答。更新文件清单，既识别生成的输入，也检查输出完整。用相同编译器、数学库、优化选项及线程数分别构建基准和候选，存下输入、可执行文件摘要、标准输出和错误输出。先用当前源码的两个独立构建验证比较器能稳定识别一致结果，再以坏签名、缺块或改动一个科学值验证它能报告差异。历史版需要旧格式时，单独固定参考输入转换和字段映射。

**交付与退出。** 对串行 `rmcdhf` 取得可重放的一轮结果。核对自旋角系数块与记录、轨道身份及 P/Q、ASF 根、能量和系数。明确预期停因为迭代上限。较大的真实多根算例在涉及相应内核改动前冻结，首轮软件回归可以独立完成。[现有工作流夹具](../../test/test_state_workflow.py) · [首轮诊断](../../test/f2018/compare_first_sweep.py#L110)

### P0 · 修正 RCI 续算记录的读取边界

**修复前。** `rci` 与 `rci_mpi` 的 `read_ci_restart` 在一条顺序无格式 `READ` 中先取得 `radial_point_count`，随即以它为上界读入核势数组，之后才检查 `max_radial_points`。核模型参数个数和每轨道尾点也在验证前用于读入。GNU Fortran Check 已复现这些坏记录造成的运行时错误。当前两种程序通过公共读取器先验证计数、回退记录并用已验证的边界读取。矩阵续算扫描也会核验块头、行元素数及列索引。[公共读取器](../../src/apps/ci-solver/common/rci_restart_records.f90) · [核参数容量](../../src/lib/relatom_base/nuclear_model_parameters_state.f90) · [径向容量](../../src/lib/relatom_base/cal_constants.f90)

1. 从写端列出每条记录的字段、计数、目标数组和后继使用者。用实际写端生成的小型合法文件作为正例。点核的参数个数为 0，现有有限核模型为 2。核对活动网格、含 10 个填充点的工作容量、每轨道尾点，以及 CSF 和对称块计数。[模型输入](../../src/lib/core/nucleus_data_input.f90) · [串行写端](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/ci-solver/read_ci_options.f90#L215)
2. 在依赖计数的读取前验证取值和目标形状。对“计数与数组同记录”的情况，可先仅读计数，检查成功后 `BACKSPACE` 回到该记录再完整读取，对探读、定位和重读分别检查 `iostat`。顺序无格式文件中两次普通 `READ` 会消费两条记录，须用既有合法文件验明记录位置。尽量将记录解析供串行和 MPI 共用，由入口决定退出方式。
3. 按文件名、记录及适用的块或轨道报告首个错误。用合法边界值、越界计数、负计数、截断记录和非法轨道尾点做回归。正例做同模型冷启动与续算的态、能量和系数对照。负例要求程序主动给出可定位的非零失败，避免仅依赖 Debug 的运行时检查。
4. 同尺寸异序基组的校验同时检查基组计数，并在读取矩阵前核对描述符摘要。[文件契约](../implemented/design-0034-cache-restart-mcp-names.md)

### P0 · 处理 RCI 的单 rank 分片失败

**修复前。** `rci_mpi` 通过 root 广播续算选择，各 rank 随后打开自己的 `rciNNN.res`。某一片缺失、打开失败或签名错误时，该 rank 可单独进入带 barrier 的 `finalize_mpi_runtime`。用 Open MPI 5.0.11 复现 2 ranks 下 root 或 worker 单片缺失、签名错误都达到 8 秒测试超时。当前分片解析失败由 `mpi_io_errors` 报告记录和文件后终止作业。各 rank 只有部分矩阵写完时，先汇总是否存在已写的块头，再进入相同的统计归约分支。[分片入口](../../src/apps/ci-solver/mpi/connect_ci_restart_file.f90) · [MPI I/O 退出](../../src/lib/mpi/mpi_io_errors.f90) · [矩阵续算](../../src/apps/ci-solver/mpi/assemble_ci_matrix.f90)

**实施。** 在所有 rank 均能到达的阶段汇总本地状态，或在不可恢复的本地 I/O 错误上复用已有 `mpi_io_errors` 终止通路。保证出错 rank 能报告文件、rank 和阶段。沿 RCI 的头记录与矩阵记录调用链排查其他依赖集体到达的错误出口。正常完成仍经应用的集体收尾路径。[MPI I/O 错误处理](../../src/lib/mpi/mpi_io_errors.f90) · [续算矩阵乘](../../src/apps/ci-solver/mpi/multiply_restart_hamiltonian.f90)

**交付与退出。** `rci_restart_serial` 和 `rci_restart_mpi_{1,2,4}` 调用实际程序生成合法文件并续算。四 CSF、两根夹具比较冷启动、完整续算和从干净记录边界补算的结果。串行和 2-rank 用例另覆盖缺文件、坏签名、坏计数及短记录，MPI 分别只破坏 root 或 worker 的一片。测试要求诊断含分片及读取阶段、命令在超时前非零退出。[回归入口](../../test/test_rci_restart.py) · [运行说明](../../test/f2018/README.md#rci-restart-records)

本机 GNU Fortran 16.2.1、OpenBLAS 与 Open MPI 5.0.11 的首批验收记录如下。

- 两套独立 Check 构建在改动 RCI 前完成 V3 单轮基线。RCI 改动后复跑，`rmcdhf` 的七份二进制文件、科学文本和规范化诊断仍一致，停因为一轮迭代上限。
- 串行以及 MPI 1、2、4 ranks 的四 CSF、两根夹具中，完整续算和文件尾补算与各自冷启动的最大能量差、相位对齐后的最大系数差均为 0。修复前写出的串行及双 rank 文件可由修复后程序续算。串行另外测了核模型参数为空的点核记录。
- 串行及 MPI 双 rank 的坏记录在 Check 和 Release 均非零退出并报告位置。合法续算仍使用原有顺序无格式记录布局。显式设置续算 ACCY 时，网格脚本修改串行和 MPI 共用的赋值位置。[网格脚本说明](../../scripts/README.md)

### P0 · 部分续算的径向轨道尾部

2026-11-27，在 Suite `8298b1ec` 上，单 rank MPI 的四 CSF、两根部分续算在 12 次复跑中失败 10 次。续算文件只保存每条轨道至其最后有效点的 P/Q 分量。径向差分仍访问整个活动网格，读到未初始化的尾部后可能写出错误的 Hamiltonian 对角元，随后在输出 ASF 贡献时越界。串行和 MPI 共用的读取器现将最后有效点之后至活动网格末端的 P/Q 补零，与冷启动读入轨道时的约定一致。复现日志在 `temp/tests/fv.raqrp1/rci-repeat-2.log`。[公共读取器](../../src/apps/ci-solver/common/rci_restart_records.f90#L105) · [径向差分](../../src/lib/core/radial_wavefunction_derivatives.f90#L43)

在 `8298b1ec` 加上本次修复的工作树中，用 macOS arm64、GNU Fortran 16.2.0、LP64 OpenBLAS 0.3.34 和 Open MPI 5.0.11 复验。`f2018-check` 和 `f2018-release` 各通过串行及 MPI 1、2、4 ranks 的 4 项续算回归。完整续算和从干净记录边界补算均复现各自冷启动的两个根，能量差和相位对齐后的系数差分别在 `1e-10 Ha` 和 `1e-8` 的容差内。两种构建的最大归一化本征残差为 `9.618e-17`，最大正交误差为 `2.220e-16`。串行及双 rank 负例均按预期拒绝缺失或损坏的记录。Check 的单 rank 用例另连续通过 12 次。构建日志和 `check-ctest.log`、`release-ctest.log`、`check-mpi1-repeat.log` 保存在工作区 `temp/tests/rci-tail-fix.gPdghA/`。[续算回归](../../test/test_rci_restart.py)

### P0 · RCI 续算基组身份

2026-11-27，以 `8298b1ec` 加径向尾部修复的构建为对照，在同一四 CSF、两根夹具中只交换第一对 CSF。当时只校验四个计数，所以仍然匹配，串行和 MPI 双 rank 均成功读取旧矩阵并为异序基组写出混合流。以 `ef3d5902` 为基线的候选工作树在第二条记录的原有计数后写入 V3 Parquet 描述符的 64 字符 SHA-256。MPI 将摘要广播给所有 rank，各 rank 在读取各自的核模型、轨道和矩阵前先核对身份。任一分片不符即报告文件并终止作业。[续算格式](../implemented/design-0034-cache-restart-mcp-names.md) · [共用读写](../../src/apps/ci-solver/common/rci_restart_records.f90) · [MPI 广播](../../src/lib/mpi/mpi_csf_block_input.f90)

用 macOS arm64、GNU Fortran 16.2.0、LP64 OpenBLAS 0.3.34 和 Open MPI 5.0.11 复验。Check 和 Release 各通过串行及 MPI 1、2、4 ranks 的 4 项续算回归。四种布局均拒绝同尺寸异序描述符，并保留原有混合流和续算文件。串行与双 rank 负例覆盖旧签名、缺失或损坏的摘要及同尺寸错误摘要。双 rank 逐一验证 root 和 worker 分片单独出错。合法的完整续算和部分补算均复现冷启动的两个根，最大归一化本征残差为 `9.618e-17`，最大正交误差为 `2.220e-16`。Check 另通过串行和 MPI 状态工作流、MPI Breit 和网格补丁回归。旧版对照、输入及 `legacy-control.log`、`check-ctest.log`、`release-ctest.log` 保存在工作区 `temp/tests/rci-id.K3G3CZ/`。[基组身份回归](../../test/test_rci_restart.py#L151)

## P1 MPI 绑定、计数及分块

Suite 的生产和测试 MPI 调用统一使用 `mpi_f08`。`mpi_state` 继续提供共享进程状态并转发实际 MPI 接口。CMake 在启用 MPI 时检查 `MPI_Fortran_HAVE_F08_MODULE`，通过 `MPI::MPI_Fortran` 向消费者传递编译和链接依赖。连续字节类型使用 `type(MPI_Datatype)`，点对点消息使用 `MPI_Status` 或明确的 `MPI_STATUS_IGNORE`。rank、tag 和错误码使用默认整数。[MPI 构建入口](../../CMakeLists.txt#L170) · [运行时接口](../../src/lib/mpi/mpi_runtime.f90) · [MPI Fortran 绑定](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node466.htm)

| 调用链 | 计数与缓冲约束 |
| --- | --- |
| CSF 装载与广播 | 保留每批最多 8192 个 CSF 的上限，再按最宽列和默认 MPI 元素数限额缩小批次。数组形状、可选字段和批次大小先在各 rank 对齐。通过 Fortran 的 `contiguous` 形参传入连续批次，跨步实参由编译器打包并回写。零列不发送 payload。[描述符广播](../../src/lib/mpi/mpi_csf_collectives.f90) |
| `rmcdhf_mpi` | 直接系数以各 rank 的实际元素数执行 `MPI_Allgatherv`，用宽整数检查累计元素位移后转成默认整数界面。空贡献发送零个元素。保留按 rank 合并的顺序与径向求解器既有的有效系数数目。[RMCDHF 汇总](../../src/apps/mcdhf/mpi/improve_orbital_mpi.f90) · [位移校验](../../src/lib/mpi/mpi_element_counts.f90) |
| 稀疏向量、双正交、密度和超精细矩阵 | 归约前以 `MPI_COUNT_KIND` 取得数组长度或计算维度乘积，再通过公共范围检查转换。现有密集初值与 RCI 稠密分支的阶数分别受求解器门槛约束。短标量、轨道和块元数据沿用相应 MPI 数据类型。[稀疏矩阵乘](../../src/lib/mpi/mpi_sparse_matrix_product.f90) · [双正交归约](../../src/apps/biorthtransform/mpi/transform_ci_coefficients.f90) · [密度归约](../../src/apps/radial-density/mpi/density_parallel_mpi.f90) |
| 文件及数值 ABI | `MPI_COUNT_KIND` 用于内存中的计数计算。输入输出文件的索引、记录和偏移使用各自格式规定的 kind。BLAS/LAPACK 仍通过 Suite 的 LP64 显式接口调用，MPI datatype 句柄不参与这些数值调用。[自旋角系数目录](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/mpi/mpi_indexed_mcp.f90) · [BLAS/LAPACK 接口](../../src/lib/relatom_base/blas_lapack_interfaces.f90) |

GNU Fortran 16.2.1 与本机 Open MPI 5.0.11 提供 `mpi_f08`，FindMPI 报告 MPI 标准版本 3.1。试编译仅广播一个元素的 `1_MPI_COUNT_KIND` 形式时，编译器报告没有匹配的 `MPI_Bcast` 重载。本次验收覆盖默认整数 collective 和有界分块路径。MPI-4 大计数重载须用提供该接口的部署库验证。[大计数标准接口](https://www.mpi-forum.org/docs/mpi-4.1/mpi41-report/node499.htm)

### 验收范围

- 1、2、4 ranks 用类型化字节及宽整数消息、点对点状态、可变长度汇总和解析求和验证接口。编译测试接受 `MPI_Datatype`，拒绝传入整数和 `MPI_Comm`。[消息契约](../../test/f2018/mpi_contracts.f90) · [类型检查](../../test/f2018/check_interface_rejections.py)
- 描述符测试覆盖一列一批、跨步缓冲区、部分最后一批、零列、一个 rank 出错与形状不一致。实际自旋角系数稀疏写入和读回在 2、4 ranks 下验证一份有列和其余空分片。[描述符用例](../../test/descriptor_collectives.f90) · [自旋角系数空分片用例](../../test/f2018/sparse_empty_rank.f90)
- 2、4 ranks 的窄化回归令 rank 1 提供超限计数，要求在调用 payload collective 前非零退出，并核对源诊断。实际 RCI 续算另覆盖 1、2、4 ranks 合法分片及双 rank 单分片错误。[计数失败检查](../../test/f2018/check_mpi_count_failure.py) · [RCI 回归](../../test/test_rci_restart.py)

本机 `f2018-check` 构建在 MPI 与串行目标均启用时通过 19 项 MPI 专项和另外 108 项 CTest，关闭 MPI 时另核对配置的目标范围。在相同 GNU Fortran、OpenBLAS、V3 输入及同 rank 布局下，`rmcdhf_mpi` 运行一轮。1、2、4 ranks 的 `.wfn` 和 `.mix` 与各自 P0 基线逐字节一致。RMCDHF 导入来源校验匹配 248 个文件。[来源快照](../reference/rmcdhf_mpi_f08_snapshot.json)

## P1 BLAS/LAPACK LP64 接口与配置验收

Suite 通过 `grasp_shared` 的显式 Fortran 接口使用 BLAS/LAPACK。RMCDHF 的矩阵求解调用 `DCOPY/DDOT/DSCAL`，Davidson 使用 `DGEMV` 和返回整数索引的 `IDAMAX`。RCI 和 Davidson 的压缩矩阵求解使用 `DSPEVX`，其矩阵阶数、根索引、前导维度、返回根数、`INFO` 和整数工作区均为默认整数。配置探针确认该 kind 为 32 位，`SLAMCH` 和 `DLAMCH` 分别返回 32 位与 64 位实数。MPI 大计数及文件偏移有独立的宽度约定。[显式接口](../../src/lib/relatom_base/blas_lapack_interfaces.f90) · [Davidson 残差扩展](../../src/lib/davidson_eigensolver/davidson_residual_expansion.f90) · [RCI MPI 特征求解](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90)

CMake 固定以 `BLA_SIZEOF_INTEGER=4` 搜索，并在发现库后运行探针。BLAS 探针单独链接 `BLAS::BLAS` 并执行有界的 `DGEMV` 和 `DDOT` 对照。LAPACK 探针和正式目标同用 `LAPACK::LAPACK` 的传递链接顺序，验证零阶 `DSPEVX` 只写入 `M` 和 `INFO` 各自的 32 位槽，再检查浮点返回与 BLAS 调用。LAPACK 目标已传递 BLAS 依赖。两项探针每次配置均重新编译并运行，替换库后会重新验收。它们的编译和运行记录保存在构建目录的 `CMakeFiles/grasp-linalg/`。[配置验收](../../cmake/BlasLapackLP64.cmake) · [运行探针](../../cmake/blas_lapack_lp64_probe.F90) · [CMake 库宽度选项](https://cmake.org/cmake/help/v3.31/module/FindBLAS.html)

| 验收项 | 本机 GNU Fortran 16.2.1 / CMake 4.5.1 结果 |
| --- | --- |
| 正常配置及运行链接 | Check 和 Release 都选中 LP64 OpenBLAS 并通过两项配置探针。RCI 和线性代数测试的实际动态加载检查解析到 LP64 的 `libopenblas.so.0`。运行回归覆盖指针子数组和步长、`DDOT` 返回值、`DSPEVX` 本征值、残差及正交性。[生产接口回归](../../test/f2018/linear_algebra_contracts.f90) |
| 请求 ILP64 或调用者整数为 64 位 | 显式给出 `BLA_SIZEOF_INTEGER=8` 时，CMake 在库搜索前报错。构造的 64 位默认整数调用者也在探针中被拒绝。[配置回归](../../test/f2018/check_blas_lapack_config.py) |
| 实际选中同名符号的 ILP64 OpenBLAS | 本机两种库均为 OpenBLAS 0.3.34，其配置接口确认测试的 64 位库启用了 `USE64BITINT`。单独替换所选 BLAS 时，`DGEMV` 探针拒绝该库。保留 LP64 BLAS、只替换所选 LAPACK 时，BLAS 探针通过，`DSPEVX` 的输出槽检查拒绝 ILP64 LAPACK。回归用可独立编译的同符号库覆盖两个路径，并复用已成功配置的目录验证重新检查。 |

本机 Check 构建通过 9 项专项和其余 119 项 CTest，涵盖 RCI 串行及 MPI 1、2、4 ranks 的续算和 Davidson 求解。禁用 MPI 的 Release 构建通过配置验收与线性代数两项回归。

交叉配置通过 `CMAKE_CROSSCOMPILING_EMULATOR` 执行探针。配置和部署应使用相同的库与加载环境。更换编译器、供应商库或部署环境后需重新配置并运行线性代数回归。

### P1 · 稀疏矩阵存储与数组所有权

RCI 的 `.res` 按列存储，每列元素数和 CSF 索引为默认整数。串行和 MPI 原先用默认整数累加内存列尾，即使读入数组按 `int64` 的总元素数分配。串行 RCI 还在进入小矩阵分支前计算了默认整数的三角长度。现在累计位置从 RCI 装载一直以 `int64` 传到矩阵乘和 Davidson 初始子空间提取。小矩阵的三角长度只在阶数检查之后计算。RMCDHF 在顺序自旋角系数及 MPI 索引自旋角系数读入后扩展列尾。自旋角系数的 32 位位置字段、RCI 每列记录和 LP64 调用继续使用各自的整数约定。[共享存储](../../src/lib/relatom_base/sparse_hamiltonian_storage.f90) · [串行 RCI 装载](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90) · [MPI RCI 装载](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90) · [MPI 自旋角系数读入](../../src/apps/mcdhf/mpi/solve_hamiltonian_blocks_mpi.f90)

矩阵值、列尾和 CSF 索引由模块中的 `allocatable` 持有。RCI 装配期间按列容量分配，求解时按所选存储方式分配。RMCDHF 按块分配，轨道势例程在其独立阶段使用索引数组。调用链上没有这三个数组的原地扩容或指针别名。串行 `rmcdhf` 的跳块分支原先漏释放矩阵值，现将值数组分配放到跳过判定之后。串行 RCI 的内存估算及 MPI RMCDHF 的工作区预留已计入每个列尾 8 字节。通用 `ralloc` 的显式下界整数和字节重载按新旧下标区间的交集复制，覆盖空交集。GNU 16.2.1 在旧实现中复现了从 `-2:1` 扩到 `-3:3` 时读取旧数组下标 `-3` 的越界。[数组回归](../../test/f2018/array_memory.f90) · [跳块及重用回归](../../test/f2018/ci_damping.F90) · [RMCDHF 来源清单](../reference/rmcdhf_sparse_storage_snapshot.json)

本地用 GNU Fortran 16.2.1、LP64 OpenBLAS 和 Open MPI 5.0.11 构建候选工作树，在 `f2018-check` 下验证。串行构建通过 83 项 CTest。MPI 构建首轮通过 126 项，更新来源清单后复跑两个来源检查通过，使用较短临时路径重跑双基组流程也通过，共 129 项。RCI 续算和生产块求解的分配、跳块及重用覆盖 MPI 1、2、4 ranks。另有稀疏矩阵乘与空分区用例。和 `f493c99` 的串行固定首轮对照中，`rmcdhf` 的七份二进制输出逐字节一致，科学文本一致。`rmcdhf_mpi` 用同一套双对称块输入分别在 1、2、4 ranks 运行，改造前后均由求解器在第 2 轮结束。各布局的能量输出、混合系数和径向波函数逐字节一致，普通 MPI 版的每 rank 矩阵及径向追踪也逐字节一致。构建目录和日志在工作区的 `temp/tests/suite-p1-sparse/`。本批未运行超过 32 位累计位置的完整大矩阵或全配置验收矩阵。

### P1 · 基组与活动系数、混合流及多根回归

本批在上一批稀疏矩阵工作树基础上验证。活动与左侧基组的占据和耦合数组使用 `allocatable`，完整加载和合并使用 `move_alloc` 转移所有权。活动本征值、混合系数和 RCI 预计算系数使用原生分配与释放。描述符的 Rust 句柄由 Fortran 类型内部管理，关闭后清除摘要、块目录及轨道表。用两套不同 V3 基组交替读取，核对一侧失败后另一侧的已知数据和摘要，覆盖重复关闭、重开、完整基组替换以及打开失败时保留原基组。[完整基组加载](../../src/lib/core/csf_full_basis_reader.f90) · [描述符回归](../../test/descriptor_lifecycle.f90) · [来源清单](../reference/rmcdhf_basis_ownership_snapshot.json)

RCI 用两条合法的顺序记录验证累计位置跨过 `2^31-1`，MPI 自旋角系数用小分片分别检查 `2^31-1` 与 `2^31` 的拒绝路径。混合流按块顺序写入，每一轮重新建立不完整流。刷出并关闭载荷后，核对磁盘长度，再写完成签名。固定写入上限复现了短写仍产生完成签名的问题，修复后的首轮与重复写入均保留不完整签名。MPI 根进程出错时调用现有的 MPI 终止回调。[RCI 计数夹具](../../test/f2018/sparse_offset_counts.f90) · [MPI 自旋角系数边界](../../test/test_rmcdhf_mcp_paths.py) · [混合流写端](../../src/lib/core/mixing_file_format.f90) · [混合流回归](../../test/f2018/check_mixing_output.py)

解析双根夹具的能隙为 `1e-7`，有限试探空间触发 Davidson 重启。改造前的两个残差范数约 `2.85e-8`，求解器已返回成功。能量和系数的变化现用于确定扩展优先级，根的接受由残差决定。修复后两个残差范数约 `6.6e-13`，通过正交性、近简并子空间和重用返回向量的检查。Breit 小夹具对照直接项、交换项及相位，非法轨道组合和零张量秩分支输出诊断并以非零状态退出，MPI 单个工作 rank 的失败触发全作业终止。[Davidson 回归](../../test/f2018/davidson_contracts.F90) · [Breit 回归](../../test/f2018/breit_radial_contracts.F90) · [RCI MPI 接线](../../src/apps/ci-solver/mpi/rci_mpi_main.f90)

串行和 MPI RMCDHF 分别与各自的上一批构建对照，使用同一套 Ni 核参数、双对称块和初始轨道，每个布局共用一份自旋角系数输入。偶块选根 1、2，奇块选根 1，等权并仅更新 `1s`。固定首轮均因迭代上限结束，独立运行中`rmcdhf` 在第 3 轮结束，2-rank `rmcdhf_mpi` 在第 2 轮结束。各自对照的能量轨迹、混合流和径向波函数一致。固定轨道 RCI 的小稠密块由实际 `.res` 重建矩阵，核对冷启动、完整续算和部分续算的两个根。串行及 MPI 1、2、4 ranks 的最大归一化残差为 `9.548e-17`，最大正交误差为 `3.331e-16`。[RCI 残差回归](../../test/test_rci_restart.py)

GNU Fortran 16.2.1、LP64 OpenBLAS 和 Open MPI 5.0.11 的 `f2018-check` 构建通过串行 87 项及 MPI 135 项 CTest。用 16 个轨道和 8,193 个 CSF 另行核对 Fortran 读取边界，检查第 8,192 和 8,193 行的占据与次序，以及末行耦合码，读取进程峰值 RSS 为 143,276 KiB。构建及日志位于工作区 `temp/tests/suite-p1-follow-up/`。该批次之后，Zn I AS1 的生产多根轨迹与逐 rank 峰值见后文。该批次之后的候选版全配置运行及严格告警状态见[24 配置实测](../reviews/evidence-0038-candidate-matrix.md)。

### P1 · 固定轨道 RCI 的 Davidson 存储分支

2026-11-27，以 Suite `ce342df0` 为基准，在本批工作树、macOS arm64、GNU Fortran 16.2.0、LP64 OpenBLAS 0.3.34 和 Open MPI 5.0.11 下复核。解析夹具取 12 阶对称三对角矩阵，对角元为 −4，相邻非对角元为 −0.5，比较第 1、3 根与正弦解析解。把初猜阶数缩至 3，用实际 RCI 块求解器分别走串行稀疏内存、磁盘分支，以及 MPI 的稀疏内存、稠密内存、磁盘分支。每例从计算摘要确认所走分支。

- 修复前，2-rank 稠密内存分支在每个 rank 上只对本地列构成的初始子矩阵调用 LAPACK，第一根能量误差为 0.398。现先归约打包的初始子矩阵，各 rank 使用同样的初猜。[MPI 稠密初猜](../../src/apps/ci-solver/mpi/initialize_dense_eigenvectors.f90)
- 磁盘分支一次扩展多个 Davidson 方向。线性相关的修正列在第二遍正交化后有时只剩舍入误差，归一化后仍被纳入投影。修复前串行第一根归一化残差为 0.0461。现用已有基上投影最小的坐标方向构造正交补列，实测串行和 MPI 1、2、4 ranks 的解析根、相位对齐系数、残差和正交性均通过。原有近简并双根、重启和返回向量重用回归也通过。[解析回归](../../test/f2018/rci_storage.F90) · [正交化](../../src/lib/davidson_eigensolver/davidson_orthonormalization.f90)

**Ni I 固定轨道对照。** 用 Suite 的 `data/isodata`、`data/test.wfn` 与 `data/test.c` 首个完整的 81-CSF、J=0 偶宇称块，生成 V3 文件对，选根 1、3。分别跑 Coulomb，以及在 Coulomb 上单独打开 Breit（频率因子 `1e-6`）、正常质量位移、比质量位移、真空极化、自能（冷启动截止 n=4）。每个算符各用基准版串行和 2-rank 程序冷启动，取得 LAPACK 根和布局匹配的 `.res`。候选的实验构建只将调用处的初猜阶数调为 8，磁盘构建另将内存门槛设为 0。从同一组记录完整续算，检查矩阵记录摘要、终止状态、根身份和逐根误差。生产入口沿用 2,000 个 CSF 和 268,435,456 个矩阵元素的门槛。

| 检查量 | 六个算符设置、两种布局和两种存储的结果 |
| --- | --- |
| 每个算符的矩阵和根 | 串行与 2-rank 分片重建的矩阵逐元素一致。Breit 包含闭壳层标量能移。独立稠密求解与基准根的最大能量差为 `1.14e-12 Ha`。 |
| 两个总能量及两根间隔 | 24 次 Davidson 续算均正常结束，与各自基准混合流的差均为 `0 Ha`。 |
| 相位对齐系数、归一化残差 | 最大系数差约为 `5.71e-10`（正常质量位移，2 ranks，稀疏内存，第 3 根的第 64 个 CSF）。最大残差约为 `5.98e-14`（自能，串行，稀疏内存，第 3 根）。 |
| 正交性 | 两根 Gram 矩阵相对单位阵的最大元素误差约为 `2.00e-15`（Breit，2 ranks，磁盘，第 3 根的归一化误差）。 |

该物理输入在内存模式选择稀疏存储。MPI 稠密内存的数值证据来自解析夹具。默认门槛下的 MPI 磁盘实测见 [Zn I AS6 生产规模 RCI](#p1--zn-i-as6-生产规模-rci)。本地算例、应答、逐根结果和分片摘要保存在工作区 `temp/tests/rci-p1/ni/`，汇总文件为 `summary.json`。原始失败见同级工作目录 `temp/tests/rci-p1/` 的 `control-serial.log`、`control-mpi.log`。[回归说明](../../test/f2018/README.md#rci-davidson-storage-paths)

Check 和 Release 各通过 14 项专项 CTest，含新增的 11 项存储回归和已有的 3 项 Davidson 回归。本机启用串行、MPI 和 OpenMP 的完整 Check 配置通过 143/146 项。基准 `ce342df0` 单独复现三项平台相关失败，原因涉及 Linux 的 `/proc/meminfo` 和 macOS 自带 `mv` 对 `-T` 的支持。同一工作目录下的 `check-targeted.log`、`release-targeted.log`、`full-ctest.log`、`baseline-platform.log` 分别保存专项、全量及基准复现结果。

### P1 · Zn I AS6 生产规模 RCI

2026-11-28，使用 Suite `17ac3842` 的 `f2018-release` 构建，在单台 Linux x86_64 测试机上通过 Open MPI 5.0.11 直接运行。GNU Fortran 16.2.1 构建日志确认 BLAS 和 LAPACK 均使用通过 LP64 探针的 OpenBLAS。每 rank 固定 1 个 BLAS 线程和 1 个 OpenMP 线程。以 MPI 4 ranks 冷启动为同输入数值对照，比较 MPI 1 rank 冷启动及同布局完整续算。三次运行均保留生产默认门槛。[MPI 分支判定](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/ci-solver_mpi/diagonalize_hamiltonian_block.f90#L263)

从 Zn I AS6 保留 `J=0` 偶宇称块的 158,236 个 CSF 及原顺序，使用相同的 Zn-67 有限核、70 个固定径向轨道和 590 点 RCI 默认网格。三个用例均取纯 Dirac–Coulomb 的第 1、2 根，关闭零阶／一阶分区。提取后 V3 描述符的 SHA-256 为 `a3b3c752cce41fb2cbc9ee888296179dc942c526c0f393ec176ffc87eb720f5b`，三份 `.cimix` 的基组摘要均与之匹配。4-rank 冷启动日志的四个本地存储计数合计为 422,373,744，与 1-rank 计数相同，占下三角位置的 3.37%。[混合流读回](../../test/mixing_stream.py)

| 运行 | 默认选择的分支 | 最大 rank 存储元素数 | 读回矩阵行数 | Davidson 迭代／矩阵向量乘 | 墙钟时间 | 每 rank 峰值 RSS | 续算文件总量 |
| --- | --- | ---: | --- | ---: | ---: | ---: | ---: |
| MPI 4 ranks 冷启动 | 稀疏内存 | 105,691,005 | 0 | 105／107 | 964.69 s | 1.549–1.596 GiB | 4.725 GiB |
| MPI 1 rank 冷启动 | 磁盘 | 422,373,744 | 0 | 59／108 | 3,786.64 s | 0.425 GiB | 4.724 GiB |
| MPI 1 rank 完整续算 | 磁盘 | 422,373,744 | 158,236／158,236 | 59／108 | 88.31 s | 0.424 GiB | 4.724 GiB |

三次运行均正常结束，各 rank 退出码为 0。1 rank 在冷启动和完整续算中均超过默认门槛 268,435,456，摘要记录 `matrix stored on disc`。续算读完该块的全部矩阵行，两个 1-rank `.cimix` 逐字节一致。三次运行在混合流精度下的两根总能量均为 `−1794.7149725709933 Ha` 和 `−1794.4606574704967 Ha`，间隔为 `0.25431510049656936 Ha`。1 rank 与 4 ranks 的相位对齐系数最大绝对差为 `9.30e-11`，位于第 2 根的第 15 个 CSF。两根 Gram 矩阵相对单位阵的最大绝对误差为 `2.22e-15`（1 rank）和 `5.11e-15`（4 ranks）。[续算矩阵读回](../../src/apps/ci-solver/mpi/assemble_ci_matrix.f90#L58)

原始输入及三个回传包保存在工作区 `temp/Zn_I/Zn_I_as6/`。文件为 `Zn_I_AS6_J0_MPI1_cold_results.tar.gz`、`Zn_I_AS6_J0_MPI1_restart_results.tar.gz`、`Zn_I_AS6_J0_MPI4_cold_results.tar.gz`，含计算日志、摘要、混合流及逐 rank 资源记录。两份 `comparison.json` 分别在 `temp/tests/zn-as6-mpi1-review.J1NwfB/` 和 `temp/tests/zn-as6-mpi1-restart-review.mYOVg0/`。原 `.restart` 矩阵分片保留在测试机。

**独立矩阵及逐根残差通过。** 2026-11-28，测试机用[独立流式校验脚本](../../scripts/verify_rci_restart_matrix.py)读回 MPI 1-rank 磁盘与 MPI 4-rank 稀疏内存的 `.restart` 分片，并用各自冷启动的 `.cimix` 复算本征方程残差。两套分片的基组和计算设置摘要相同，均覆盖 158,236 个 CSF 行。逐项对照的 422,373,744 个下三角存储位置全部匹配，差异元素为 0，矩阵最大绝对差为 `0 Ha`，两套矩阵的 Frobenius 范数均为 `702406.4481726538 Ha`。下三角记录通过索引校验，每个非对角元按镜像关系累加到 `Hc` 的两个分量。独立装配交换元需要额外计算。

| 布局 | 根 | 残差二范数（Ha） | 归一化残差 | 最大残差分量（Ha）及 CSF |
| --- | ---: | ---: | ---: | --- |
| MPI 1 rank | 1 | `6.85304e-10` | `9.73165e-16` | `6.90223e-11`（153） |
| MPI 1 rank | 2 | `7.66301e-10` | `1.08819e-15` | `7.91938e-11`（98） |
| MPI 4 ranks | 1 | `5.80967e-10` | `8.25001e-16` | `4.80429e-11`（117） |
| MPI 4 ranks | 2 | `8.33238e-10` | `1.18324e-15` | `8.12214e-11`（56,639） |

四个归一化残差均通过本次采用的 `1e-10` 判据。回传报告位于工作区 `temp/Zn_I/Zn_I_as6/zn_as6_j0_matrix_validation.json`，SHA-256 为 `e42c110840ae231e879463c26b946f35b5855bb58f62a3a70ab9b9ecb1dc96bc`。两套报告能量与原回传混合流一致，4-rank 的各分片元素数与冷启动日志一致。[数值对照协议](#数值对照协议)

**串行默认磁盘冷启动与完整续算通过。** 2026-11-28，用同一份 Zn I AS6 输入在 Linux x86_64 测试机上运行串行 `rci`。回传构建记录确认 Suite `17ac3842`、`f2018-release`、GNU Fortran 16.2.1 及通过 LP64 探针的 OpenBLAS。两次使用同一可执行文件，均以退出码 0 正常结束，摘要均记录 `matrix stored on disc`。串行矩阵存储 422,373,744 个下三角元素，程序的内存存储估算为 633,718,853 个实数元素当量，超过默认门槛 268,435,456。完整续算前后同一份 4.724 GiB 矩阵文件的 SHA-256 一致。[串行分支判定](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90#L223)

| 串行运行 | 读回矩阵行数 | Davidson 迭代／矩阵向量乘 | 墙钟时间 | 峰值 RSS | 第 1 根归一化残差 | 第 2 根归一化残差 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 冷启动 | 0／158,236 | 59／108 | 3,726.96 s | 0.329 GiB | `9.72095e-16` | `1.09221e-15` |
| 完整续算 | 158,236／158,236 | 59／108 | 82.78 s | 0.326 GiB | `9.72095e-16` | `1.09221e-15` |

两份串行 `.cimix` 逐字节一致。与 MPI 1 rank 和 4 ranks 的冷启动对照，两根总能量及根间隔的绝对差均为 `0 Ha`。相位对齐后的最大系数差分别为 `9.00084e-13`（MPI 1 rank，第 2 根第 46 个 CSF）和 `9.33979e-11`（MPI 4 ranks，第 2 根第 15 个 CSF），均低于本次采用的 `1e-8`。串行两根的最大 Gram 误差为 `3.33e-15`，归一化残差均低于 `1e-10`。最大残差分量为 `7.84849e-11 Ha`，位于第 2 根的第 98 个 CSF。回传包 `temp/Zn_I/Zn_I_as6/serial_results.tar.gz` 保存测试机流式复算报告 `serial_validation.json`、构建记录、两份混合流和日志，SHA-256 为 `5502cbe2cbda96c31872e7d00293e5f3e0079c16c8e44674b8cbe184ccbba37a`。本地从回传的串行与 MPI 混合流复核了根身份、能量及系数差。[串行验收脚本](../../scripts/accept_rci_serial_restart.py)

**MPI 4-rank 默认稀疏内存完整续算通过。** 2026-11-29，在同一台 Linux x86_64 测试机上用 Suite `17ac3842` 的 `f2018-release` 构建运行，使用 GNU Fortran 16.2.1、Open MPI 5.0.11 和通过 LP64 探针的 OpenBLAS。沿用 Zn I AS6 的 `J=0` 偶宇称块、70 个固定径向轨道及冷启动的四份矩阵分片。每个 rank 读回 `39,559／39,559` 行，合计 158,236 行，补算 0 行。四份分片续算前后的 SHA-256 逐一相同，合计 422,373,744 个存储元素、4.725 GiB。最大 rank 的存储元素数为 105,691,005，低于默认门槛 268,435,456，日志确认进入 Davidson 稀疏内存分支。四个 rank 均正常结束，Davidson 迭代和矩阵向量乘仍为 105／107。含 MPI 启动的墙钟时间为 24.97 s，最慢 rank 用时为 24.20 s。[MPI 矩阵续算入口](../../src/apps/ci-solver/mpi/assemble_ci_matrix.f90#L58)

| MPI rank | 冷启动峰值 RSS（MiB） | 完整续算峰值 RSS（MiB） | 续算减冷启动（MiB） |
| ---: | ---: | ---: | ---: |
| 0 | 1,634.20 | 1,626.37 | −7.84 |
| 1 | 1,604.84 | 1,585.59 | −19.25 |
| 2 | 1,586.43 | 1,604.42 | +17.98 |
| 3 | 1,587.13 | 1,586.37 | −0.76 |

冷启动与续算的 `.cimix` 逐字节一致。两根身份一致，总能量分别为 `−1794.7149725709933 Ha` 和 `−1794.4606574704967 Ha`，能量和根间隔差均为 `0 Ha`，相位对齐后的最大系数差均为 0。测试机在两次运行的分片上独立流式计算，得到相同的两根归一化残差 `8.25001e-16` 和 `1.18324e-15`，与前次验收的冷启动残差一致，均通过 `1e-10` 判据。

回传包 `temp/Zn_I/Zn_I_as6/mpi4_sparse_restart_results.tar.gz` 的 SHA-256 为 `ff9829d274f7cdad0fb528d78507466f4640b2cb89212186dda3cffa5cdde9cf`，含 `mpi4_sparse_restart_validation.json`、构建及逐 rank 日志、两份混合流和分片摘要。原始矩阵分片保留在测试机。本地核对了日志及分片摘要，从回传混合流复核了两根能量和系数，并结合报告中的矩阵范数与残差范数核对了归一化残差。本地复核报告为 `temp/tests/zn-as6-mpi4-full-restart.20261129/linux-return-review-8wu3yn1a/local_review.json`。

### P1 · Zn I AS6 8-rank MPI 磁盘运行

**目标部署布局的默认磁盘运行通过。** 2026-11-29，在单台 Linux x86_64 测试机的 NVMe/XFS 工作盘上以 8 ranks 验收，另以 4 ranks 在同一盘独立冷启动作参考。目标运行的 Open MPI 日志确认八个 rank 分别绑定到不同的物理核心，两次均设每 rank 一个 BLAS 线程和一个 OpenMP 线程。两次使用同一 Suite `17ac3842` 的 `f2018-release` 可执行文件，由 GNU Fortran 16.2.1、Open MPI 5.0.11 和通过 LP64 探针的 OpenBLAS 构建。算例取 Zn I AS6 的完整 `J=1` 偶宇称块，共 451,793 个 CSF，沿用 Zn-67 有限核、70 个固定径向轨道和默认网格。求纯 Dirac–Coulomb 第 1、2 根，关闭一阶分区。基组摘要为 `5b1195380fb39e5818ed91297ea0be97c35cdf2b016ee9e094b665378681b169`。

目标和参考的最大分片分别存储 350,367,889 和 700,716,689 个元素，均超过默认门槛 268,435,456。两次均记录 `Sparse - Disk, iniestsd`，所有 rank 都从零行开始装配并随后从各自的分片读取对角元。两次各经 61 次 Davidson 迭代和 120 次矩阵向量乘正常结束，含 MPI 启动的墙钟时间分别为 4,540.26 s 和 8,201.69 s。参考耗时为目标的 1.81 倍。分片总量分别为 31.331 GiB 和 31.329 GiB。[MPI 磁盘分支判定](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/ci-solver_mpi/diagonalize_hamiltonian_block.f90#L270)

| 运行 | MPI rank | 装配行数 | 峰值 RSS（MiB） | 分片字节数 |
| --- | ---: | ---: | ---: | ---: |
| 8 ranks | 0 | 56,475 | 904.16 | 4,205,653,034 |
| 8 ranks | 1 | 56,474 | 853.20 | 4,205,802,018 |
| 8 ranks | 2 | 56,474 | 850.83 | 4,204,192,290 |
| 8 ranks | 3 | 56,474 | 868.13 | 4,204,734,774 |
| 8 ranks | 4 | 56,474 | 852.21 | 4,204,990,410 |
| 8 ranks | 5 | 56,474 | 851.27 | 4,206,031,086 |
| 8 ranks | 6 | 56,474 | 852.11 | 4,205,796,546 |
| 8 ranks | 7 | 56,474 | 852.82 | 4,203,927,690 |
| 4 ranks | 0 | 112,949 | 901.06 | 8,410,156,506 |
| 4 ranks | 1 | 112,948 | 850.79 | 8,411,346,166 |
| 4 ranks | 2 | 112,948 | 868.62 | 8,409,501,898 |
| 4 ranks | 3 | 112,948 | 852.02 | 8,408,175,526 |

测试机流式逐项比对两套分片。2,802,349,707 个下三角存储位置均匹配，矩阵最大元素绝对差为 `0 Ha`。两根按重叠匹配后身份一致，各自总能量及根间隔差均为 `0 Ha`。最大相位对齐系数差位于第 2 根的第 65 个 CSF。两组独立复算的逐根归一化残差均低于 `1e-10`，最大 Gram 误差为 `2.66e-15`。[数值对照协议](#数值对照协议)

| 根 | 两种布局的总能量（Ha） | 最大相位对齐系数差及 CSF | 8-rank 归一化残差 | 4-rank 归一化残差 |
| ---: | ---: | --- | ---: | ---: |
| 1 | `−1794.4702709355574` | `4.55663e-13`（6） | `5.29923e-16` | `5.31477e-16` |
| 2 | `−1794.4288216641708` | `1.00381e-12`（65） | `5.45534e-16` | `5.45683e-16` |

回传包 `temp/Zn_I/Zn_I_as6/mpi_disk_results.tar.gz` 的 SHA-256 为 `1cb80456a08c11df696dd2246361692c4c6122471e199c0d85341a7fb00f9a7b`，含 `mpi_disk_validation.json`、两份 `.cimix`、构建和逐 rank 日志及分片摘要。原始 `.restart` 留在测试机，矩阵逐项对照和 `Hc − Ec` 复算均在该机完成。本地复核了绑定、分片计数与大小、两根能量及系数，并根据矩阵范数和残差范数复核了归一化残差。本地报告为 `temp/tests/zn-as6-mpi-disk.20261129/linux-return-review-0gehyotu/local_review.json`。

### P1 · Zn XXIX MPI 稠密内存

**真实基组的默认 MPI Davidson 稠密内存通过。** 2026-11-28，在 Linux x86_64 测试机上用 Suite `17ac3842`、`f2018-release`、GNU Fortran 16.2.1、Open MPI 5.0.11 和通过 LP64 探针的 OpenBLAS，以 4 ranks 运行 `rci_mpi`。算例采用 Zn-67 有限核、固定的 `1s–63s` 点 Dirac–Coulomb 试探轨道和默认径向网格，保留全部 2,016 个两电子 `J=0` 偶宇称 CSF，选纯 Dirac–Coulomb 的第 1、2 根。V3 基组摘要为 `9d8f46ae72485114837236fe98c655ad73de7000914d78b90e14f38cc5429a6a`。

该块超过 2,000 CSF 的直接 LAPACK 门槛。四个分片分别存储 507,528、508,032、508,536 和 509,040 个矩阵元素，覆盖下三角的全部 2,033,136 个位置。最大分片超过稠密存储估算 508,032，且低于默认磁盘门槛 268,435,456。日志记录 `Dense - Memory, iniestdm`，运行经 6 次 Davidson 迭代及 8 次矩阵向量乘正常结束，墙钟时间为 4.74 s。[MPI 分支判定](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/ci-solver_mpi/diagonalize_hamiltonian_block.f90#L263)

| 根 | MPI 总能量（Ha） | 对固定串行 LAPACK 参考的能量绝对差（Ha） | 相位对齐后最大系数差及 CSF | MPI 归一化残差 |
| --- | ---: | ---: | --- | ---: |
| 1 | `−892.0159088337220` | `1.81899e-12` | `8.72300e-14`（59） | `3.02822e-14` |
| 2 | `−562.6639884473714` | `9.09495e-13` | `4.39467e-13`（60） | `2.46079e-14` |

固定参考来自同版本的 macOS arm64 串行 `rci` 独立装配矩阵，再用 LAPACK 求解。两根间隔的绝对差为 `2.72848e-12 Ha`，MPI 的最大 Gram 误差为 `6.66e-16`。测试机从四片重建矩阵并独立用 LAPACK 求解，MPI 与该参考的最大能量差为 `1.59e-12 Ha`，最大相位对齐系数差为 `4.40e-13`。能量及间隔、系数、逐根归一化残差和 Gram 误差均通过本批采用的 `1e-10 Ha`、`1e-8`、`1e-10` 和 `1e-12` 判据。

本地校验回传分片 SHA-256 后重建 Linux 矩阵，复算两根归一化残差为 `3.02810e-14` 和 `2.46138e-14`，并用独立 LAPACK 求解复核两根。Linux MPI 与 macOS 串行矩阵的存储位置一致，最大元素绝对差为 `1.76087e-12 Ha`，位于下三角第 1,766 行、第 38 列。回传包 `temp/Zn_I/Zn_I_as6/mpi_dense_results.tar.gz` 保存 `mpi_dense_validation.json`、构建及运行日志、混合流和四份分片，SHA-256 为 `2a7872972b8f9c873612384593741c21cf0f0c254eb0701d8cdb2dddca33c07b`。本地复核报告为 `temp/tests/zn-xxix-mpi-dense.20261128/linux-return-review-cpsll8k5/local_replay.json`。

### P1 · Zn I AS1 MPI 多块部分续算

**真实多块部分续算通过。** 2026-11-28 在 Linux x86_64 测试机运行，2026-11-29 从回传分片独立复核。冷启动与部分续算均用 Suite `17ac3842` 的同一 `f2018-release` 可执行文件，使用 GNU Fortran 16.2.1、Open MPI 5.0.11 和通过 LP64 探针的 OpenBLAS，以 4 ranks 正常结束。输入沿用 Zn-67 有限核和 [Zn I AS1 收敛轨道](../reviews/evidence-0026-rmcdhf-zn-multiroot.md)，冻结 17 个径向轨道和四个偶宇称块的 14,551 个 CSF。V3 基组摘要为 `e00af37adf67f149b43f8674f7842226f01f27cba2aa6f556003a268340580f5`。保持默认存储门槛和纯 Dirac–Coulomb，前三块各选第 1、2 根，第四块选第 1 根。

在完整记录边界截断冷启动分片的副本，完整保留 `J=0` 块。`J=1` 的 rank 0 保留前 412 行，rank 1 保留全部 825 行，rank 2 仅保留块头，rank 3 从块头起缺失。`J=2,3` 由四个 rank 从头装配。逐 rank 的读回与装配日志符合预期，完整保存的块及行保持逐字节一致。冷启动和部分续算墙钟时间分别为 8.97 s 和 8.42 s。[MPI 部分续算入口](../../src/apps/ci-solver/mpi/assemble_ci_matrix.f90#L58)

| 偶宇称块 | 复用行数 | 补算行数 | 冷启动与续算的最大归一化残差 |
| --- | ---: | ---: | ---: |
| `J=0` | 1,212 | 0 | `1.80428e-17` |
| `J=1` | 1,237 | 2,061 | `6.40891e-15` |
| `J=2` | 0 | 4,765 | `5.45449e-15` |
| `J=3` | 0 | 5,276 | `4.62839e-15` |

四份补齐后的分片及 `.cimix` 均与冷启动逐字节一致。两组矩阵的 5,048,529 个下三角存储位置及元素全部匹配。七根的块身份和按重叠匹配的根身份一致，能量差均为 `0 Ha`，相位对齐后的最大系数差均为 0。独立逐根复算在冷启动和续算之间得到相同残差，最大值位于 `J=1` 块第 1 根，低于本批采用的 `1e-10` 判据。最大 Gram 误差为 `3.42e-15`。回传包 `temp/Zn_I/Zn_I_as6/partial_restart_results.tar.gz` 的 SHA-256 为 `67e8e47fdd6f7beaa24f0f50414ac8d11773e80d7eec766f1ad5a3152f4eb20d`，含逐 rank 日志、截断快照、矩阵分片及混合流。本地复核报告为 `temp/tests/zn-as1-mpi-partial.20261128/linux-return-review-lhiu8zzb/local_replay.json`。

### P1 · Zn I 生产多根 RMCDHF 收敛与逐 rank 内存

Zn I AS1 的 14,551 个 CSF 分成四个偶宇称块，按统计权重优化七根。串行和 MPI 程序在同输入、同布局下分别对照 `ce342df0`。串行和 2-rank MPI 的正常计算均在第 16 轮达到加权能量停止条件，逐轮混合流和径向流与各自基准逐字节相同。每个求解进程均有操作系统记录的峰值 RSS。[Zn I 生产多根实测](../reviews/evidence-0026-rmcdhf-zn-multiroot.md)

### P1 · 双正交轨道和混合系数补偿

以 Suite `5e2320a8` 为基准，`rbiotransform` 和 `rbiotransform_mpi` 在正序、共同逆序及两侧分别多一个轨道的单电子夹具上均保持了原态波函数。Check、Release 各自同输入、同布局的四份轨道与混合流逐字节一致。修复了非法顺序与奇异重叠的退出状态、同维度错误基组的角缓存误用、MPI 所选 J 的广播及共享径向流的并发写出。[数值、故障复现与回归范围](../reviews/evidence-0027-biorthogonal-states-and-cache.md)

### P1 · 多电子双正交与跃迁端到端对照

类氦 Ni XXVII 的偶、奇态分别经 SCF 优化。Check 和 Release 的串行及 2-rank MPI 均将共享 s 轨道的交叉重叠恢复至矩形单位阵，最大逐元误差为 `2.44e−12`。混合系数补偿后，两电子态重建误差最大为 `4.85e−16`。两种规范的 E1 约化矩阵元与共同轨道直接计算相差至多 `9.1e−14` a.u.（偶态先读）。MPI 换序对照将非零贡献移到 rank 1，复现同一谱线。两种构建各通过七项定向 CTest。[输入、实测值、精度与复验入口](../reviews/evidence-0036-multielectron-biorthogonal-e1.md)

### P1 · 辐射跃迁的选择定则、弱线与相位

以 Suite `5a664b58` 为基准，三个跃迁入口均已核对单电子 E1 两规范、M1、宇称与角动量禁戒、相消弱线、相位反转和谱线对能差的依赖。Ni I 五个偶宇称块九根给出 14 条 M1 和 25 条 E2，两种构建中各入口的默认报告均与自身基准逐字节相同。修复了单侧 κ 组的双正交系数补偿、不同文件的零频率处理、错误角缓存复用，以及限制不同 J 时的报告筛选。[夹具、验收范围与复验入口](../reviews/evidence-0028-radiative-transition-lines.md)

2026-12-01，基于 Suite `79b6ff19` 的工作树统一了主报告与 LSJ 报告的谱线筛选。通过角动量和宇称选择后，三个入口均跳过零频，再按发射方向的 Einstein A 与同一阈值（s⁻¹，含等号，默认 0）比较。电跃迁两种规范都须达标，磁跃迁检查一个 A。主报告同时写出能级差（cm⁻¹）和真空波长（Å），LSJ 报告另列空气波长（Å）。三个入口均以 s⁻¹ 输出主报告的 A 和 LSJ 报告的 AKI。非默认输入完成多极选择后直接进入径向网格设置。本机 Audit 通过 16 项定向 CTest，含串行、phase 和双进程 MPI 的近简并谱线与初末态换序。[谱线单位回归](../../test/test_radiative_transitions.py) · [A 阈值边界](../../test/transition_rate_cutoff.f90)

### P1 · Landé 因子与混合态身份

`gj`、`gj_mpi` 已核对三个单电子 LS 态的普通项与反常磁矩修正，并在相同轨道上匹配 Ni I 的 MCDHF、Coulomb CI 和 Coulomb+Breit CI 九根。修复了混合流标签与 CSF 基组不符时仍能给出错误 g 因子的问题。Check、Release 下串行及 MPI 1/2/4 ranks 的 32 份合法输入报告与各自基准逐字节相同。[Landé 因子实测](../reviews/evidence-0029-lande-g-factors.md)

### P1 · RHFS 超精细常数及非对角矩阵元

`rhfs`、`rhfs_mpi` 已完成单电子磁偶极和电四极解析对照，以及 Ni I 九根 MCDHF 与固定轨道 CI 的逐态验证。两个入口能正确处理零自旋核。Ni I 的七组对角 A、B、27 组非对角相互作用常数和 55 个 F 分辨非对角元已核对单位、相位与 MPI 归约。[超精细结构实测](../reviews/evidence-0030-hyperfine-constants.md)

### P1 · 同位素质量位移、场位移与谱线两态差

单电子检验了 NMS 极限、零 SMS 和接触密度。Ni I 九根的 MCDHF 与 Coulomb+Breit CI 均已逐对核对质量位移、场位移及其总和。修复了同尺寸错误基组的角缓存误用、接触密度模式的多余二次项、交换同位素后的场位移符号，以及截断报告的误读。Check、Release 的串行与 MPI 1/2/4 ranks 共核对了 32 份态报告和 888 条谱线记录。[同位素位移实测](../reviews/evidence-0031-isotope-shifts.md)

### P1 · 密度矩阵和自然轨道

以 `bd4dcaa` 为基准，串行及 MPI 1/2/4 ranks 核对了单电子统计权重、两重简并投影、Ni I 九根的电子数和占据数，以及自然轨道 `RAD--WFN` 读回。候选在三个固定模型上的 24 份密度和轨道文件与同布局基准逐字节一致。Ni I 跨布局的矩阵和占据数最大差为 `1.78e-15`。同时关闭了 RIS4 错 J 标签和 FICAL 点核误判两项复现问题。[密度及性质输入实测](../reviews/evidence-0032-density-natural-orbitals.md)

### P1 · 默认径向网格上的轨道初猜与导入

2026-11-27，在 Suite `90b4eb9a` 上的当前工作树中，用 GNU Fortran 16.2.0 和 macOS arm64 比较本批修复前后的 `rwfnestimate`。四轨道夹具用 Z=28、2 个电子，分别走点核的 220 点和有限核的 590 点默认网格。两种核模型均核对 Thomas–Fermi、屏蔽氢样初猜和保存轨道的导入。导入夹具反转文件记录顺序并翻转轨道相位，以检查按 `(n, κ)` 匹配以及 P/Q 的相位对齐。Check 与 Release 的最大归一化误差为 `9.64e-11`，最大同 κ 非对角重叠为 `5.82e-12`，相位对齐后 P/Q 最大绝对差为 `2.25e-12`。同一构建配置下，修复前后的 8 份合法输出逐字节一致。[默认网格回归](../../test/rwfnestimate/default_grid.py)

修复前，单点轨道表和重复半径可触发运行时信号。导入现在检查轨道元数据、表长、半径顺序与覆盖范围，并在拒绝输入时报告文件名。共用插值例程按源表的点数限制插值模板，保留与源表末点重合的目标网格点。两点源表只要覆盖足够的目标网格点即可通过。Check 和 Release 均通过 4 项初猜回归，包括原有 Ni/Zn 高角动量夹具。Check 另通过串行和 MPI 的状态工作流、4 项 RCI 续算回归及两项源码检查。输入、旧版复现、`metrics.log`、`check-ctest.log` 和 `release-ctest.log` 保存在工作区的 `temp/tests/rwfn-p1.dRQXeT/`。[导入检查](../../src/apps/wfn-estimator/estimate_from_saved_orbitals.f90) · [共用径向插值](../../src/lib/core/radial_orbital_interpolation.f90)

### P1 · 串行和 MPI 角系数及相位

2026-11-28，以 Suite `17ac3842` 的计算代码为基线，在 macOS arm64、GNU Fortran 16.2.0、Open MPI 5.0.11 和 LP64 OpenBLAS 0.3.34 下完成本机数值对照。`f2018-check` 与 `f2018-release` 使用同一 V3 夹具，含一个闭合 `1s` 核壳及两个价电子。四个 `J^π` 块 `0+`、`2+`、`1-` 和 `1+` 分别有 5、2、3 和 1 个 CSF。串行通道文件作为同配置对照，按块、CSF 行列对、积分标签与通道核对 MPI 1、2、4 ranks 索引分片中的每个稀疏位置和带符号系数。比较保留同一键下的多重贡献。4 ranks 下 `1+` 块有 3 个空分片。[逐 CSF 对回归](../../test/rangular/test_pair_coefficients.py) · [自旋角系数比较规则](../implemented/design-0024-mcp-compare.md) · [必需测试清单](../../test/f2018/required.json)

| 相互作用 | 各块稀疏位置数 | T 与各秩 V 的贡献数 | 各 MPI 布局对串行的最大绝对差 |
| --- | --- | --- | --- |
| 全相互作用 | 15、3、6、1 | 2、10、12、5、0 | 0 |
| 一阶限制，零阶 CSF 数 `[1, 2, 1, 1]` | 9、3、5、1 | 1、7、7、4、0 | 0 |

一阶限制从全相互作用结果中只移除 7 个两侧均为一阶 CSF 的非对角位置及其贡献。独立解析对照覆盖 `2s 3s` 的 `J=0`、`J=1` 库仑交换系数 `+1`、`−1`，`2s² ↔ 3s²` 的 `+1`，以及 `2s² ↔ 2s 3s (J=0)` 的一体 `+√2` 和闭壳层交换 `−√2`。两种构建的解析最大绝对差为 `4.44e-16`。串行多块按通道续写和 MPI 索引分片均完整读回。这项验收覆盖一次运行中连续写出多个对称块。作业中断时按[本计划的重跑约定](#验收记录与复验条件)处理。[生成和续写路径](../implemented/design-0017-rangular-flow-and-state.md)

两种配置各通过 19 项相关 CTest，覆盖串行复用开关、MPI 描述符与空分片、自旋角系数通道及串行和 MPI RMCDHF 的合法读回。索引分片回归拒绝同尺寸异序基组、错误 rank、不同批次以及缺失或截断分片。本机的构建日志、`check-ctest.log` 和 `release-ctest.log` 在工作区 `temp/tests/angular-p1.9OOJw8/`。[串行复用回归](../../test/rangular/test_reuse.py) · [MPI 路径回归](../../test/test_rmcdhf_mcp_paths.py) · [状态工作流](../../test/test_state_workflow.py)

<a id="p1--串行-mcp-基组身份"></a>

### P1 · 串行自旋角系数基组身份

2026-11-29，以 Suite `a4f740f3` 为修复前基线，在 macOS arm64、GNU Fortran 16.2.0 和 LP64 OpenBLAS 0.3.34 上验证该基线加本次修改的工作树。复用 5-CSF 双块夹具，`0+` 块有 4 个 CSF，`1−` 块有 1 个。固定初始轨道、每块第一根、等权 EOL 和两轮迭代上限。对照组使用原顺序的描述符和整套自旋角系数。负例反排第一块的描述符，或每次只混入一个由反排基组生成的通道。下表摘录串行 `rmcdhf` 在 Check 和 Release 配置下的结果。[夹具及生产入口回归](../../test/test_serial_mcp_identity.py)

| 5-CSF 输入 | 修复前 | 修复后 |
| --- | --- | --- |
| 描述符与四个通道匹配 | 两轮后达到迭代上限，两块终轮能量为 −774.686229925、−488.684316182 Ha | 两种配置均复现各自基线。逐轮输出的根能量及权重相同，终轮混合流、径向轨道和 SCF 摘要逐字节一致。两种配置下均逐项核对 11 个稀疏位置及 10 项角系数贡献，最大绝对差为 0。 |
| 同尺寸、第一块 CSF 异序 | 两种配置均进入求解，第一块终轮能量变为 −774.645360936 Ha | 两种配置均指出自旋角系数基组摘要与 V3 描述符不符。 |
| 逐一混入另一基组的 `.30`、`.31`、`.32` 或 `.33` | 8 例全部进入求解。单换 `.32` 时第一块为 −774.642515836 Ha；单换 `.30` 时该夹具的能量碰巧相同。 | 8 例均定位通道间的摘要冲突。连同异序描述符的 2 例，全部在读取选根应答和开始 SCF 迭代前以状态码 1 退出。 |

串行 `rangular` 将 V3 读取器已验证的 Parquet SHA-256 和通道号写入每个 `MC2` 公共头。`rmcdhf` 先核对各通道与结构通道 `.30` 的摘要，再核对实际加载的 V3 基组。两种配置也都拒绝修复前写出的无摘要通道，并提示用 `rangular` 重新生成。回归另验证已有 `.mix` 和 `.wfn` 在错误退出后保持逐字节一致。[公共通道头](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/core/serial_mcp_header.f90) · [描述符核对](../../src/lib/core/rmcdhf_csf_input.f90) · [旧文件处置](../implemented/design-0034-cache-restart-mcp-names.md)

Check 和 Release 各通过 11 项相关 CTest。输入、构建脚本与日志保存在工作区 `temp/tests/serial-mcp.8PHam0/`；每种配置的 `*-baseline.log`、`*-final.log`、`*-angular-comparison.json` 和 `*-ctest.log` 分别记录复现、修复后矩阵、角系数对照和回归结果。跨格式抽查中，Release 生成的串行通道与另一套夹具归档的双 rank Release 索引分片逐项相同。Check 对这份 Release 归档有一项角系数差 `1.11e-16`，旧 Check 写端复现了同一位置和差值。

### P1 · 候选版共享库与部署回归

单节点 Linux x86_64 上，启用 MPI/OpenMP 的 Check、Release 各通过 33/33 项 CTest，关闭两者的独立 Check 构建通过 6/6 项。MPI 1/2/4 ranks 均通过正常通信、空分区、描述符分块和计数边界核对。两个构建中的 24 次故障注入都由预期 rank 报错中止。共享库调用链以及 `jj2lsj_omp` 的 1/2/4 线程和串行回退已复验。目标机的 `mpi_f08` 支持此次使用的默认整数 collective，未提供宽计数广播重载。[环境、分项结果与回传摘要](../reviews/evidence-0037-shared-library-deployment.md)

### P1 · isodata 打开失败路径

2026-11-30，在 macOS arm64、GNU Fortran 16.2.0 上，以 `ec4e727fe79a` 的读取例程为基准，在修复前后分别构建 `f2018-check` 和 `f2018-release`。复用 Ni 的 `data/isodata`，将文件复制到含空格的完整路径，将子进程的文件描述符软上限设为 64，连续打开临时文件直至耗尽，再调用实际的 `read_isotope_data`。[原始告警与故障注入](../reviews/evidence-0038-candidate-matrix.md#已复现的-isodata-失败路径) · [回归驱动](../../test/f2018/check_nucleus_data_input.py) · [Fortran 夹具](../../test/f2018/nucleus_data_probe.f90)

| 输入 | 修复前的 Check 和 Release | 修复后的 Check 和 Release |
| --- | --- | --- |
| 合法 Ni 文件 | 退出码 0，读出全部 8 个字段 | 退出码 0，四份输出逐字节一致 |
| 文件存在，描述符耗尽 | 读取例程的诊断缺少路径，退出码 0 | 标准错误打印完整路径，退出码 1 |
| 文件不存在 | 报告缺失文件的路径，退出码 0 | 报告完整缺失路径，退出码 1 |

读取例程以只读模式打开既有文件，打开失败时直接输出实参路径并以非零状态终止。合法输入核对了核模型参数个数、核电荷、核质量、两个费米模型参数、核自旋、磁偶极矩和电四极矩。修复后，整数哨兵 1 和 4096 都得到相同的完整路径和退出码 1；用 Audit 的优化和告警选项单独编译该源文件时，原有的 `path_length` 未初始化告警已消除。[读取例程](../../src/lib/core/nucleus_data_input.f90)

Check 和 Release 的定向 CTest 各通过 7/7，含新增的 `f2018_isodata_input`、四项 `rwfnestimate` 回归、库源码检查和验收驱动检查。原始结果在工作区 `temp/tests/p4-isodata-open/`，各配置的 `valid.stdout`、`exhaust.stderr`、`missing.stderr` 和 `results.json` 记录修复前后对照，`after-check/suite-ctest.xml` 与 `after-release/suite-ctest.xml` 记录本轮验收。

固定提交 `db419139c604231a1afd1cd96f446e3d1cf76420` 的 Linux 复验已完成。新增用例在 24 组中各通过一次，覆盖合法 Ni 输入、描述符耗尽和缺失文件。对照两轮的逐对象记录，8 个 Check 和 8 个 Audit 配置均从 `core` 的一次 `path_length` 未初始化告警降至零。该失败路径的修复已验收。[目标机逐组对照与回传摘要](../reviews/evidence-0038-candidate-matrix.md#db419139-linux-复验)

### P1 · 跃迁混合流的未初始化告警

2026-11-30，对照 Linux 候选 `db419139`，`rtransition`、`rtransition_phase` 的 `mixing_file.44` 和 `rtransition_mpi` 的 `mixing_file.58` 均为 `-Wuninitialized`。每个身份在启用相应目标的四个 Audit 配置中各出现一次，Check 未报。修改前在 macOS arm64、GNU Fortran 16.2.0 上用相同的 Audit 编译选项复现三项。前端和优化后的转储均指向初态局部读取器的默认初始化。编译器设定了全部标量并将可分配目录的数据指针置空，又复制了此时尚无有效值的维度描述符字段，包括第二维的步长和上界。[逐项审查表](../reference/f2018/ec4e727f-correctness-review.tsv) · [读取器定义与打开校验](../../src/lib/core/mixing_file_format.f90)

| 生产入口的路径 | 实际访问与退出条件 |
| --- | --- |
| 同名初末态 | 直接使用原始 `.mix` 或 `.cimix`。旧代码在初态成功打开、分配并验证目录后才复制给末态。两侧分别推进块号，以显式位置读取同一文件，最后只关闭一次。 |
| 异名初末态 | 先验证有序双正交文件对的清单及摘要。MPI 由 rank 0 验证后同步，各 rank 再分别读取。初末态各有自己的单元和目录，失效清单在进入计算前退出。 |
| 空目录、截断或读取失败 | 打开初态失败、块数为零或目录与载荷尺寸不足时，`open_mixing_input` 终止进程。合法目录至少有一块。进入块读取后，非法根号由 `read_mixing_levels` 拒绝。分配前的清理只检查数据指针，深复制及索引所用的边界均取自成功打开后的目录。 |

上述路径均未复现读取未初始化混合系数、错误释放或谱线错误。工作树把两侧读取器的初始化集中到 `open_transition_mixing_pair`。每种多极只打开一次所需的流，切换初态块时将末态游标归零。对三个控制器和共享读取模块分别按 Check、Audit 选项编译，三条告警均已消除，共享模块也没有出现同类告警。[成对打开与块读取](../../src/apps/transition/common/read_transition_mixing_coefficients.f90) · [现行共享控制器](../../src/apps/transition/common/transition_strengths.f90)

工作树基于 `db319818`，此次涉及的四个生产源文件在改动前与 `db419139` 相同。Check、Release 各通过 7/7 项定向 CTest。另用同一双块单电子夹具对照修改前后，逐一运行普通串行、串行相位和双 rank MPI。每种构建的 12 份正常报告（同态／异态 × MCDHF／CI × 三个入口）均与修改前逐字节一致，两个构建之间也一致。六种失败输入分别为初态文件缺失、零块、目录截断、系数截断、末态产物与清单摘要不符、末态根号为零。最后一项用与坏载荷相符的夹具清单单独到达块读取器。每种构建的 18 个负例在修改前后均打印预期诊断并以状态 1 退出。[回归夹具](../../test/test_radiative_transitions.py)

原始对照在工作区 `temp/tests/mxf/`。`before/`、`core-dump/` 保存编译器转储，`paired-compile/` 保存两版逐文件编译命令、源码摘要及诊断，四份 `{before,after}-{check,release}/results.json` 保存报告摘要与失败退出码。`check.xml` 和 `release.xml` 保存 CTest 结果。一次额外运行在 OpenBLAS 初始化 libomp 时遭遇系统文件映射错误，同一输入独立重复 20 次及完整对照重跑均通过。本次三项诊断随后在 Linux 候选 `2224205d` 中消除。[Linux 复采逐组结果](../reviews/evidence-0038-candidate-matrix.md#2224205d-linux-复采)

### P1 · RMCDHF 的 CI 零范数与主分量

2026-11-30，以 Suite `145d0a05` 的工作树复核 Linux 严格告警清单中 6 个 `ia` 身份。串行和 MPI 各有一处出现在对角化后的相位选择，一处出现在阻尼及 Schmidt 正交化后。两套 CI 测试目标还各编译一次生产阻尼例程。旧代码只在找到绝对值严格大于零的分量时赋值给 `ia`。全零时可能读取未定义的下标，也可能沿用前一根的主分量。阻尼循环还先计算了范数的倒数。[逐项审查表](../reference/f2018/ec4e727f-correctness-review.tsv)

EOL 初始求解保存本轮根并跳过阻尼。从第二次求解起，先取上轮根，再按请求根顺序混合新旧系数。逐根阻尼因子默认是 0，非默认输入可逐根指定实数，MPI 由 rank 0 读取后广播。因子为 0 的根保留新解，其余根混合后归一化，再依次减去沿前面各根的投影。[串行输入](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/mcdhf/read_scf_options.f90#L375) · [MPI 输入及广播](../../src/apps/mcdhf/mpi/read_scf_options_mpi.f90#L396) · [串行矩阵求解](../../src/apps/mcdhf/serial/solve_hamiltonian_blocks.f90) · [MPI 矩阵求解](../../src/apps/mcdhf/mpi/solve_hamiltonian_blocks_mpi.f90)

| 路径 | 可达性与修复前实测 | 修复后 Check、Release 的串行和双 rank MPI |
| --- | --- | --- |
| 直接阻尼 | 使用同一 5-CSF 双块 SCF 输入，两块各选第一根。第二块只有 1 个 CSF，新旧系数均为 +1。输入接受 `d=2^54`，双精度下 `1-d` 舍入为 `-d`，混合恰为零。Check 触发浮点异常。Release 串行在轨道改进处失败，MPI 收到 SIGBUS。 | 四次均以状态 1 退出，报告 `Zero-norm CI vector after damping, block 2, root 1`。 |
| Schmidt 投影 | 控制矩阵装配先后返回 `diag(-1,1)`、`diag(1,-1)`，由生产对角化器和实际 LAPACK 按能量排序。逐根取 `d=(0,1)`，第一根选新解，第二根保留旧解，两根重合。减去投影后第二根恰为零。Check 触发浮点异常，Release 从矩阵求解返回后才被夹具拦下。 | 四次均在第 1 块第 2 根的 `Schmidt projection` 阶段以状态 1 退出。 |
| 对角化直接返回零根 | 单 CSF 根固定为 +1，成功求出的单位向量总有非零分量。小块的 `DSPEVX` 状态未用于阻止复制，大块 Davidson 的非零状态只作输出。另行注入 `DSPEVX INFO=1` 且第一根全零，旧 MPI Check 在对角化尾部复现下标越界。正常 Hamiltonian 上未观察到成功求解返回零根。 | 四次均在首次对角化、第 1 块第 1 根以状态 1 退出。 |

两条程序现共用相位选择。零根在取主分量、除以范数及写出该轮坏块之前终止，MPI 调用 `MPI_Abort`。有限非零根保留「最大绝对值并列时取第一项，使其为正」的约定。极小或极大幅度在平方求和前先按最大分量缩放。回归覆盖并列主分量、平方会下溢的非零根和平方会上溢的非零根。[相位与归一化实现](../../src/apps/mcdhf/common/ci_root_phase.f90) · [解析对照](../../test/f2018/ci_damping.F90) · [失败诊断断言](../../test/f2018/check_ci_zero_norm.py)

正常双块输入取 `d=(0,0.5)`。Check 和 Release 的串行、双 rank MPI 均正常完成，每次的 `.mix` 和 `.wfn` 均与同程序、同构建的修复前输出逐字节相同。同程序跨构建时，两块的能级最大绝对差为 `1.03e-12` Hartree 以内，CI 系数最大绝对差为 `4.67e-16` 以内。每种构建通过 12/12 项定向 CTest，含串行及 1/2/4 ranks 的解析阻尼、故障诊断、源码检查、来源校验及两种程序的 Makefile 构建。

本机 macOS arm64、GNU Fortran 16.2.0 按目标编译选项逐对象复采，Audit 的 6 条 `ia` 告警均从 1 次降至 0 次，Check 在两版均为 0。新增共用例程的 Check、Audit 单独编译也均无告警。工作区 `temp/tests/p4norm/` 下，`cli-comparison.json` 记录正常产物摘要和跨构建差值，`cli/`、`dense/`、`raw/` 分别保存生产入口、根交换和异常返回的前后日志，`strict/` 保存逐对象告警。此后 Linux 候选 `2224205d` 的完整矩阵确认 6 个 `ia` 身份均已消除。[Linux 复采逐组结果](../reviews/evidence-0038-candidate-matrix.md#2224205d-linux-复采)

### P1 · 剩余 19 项严格告警边界

2026-11-30，在 Suite `145d0a05` 的工作树完成最后 19 项边界审查。计数沿用 Linux 候选 `db419139` 的诊断身份，同一表达式涉及的不同变量、同一实现的不同目标各有独立记录。下表说明哪些输入能从程序入口到达，哪些需要在例程接口或求解过程中构造。[逐项审查表](../reference/f2018/ec4e727f-correctness-review.tsv)

| 范围 | 项数 | 可达性、修复前后对照 |
| --- | ---: | --- |
| 同位素场位移的拟合网格 | 2 | 用 Ni 输入运行 `isotope` 及双 rank `isotope_mpi`。旧 Release 接受点核高阶拟合并写出 NaN，也接受不足 14 点的 Fermi 拟合窗口；旧 Check 均异常终止。现先检查核模型及有效网格能否夹住拟合半径，再读第 10、12、14 点。两种构建均对错误输入以状态 1 退出。正常 Ni 高阶拟合、点核非拟合报告在四种组合中各自与修复前逐字节一致。20 点网格的单独探针覆盖恰满 14 点、最后一个有效区间、等于及越过末点。 |
| jj → LS 壳层伙伴占据 | 4 | 套件按 κ 分配伙伴。合法 s 壳层的双 j 编码为 (−1,1) 或 (1,1)，均走正序。直接传反序给公开的系数例程时，旧版读尚未赋值的占据数，两个构建可返回不同系数。现直接按实际占据数判断；两种合法编码及反序单伙伴用例在两种构建均得预期值。 |
| 串行自旋角系数稀疏列端点 | 1 | 生成器为每列保留对角元。在写端单独送入零条记录，带整数哨兵的旧 Check 使用 −73 作下标。现正常两列端点为 [1,2]，有所属列但总记录数不足时报错，无所属列的分区和零 CSF 的空块均可写回零计数。 |
| 整数及半整数文本宽度 | 6 | 两个整数入口对最小默认整数 −2147483648 先取反，旧 Check 异常，旧 Release 格式化失败。半整数入口的最小偶数先除二，可正常表示。三个入口现按实际十进制文本取宽度；覆盖正负十的幂及相邻值、两个极值、奇数分子的 `/2` 和调用者缓冲区后缀。 |
| RCI 自能的近核密度比 | 1 | 自能积分调用氢样轨道生成器后，在两个轨道的共同区间内寻找满足截止值的点。真实径向求积配合粗网格或短尾点，旧 Release 可收到 SIGBUS，仅有第 2 点可用时得到 NaN。现在分别诊断无合格点和参考积分不为正；正常同一轨道之比在修复前后均为 1。 |
| RMCDHF 径向变分步长 | 2 | 方法 2、4 共用正判别式的双根选择。5-CSF 双块的正常方法 2 实际进入该分支；Check、Release 的串行和双 rank MPI 均完成，四组各自的 `.mix`、`.wfn` 与修复前逐字节一致。在此处分开注入全零窗口和试探幅度 (0,+2)，旧 Check 分别暴露未定义下标和未更新的步长。现全零窗口走已有求解失败路径，(0,+2) 选择步长 +1，含零且无正幅度时返回失败。正常算例未自然触发精确抵消；步长探针在读出所选值后停止。 |
| 旧 CSF 文本对照解析器 | 3 | 仅测试校验器使用。孤立右括号、截断壳层、无分母分数和尾分隔符可使旧解析器越界、误收记录或多读一个零。现先识别完整字段再读值，合法空分壳行仍可读。校验器传播错误，缺半条记录、缺宇称或分数不全时，两种构建均非零退出；原始文本与 V3 描述符仍逐数组吻合。 |

本机 macOS arm64、GNU Fortran 16.2.0 的逐目标编译在修复前复现 Audit 19 条、Check 10 条，本次对应诊断在修复后均为 0。Check、Release 各通过 14/14 项定向 CTest，覆盖同位素串行及 MPI、jj2lsj、QED、文本描述符、自旋角系数、径向求积和来源校验。工作区 `temp/tests/p4-boundaries/` 的 `summary.json` 汇总逐项核验，`before/`、`after/`、`strict/` 和两份 JUnit XML 保留原始数据。117 项依赖输入或调用约束的条目仍保留原结论。Linux 候选 `2224205d` 的 24 配置复采已完成，这 19 个身份在各自适用的严格配置中均为零。[Linux 复采逐组结果](../reviews/evidence-0038-candidate-matrix.md#2224205d-linux-复采) · [边界回归](../../test/f2018/strict_warning_boundaries.f90) · [同位素回归](../../test/test_isotope_shifts.py) · [QED 截止与积分回归](../../test/f2018/check_qed_boundary.py) · [文本入口回归](../../test/test_csf_descriptors.py)

<a id="p1--默认告警预算与-mpi-mcp-批量读取复验"></a>

### P1 · 默认告警预算与 MPI 自旋角系数批量读取复验

2026-11-30，Suite 将已审查的 `2224205d` Linux 快照原样设为默认告警预算，SHA-256 为 `adfc21d70e5036f52555313fd5c423b3a8cf87b655085a14dcc5399971c44a89`。用仓库默认入口加载预算后回放 Linux 的 16 份诊断清单，逐组复现原判定。向每份清单中的一条诊断增加一次计数，16 组都拒绝。默认入口沿用 GNU 16.2 补丁版本兼容规则。逐文件索引涵盖 774 个源文件。[默认预算](../reference/f2018/gfortran16-warning-baseline.json) · [逐文件索引](../reference/f2018/evidence-0019-gnu16-warning-baseline.md) · [Linux 签收记录](../reviews/evidence-0038-candidate-matrix.md#2224205d-严格告警预算定向复验)

本次对照 Suite `145d0a05` 的工作树与固定候选 `2224205d`。24 组编译清单中，启用 MPI 的 12 组都将 `assemble_hamiltonian_block.f90`、`mcp_density_contractions.f90`、`rmcdhf_mcp_io.f90` 编入 `rmcdhf_mpi`，后两份还编入 CI 测试目标 `test.f2018_ci_rmcdhf_mpi`。初次 Check 编译中，汇入批量读取参数的续行使 4 条原有实数相等比较诊断各后移一行。移除导入段的一行重复说明并同步来源摘要后，4 条诊断恢复原有位置。Audit 另有 CI 测试目标第 108 行 `column_ends.dim[0].ubound` 的已审查告警。[组装例程](../../src/apps/mcdhf/mpi/assemble_hamiltonian_block.f90) · [密度收缩](../../src/apps/mcdhf/mpi/mcp_density_contractions.f90) · [批量读取实现](../../src/apps/mcdhf/mpi/rmcdhf_mcp_io.f90) · [来源摘要](../reference/rmcdhf_read_batch_snapshot.json)

在 macOS arm64、GNU Fortran 16.2.0、Open MPI 5.0.11 和 LP64 OpenBLAS 下，将串行应用和 jj2lsj OpenMP 的开关全部交叉。每个配置重编 5 个受影响对象。严格配置逐对象核对编译命令、源码与目标文件摘要，再比较告警身份和次数。

| 构建 | MPI 配置 | 严格编译记录 | 告警次数（实测 / 预算） | 定向 CTest |
| --- | ---: | ---: | ---: | ---: |
| Check | 4 | 20 | 16 / 16 | 32/32 |
| Audit | 4 | 20 | 20 / 20 | 32/32 |
| Release | 4 | 按生产配置构建 | 不采集 | 32/32 |

每组均覆盖 CI 阻尼的 1/2/4 ranks、双 rank 零范数、来源及篡改检查和预算驱动。启用串行应用的 6 组另跑 MPI 状态工作流和双 rank 自旋角系数端到端用例。默认 65,536 条、每批 1 条及 262,144 条的两轮 SCF 结果中，`.mix`、`.wfn` 和逐 rank 位模式文件分别逐字节一致。测试核对载荷读取次数，并验证 6 个非法批量参数都给出自旋角系数诊断并非零退出。[自旋角系数回归](../../test/test_rmcdhf_mcp_paths.py)

串行应用开启、OpenMP 关闭的 Check 配置首次运行自旋角系数用例时，一个 rank 在 OpenBLAS 调用 libomp 的初始化阶段收到 SIGBUS。系统记录为文件映射换页错误。同一配置重新运行全部 9 项均通过。工作区 `temp/tests/p4wt/verified.json` 汇总 12 组结果，各配置目录保存编译命令、CTest 日志和 JUnit，8 个严格配置另有原始诊断及逐项预算对照。该 Check 目录的 `attempt1-ctest.log` 和 `attempt1-initializer.json` 保存首次失败。当前工作树的实测范围为这 3 个源文件及相关用例。Linux 的 24 配置记录对应固定候选 `2224205d`。

整合到 `3.4dev1` 后，在 macOS arm64 上重新构建 `f9bf389f` 的 F2018 Check 配置，启用串行应用、MPI 和 jj2lsj OpenMP。首次完整 CTest 通过 147/148 项。`biorthogonal_states_mpi` 的一个 rank 在 OpenBLAS 初始化 libomp 时收到 SIGBUS，系统记录为文件映射换页错误。同一构建单独连续复跑该用例三次，全部通过。整合后的默认预算也逐组通过了 16 份 Linux 历史诊断清单的回放。工作区 `temp/tests/i4.qUkz/` 下的 `build.log`、`ctest.log` 和 `repeat.log` 保存本次本机构建、完整测试和复跑记录。

## 后续批次与共享库

先用第一批夹具保护读写和失败语义，再迁移通信接口。改动共用矩阵、轨道或角系数之前，先取得相应消费者的固定输入数值基线。单个子项目可按自身依赖推进。以下路径以实现库为单位；描述符的 Rust 端和 Fortran 调用端共同验收。

| 位置与优先级 | 实施范围和已有基础 | 验收证据 |
| --- | --- | --- |
| `mpi` · P1 | 本机迁移覆盖 communicator、datatype、status、常规元素计数和已有分块调用。部署库升级时重新验证可用绑定和重载。[本批验证](#p1-mpi-绑定计数及分块) | 候选版已在 Linux 目标机核对 1/2/4 ranks 的正常与失败路径、空分区、分块和计数范围。[部署实测](#p1--候选版共享库与部署回归) |
| `grasp_shared` · P1 | LP64 配置、稀疏矩阵存储、活动 SCF 系数和基组数组所有权已进行本地验收。`alloc` 约定传入无活跃目标的指针，先 `nullify` 再 `associated` 无法检测误传的活目标。按调用方选择拥有数据的 `allocatable` 或有明确生存期的借用视图。[LP64 配置验收](#p1-blaslapack-lp64-接口与配置验收) · [稀疏矩阵验收](#p1--稀疏矩阵存储与数组所有权) · [分配接口](https://github.com/YenochQin/relatom/blob/fd5eeba78327987b177dfa9b0cf8a96f113e42eb/src/lib/grasp_shared/array_memory_management.f90#L11) | 对改动的分配路径测试零长度、非 1 下界、重分配保留重叠区、释放后再用。维度扩大须在算术前转换，并在转入默认整数前检查上界。 |
| `core` · P1，混合系数按文件顺序写入 | 混合系数写入器约定每进程一次写一个流，MPI 由 root 写。已核对打开、写块、刷新、完成标记及关闭路径，并覆盖短写和根进程失败。双正交变换依次写完初态和末态的混合系数文件。径向网格与稀疏矩阵乘按已确认的共享写入依赖收紧接口。[混合流](../../src/lib/core/mixing_file_format.f90#L25) · [双正交消费者](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/biorthtransform/biorthtransform_main.f90#L194) · [网格](../../src/lib/core/radial_grid_setup.f90) | 正常文件可由独立解析器读回。核对块目录、基组摘要、根顺序和完成标记，验证中断或截断文件及 root 写入失败。保留各程序活动网格、填充点与精度初始化时序，并用同输入核对径向数组与矩阵乘结果。 |
| `csf_descriptor` 与 Fortran reader · P1 | 现行 V3 跨语言接口已有版本、容量及分块检查。`descriptor_source` 拥有 Rust 句柄，调用方须显式关闭并避免复制活句柄。已覆盖不同基组交替读取、句柄关闭及失败后的重开和替换。[Fortran 所有权](../../src/lib/core/csf_descriptor_reader.f90#L19) · [C 绑定](../../src/lib/core/csf_descriptor_c_bindings.f90) · [Rust FFI](../../rust/src/descriptor_ffi.rs) | 双基组交替读取、失败后重开、重复关闭及错误摘要均可诊断。每个所有者只释放一次。块顺序、占据与耦合码逐项一致，分块读取记录峰值内存。 |
| `davidson_eigensolver` · P1 | 保留显式矩阵乘回调，核对内部 assumed-size 数组的实际形状、下界和调用方式，先处理影响索引校验的入口。已用近简并双根夹具验证重启、返回向量重用和按根的残差判定。[回调](../../src/lib/davidson_eigensolver/davidson_eigensolver.f90) · [稀疏初值](https://github.com/YenochQin/relatom/blob/fd5eeba78327987b177dfa9b0cf8a96f113e42eb/src/lib/davidson_eigensolver/davidson_sparse_initial_estimates.f90) | 扩展已有解析矩阵和提前收敛用例，增加近简并多根、重启向量、空分区。分别比较每根本征残差、正交性和近简并子空间。 |
| `spin_angular` · P1 核查，P2 已按 `jj2lsj_omp` 的需求完成 | 通用 bra/ket 配对沿用现有工作区。`jj2lsj_omp` 按 LS 行分配并行计算，各行独立写入结果，每个线程使用私有的 Wigner 6j 缓存，初始化后的阶乘对数表只读共享。[配对数据](../../src/lib/relatom_base/csf_pair_angular_state.f90) · [并行行循环](../../src/apps/jj2lsj/jj2lsj_conversion.f90#L242) · [6j 缓存](../../src/lib/spin_angular/wigner_6j.f90#L38) | Linux 部署回归已对照标量与 OpenMP 1、2、4 线程的系数和输出，并重复运行 4 线程。修改相关调用链时，保留 NMTEJJ 整数对照及高 J、交换相位和解析零值检查，并逐对核对角系数。若修改线程缓存的生存期或初始化，在 `jj2lsj_omp` 核对冷启动、重复调用和不同线程数。[部署实测](../reviews/evidence-0037-shared-library-deployment.md) |
| `breit_angular_support` · P1 | 明确 Breit 系数累加与回调的输入输出。非法轨道组合和零张量秩已有可诊断的串行失败和 MPI 终止回归。[径向系数](https://github.com/YenochQin/relatom/blob/6629d92cdb981dd801a8e9c5b58e326ac7989eac/src/lib/breit_angular_support/breit_radial_integral_coefficients.f90#L311) · [回调回归](../../test/f2018/breit_procedure_hooks.f90) | 对照直接项、交换项、开关前后矩阵元素和相位；非法组合产生可识别的失败。用固定轨道 RCI 确认库测试覆盖的分支可在生产路径触发。 |

跨库审查应随涉及的调用链执行。以实际编译目标、宏和模块目录重新收集编译器及 Fortitude/fortls 诊断，优先逐条查明未初始化、越界、窄化、接口与跨调用局部状态。改动 `INTENT`、可见性、固定单元号或 `USE ONLY` 前检查关键字调用、重导出、回调和错误清理。早期提示数和 529 项命名映射属于各自快照。GNU 16.2.1/Linux 历史复采的 37 个新增诊断身份中，9 个是 `-Wmaybe-uninitialized`，复核时记录赋值路径和可达输入。[告警基线](../reference/f2018/evidence-0019-gnu16-warning-baseline.md) · [静态审查及工具限制](../reviews/evidence-0012-fortls-fortitude-audit.md) · [命名映射](../reference/non_csfg_variable_renames_2026-11-16.json)

## 应用程序实施与退出条件

同一行的串行、MPI 或 phase 变体分别登记对照结果。各变体先与自身版本基线比较，再解释跨变体的归约顺序、存储方式和计算分支差异。

| 应用目标 | 工作项 | 退出条件 |
| --- | --- | --- |
| `rwfnestimate` · P1 本机默认网格验收完成 | 点核和有限核的默认网格均覆盖轨道导入、Thomas–Fermi、氢样初猜及正交化。Ni/Zn 高角动量夹具已通过。网格参数变化按全流程径向网格计划验收，在各建网格阶段统一设置 `RNT/H/HP/N` 并记录实际 `ACCY`。[入口](../../src/apps/wfn-estimator/wfn_estimator_main.f90) · [全流程径向网格计划](../plans/plan-0001-radial-grid-validation.md) | 已核对轨道身份、节点数、同 κ 正交、归一化及相位对齐后的 P/Q，串行和 MPI 工作流已确认首轮 RMCDHF 可读入输出。坏轨道元数据、点数与表长有明确诊断。 |
| `rangular`、`rangular_mpi` · P1 本机数值与基组身份验收通过 | 已核对各块配对、计数、排序、通道续写及 MPI 空分片。串行按自旋角系数通道读取，MPI 按 rank 使用索引分片。[逐 CSF 对实测](#p1--串行和-mpi-角系数及相位) | 全相互作用和一阶限制均逐 CSF 对核对了稀疏位置、积分标签、带符号系数及解析相位。串行复用开关和串行及 MPI RMCDHF 合法读回已通过。MPI 拒绝异序基组及身份不符分片。串行 `rmcdhf` 在求解前拒绝同尺寸异序基组及混入通道。[串行身份验收](#p1--串行自旋角系数基组身份) |
| `rmcdhf`、`rmcdhf_mpi` · P0 首轮夹具，P1 多根 | 分别冻结 EOL 根、权重、初始轨道、变化轨道、阻尼和停止参数。跟踪每块矩阵装配、每轮混合更新、轨道更新次序以及缓存或收缩失效条件。[SCF 状态及顺序](../implemented/design-0019-rmcdhf-flow-and-state.md) | 每个变体保存同输入下的固定轮次轨迹与独立收敛轨迹。逐轮核对能量、根与权重、系数、残差、P/Q 和停止原因。MPI 分别生成与本次 rank 布局匹配的自旋角系数，记录各 rank 峰值内存。 |
| `rci`、`rci_mpi` · P0 续算通过，P1 生产规模验收完成 | 小稠密块、解析存储分支及 Ni I 六种算符设置已通过。Zn I AS6 `J=0` 块通过串行和 MPI 1 rank 默认磁盘冷启动与完整续算，以及 MPI 4 ranks 默认稀疏内存冷启动与完整续算。Zn I AS6 `J=1` 块通过目标布局的单节点 8-rank 默认磁盘运行，对照同机 4-rank 独立冷启动。Zn XXIX 的 4-rank 默认 Davidson 稠密内存和 Zn I AS1 的 4-rank 多块部分续算均通过。[生产规模实测](#p1--zn-i-as6-生产规模-rci) · [MPI 磁盘运行](#p1--zn-i-as6-8-rank-mpi-磁盘运行) · [MPI 稠密内存](#p1--zn-xxix-mpi-稠密内存) · [多块部分续算](#p1--zn-i-as1-mpi-多块部分续算) · [Breit 回归](../../test/rci_breit.py) | 已核对分支、读回或补算、逐根能量与系数、归一化残差及逐 rank 资源，保存了最大差异的块、根和元素位置。 |
| `biorthtransform`、`biorthtransform_mpi` · P1 本机解析验收完成 | 正逆序、不等维、非法顺序、奇异重叠有生产入口回归。复用角缓存前校验来源基组、κ 分组、选定 J 和 rank 身份。[解析验收](../reviews/evidence-0027-biorthogonal-states-and-cache.md) | 已核对交叉重叠、补偿后波函数、单位算符矩阵元及混合流的来源摘要。单侧独有 κ 组已在单电子跃迁流水线补验。两套独立优化的多电子轨道已完成系数补偿、两电子态重建与 E1 端到端对照。[多电子实测](#p1--多电子双正交与跃迁端到端对照) |
| `rtransition`、`rtransition_mpi`、`rtransition_phase` · P1 本机验收，P2 计算与输出已合并 | 单电子固定输入已覆盖允许、禁戒、弱线和相位约定。角缓存识别两套基组、多极、J 筛选及进程布局。[谱线验收](../reviews/evidence-0028-radiative-transition-lines.md) | 已复核 E1 两规范、M1、频率因子，Ni I 的 M1 和 E2，以及类氦 Ni XXVII 独立初末态的带符号 E1 矩阵元。单电子非零 E3 两规范及 M2 已通过解析长波、能差和相位对照。生产模型的物理收敛按算例验证。 |
| `gj`、`gj_mpi` · P1 本机验收完成 | 已验证三个单电子 LS 态、Ni I 的 MCDHF 与固定轨道 CI，并按对称块和向量重叠匹配九根。[Landé 因子实测](../reviews/evidence-0029-lande-g-factors.md) | 已核对七个 J>0 态的普通项、反常磁矩修正及总和。覆盖根重排、缺选根、整体相位和空 rank，已对照两个算符的局部矩阵元和归约。 |
| `rhfs`、`rhfs_mpi` · P1 本机验收完成 | 已核对核矩缩放、零自旋、工作区释放和 Ni I 同对称块态匹配。[超精细结构实测](../reviews/evidence-0030-hyperfine-constants.md) | MCDHF、纯 Coulomb 及 Coulomb+Breit CI 已覆盖 ΔJ=0、1、2。翻转单态符号后复原带符号矩阵元，分别对照 MHz 常数、Hartree 矩阵元与各 rank 的五路张量贡献。 |
| `ris4`、`ris4_mpi`、`fical` · P1 本机验收完成 | 已验证一体与二体缓存的基组身份、筛选阈值和有效复用。RIS4 核对混合流目录的维度、块边界、J 和宇称，FICAL 逐段检查记录与单位并按质量数识别点核。[同位素位移实测](../reviews/evidence-0031-isotope-shifts.md) | 已核对 NMS、SMS、接触密度和高阶场因子。两态差覆盖 MCDHF、CI、两种核半径输入及 GHz、MHz、meV 输出。 |
| `rdensity`、`rdensity_mpi` · P1 本机验收完成 | 根进程直接归约二维矩阵，检查 MPI 元素计数和 DSYEV 工作区。校验混合流块身份。[密度实测](../reviews/evidence-0032-density-natural-orbitals.md) | 串行及 MPI 1/2/4 ranks 已核对对称性、迹、占据数、简并子空间、自然轨道正交及流文件读回。部署平台仍按整体验收。 |
| `jj2lsj_omp` · P1 部署回归通过 | 分开核对控制器状态、只读表和线程私有缓存。关闭 OpenMP 时同一目标使用串行后端。[目标定义](../../src/apps/jj2lsj/CMakeLists.txt) · [已有 Gd I 回归](../reviews/evidence-0002-jj2lsj-gd-i-validation.md) | 串行与 OpenMP 1/2/4 线程对照完整系数、排序、标签和提前停止路径；在改动缓存生存期时加重复调用或线程组变化用例。 |
| `rlevels` · P2 本机验收通过 | 复用混合流 reader，核对多文件能级排序、可选 LSJ 标签匹配和高 J 输出。[能级入口](../../src/apps/energy-levels/energy_levels_main.f90) | 逐态核查绝对能量、激发能、相邻能级间隔与标签归属。Ni I 九根和两个混合流的同能异对称态、高 J、缺标签及损坏记录均已覆盖。[多文件实测](#p2--rlevels-多文件能级与标签) |

### P2 · 三个跃迁入口的计算与输出

2026-12-01，在 Suite `79b6ff19` 工作树上，以已统一单位和筛选规则的三个可执行文件为合并前基准。串行、phase 和 MPI 现在共用多极角系数生成、初末态块遍历、能级选择、CSF 振幅收缩及谱线计算。每条线的 Einstein A、gf 和 S 只求一次，主报告、CSV 与 LSJ 写出器使用同一组结果。phase 主报告沿用原振幅符号。MPI 按原 CSF 分配和顺序归约两个振幅，随后由 rank 0 计算并写出结果。[块遍历](../../src/apps/transition/common/transition_strengths.f90) · [能级配对](../../src/apps/transition/common/transition_level_pairs.f90) · [谱线物理量](../../src/apps/transition/common/radiative_line_strengths.f90) · [MPI 归约](../../src/apps/transition/mpi/rtransition_mpi_main.f90)

本机 GNU Fortran 16.2 Audit 定向 CTest 通过 16/16，三个入口均通过旧 Make 构建，关闭 MPI 的串行专用构建和关闭串行应用的 MPI 专用构建也已验证。对每个入口分别与其合并前基准逐字节比较，46 份主报告、10 份 LSJ 报告和 148 个角缓存完全一致。覆盖零频、近简并、弱线、相位翻转、交换初末态、单电子 E1/M1/E3/M2 及 Ni I 的 M1/E2。多电子 E1 另由端到端回归核对。回归中还修正了 MPI 拼接长工作目录时截断 `isodata` 路径的问题，已用原触发目录长度复验。逐文件摘要位于工作区 `temp/tests/p4-transition-merge/report-comparison.json`。[谱线回归](../../test/test_radiative_transitions.py) · [多电子 E1 回归](../../test/test_multielectron_transition.py)

### P2 · rlevels 多文件能级与标签

在 `b4ca4e49` 的 Check 和 Release 构建中，`rlevels_file_output` 均通过。仓库 Ni I 五块九根的绝对能量、激发能、相邻间隔、标签与参考表逐行一致。另将 MCDHF 和 CI 两个混合流按两种文件顺序输入。四个能量同为 −2 Ha 的态按输入顺序稳定排列，25/2 的正负宇称及 23/2 的标签均与各自的对称块匹配，101/2 的无标签态正常显示。相对 −2.25 Ha 基态的激发能为 54,868.66 cm⁻¹，同能相邻态间隔为零。第二个文件的 LSJ 首分量记录截断时，程序报告文件名并在输出能级表前非零退出。日志在工作区 `temp/tests/hm4/rlevels-{check,release}.log`。[Ni I 参考表](../../data/test.level) · [多文件回归](../../test/energy-levels/regression.py)

## 验收记录与复验条件

P0 的 RCI 续算及 V3 基线、P1 的 MPI 绑定及 LP64 接口、生产规模固定轨道 RCI 和本轮 Linux 自旋角系数定向验收均已完成。后续工作随具体变更、部署或发布触发。

本计划中的自旋角系数由 `rangular` 或 `rangular_mpi` 生成，供 `rmcdhf` 或 `rmcdhf_mpi` 读取。固定候选 `b4ca4e49` 的回传使用历史名称 `MCP`。当前工作树的文件名和旧数据读取规则见[命名迁移](../implemented/design-0034-cache-restart-mcp-names.md)。

**候选版严格告警预算已签收。** Linux 候选 `2224205d` 的 16 个 Check/Audit 配置在原构建目录通过已审查预算。逐组核对了 11,040 份编译记录，告警身份及次数与预算一致。保留的 220 个正确性告警身份中，103 项已有路径解释，117 项依赖输入或调用约束。24 个配置的 2,364 项次 CTest 全部来自上轮。该轮有 8 组 Release 通过原矩阵，原报告使用历史预算，记录 `full_matrix_acceptance=false`。此次定向复验单独记录 `all_strict_gates_passed=true`。[定向复验记录](../reviews/evidence-0038-candidate-matrix.md#2224205d-严格告警预算定向复验) · [逐项审查表](../reference/f2018/ec4e727f-correctness-review.tsv)

**整合版已通过一个 Audit 配置的 Linux 增量验收。** 对照 `2224205d`，`b4ca4e49` 的生产 Fortran 变更集中在 `rmcdhf_mpi` 的三个文件。选定串行应用开、MPI 开、jj2lsj OpenMP 关，串行目标提供工作流夹具的依赖。完整编译该配置一次，按仓库的默认预算核对全部编译记录。计算保留两项，每项运行一次。

| 本轮取舍 | 依据 |
| --- | --- |
| 保留 `rmcdhf_mcp_paths` | 双 rank 逐项核对批量大小、读调用、两轮 SCF 数值和位模式，并覆盖错误参数及分片边界。[自旋角系数回归](../../test/test_rmcdhf_mcp_paths.py) |
| 保留 `state_workflow_mpi` | 覆盖默认无诊断参数下从角系数生成、SCF 读回直到 CI 的生产入口。[状态工作流](../../test/test_state_workflow.py) |
| 省略其余 146 个测试名及其配置重复 | 已签收 `2224205d` 的 Linux CTest 结果。整合源码又在 macOS 通过 12 组 96 项次定向回归。串行自旋角系数、CI 阻尼、来源检查和其他程序沿用各自已有证据。[定向复验记录](#p1--默认告警预算与-mpi-自旋角系数批量读取复验) |

已从 Linux 回传包核对单配置的 884 份编译记录，重算默认告警预算，并确认两项 JUnit 均已执行通过。后续跨机器复测可通过 `SUITE_REPO` 复用目标机已有的 Rust 静态库。[回传范围与包名](../reviews/evidence-0038-candidate-matrix.md#b4ca4e49-整合版-linux-定向验收)

**LBL 的角系数生成中断时，重跑当前活性空间层的角系数生成步骤。** 在逐层优化轨道的流程中，`rangular` 或 `rangular_mpi` 用该层输入从头生成自旋角系数。按 CSF 对或 MPI 分片保存、分析和恢复中间进度不列入 Plan 0004 的实施与验收。使用固定轨道的 ML 筛选流程继续用 `rci` 计算筛选后的 CSF。生产模型的物理收敛按相应算例验证。[应用退出条件](#应用程序实施与退出条件) · [角系数生成与读回](#p1--串行和-mpi-角系数及相位)

| 何时复验 | 工作内容 |
| --- | --- |
| 计算代码或部署环境变化 | 先按受影响的调用链复验。MPI 或数学库升级时，在目标机复核实际使用的绑定、计数边界和数值接口。[部署回归](#p1--候选版共享库与部署回归) |
| 共享接口或绑定的变更涉及多个调用方，或进入正式发布验收 | 对待验收提交运行 24 配置矩阵并记录测试、告警预算和环境。当前 `b4ca4e49` 的 Linux 结果覆盖一个 Audit 配置和两项 MPI 回归。[完整矩阵入口](#执行入口与验收记录) |
| 新的生产算例 | 按模型验证轨道和活性空间收敛。Cd I 的 I/O 和 MPI 扩展性由 Plan 0003 跟踪。单电子 E3/M2 和 `rlevels` 多文件回归已有本机验收记录。[Plan 0003](../plans/plan-0003-rmcdhf-mpi-stall-diagnostics.md#5-实施状态与后续交付) · [高多极实测](../reviews/evidence-0028-radiative-transition-lines.md#单电子-e3-和-m2-非零谱线) · [多文件能级](#p2--rlevels-多文件能级与标签) |

### P2 · 混合系数写入方式

`biorthtransform` 和 `biorthtransform_mpi` 都先写完初态混合系数文件，再写末态文件。这个顺序已满足双态输出需求。结项时决定沿用现有写入器，关闭同一进程交错写多个文件的提案。[串行双态输出](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/apps/biorthtransform/biorthtransform_main.f90#L194) · [MPI 双态输出](../../src/apps/biorthtransform/mpi/biorthtransform_mpi_main.f90#L248)

## 数值对照协议

1. **固定对照条件。** 选取可重放的小型单根模型、含近简并块的多根模型，以及一套来源可追溯的真实多根输入，例如 Zn I 奇宇称小 MR。记录核模型、网格与精度、CSF 及块顺序、初猜、变分轨道、每块根选择、EOL 权重和算符开关。保存提交及构建选项、编译器/MPI/BLAS 版本、rank 和线程布局、输入摘要。近简并簇和容差在参考构建上预先确定。
2. **先比身份，再比数值。** 块的 J 与宇称、CSF 顺序、轨道量子数和离散映射精确比对。非简并态在相同对称块内按重叠匹配，比较向量和带符号矩阵元前对齐相位。近简并簇比较投影子空间，孤立的根编号或能量排序不足以确认态身份。轨道比较包含 P/Q 两分量、节点、归一化和同 κ 正交。
3. **为不同问题保留各自的判据。** 下表摘取历史方案中条件良好小夹具的候选阈值。实施时先用足够精度的输出检查基准稳定性，记录最终采用的阈值和依据。生产模型精度、活性空间收敛、I/O 性能另行评估。[候选阈值与单位](plan-0002-f2018-migration-gnu15.md#L223)

| 量 | 判读方法 |
| --- | --- |
| RCI 总能量、激发能 | 固定轨道小夹具分别比较两者的绝对差，各自候选上限为 `1e-10 Ha`。精细结构间隔另列。 |
| CI 本征方程残差 | 对每个根计算 `norm(Hc − Ec)₂ / ((norm(H)F + abs(E)) × norm(c)₂)`，候选上限为 `1e-10`。分母为零单独处理。 |
| CI 系数归一化与正交 | 计算 `max(abs(CᵀC − I))`，候选上限为 `1e-12`。同时保留最差的根或根对。 |
| SCF 固定轮次和正常收敛 | 固定轮次比较相同迭代位置的能量、系数、轨道和分支。收敛用例要求两边各自满足冻结的停止条件，记录停因、轮次和最终态匹配。达到迭代上限仅用于固定轮次结论。 |
| 性质和跃迁 | 固定核矩、算符和单位，分项对照。弱线、解析零或强抵消项使用绝对误差；电跃迁的长度及速度形式分别与自身基线比较。 |

## 执行入口与验收记录

以下示例从 Suite 仓库根目录运行。先在目标机加载匹配的 GNU Fortran 16.2、Open MPI 和 BLAS/LAPACK；示例使用工作区共享 Python 环境的 V3 `rcsfs`。每次建立独立构建目录，临时文件集中在工作区的 `temp/tests`，以满足双基组 MPI 流程的路径长度限制。第一组命令运行接口、续算及工作流回归。首轮驱动由 CTest 运行，实际二进制首轮对照使用独立的两构建入口。[首轮比较命令](../../test/f2018/README.md)

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC "$FC"
$FC -dumpfullversion
mpifort -dumpfullversion
set suite_venv (realpath ../relatom-workflows/.venv)
set suite_python "$suite_venv/bin/python"
set -gx RCSFS_TEST_CLI "$suite_venv/bin/rcsfs"
mkdir -p ../temp/tests
set suite_run (realpath (mktemp -d ../temp/tests/suite-f2018.XXXXXXXX))
set -gx TMPDIR (realpath ../temp/tests)
./configure.sh --debug --profile f2018-check --build-dir "$suite_run/check" -DRCSFS_TEST_CLI="$RCSFS_TEST_CLI"
cmake --build "$suite_run/check" --parallel 4
ctest --test-dir "$suite_run/check" --no-tests=error --output-on-failure -R '^(f2018_linear_algebra_contracts|f2018_array_memory|f2018_davidson_contracts|state_workflow_(serial|mpi)|serial_mcp_identity|csfs-interact_restart_(serial|mpi_[124])|f2018_first_sweep_driver)$'
```

完整配置验收按[上述触发条件](#验收记录与复验条件)运行。矩阵覆盖三种 profile，各有 serial、MPI 和 jj2lsj OpenMP 的八种组合。保留 `matrix-validate.json`、每个配置的 CTest 结果和严格配置的逐文件告警比对。某个组合单独通过时，按该组合报告。现行默认预算来自已审查的 `2224205d`。正式发布候选使用仓库默认预算运行 validate。[矩阵执行器](../../test/f2018/matrix.py) · [警告预算与测试范围](../../test/f2018/README.md)

```fish
"$suite_python" test/f2018/matrix.py "$suite_run/matrix" \
    --rcsfs-cli "$RCSFS_TEST_CLI" --stage validate --parallel-configs 2 --jobs 3
```

另行更新预算时，先采集 16 个严格配置的告警记录，再逐项审查源文件变化和正确性诊断。

```fish
"$suite_python" test/f2018/matrix.py "$suite_run/matrix" \
    --rcsfs-cli "$RCSFS_TEST_CLI" --stage build --parallel-configs 2 --jobs 3
"$suite_python" test/f2018/warning_inventory.py record "$suite_run/matrix" \
    --output "$suite_run/candidate-warnings.json"
```

完成诊断审查后，用已审核的候选基线运行完整验收。

```fish
"$suite_python" test/f2018/matrix.py "$suite_run/matrix" \
    --rcsfs-cli "$RCSFS_TEST_CLI" --baseline "$suite_run/candidate-warnings.json" \
    --parallel-configs 2 --jobs 3
```

每批在结果记录中写明基准与候选提交、受影响的程序、实际运行的配置、输入与日志位置、通过/失败/跳过项及未覆盖路径。数值对照同时报告最差差异的块、态、单位和终止原因。对已确认的错误保存修复前的表现、修复后的正反例和合法输入对照；对仅由诊断提示的风险保存调用链及可达性判断。后续复验结果随对应的变更或发布记录保存。

| 交付批次 | 完成时应能查到的结果 | 已取得的结果 |
| --- | --- | --- |
| 首批 · 基线与续算 | V3 实际首轮对照、串行/MPI 合法续算、基组身份、坏记录和单 rank 失败报告 | GNU Fortran 16.2.1/OpenBLAS/Check 下，两套独立构建的 `rmcdhf` 首轮科学输出一致。补齐轨道尾部并启用重启基组摘要校验后，Check 和 Release 的串行及 MPI 1/2/4-rank 续算回归均通过。 |
| MPI、ABI 与共享库 | 绑定和计数用例、链接库身份、错误传播、所有权及共享核差异报告 | 本机已增加 32 位边界、CSF 基组及活动系数所有权、混合流故障、Davidson 近简并和 Breit 回归。候选版已在 Linux 目标机通过共享库定向回归，覆盖 MPI 1/2/4 ranks、OpenMP 1/2/4 线程和串行回退。[部署实测](#p1--候选版共享库与部署回归) |
| 各程序的科学数值回归 | 串行和 MPI RMCDHF 各自的固定轮次/收敛记录、固定轨道 RCI、双正交及性质与跃迁分项对照 | 串行和 MPI RMCDHF 已完成小型多根、Zn I AS1 七根收敛及串行／2-rank 峰值内存对照。固定轨道 RCI 已覆盖小稠密块、解析存储分支及 Ni I 六种算符设置的双根对照。双正交已完成单电子解析、角缓存与类氦 Ni XXVII 独立优化轨道的两电子态重建及 E1 端到端验收。辐射跃迁已完成单电子 E1/M1/E3/M2 及 Ni I 的 M1/E2 对照；Landé 因子已完成 LS、Ni I 态匹配和 MPI 归约对照。RHFS 已完成 A、B 及非对角元的相位、单位与归约对照。RIS4 与 FICAL 已核对 NMS、SMS、场位移及谱线总位移。密度批次已完成单电子解析和 Ni I 九根的串行与 MPI 对照。 |
| P1 · 生产规模固定轨道 RCI | 默认存储分支、冷启动与续算数值对照、逐根残差和逐 rank 资源记录 | 验收完成。[Zn I AS6 `J=0`](#p1--zn-i-as6-生产规模-rci) 的串行及 MPI 1 rank 默认磁盘冷启动与完整续算、MPI 4 ranks 默认稀疏内存冷启动与完整续算均通过，1-rank 和 4-rank 矩阵逐元素一致。[Zn I AS6 `J=1` 的单节点 8-rank 默认磁盘](#p1--zn-i-as6-8-rank-mpi-磁盘运行)对照 4-rank 冷启动通过。[Zn XXIX 的 4-rank 默认稠密内存](#p1--zn-xxix-mpi-稠密内存)和 [Zn I AS1 的 4-rank 多块部分续算](#p1--zn-i-as1-mpi-多块部分续算)已通过。 |
| 整体验收 | 候选提交的 24 配置结果、正确性告警逐项处理结论及目标部署环境报告 | Linux 候选 `2224205d` 的 24 个配置共通过 2,364/2,364 项次 CTest。28 个边界告警身份及 isodata 的 `path_length` 均为零。8 组 Release 通过原矩阵，16 组 Check/Audit 通过已审查预算的定向复验。原矩阵记录 `full_matrix_acceptance=false`。整合版 `b4ca4e49` 已通过一个 Linux Audit 配置的预算和两项 MPI 回归。[告警预算复验](../reviews/evidence-0038-candidate-matrix.md#2224205d-严格告警预算定向复验) |

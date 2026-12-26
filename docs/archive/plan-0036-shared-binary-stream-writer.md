# Plan 0036 · C 可读二进制流的公共写入基础设施与角系数迁移

**2026-12-26 结项归档。** A–D 四个阶段的 12 项工作均已完成。RelAtom `7b5d81d` 实施二进制流改造，
`b4916c8` 调整来源验收。该独立提交的 [GNU Release 全量回归](#standalone-acceptance)通过 **243/243**。
部署与读写以[现行文件格式](../implemented/design-0034-cache-restart-mcp-names.md)为准。

以 `9004772` 为数值对照。每类产物只保留一种布局，D2 与各读写端同时切换，不提供格式开关、旧签名别名、混读或转换分支。旧缓存视为未命中，旧重启与显式复用输入拒读。写入成功前保留原目标。布局改变时更换 8 B 标签。基组相关角缓存使用有序 SHA-256 和业务参数，不增加格式版本号和端序标记。

**目标**是在 `core` 统一无格式流的编码、缓冲、错误处理与原子发布。业务模块定义签名、基组身份、参数和载荷。按解码后的数据和下游结果验收，跨格式不比较整文件字节。

本计划横向收敛 [Plan 0023](../plans/plan-0023-fortran-performance-portability-and-angular-io.md)、[Plan 0023-1](../plans/plan-0023-1-spin-angular-mcdhf-sparse-storage.md)、[Plan 0023-3](../plans/plan-0023-3-transition-angular-storage.md)、[Plan 0023-6](../plans/plan-0023-6-jj2lsj-transformation-storage.md) 与 [Plan 0025](../plans/plan-0025-isotope-mpi-direct-calculation.md) 中的二进制流写出逻辑，现有格式契约见 [design-0034-cache-restart-mcp-names.md](../implemented/design-0034-cache-restart-mcp-names.md)。

---

## 1. 文件和部署边界

[正式文件名、字段表与恢复条件](../implemented/design-0034-cache-restart-mcp-names.md)是读写双方的契约。使用同一份源码构建生成器、求解器及离线工具。此次修改了 [Rust 端的重启头摘要](../../rust/src/state_file_ffi.rs)，需要同步更新 `libcsf_descriptor.a`。旧归档不能用于新重启头的跨基组复用校验。

| 文件标签 | 读取与发布行为 |
| --- | --- |
| `ANG-CSFS` | 串行单文件和 MPI 分片统一布局，仅接受规范序。旧角文件必须重建。 |
| `BIO-COLS` | 每块、每组有绝对偏移。复用时扫描组目录和数据，MPI 校验代次。 |
| `ISO-1ANG`、`ISO-2ANG` | 每算符一份全局缓存。保存时单写者，读取可更换进程数。 |
| `TRN--ANG`、`LSJ-TRAN` | 已有的流布局继续作为各自唯一的格式。旧顺序记录拒读。前者可重建，后者显式读取时报告错误。 |
| `CSF--MIX`、`RAD--WFN` | 只接受当前 Suite 标签。Kit 已删除对 `GRMIX001` 和 `GRWFRAD1` 的识别。独立 GRASP 导入入口不属于 Suite 缓存。 |
| `RCI-SERL`、`RCI-DIST` | 串行和 MPI 独立签名。旧检查点与旧复用包须从原始输入重新生成。 |

## 2. 公共模块

- [binary_stream_codec](../../src/lib/core/binary_stream_codec.f90) 检查 8 位存储单元、字段位宽、大小端及 IEEE binary64。复用 [memory_budget](../../src/lib/core/memory_budget.f90) 的受检整数运算。原生数值读取前按实际文件单元比较同一字段的原始字节和整数读值，识别运行库字节交换。
- [binary_stream_writer](../../src/lib/core/binary_stream_writer.f90) 的 `stream_writer` 持有默认 1 MiB 的可配置缓冲。标量按小端打包，数值数组分块复制到缓冲，必要时逐字反转。用 C 互操作的 `memcpy` 避免数组 `transfer` 结果的临时分配。实数拒绝 NaN/Inf。所有数值最终以 int8 字节写出。
- [binary_stream_publish](../../src/lib/core/binary_stream_publish.f90) 和 [POSIX 接口](../../src/lib/core/posix_services.f90) 使用[非阻塞锁、链接和同步原语](../../src/lib/core/stream_files.c)。可选 `sync_on_publish` 在提交前同步文件并在提交后同步父目录。若目录同步失败，返回已发布但持久化未确认的错误。锁、改名、硬链接及目录同步均要求文件系统支持。

### 2.1 写入与错误处理

`open_staged` 在同目录创建暂存。`open_scratch` 创建无名读写流。`attach` 借用调用方的流，先保存当前位置再刷新读缓冲，防止 ifx 在读写切换后报告相对位置。`append` 根据实参类型选择编码器。`tell` 返回含未落盘数据的零基 int64 偏移。`seek` 用于有目录的区间写，`write_at` 限于已写范围并恢复追加位置。只有业务格式要求时才调用 `pad_align8` 补零。

`stream_error` 保留首次错误的操作、路径、状态及消息。后续写入不覆盖这个错误。`abort` 可以重复调用，负责关闭自有单元、删除本次暂存和释放锁。业务入口调用 `require_stream`、`fail_file_io` 或已有中止回调，公共层不直接调用 MPI。写前核对进程文件大小上限，避免部分运行库先被 SIGXFSZ 终止。

### 2.2 发布顺序

`seal` 刷出缓冲、关闭并通过路径检查实际长度。`publish` 使用同目录改名，独占目标用硬链接创建后删除暂存名，不允许退化为覆盖。`finish_for_read` 对持久文件先在封存后打开同一个暂存文件再发布，避免并发替换目标导致本轮读回另一份内容。对无名流，刷新后通过 `release_unit` 向读者转交句柄。

固定名由锁保护，下一次写入可以清理该保留路径。唯一暂存名采用 PID 和随机后缀，正常失败只清理本次文件，不通配删除其他进程的文件。强制杀死进程、机器掉电或清理操作本身失败时，唯一暂存仍可能残留。MPI 的同步和代次检查不构成跨文件事务。

## 3. 实施清单

### A · 基础设施

- [x] 实现平台守卫、受检偏移、标量和数组、布尔 0/1、定点回填、暂存与发布，注册到 [core](../../src/lib/core/CMakeLists.txt)。
- [x] [Fortran 单元测试](../../test/binary_stream_writer_test.f90)、[独立 C 读者](../../test/binary_stream_reader.c)和[故障注入](../../test/check_binary_stream.py)覆盖跨缓冲、非连续数组、非法浮点、强制转换、截短、锁冲突、进程中断、独占竞争、发布失败和原文件保护。

### B · 角系数流

- [x] **B1 双正交**。[排序暂存](../../src/apps/biorthtransform/common/biorthogonal_staging.f90)用四列批量溢出和恢复，跳过空批。[稳定排序](../../src/apps/biorthtransform/common/sort_biorthogonal_mcp.f90)保留同标签顺序，复用直方图存放边界。[分片读写](../../src/apps/biorthtransform/common/biorthogonal_angular_cache.f90)核对关闭后的长度，按组窗口回读。整组排序仍需容纳该组的记录和 64 位排列索引。[C 读者](../../test/biorthogonal_stream.c)与[串行及 MPI 回归](../../test/test_biorthogonal_states.py)覆盖错代、缺片、损坏、锁竞争和重建。
- [x] **B2 同位素**。[读写入口](../../src/apps/isotope/common/open_isotope_shift_angular_cache.f90)统一处理暂存、对头、项数及尾部。跳过零项一体对时保留绝对列号，固定归约组不变。二体明确保存轨道对 `(a,c)` 和 `(b,d)`。[C 读者](../../test/ris4/isotope_stream.c)和[反向夹具](../../test/ris4/check_cache_io.py)核对精确字节、损坏输入和跨 rank 数读取。
- [x] **B3 自旋角系数**。[稀疏列](../../src/apps/spin-angular/common/angular_columns.f90)直接写行号，父层前缀分块按字节解码。[写者](../../src/apps/spin-angular/common/angular_output.f90)直接写最终位置及系数列，后置组目录。删除段暂存和回拷，因而无需 `copy_file_range`。外排只保留规范序归并，私有文件打开后即解链。显式绑定每个通道的压力检查回调，防止 AOCC 的动态数组成员在扩容时为空。[独立 C 读者](../../test/angular_sparse_c_reader.c)、[跨语言解析](../../test/test_angular_sparse_storage.py)、[空秩](../../test/f2018/sparse_empty_rank.f90)和 [LBL](../../test/rangular/test_lbl_angular.py)覆盖分段边界、重复位置、顺序及复用。

### C · 跃迁和 jj–LSJ

- [x] [跃迁](../../src/apps/transition/common/transition_angular_cache.f90)保存和不保存路径使用同一编码，按逻辑偏移写尾部长度。排序前的私有流按 CSF 对分列写入，两次扫描共用受检解码。消费端只用局部变量接收块元数据，检查行号和有限值。保持原有排序以及命中、重建和空 rank 的共同归约顺序。联合多极生成仍归 [Plan 0023-3](../plans/plan-0023-3-transition-angular-storage.md)。
- [x] [jj2lsj](../../src/apps/jj2lsj/jj2lsj_conversion.f90)模式 1 不覆盖既有文件。模式 2 校验身份、掩码、序号、系数、完成标记和 EOF。缓存模式继续串行计算，直接变换的 OpenMP 路径独立验证。
- [x] [共用 C 读者](../../test/angular_stream.c)、[跃迁回归](../../test/test_radiative_transitions.py)、[变换回归](../../test/jj2lsj/check.py)覆盖缓存冷热路径、重复创建、单分片失败和不同线程数。

### D · 关联输出和新布局

- [x] **D1 混合流**。[混合系数](../../src/lib/core/mixing_file_format.f90)每轮独立暂存，分块写根号、能量和系数。快照检查读写状态并独占发布。[故障测试](../../test/f2018/check_mixing_output.py)要求首轮失败保留既有目标，重写失败保留上一轮完整结果。
- [x] **D1 径向流**。[轨道](../../src/lib/core/radial_wavefunction_format.f90)按列写入共享网格和 P、Q，有效点做有限值检查，短列补零。估计、SCF、自然轨道、双正交和快照入口共享发布路径。
- [x] **D2 角系数布局**。双正交使用 64 位计数、边界与块组偏移表。同位素使用 104 B 文件头和 16 B 一体对头。自旋角系数按稀疏结构、数据、目录排列。三者均按需对齐 8 字节。
- [x] **D2 RCI**。[重启记录](../../src/apps/ci-solver/common/rci_restart_records.f90)将五个逻辑开关编码为 int32 的 0 或 1。冷启动在暂存文件中完成矩阵装配和回读，封存后发布。热启动要求完整记录边界。跨基组复用先校验本轮暂存头的摘要，再对已发布的矩阵、混合流和修正数据写完成记录。[矩阵验证](../../scripts/verify_rci_restart_matrix.py)与[跨轮准备](../../scripts/prepare_rci_matrix.py)同步切换。复用包头、修正开关、行偏移、矩阵项和[离线 LBL 前缀](../../scripts/prepare_lbl_angular.py)均显式按小端编码。覆盖串行、MPI 1/2/4 秩、断点补行、混合代次拒绝和[中断重试](../../test/test_cross_basis_retry.py)。

## 4. 验证记录

### 数值与文件

本地使用 GNU Fortran 16.2.1、Open MPI 5.0.11、OpenBLAS 和仓库小夹具，对比 `9004772` 与 Plan 0036 独立源码快照。固定描述符和输入字节，串行与 MPI 分别在相同布局下对照。以下数字按文件计，含重复输入副本和不同进程布局，不是独立物理样本数。

- 配对的 78 个文件中，62 个原始字节相同。另 16 个涉及不同标签、字段顺序或代次。按各自布局解码，去除运行标识和物理偏移，核对系数位型、顺序、稀疏结构和业务参数，78 个文件的可比数据全部一致。包含 Ni I 同位素报告、RCI 矩阵与混合向量、双正交变换、E1 跃迁、jj–LSJ 回放、径向 P/Q。
- 两电子偶、奇态分别在第 6、5 轮达到同轮能量和轨道停止条件。另一组两块夹具在串行和 MPI 双秩下都按 2 轮预算停止，未收敛。两侧的迭代记录和输出相同。MPI 1/2 秩相邻层 AS2 和 AS3 分别复用 12、21 个 CSF 对，去掉两处代次后与同布局全量生成逐字节相同。AS2 到 AS3 的离线前缀含 4 个目标块，显式指定小端后，块文件、各自摘要和来源记录与此前在小端主机导出的内容相同。
- 强制 `-fconvert=big-endian` 时，独立 C 读者仍可读公共写入器和自旋角系数产物，混合及径向流测试通过。原生数值读者可明确拒绝交换。编译开关测试不等同于真实大端主机验证。

### 编译器、故障和回归边界

- 归档前的 GNU Release 完整 CTest 通过 241/244，含 Rust 读者的十个单元测试。其余三项在 `9004772` 也失败。`plan_0009_compiled_scopes` 对构建树生成的 `angular_staging_config.f90` 求源码相对路径时失败，`f2018_mcdhf_provenance` 的历史清单缺少 15 个路径，`f2018_numeric_provenance` 报告的首个摘要差异为 `mcp_density_contractions.f90`。该次运行保留了原核查标准和历史清单。
- Intel oneAPI ifx 与 AOCC aof 分别跑同一组 33 项串行、MPI、OpenMP 和格式回归，均通过。[RCI 重启头独立检查](../../test/f2018/rci_restart_position.f90)另在三套工具链上交替开启五个哈密顿量开关，直接读取各 int32，再核对生产读者还原的逻辑值。Kit 启用 V3 夹具后 329 项测试和 23 个子测试通过。
- 在独立进程中只对测试暂存文件注入短写，写入 4,096 B 后返回 `ENOSPC`。写者报告 `iostat=28` 并以非零状态退出，保留旧目标，未留下半成品。另测强制交换时的 RCI 冷启动和同位素缓存失败，均无本轮暂存残留。注入验证的是失败处理，未填满物理磁盘。

### 2026-12-26 · 来源验收调整后的复测

[三项历史检查](../../test/archive/README.md)按原版本复跑通过。Plan 0009 使用 `7a53c5b`，
两项 MCDHF 检查使用 `1e87f38`。保留原始清单、作用域索引和逐文件迁移快照。
[当前验收](../implemented/design-0004-f2018-compatibility.md#来源校验)以两个必测项覆盖
导入记录、源码归属、配置范围和拒绝路径。工作树同时新增两项终端报告测试，因此注册总数为 245。

首次复测通过 244/245，`radiative_transitions_mpi` 的分片计数为正确的 `1 / 2`，预期缩进与输出不符。
保留该轮二进制和输入，仅调整内存中的预期空格后该项通过。使用包含报告断言更新的完整源码副本重新构建，
GNU Fortran 16.2.1、Open MPI 5.0.11、OpenBLAS 的 `f2018-release` 在串行、MPI 和 jj2lsj OpenMP
均启用时通过 **245/245**，无跳过。Release 不采集 Check/Audit 的编译告警预算。

<a id="standalone-acceptance"></a>
### 2026-12-26 · 独立提交结项验收

| 项目 | 结果 |
| --- | --- |
| 版本 | 父仓库 `d4cb4b6` 指向 RelAtom `b4916c8` 和 Kit `db567f0`。本轮测试对象是 RelAtom 独立提交。 |
| 源码核对 | 核对独立副本的 1,527 个文件、可执行位和 Git 树 `f9b13d4bc3e0`。980 条编译命令均使用独立源码或其构建树。 |
| 工具链 | GNU Fortran 16.2.1、Open MPI 5.0.11、OpenBLAS，启用串行、MPI 和 jj2lsj OpenMP。 |
| 验收结果 | `f2018-release` 完成配置和构建，CTest **243/243** 通过，耗时 637.33 秒。失败、跳过、禁用、漏跑和重复均为 0。 |

[验收程序](../../test/f2018/check.py)按[必测清单](../../test/f2018/required.json)检查目标和用例，
随后执行全部注册测试。编译并行度为 5，CTest 并行度为 6，各用例沿用自己的进程与线程设置。
验收前后的注册名单、JUnit 结果和运行器摘要逐项一致。此前定向检查的 14 项也在本轮重新执行，每项只计一次。

上节 245 项来自同时开发终端报告的工作树。独立提交中没有注册 `run_report_template` 和
`run_report_template_mpi`，其余 243 个测试名称一致。本轮包含新来源检查、负例和二进制流回归。
Release 不执行 Check/Audit 的编译告警预算。真实大体系收敛性和物理精度仍需按算例单独评估。

### 合成 I/O 对照

同机 XFS、GNU Release、单线程。未独占主机，其他构建和测试可能影响计时。每组 1,048,576 条输入，交替运行七次取中位数。墙钟包括进程启动，分段计时只包含被测路径。读写次数为 Linux 进程级 `syscr/syscw`，峰值 RSS 取 `VmHWM`。磁盘峰值按工作目录和已打开的私有文件去重采样逻辑长度，短生命周期文件可能漏采，不等于设备写入量。

| 路径 | 墙钟 ms | 被测段 ms | 读 / 写调用 | RSS KiB | 采样峰值 MiB |
| --- | ---: | ---: | --- | ---: | ---: |
| 一体同位素，每对两项 | 156.51 → 100.91 | 152.28 → 96.89 | 17 / 355 → 18 / 51 | 6304 → 7948 | 44 → 48 |
| 二体同位素，每对一项 | 115.29 → 59.56 | 111.23 → 55.78 | 17 / 259 → 18 / 35 | 6332 → 7904 | 32 → 32 |
| 双正交暂存，批量 4096，含回读 | 89.96 → 19.86 | 84.66 → 15.03 | 174 / 162 → 174 / 172 | 26984 → 26956 | 20 → 20 |
| 自旋角系数，单组重复位置 | 19.52 → 13.30 | 12.04 → 9.47 | 26 / 35 → 14 / 22 | 9076 → 8512 | 22.25 → 12 |

一体流的对头增加 4 B，在无空对的合成样本中占用更多磁盘。Ni I 夹具的一体对头从 4,470 个降到 1,042 个，保留全部 11,157 项，文件从 232,276 B 降到 195,312 B。二体的 45,892 项不变，文件因头部对齐从 1,468,668 B 增至 1,468,672 B。

双正交暂存的系统写调用略增，收益主要来自消除逐项回读。自旋角系数的进程写入字符数从 25,166,206 降到 12,583,318。未测真实大体系、跨节点并发、掉电恢复或物理精度，不将这些样本的速度推广到生产作业。

---

## 改造前的审计记录

下列问题来自初版计划。源码行号指向改造前的提交，不能用来描述当前文件。

原始审计覆盖 `bac84de5` 的 6 类流和 `9004772` 的跃迁、jj–LSJ 补充改造。各模块当时独立处理编码、缓冲、错误和发布。

| 格式 / 模块 | 源码位置 | 编码与防 `-fconvert` | 8 字节对齐 | 写缓冲与暂存 | 写错误 `iostat` | 发布与大小校验 |
| --- | --- | --- | --- | --- | --- | --- |
| `CSF--ANG`（`spin-angular`） | [angular_output.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/spin-angular_support/angular_output.f90)、[angular_columns.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/spin-angular_support/angular_columns.f90)、[angular_sparse_storage.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/core/angular_sparse_storage.f90) | 手工 `put_i32`/`put_i64`/`put_f64` | 是（`align8`） | 段缓冲 65536，但需先写 `.segments` 再整块拷贝 | 完整 | `.part-<gen>` + `flush` + `close` + `inquire(size)` + `rename` |
| `BIO-TRAN`（`biorthtransform`） | [biorthogonal_angular_cache.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/biorthogonal_angular_cache.f90)、[sort_biorthogonal_mcp.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/sort_biorthogonal_mcp.f90)、[biorthogonal_staging.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/biorthogonal_staging.f90) | 原生写出 + 回读 `int8(4)` 拦截字节交换 | 否 | 写盘按列批量，但暂存回读为标量隐式 DO | 大部分缺失 | `.lock` + 固定 `.part.cols` + `close` + `rename`（无 `size` 校验） |
| `ISO-ONEB/TWOB`（`isotope`） | [open_isotope_shift_angular_cache.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/apps/isotope/open_isotope_shift_angular_cache.f90) | 原生写出 + 回读 `int8(4)` 拦截字节交换 | 否（100 B 头） | 无用户态缓冲（逐对/逐项直写） | 完整 | `.part.<ticks>` + `close` + `inquire(size)` + `rename` |
| `CSF--MIX`（混合系数） | [mixing_file_format.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/core/mixing_file_format.f90) | 校验小端 + `transfer(..., [0_int8])` | 是 | 131072 元素分块 | 主路径完整（snapshot 缺失） | 原地写 `GRMIXTMP` → 验 `size` → 覆写 `CSF--MIX` |
| `RAD--WFN`（径向轨道） | [radial_wavefunction_format.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/core/radial_wavefunction_format.f90) | 校验小端 + `transfer(..., [0_int8])` | 是 | 整块一次写出 | 完整 | 调用方原地 `replace` |
| `CI-RST-S/M`（RCI 重启） | [rci_restart_records.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/ci-solver_common/rci_restart_records.f90) | 原生写出（含 Fortran `logical`） | 否 | 按行写 | 完整 | 原地 `endfile` 截断覆写 |
| `TRN--ANG`（`transition`） | [缓存](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/transition_common/transition_angular_cache.f90)、[生成](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/transition_common/transition_angular_generation.f90)、[排序](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/transition_common/sort_transition_angular_coefficients.f90) | 原生小端，检查主机表示 | 152 B 头，块与系数不保证对齐 | 分组写；排序前另用块对临时流 | 头、组、尾写入缺失 | 直接 `replace`；回读探测检查长度和尾标记 |
| `LSJ-TRAN`（`jj2lsj`） | [变换缓存](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/apps/jj2lsj/jj2lsj_conversion.f90) | 同上 | 92 B 头，系数不保证对齐 | 按变换顺序逐项写 | 头、掩码、系数和尾写入缺失 | 模式 1 直接 `new`；模式 2 检查完成标记和 EOF |

### 角系数写者的原始问题

1. **`spin-angular`（`CSF--ANG`）**
   - **块级写放大**：因 V1 布局要求 `sparse -> directory -> data` 顺序，写段数据时 `group_count` 未知，[angular_output.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/spin-angular_support/angular_output.f90#L149-L195) 先把段数据写入 `.part-<gen>.segments`，在 [end_block](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/spin-angular_support/angular_output.f90#L384-L398) 写完目录后再以 1 MiB 块读回并拷贝到主文件，导致每块 2 次落盘、1 次回读与双倍峰值盘占。
   - **热路径逐字节编码与分配风险**：[build_segment_payload](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/core/angular_sparse_storage.f90#L951-L977) 每次 `flush_segment` 重新分配字符串并逐元素调用 `put_i32`/`put_f64`；[angular_columns.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/spin-angular_support/angular_columns.f90#L77-L88) 的 `flush_rows` 使用栈上自动数组 `character(4) :: encoded(self%pending)`，大 `capacity` 下存在栈溢出风险。
   - **端序守卫不对称**：[open_output](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/spin-angular_support/angular_output.f90#L94) 未检查主机字节序与 IEEE binary64；写端虽然手写小端，但 [angular_columns.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/spin-angular_support/angular_columns.f90#L102-L113) 的 `restore_prefix` 直接 `read(unit)` 原生整型。
   - **孤儿文件残留**：异常中止后 `.part-<gen>` 与 `.part-<gen>.segments` 不会在下一次换代启动时自动清理。

2. **`biorthtransform`（`BIO-TRAN`）**
   - **写路径普遍缺少错误检查**：[open_cache_file](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/biorthogonal_angular_cache.f90#L260)、[write_biorthogonal_mcp.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/apps/biorthtransform/write_biorthogonal_mcp.f90#L70)（及 MPI 版 L80）、[sort_biorthogonal_mcp.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/sort_biorthogonal_mcp.f90#L34-L132) 中全部 `write` 与 `allocate(weight_batch(batch))`、以及 [biorthogonal_staging.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/biorthogonal_staging.f90#L46-L85) 的 `allocate`/`open`/`write`/`read`/`close` 均无 `iostat=`/`stat=` 检查。
   - **暂存效率与边界隐患**：`type :: contribution` 为 AoS 布局，64 位平台上含 4 B 填充（占 24 B/项，多占 20% 内存）；[collect_transfers](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/biorthogonal_staging.f90#L83) 使用 `4 × spilled` 次标量隐式 DO 读取；[drain_staging](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/biorthogonal_staging.f90#L66-L73) 未判断 `buffers(i)%used > 0` 即调用 `spill`。
   - **发布前缺少大小复核**：[finish_cache_file](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/biorthogonal_angular_cache.f90#L270-L285) 在 `close` 后直接 `rename`，未按 `inquire(file=staging_path, size=...)` 复核实际落盘字节。
   - **格式与 C 端零拷贝限制**：[sort_biorthogonal_mcp.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/biorthogonal_common/sort_biorthogonal_mcp.f90#L113) 写组边界含隐式 DO；`weight[N]` 起始偏移不保证 8 字节对齐；缺少块/组偏移表；单组计数和偏移为 `int32`。

3. **`isotope`（`ISO-ONEB` / `ISO-TWOB`）**
   - **极高频小粒度写入**：[write_sms_term](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/apps/isotope/open_isotope_shift_angular_cache.f90#L311-L319) 每项 32 B 直接调用一次 7 标量 `write`；[write_one_body_pair](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/apps/isotope/open_isotope_shift_angular_cache.f90#L298-L309) 每对调用一次含隐式 DO 的 `write`，且 [calculate_field_shift_factors.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/apps/isotope/calculate_field_shift_factors.f90#L98-L100) 对筛选后 `n=0` 的对角块仍写 12 B 空对头。
   - **头部长度破坏全文件 8 字节对齐**：`head_bytes = 100`（`100 mod 8 == 4`），使 `ISO-TWOB` 中所有 `double` 系数和末尾 3 个 `int64` footer 均落在 `mod 8 == 4` 的非对齐偏移上；`ISO-ONEB` 的 12 B 对头同样破坏对齐，导致 [isotope_stream.c](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/test/ris4/isotope_stream.c) 等 C 读者无法 `mmap` 直接映射。
   - **暂存命名与清理脆弱**：[create_angular_cache](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/apps/isotope/open_isotope_shift_angular_cache.f90#L278-L296) 仅靠 `system_clock` 生成 `.part.<ticks>`，无锁、无 PID/随机数；[finish_angular_cache](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/apps/isotope/open_isotope_shift_angular_cache.f90#L338-L346) 在 `close` 后若校验或 `rename` 失败未删除暂存文件。
   - **接口与落盘字段顺序不一致**：`write_sms_term` 形参为 `(a, b, c, d)`，写盘为 `(a, c, b, d)`，增加外部读者误用风险。

### 关联流的原始问题

- **`CI-RST-S/M`**：[rci_restart_records.f90](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/ci-solver_common/rci_restart_records.f90#L88-L90) 直接写入 Fortran `logical`（`gfortran` 中 `.true.` 为 `1`，`ifx` 中为 `-1`），跨编译器和 C 读取均不安全；冷启动原地 `endfile` 截断会破坏已有重启文件。
- **`CSF--MIX` / `RAD--WFN`**：均为原地覆写而非 staging + `rename`；[snapshot_mixing_stream](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/core/mixing_file_format.f90#L203-L228) 缺少 `iostat=` 检查；[write_radial_orbital_set](https://github.com/YenochQin/relatom/blob/9004772f638f925416063c268ddfc299e0289183/src/lib/core/radial_wavefunction_format.f90#L59-L73) 未做 `ieee_is_finite` 校验，且整阵 `transfer(radial_columns, [0_int8])` 产生临时整阵副本。

---

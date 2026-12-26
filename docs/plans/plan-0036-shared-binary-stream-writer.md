# Plan 0036 · C 可读二进制流的公共写入基础设施与角系数迁移

**待实施。** 2026-12-26 制定，源码基线为 RelAtom `bac84de5`。`transition` 与 `jj2lsj` 的单程序 `access="stream"` 改造已在未同步的另一台开发机完成，待合入主分支后按本计划阶段 C 统一接入公共写入层，本文不预设未同步分支的私有字节布局。

**目标是在 `core` 中建立一套统一的 C 可读无格式流（`access="stream", form="unformatted"`）写入与原子发布基础设施。** 先在不破坏既有文件格式的前提下，消除现有角系数及关联流写者在错误处理、写入缓冲、端序守卫和暂存发布上的具体缺陷；随后统一承接已单程序流化的 `transition` 与 `jj2lsj`；最后按需推进涉及文件版本升级的 8 字节对齐与跨编译器互操作改进。

本计划横向收敛 [Plan 0023](plan-0023-fortran-performance-portability-and-angular-io.md)、[Plan 0023-1](plan-0023-1-spin-angular-mcdhf-sparse-storage.md)、[Plan 0023-3](plan-0023-3-transition-angular-storage.md)、[Plan 0023-6](plan-0023-6-jj2lsj-transformation-storage.md) 与 [Plan 0025](plan-0025-isotope-mpi-direct-calculation.md) 中的二进制流写出逻辑，现有格式契约见 [design-0034-cache-restart-mcp-names.md](../implemented/design-0034-cache-restart-mcp-names.md)。

---

## 1. 现状审计与待解决问题

在 `bac84de5` 中，已完成 `access="stream"` 迁移的 6 类二进制流各自维护了一套编码、缓冲、错误处理与发布流程：

| 格式 / 模块 | 源码位置 | 编码与防 `-fconvert` | 8 字节对齐 | 写缓冲与暂存 | 写错误 `iostat` | 发布与大小校验 |
| --- | --- | --- | --- | --- | --- | --- |
| `CSF--ANG`（`spin-angular`） | [angular_output.f90](../../src/lib/spin-angular_support/angular_output.f90)、[angular_columns.f90](../../src/lib/spin-angular_support/angular_columns.f90)、[angular_sparse_storage.f90](../../src/lib/core/angular_sparse_storage.f90) | 手工 `put_i32`/`put_i64`/`put_f64` | 是（`align8`） | 段缓冲 65536，但需先写 `.segments` 再整块拷贝 | 完整 | `.part-<gen>` + `flush` + `close` + `inquire(size)` + `rename` |
| `BIO-TRAN`（`biorthtransform`） | [biorthogonal_angular_cache.f90](../../src/lib/biorthogonal_common/biorthogonal_angular_cache.f90)、[sort_biorthogonal_mcp.f90](../../src/lib/biorthogonal_common/sort_biorthogonal_mcp.f90)、[biorthogonal_staging.f90](../../src/lib/biorthogonal_common/biorthogonal_staging.f90) | 原生写出 + 回读 `int8(4)` 拦截字节交换 | 否 | 写盘按列批量，但暂存回读为标量隐式 DO | 大部分缺失 | `.lock` + 固定 `.part.cols` + `close` + `rename`（无 `size` 校验） |
| `ISO-ONEB/TWOB`（`isotope`） | [open_isotope_shift_angular_cache.f90](../../src/apps/isotope/open_isotope_shift_angular_cache.f90) | 原生写出 + 回读 `int8(4)` 拦截字节交换 | 否（100 B 头） | 无用户态缓冲（逐对/逐项直写） | 完整 | `.part.<ticks>` + `close` + `inquire(size)` + `rename` |
| `CSF--MIX`（混合系数） | [mixing_file_format.f90](../../src/lib/core/mixing_file_format.f90) | 校验小端 + `transfer(..., [0_int8])` | 是 | 131072 元素分块 | 主路径完整（snapshot 缺失） | 原地写 `GRMIXTMP` → 验 `size` → 覆写 `CSF--MIX` |
| `RAD--WFN`（径向轨道） | [radial_wavefunction_format.f90](../../src/lib/core/radial_wavefunction_format.f90) | 校验小端 + `transfer(..., [0_int8])` | 是 | 整块一次写出 | 完整 | 调用方原地 `replace` |
| `CI-RST-S/M`（RCI 重启） | [rci_restart_records.f90](../../src/lib/ci-solver_common/rci_restart_records.f90) | 原生写出（含 Fortran `logical`） | 否 | 按行写 | 完整 | 原地 `endfile` 截断覆写 |
| `transition` / `jj2lsj` | 待同步远端 stream 实现后核对 | 单程序私有实现 | 待核对 | 待核对 | 待核对 | 待核对（`jj2lsj` 模式 1 须保独占不覆盖） |

### 1.1 角系数写者的具体问题

1. **`spin-angular`（`CSF--ANG`）**
   - **块级写放大**：因 V1 布局要求 `sparse -> directory -> data` 顺序，写段数据时 `group_count` 未知，[angular_output.f90](../../src/lib/spin-angular_support/angular_output.f90#L149-L195) 先把段数据写入 `.part-<gen>.segments`，在 [end_block](../../src/lib/spin-angular_support/angular_output.f90#L384-L398) 写完目录后再以 1 MiB 块读回并拷贝到主文件，导致每块 2 次落盘、1 次回读与双倍峰值盘占。
   - **热路径逐字节编码与分配风险**：[build_segment_payload](../../src/lib/core/angular_sparse_storage.f90#L951-L977) 每次 `flush_segment` 重新分配字符串并逐元素调用 `put_i32`/`put_f64`；[angular_columns.f90](../../src/lib/spin-angular_support/angular_columns.f90#L77-L88) 的 `flush_rows` 使用栈上自动数组 `character(4) :: encoded(self%pending)`，大 `capacity` 下存在栈溢出风险。
   - **端序守卫不对称**：[open_output](../../src/lib/spin-angular_support/angular_output.f90#L94) 未检查主机字节序与 IEEE binary64；写端虽然手写小端，但 [angular_columns.f90](../../src/lib/spin-angular_support/angular_columns.f90#L102-L113) 的 `restore_prefix` 直接 `read(unit)` 原生整型。
   - **孤儿文件残留**：异常中止后 `.part-<gen>` 与 `.part-<gen>.segments` 不会在下一次换代启动时自动清理。

2. **`biorthtransform`（`BIO-TRAN`）**
   - **写路径普遍缺少错误检查**：[open_cache_file](../../src/lib/biorthogonal_common/biorthogonal_angular_cache.f90#L260)、[write_biorthogonal_mcp.f90](../../src/apps/biorthtransform/write_biorthogonal_mcp.f90#L70)（及 MPI 版 L80）、[sort_biorthogonal_mcp.f90](../../src/lib/biorthogonal_common/sort_biorthogonal_mcp.f90#L34-L132) 中全部 `write` 与 `allocate(weight_batch(batch))`、以及 [biorthogonal_staging.f90](../../src/lib/biorthogonal_common/biorthogonal_staging.f90#L46-L85) 的 `allocate`/`open`/`write`/`read`/`close` 均无 `iostat=`/`stat=` 检查。
   - **暂存效率与边界隐患**：`type :: contribution` 为 AoS 布局，64 位平台上含 4 B 填充（占 24 B/项，多占 20% 内存）；[collect_transfers](../../src/lib/biorthogonal_common/biorthogonal_staging.f90#L83) 使用 `4 × spilled` 次标量隐式 DO 读取；[drain_staging](../../src/lib/biorthogonal_common/biorthogonal_staging.f90#L66-L73) 未判断 `buffers(i)%used > 0` 即调用 `spill`。
   - **发布前缺少大小复核**：[finish_cache_file](../../src/lib/biorthogonal_common/biorthogonal_angular_cache.f90#L270-L285) 在 `close` 后直接 `rename`，未按 `inquire(file=staging_path, size=...)` 复核实际落盘字节。
   - **格式与 C 端零拷贝限制**：[sort_biorthogonal_mcp.f90](../../src/lib/biorthogonal_common/sort_biorthogonal_mcp.f90#L113) 写组边界含隐式 DO；`weight[N]` 起始偏移不保证 8 字节对齐；缺少块/组偏移表；单组计数和偏移为 `int32`。

3. **`isotope`（`ISO-ONEB` / `ISO-TWOB`）**
   - **极高频小粒度写入**：[write_sms_term](../../src/apps/isotope/open_isotope_shift_angular_cache.f90#L311-L319) 每项 32 B 直接调用一次 7 标量 `write`；[write_one_body_pair](../../src/apps/isotope/open_isotope_shift_angular_cache.f90#L298-L309) 每对调用一次含隐式 DO 的 `write`，且 [calculate_field_shift_factors.f90](../../src/apps/isotope/calculate_field_shift_factors.f90#L98-L100) 对筛选后 `n=0` 的对角块仍写 12 B 空对头。
   - **头部长度破坏全文件 8 字节对齐**：`head_bytes = 100`（`100 mod 8 == 4`），使 `ISO-TWOB` 中所有 `double` 系数和末尾 3 个 `int64` footer 均落在 `mod 8 == 4` 的非对齐偏移上；`ISO-ONEB` 的 12 B 对头同样破坏对齐，导致 [isotope_stream.c](../../test/ris4/isotope_stream.c) 等 C 读者无法 `mmap` 直接映射。
   - **暂存命名与清理脆弱**：[create_angular_cache](../../src/apps/isotope/open_isotope_shift_angular_cache.f90#L278-L296) 仅靠 `system_clock` 生成 `.part.<ticks>`，无锁、无 PID/随机数；[finish_angular_cache](../../src/apps/isotope/open_isotope_shift_angular_cache.f90#L338-L346) 在 `close` 后若校验或 `rename` 失败未删除暂存文件。
   - **接口与落盘字段顺序不一致**：`write_sms_term` 形参为 `(a, b, c, d)`，写盘为 `(a, c, b, d)`，增加外部读者误用风险。

### 1.2 非角系数写者的共性问题

- **`CI-RST-S/M`**：[rci_restart_records.f90](../../src/lib/ci-solver_common/rci_restart_records.f90#L88-L90) 直接写入 Fortran `logical`（`gfortran` 中 `.true.` 为 `1`，`ifx` 中为 `-1`），跨编译器和 C 读取均不安全；无 `endian_marker`；冷启动原地 `endfile` 截断会破坏已有重启文件。
- **`CSF--MIX` / `RAD--WFN`**：缺少显式 `endian_marker`/版本号，均为原地覆写而非 staging + `rename`；[snapshot_mixing_stream](../../src/lib/core/mixing_file_format.f90#L203-L228) 缺少 `iostat=` 检查；[write_radial_orbital_set](../../src/lib/core/radial_wavefunction_format.f90#L59-L73) 未做 `ieee_is_finite` 校验，且整阵 `transfer(radial_columns, [0_int8])` 产生临时整阵副本。

---

## 2. 目标架构与模块边界

公共写入层位于 `src/lib/core/`，遵守 [Fortran 编码与库边界约定](../../AGENTS.md#coding-style--naming-conventions)：不引入 MPI 依赖、不感知物理算符与业务目录结构，复用现有的 [posix_services.f90](../../src/lib/core/posix_services.f90)、[state_file_services.f90](../../src/lib/core/state_file_services.f90) 与 [memory_budget.f90](../../src/lib/core/memory_budget.f90)。

| 拟新增/扩展模块 | 职责 | 不得承担的职责 |
| --- | --- | --- |
| `src/lib/core/binary_stream_codec.f90` | 平台编码校验（8 位字节、小端、IEEE binary64）、防 `-fconvert` 的批量 `int8` 打包与大端回退、`int32`/`int64`/`real64`/`bool_as_i32` 显式编码、8 字节对齐计算与受检偏移算术 | 不管理文件句柄、不写业务头结构、禁止导出原生 `logical` 写接口 |
| `src/lib/core/binary_stream_writer.f90` | `binary_stream_writer` 类型：持有可复用 `int8` 用户态写缓冲（默认 256 KiB–1 MiB，可配置）、精确 `int64` 逻辑偏移跟踪、顺序追加、8 字节补零对齐、`write_at` 定点回填、内置 `ieee_is_finite` 批量校验、统一错误状态与 `iostat`/`iomsg` 记录 | 不直接调用 MPI，不在库内擅自 `error stop` 中断集体通信，不做业务格式语义校验 |
| `src/lib/core/binary_stream_publish.f90`（及扩展 `posix_services.f90`） | 统一暂存创建、孤儿清理、原子提交与独占创建：支持锁保护固定暂存名（`.lock` + `.part`）和无冲突唯一暂存名（PID + 熵值）；提交执行 `flush` → `close` → `inquire(size)` 校验 → 可选 `fsync` → 原子发布；失败自动关句柄、删暂存、解锁 | 不决定缓存命中策略，不跨进程发起 MPI 协调 |
| 各业务模块（角系数/混合/轨道/重启） | 定义自身签名、版本号、目录布局、MPI 协调与失败中止回调，通过 `binary_stream_writer` 组织序列化 | 不再各自手写 `put_i32` 编码循环、裸 `system_clock` 暂存命名或无 `iostat` 裸写 |

### 2.1 `binary_stream_writer` 核心接口草案

```fortran
type :: stream_error
    integer :: code = 0              ! 0 表示成功；非零为 Fortran iostat 或语义错误码
    integer :: io_status = 0
    character(:), allocatable :: operation, path, message
end type

type :: binary_stream_writer
    private
    integer :: unit = -1
    integer(c_int) :: lock_fd = -1
    integer(int8), allocatable :: buffer(:)
    integer :: buffered = 0
    integer(int64) :: logical_size = 0, cursor = 0
    logical :: exclusive_target = .false., sync_on_publish = .false.
    character(:), allocatable :: target_path, staging_path, lock_path
contains
    procedure :: open_staged         ! 打开暂存文件（可选加锁、清旧孤儿、独占目标）
    procedure :: open_scratch        ! 打开私有无名暂存流（供不保存缓存路径复用同一写者）
    procedure :: write_bytes         ! 追加原始字节（经缓冲或大块直写）
    procedure :: write_ascii         ! 追加定长 ASCII 签名/摘要（无 NUL）
    procedure :: write_i32_scalar / write_i32_array
    procedure :: write_i64_scalar / write_i64_array
    procedure :: write_f64_scalar / write_f64_array  ! 可选 finite=.true. 校验
    procedure :: write_bool_i32      ! 将 logical 显式编码为 0_int32 / 1_int32
    procedure :: pad_align8          ! 补零至 8 字节边界
    procedure :: tell                ! 返回当前零基 int64 字节偏移
    procedure :: write_at            ! 先 flush 再在指定零基偏移覆写（回填头/块表）
    procedure :: flush_buffer        ! 刷出用户态缓冲到流
    procedure :: finish_and_publish  ! flush -> close -> inquire(size) -> 可选 fsync -> 发布 -> 解锁
    procedure :: abort               ! 关闭并删除暂存文件、释放锁（幂等）
end type
```

### 2.2 编码与防 `-fconvert` 策略

1. 在 `open_staged` / `open_scratch` 阶段执行一次性平台守卫：检查 `file_storage_size == 8`、`storage_size(0_int32) == 32`、`storage_size(0_int64) == 64`、`ieee_support_datatype(0.0_real64)`。
2. 所有写盘数据统一经 `int8` 字节缓冲写出（`write(unit) buffer(:buffered)`，超过缓冲阈值的大连续数组在小端主机分块 `transfer(arr(a:b), [0_int8])` 直接写出）。因为 Fortran 标准与主流编译器（GNU/oneAPI/AOCC）对 `integer(int8)` 字节流不做字节交换，这同时满足：
   - 免疫 `-fconvert=big-endian` / `GFORTRAN_CONVERT_UNIT` 运行时环境变量污染；
   - 在小端主机上免除逐元素 `put_i32`/`put_f64` 移位切片循环；
   - 在大端主机上自动切到显式小端字节填充分支，保持字节序确定性。
3. 所有公开接口强制通过 `type(stream_error)` 返回错误；各业务入口按串行或 MPI 要求，将错误交由现有 `fail_file_io` 或 `abort_handler` 统一处理，禁止在 MPI 集体通信前静默单 rank 退出。

### 2.3 POSIX 最小扩展（`posix_services.f90`）

- `unlink_file(path)`：用于在 `close` 后校验失败或发布失败时清理孤儿暂存文件。
- `get_process_id()`：配合 `read_random_identity` 生成无碰撞的唯一暂存后缀，替代裸 `system_clock`。
- `fsync_file(path)` / `fsync_parent_dir(path)`（条件编译，仅在显式启用 `sync_on_publish` 时调用，用于关键计算产物在 HPC 分布式文件系统上的持久化保护）。
- `publish_exclusive(staging, destination)`：面向 `jj2lsj` 模式 1 等禁止覆盖已有文件的场景（在 POSIX 下用 `link` + `unlink` 实现原子独占发布，目标已存在时返回 `EEXIST` 且原目标逐字节不受影响）。
- 可选：`copy_file_range_fd`（Linux 专用，若阶段 B3 对 `CSF--ANG` V1 仍保留 `.segments` 回拷，可零拷贝加速；不支持时自动回退 1 MiB 缓冲拷贝）。

---

## 3. C 可读二进制流的公共设计契约

本节约束所有**新增格式**与**后续升版格式**；阶段 B 对既有格式的重构必须严格保持现行字节布局不变，仅在阶段 D 显式升版时切换新布局。

1. **类型与字节序**：小端、无记录标记、无隐式结构体填充；整数限定 `int32`/`int64`，浮点限定有限的 IEEE 754 `binary64`；布尔值一律编码为 `int32`（`0`/`1`）或位掩码，**严禁写入原生 Fortran `logical`**。
2. **公共文件头**：起始 8 B ASCII 签名（无 NUL），紧跟 `int32` 格式版本号与 `int32` 端序标记 `0x01020304`（文件字节 `04 03 02 01`）；文件头总字节数必须为 8 的倍数。
3. **8 字节自然对齐**：每个块起始、目录表（`int64` 偏移）和 `real64` 载荷列均按 `align8` 补零对齐，确保 C / Rust / Python 通过 `mmap` 可直接按定宽指针零拷贝读取，不依赖逐字节解码。
4. **单遍流式写出（目录后置）**：新设计的分块/分列角系数格式优先采用“先流式写载荷，再写变长块目录/文件目录，最后写固定长度 footer（含总字节数、目录偏移、代次与结束签名）”的布局，消除 `.segments` 中转拷贝与双倍峰值盘占。
5. **暂存与内存契约**：排序/聚合前的内部溢出暂存统一使用 SoA 平行数组分批块读写，避免 AoS 内存填充与标量隐式 DO；热点路径禁止在栈上声明长度随配置缩放的自动数组。
6. **发布与恢复契约**：所有持久化输出先写同目录暂存文件，完成 `flush` → `close` → `inquire(size)` 校验后再原子发布；MPI 各 rank 独立写私有分片，任何单 rank 写失败均通过统一失败通道传播。

---

## 4. 分阶段实施路线

### 阶段 A · 建立 `core` 公共写入与发布原语（必做，不改变任何现有文件格式）

- [ ] 在 `src/lib/core/` 新增 `binary_stream_codec.f90`、`binary_stream_writer.f90`、`binary_stream_publish.f90`，在 `posix_services.f90` 补齐 `unlink_file`、`get_process_id`、`publish_exclusive` 与可选 `fsync` 辅助，更新 [src/lib/core/CMakeLists.txt](../../src/lib/core/CMakeLists.txt)。
- [ ] 在 `test/` 新增单元测试与独立 C 读取器（如 `test/binary_stream_writer_test.f90` + `test/binary_stream_reader.c`），覆盖：
  - 标量/数组/字符串/布尔/8 字节对齐填充/`write_at` 定点回填/超缓冲大数组直写；
  - `NaN`/`Inf` 拒绝写入；
  - 环境变量或编译器标志强制大端转换（`-fconvert=big-endian` / `GFORTRAN_CONVERT_UNIT=big_endian`）下仍写出合法小端流；
  - 覆盖发布、独占发布（目标已存在时保持原文件逐字节不变且清理暂存）、中途失败清理孤儿暂存、锁冲突和截断/短写检测。

### 阶段 B · 既有角系数写者的无格式破坏加固（必做，逐字节兼容既有格式）

按风险与收益从高到低依次切换，每步完成后必须与既有 C 读取器及回归夹具**逐字节一致**：

#### B1 · `biorthtransform`（`BIO-TRAN`）

- [ ] 将 [biorthogonal_angular_cache.f90](../../src/lib/biorthogonal_common/biorthogonal_angular_cache.f90)、[write_biorthogonal_mcp.f90](../../src/apps/biorthtransform/write_biorthogonal_mcp.f90)（串行与 MPI）与 [sort_biorthogonal_mcp.f90](../../src/lib/biorthogonal_common/sort_biorthogonal_mcp.f90) 接入 `binary_stream_writer`，补齐全部写路径和 `allocate` 的错误检查与失败清理。
- [ ] 消除 [sort_biorthogonal_mcp.f90](../../src/lib/biorthogonal_common/sort_biorthogonal_mcp.f90#L113) 写组边界的隐式 DO；在发布前补齐关闭后的 `inquire(file=staging_path, size=...)` 落盘字节校验。
- [ ] 重构 [biorthogonal_staging.f90](../../src/lib/biorthogonal_common/biorthogonal_staging.f90)：将 `contribution` AoS 改为 4 个 SoA 数组（消除 20% 结构体填充与回读 `4N` 次标量隐式 DO），补齐 `iostat=`/`stat=` 检查，并修复 `drain_staging` 在 `used == 0` 时调用 `spill` 的边界问题。
- [ ] 回归 [test/biorthogonal_stream.c](../../test/biorthogonal_stream.c) 及既有串行/MPI 双正交测试，验证产物逐字节一致与满盘/失败清理行为。

#### B2 · `isotope`（`ISO-ONEB` / `ISO-TWOB`）

- [ ] 将 [open_isotope_shift_angular_cache.f90](../../src/apps/isotope/open_isotope_shift_angular_cache.f90) 的写路径接入 `binary_stream_writer`，用内存写缓冲替换 `write_one_body_pair` 的隐式 DO 与 `write_sms_term` 的 32 B 逐项直写。
- [ ] 用公共发布层的唯一暂存命名（或锁保护固定暂存名）替换裸 `system_clock` 命名，确保 `close` 后校验失败或 `rename` 失败时删除暂存文件、不留孤儿。
- [ ] 保持现行 100 B 头与 `(a, c, b, d)` 落盘布局不变，回归 [test/ris4/isotope_stream.c](../../test/ris4/isotope_stream.c) 与 [test/ris4/check_cache_io.py](../../test/ris4/check_cache_io.py)，核对逐字节一致与写入系统调用/耗时变化。

#### B3 · `spin-angular`（`CSF--ANG`）

- [ ] 将 [angular_output.f90](../../src/lib/spin-angular_support/angular_output.f90) 和 [angular_columns.f90](../../src/lib/spin-angular_support/angular_columns.f90) 的编码与写盘接入 `binary_stream_codec` / `binary_stream_writer`：复用固定字节缓冲，小端主机用批量 `transfer` 替代 `build_segment_payload` 与 `flush_rows` 中的逐元素 `put_i32`/`put_f64` 循环，消除 `flush_rows` 栈上自动数组。
- [ ] 补齐 `open_output` 平台编码守卫，并修复 [angular_columns.f90](../../src/lib/spin-angular_support/angular_columns.f90#L102-L113) 中 `restore_prefix` 直接读原生整型导致的端序不对称。
- [ ] 接入公共暂存与清理机制；在保持 V1 格式不变前提下，评估对小块使用内存段暂存、对大块在 Linux 下使用 `copy_file_range` 降低 `.segments` 回拷开销。
- [ ] 回归既有 `spin-angular` / `mcdhf` 串行与 MPI 测试及外部 `CSF--ANG` 读取器，确认逐字节一致。

### 阶段 C · 接入 `transition` 与 `jj2lsj`（同步远端 stream 改动后执行）

待另一台开发机上已完成的 `transition` 和 `jj2lsj` stream 改动合入主分支后：

- [ ] **现状核查**：分别盘点两个程序当前 stream 写者的文件头、端序标记、对齐方式、缓冲、暂存命名、错误检查与 C 端可读性，记录到本计划实施记录中。
- [ ] **`transition` 接入**：替换私有 stream 写与发布逻辑为 `binary_stream_writer`；核对是否满足 8 字节对齐、`int64` 偏移、单遍写出（避免二次拷贝）及 [Plan 0023-3](plan-0023-3-transition-angular-storage.md) 的 MPI 失败传播边界；补充独立 C 读取测试。
- [ ] **`jj2lsj` 接入**：替换私有 stream 写与发布逻辑为 `binary_stream_writer`；模式 1 显式启用 `exclusive_target = .true.` 保证已有目标文件不被覆盖，失败清理绝不触碰已有文件；核对 [Plan 0023-6](plan-0023-6-jj2lsj-transformation-storage.md) 中的串行/OpenMP 缓存一致性约束；补充独立 C 读取测试。

### 阶段 D · 非角系数流加固与可选格式升版（按需分批确认）

#### D1 · 无格式破坏加固

- [ ] **`CSF--MIX`**：补齐 [snapshot_mixing_stream](../../src/lib/core/mixing_file_format.f90#L203-L228) 的 `iostat=` 检查；评估将 `open_mixing_output` / `write_mixing_block` 迁移到公共层的 staging + `rename`（避免多轮 SCF 重写 `.mix` 中途崩溃导致上一轮有效 `.mix` 损毁为 `GRMIXTMP`）。
- [ ] **`RAD--WFN`**：[write_radial_orbital_set](../../src/lib/core/radial_wavefunction_format.f90#L39-L74) 接入 `binary_stream_writer` 分列缓冲写出，消除整阵 `transfer` 双倍峰值副本，补齐 `ieee_is_finite` 检查与可选原子发布。

#### D2 · 涉及线格式升版的演进项（须另行确认兼容性窗口后再实施）

任何修改既有字节布局的变动都必须升级签名或版本号，并同步更新 Fortran/C/Python 读取端与 [design-0034-cache-restart-mcp-names.md](../implemented/design-0034-cache-restart-mcp-names.md)，禁止静默兼容或混读：

- [ ] **`CI-RST-S/M` V2**：消除原生 Fortran `logical` 落盘（改为 `int32` 0/1 或位掩码），增加 `endian_marker` 与版本号，冷启动改用 staging + `rename` 替代原地 `endfile` 截断。
- [ ] **`ISO-ONEB/TWOB` 对齐修订**：头部补 4 B 保留字段对齐至 104 B（`ISO-ONEB` 块化或对齐对头），消除 `ISO-TWOB` 全文件 `double` 与 footer 非对齐；评估跳过 `ISO-ONEB` 的 `n=0` 空对头。
- [ ] **`BIO-TRAN` 演进（按实测决定）**：补充块/组偏移表、8 字节对齐与 `int64` 组内计数/偏移。
- [ ] **`CSF--ANG` V2（按实测决定）**：将块内布局调整为 `sparse -> data -> directory`，彻底移除 `.segments` 临时文件与 2× 写放大。

---

## 5. 验证与验收标准

实现/格式验证与性能/物理验收分开报告：

| 验收维度 | 最低要求 | 说明 |
| --- | --- | --- |
| 格式逐字节兼容（阶段 B、D1） | 现有格式产出的二进制文件与改造前基线 SHA-256 逐字节一致 | 覆盖串行、MPI 单 rank 与多 rank（含空 rank） |
| C 独立可读性 | 每种角系数流均由无 Fortran 运行时的纯 C 测试程序独立解析校验 | 复核端序、长度、边界与有限浮点，不依赖结构体填充 |
| 跨编译器与 `-fconvert` 负测 | GNU Fortran 16、oneAPI `ifx`、AOCC 编译通过；在强制大端 I/O 转换设置下仍写出合法小端文件或被显式拒绝 | 重点验证无 `logical` 跨编译器差异与 `int8` 缓冲免疫转换 |
| 故障注入与恢复 | 覆盖不可写目录、满盘/短写、截断、锁占用、孤儿暂存清理、独占目标已存在保护及 MPI 单 rank 失败传播 | 确认无半成品发布、无孤儿残留、无 MPI 其余 rank 挂起 |
| 性能观测（与基线对照） | 分别记录墙钟、写阶段耗时、系统调用次数（重点观察 `ISO-ONEB/TWOB` 与 `BIO-TRAN` 溢出路径）、峰值 RSS 与峰值磁盘占用 | 不以写入提速替代物理计算精度或收敛验收 |
| 物理与数值回归 | 仅验证下游消费新写者产物的物理输出与改造前一致 | 涉及真实大体系计算或作业提交须另行授权 |

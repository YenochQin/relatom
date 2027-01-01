# 角系数基准清单、阶段计时与 I/O 报告工具

> **现行接口**　计算参数从 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他单层配置。额外跟踪、计时和回放由[独立诊断程序](../../src/diagnostics/README.md)执行。下文涉及旧入口的说明保留对应版本的实现背景。

2026-12-17 · Plan 0023-1 阶段 A（A1/A2/A3）。依据 RelAtom `1e87f38` 及当前工作树。
这些工具只收集清单、运行诊断计时或读取已有文件，不自动启动原子计算或提交作业。

## 1. 可重放基线清单

[capture_angular_baseline.py](../../scripts/capture_angular_baseline.py) 读取一份 JSON 规范并生成新的归档目录：

```fish
../relatom-workflows/.venv/bin/python scripts/capture_angular_baseline.py \
    --spec baseline-spec.json --output /path/to/new-baseline-dir
```

输出目录必须不存在；失败时清理已创建的目录。归档包含 `manifest.json`、`working_tree.patch`、
`inputs/`、`protocol/<mode>/` 和 `SHA256SUMS`。规范字段：

- `source_repo`：Git 仓库路径。记录 HEAD、分支、脏状态、`git diff HEAD --binary` 补丁和未跟踪文件清单。清单版本 2 将未跟踪的常用源码、构建脚本和 Markdown 按相对路径复制到 `untracked/`，拒绝未跟踪符号链接。恢复时在对应提交的独立副本应用补丁，再将该目录内容复制到源码根。其他未归档文件、忽略文件和外部依赖仍需另行确认。
- `build_dir`：含 `CMakeCache.txt`、`compile_commands.json` 和
  `src/apps/<target>/CMakeFiles/<target>.dir/link.txt` 的构建目录。记录 CMake 关键项、目标实际编译命令、
  链接命令、编译器/MPI 版本、二进制 SHA-256 以及 `ldd` 实际库路径与摘要。
- `inputs`：必须提供 `descriptor`、`header`、`initial_wavefunction`、`config`（本次运行的 `relatom.toml`），可选 `csf_text`、`nucleus`；
  文件复制到 `inputs/` 并核对复制前后摘要。
- `settings`：必须固定 `nuclear_model`、`zero_order_cutoff`、`orbital_order`、`asf`、`weights`、
  `threshold`（有限非负数值）、`damping`、`threads`（至少一项线程环境设置）、`binding`、`filesystem`、
  `cache_state`（`cold` 或 `warm`）。同时记录实际观测到的线程环境变量。
- `modes`：必须分别给出 `serial`、`mpi_single_rank`、`mpi_multi_rank`，不能省略或用 MPI 单 rank 代替串行。
  - N3 按[文件契约](design-0034-cache-restart-mcp-names.md#final-identity)逐片核验 Final，在每个模式记录头部实际的 `angular_convention` 和 `angular_cutoff_bits`。用户填写的 `settings.threshold` 不能代替分片身份。
  - `serial`：`layout` 必须为 `ANG-CSFS`，不得提供 `mpi_launcher`，`ranks` 缺省或为 1；协议样本必须是串行
    `S.spin-angular`。
  - MPI 两个模式：`layout` 必须为 `ANG-CSFS`，提供 `mpi_launcher` 与 `ranks`（单 rank 为 1，多 rank 大于 1），
    协议样本必须是 `mpi_*.spin-angular` 分片。串行与 MPI 单 rank 二进制路径和 SHA-256 都必须不同。
  - 归档后解析完整协议，核对分片数、通道、基组标识、模式间元数据与两组 MPI 截断。头文件的
    `csf_sha256` 必须等于描述符摘要。修改过轨道基数的构建需在规范顶层给出 `keyorb`，默认 215。
  - 每个模式可给出 `target`、`run_directory`、`command`；若提供运行目录则记录挂载来源、文件系统类型、
    选项和 `statvfs` 容量信息。
- 主机部分记录平台、内核、CPU 型号/微核、亲和核、cgroup 内存上限、线程环境观测值和采样工具版本信息。
  基线报告如需对外公开，应另行脱敏，不把本清单中的本机路径直接提交到公共仓库。

[test_angular_baseline.py](../../test/test_angular_baseline.py) 用临时 Git 仓库和假构建目录验证完整清单、
摘要归档、三种模式分离、复用输出目录拒绝以及缺失设置、混用模式、错误 rank 和协议样本拒绝。
真实 Cd/Ni 生产基线需要相应构建与运行授权后单独采集；本实现没有悄悄运行或伪造生产基线。

## 2. 生成端与求解端阶段计时

本节保留 `1e87f38` 的历史采样约定。现行 [ANG-CSFS](design-0034-cache-restart-mcp-names.md#ang-csfs) 的负载按每项 12 B 及物理段对齐填充统计。

### 生成端

自 [Plan 0040-1](../archive/plan-0040-application-separation-completed.md#plan-0040-1) 分离后，生成端计时使用
[独立诊断程序](../../src/apps/spin-angular/README.md#正式运行与诊断)。
`--timings NEW_FILE.csv` 写出阶段记录，MPI 为逐 rank 的 `.rankRRR.csv`。加 `--timing-detail`
后，[配对计时](../../src/diagnostics/apps/spin-angular/common/rangular_profile.f90)记录单电子、双电子、
位置与贡献暂存和串行缓存路径。缓存未命中时的内核计算计入 `pair_loop_reuse_cache`。
`coefficient_buffer_allocation` 从开块前算起，包含预算、窗口、可能的父层导入和缓冲准备。
`pair_generation_and_buffering` 包含配对循环触发的封窗。不将包络时间和子项相加。
`window_sort_and_write` 的五个分项随普通计时写出，即使不启用逐对计时也可取得。
`formal_write_calls` 和 `formal_flush_calls` 表示 Fortran 流调用，不代表设备持久化。
历史通道 30 暂存、堆排序和外排阶段属于旧版记录。

[串行驱动](../../src/diagnostics/apps/spin-angular/serial/rangular_diag_main.f90)和
[MPI 驱动](../../src/diagnostics/apps/spin-angular/mpi/rangular_mpi_diag_main.f90)围绕共用计算步骤计时。
[分窗计时](../../src/diagnostics/apps/spin-angular/common/angular_window_writer.f90)复用正式的排序与编码过程。
[流调用计时](../../src/lib/core/binary_stream_channel.f90)包围实际写入和刷新，采集本身不增加刷新次数。

[合成探针](../../test/rangular/test_angular_diagnostics.py)检查计数开关与发射记录。
[分离回归](../../test/rangular/test_separation.py)对照正式、诊断关闭和诊断开启时的文件及链接符号。

### MPI 求解端

`mcdhf_mpi_diag` 的 `--spin-angular-trace` 的 `S.spin-angular.io.csv` 保持原列与旧行含义，并在每个通道增加
`source=<原source>_detail` 的独占微阶段行：`directory`（组目录读取）、`decode`（组校验与标签解码）、
`payload`（贡献段读取）、`accumulate`（矩阵或收缩内层累加）、`radial_integral`（径向积分求值）。
`sparse` 行现在也记录结构读取墙钟时间。微阶段只在 trace 打开时用 `mpi_wtime` 累计，关闭时返回零，
不增加 barrier。通道总读量包含目录。分析器按每条贡献 16 B 统计有效载荷，其余读量归入目录，兼容旧 trace。MPI 收缩循环在同一次遍历里完成 CSF 密度求值和加权累加，因此报告把该项明确标为
`present_combined_with_density_evaluation`，没有用逐贡献计时破坏测量。

### 串行求解端

串行诊断程序 `mcdhf_diag` 提供 `--timings NEW_FILE.csv`（默认关闭），通过 [solver_profile](../../src/diagnostics/lib/core/solver_profile.f90)
记录以下阶段（`stage,block,orbital,channel,wall_seconds,records,bytes,source`）：
`angular_preload`、`scf_iteration`、`lagrange_multipliers`、`orbital_update`、`extra_orbital_update`、
`solve_hamiltonian_blocks`、`update_scf_mixing`、`orthogonalize_radials`、`write_wavefunctions`、
`sparse_structure_read`、`skipped_block_read`、`matrix_assembly`、`diagonalization`、
`matrix_diagonal_terms`、`matrix_decode`、`matrix_radial_integral`、`matrix_payload_read`、
`matrix_accumulation`、`density_evaluation`、`potential_coefficients`、`radial_direct_potential`、
`radial_exchange_potential`、`potential_constraints`、`potential_decode`、`potential_payload_read`、
`contraction`、`potential_skipped`。
基于 `274d73ce` 后的串行 AS0 实现，`angular_preload` 统计全部块的结构、目录、贡献读量和解码时间。
读量不含文件头、块表及尾标。后续装配和收缩的读盘字节为零。跳过的块和组仍计数。
分析器将预读字节计入 `effective_bytes` 一次，并兼容旧版按阶段读盘的报告。MPI 等待和归约标为 `not_applicable`。
`density_evaluation` 对应势系数装填前的对角密度项；`contraction` 包含 MCP 组的密度求值与加权累加。

## 3. 报告归一化与外部 I/O

[analyze_angular_profile.py](../../scripts/analyze_angular_profile.py) 接受生成计时、求解 trace、
串行求解 profile 和 [sample_rmcdhf_mpi.py](../../scripts/sample_rmcdhf_mpi.py) 生成的 `samples.jsonl`：

```fish
../relatom-workflows/.venv/bin/python scripts/analyze_angular_profile.py \
    --generation timings.csv timings.rank000.csv timings.rank001.csv \
    --solver-trace 000/case.spin-angular.io.csv \
    --solver-profile serial-timings.csv \
    --samples run-local-diagnostics/samples.jsonl --device 8:1 \
    --json report.json
```

报告文件必须不存在。缺少有效差分的进程计数器输出 `null`。报告分开给出：

- `generation.breakdown`：配对筛选/内核/暂存总包络与独占片段、读回、排序/分组/最终写出、目录与发布；
  缺少的阶段列入 `missing_stages`，单 rank 无目录发布时标为 `not_applicable`。
- `solver_trace.categories` 与 `solver_profile.categories`：目录、稀疏结构、有效载荷、解码、矩阵累加、
  密度求值、收缩、势、乘子、等待和归约；列出缺失或不适用的类别。
  通道行汇总应用读取次数、读入/跳过组数、贡献数、有效/跳过字节、最大组和按 `payload_reads=` 统计的应用载荷读取批数。
- `io_samples`：进程级 `rchar`、`wchar`、`syscr`、`syscw`、`read_bytes`、`write_bytes`、
  `cancelled_write_bytes` 的首末增量（区分覆盖全部快照的完整进程与部分观测进程），指定设备的
  `/proc/diskstats` 扇区换算字节数、请求数、`io_ms`、`weighted_ms` 和平均队列深度，`/proc/meminfo`
  的 `Cached`、`MemAvailable`、`Dirty`、`Writeback` 首末/最小/最大（KiB，页缓存外部观测），以及
  `/proc/pressure/io` 的 `some/full total` 微秒增量。缺测、权限失败或设备不匹配时明确标为缺失，
  不填零。`--device` 使用运行时 `findmnt -n -o MAJ:MIN -T <path>` 得到的主次设备号。
- 默认值：生成、求解和外部样本互不替代；报告区分应用逻辑读取、结构检查/跳过字节和系统级设备/页缓存。
  生产数值验收仍需配合真实输入的分片逐位比较和 SCF 结果对照。

[test_angular_profile.py](../../test/test_angular_profile.py) 覆盖生成详细/稀疏阶段、串行 profile
分类与字节汇总、MPI trace 详情/通道 I/O、样本进程计数、设备字节、页缓存、PSI 和输入拒绝。
本地 GNU 16.2.1 Release 构建用小型真实夹具运行串行/MPI 生成器与求解器，确认新增阶段行存在，
分析器对真实 `--timings`、`--spin-angular-trace` 和串行 profile 给出完整分类。

## 4. B3 独立 I/O 回放夹具

[angular_io_fixture.f90](../../test/rangular/angular_io_fixture.f90) 是独立 Fortran 夹具，
[test_angular_io_fixture.py](../../test/rangular/test_angular_io_fixture.py) 驱动并核对：

- `construct` / `sort-only`：固定种子和字段，分别覆盖 12 B（三个 int32）和 20 B（三个 int32 + real64）
  载荷；输出计数和原始位校验和，防止纯计算被优化删除；分别计时序列构造和堆排序。
- `write-read` / `full`：顺序无格式逐条写、同 unit 刷新、重绕和读回、合并批量写和批内尾批，覆盖计数 0、1、
  非整批和整千，逐条写和批写共用预先构造的数组，核对文件长度公式、字段、顺序、系数位、时间、`/proc/self/io` 增量；`full` 另含排序。
- `interleaved`：多个通道（30 为 12 B，31/32+k 为 20 B）交错写、空通道、重绕读回并删除；测试使用按
  历史 Cd 分布缩小并保留零计数尾通道的通道集。
- `same-write` / `same-sequential` / `same-stream`：同一固定字节文件分别由顺序无格式和显式 stream
  读回；stream 显式核对每条记录首尾 4 字节长度标记，验证文件 SHA-256 不变、逻辑校验和与标记数一致，
  区分运行库记录标记解析和文件大小本身。
- `short-read`：截断文件中间记录和整条尾记录，要求返回非零 IOSTAT 并报告已读条数。
- `close-failure`：在只读目录对已打开文件执行 `close(status="delete")`，要求报告非零关闭状态且保留原文件。

夹具不内置调用跟踪；`strace`/调用栈跟踪只建议用于很短的独立回放，生产计时保持关闭。CTest 注册为
`angular_io_fixture`。

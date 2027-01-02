# RelAtom Plan 0038 · 第三版 A8–A10 统一手动验收包

本版基于 RelAtom `4820fec`，附本轮改动、两套 Ni I 输入、冻结 N3 参考和新版 Rust 静态库。使用全新目录。旧包的 work、缓存和旧版静态库请单独保留。本轮仅核对源码与编译链接，尚无数值、性能或故障注入的通过结论。运行者自行选择资源和启动时间，驱动不提交作业。

使用新的解压目录及 work，避免覆盖前两版的回传。第三版已合并两次专项修正，不需要再运行补跑脚本。完整运行只需下方第一条命令。旧的 442 份比较和 192 次计时不计入本轮。

## 环境和运行

Linux x86-64，Python 3.11 以上、NumPy、PyArrow，CMake 3.31 以上、GNU Fortran 16、C 编译器、匹配的 MPI 和 LP64 BLAS/LAPACK。默认链接随包 `lib/libcsf_descriptor.a`，使用 `lib/rcsfs`。若设置 `RUST_READER_LIB` 或 `RCSFS_TEST_CLI`，请确认路径指向本版兼容文件。也可用 `--reader` 和 `--rcsfs` 指定。构建不会调用 Cargo 或 rustc。

在解压出的 `plan0038` 目录中，从已分配的单节点环境启动。整套含主回归、扩展、21 项契约、内存和磁盘 Davidson 分支。主回归含串行与 MPI，默认使用 2 个 MPI 进程、每个进程 1 线程。SLURM 中默认从 `SLURM_NTASKS` 和 `SLURM_CPUS_PER_TASK` 取值并用 srun。以下示例显式选择与 N3 一致的双 rank、单线程。`--jobs` 只控制构建。附加 CTest 夹具需要能用 CMake 检出的 MPIEXEC 在本机启动 1、2、4 个进程，至少分配 4 核。不要用 MPI 启动 Python 驱动。

```fish
python3 run.py --full --jobs 4 --ranks 2 --threads 1 --repeats 3 --reader ./lib/libcsf_descriptor.a --rcsfs ./lib/rcsfs
```

每个分支的输出放在 `work` 下独立时间戳目录。`work/full-*.json` 的 main、memory、disk 为三个进程的退出码，0 表示该进程成功。遇到某组失败也会继续其他独立组。请保留并返回整个 work 目录。脚本默认逐程序超时 600 秒，较慢机器可加 `--timeout 1800`。不要同时在相同 work 目录构建。每次启动都会检查包内 SHA256SUMS。

单独构建、复跑和分开诊断时可以选用下列命令。执行过 `--full` 后无须重复运行。

```fish
python3 run.py --jobs 4 --build-only
python3 run.py --no-build --ranks 2 --threads 1 --extended --contracts --repeats 3
python3 run.py --jobs 4 --davidson memory --ranks 2 --threads 1
python3 run.py --jobs 4 --davidson disk --ranks 2 --threads 1
```

`--mode serial` 或 `--mode mpi` 限定主回归布局，`--launcher` 可覆盖启动器。CTest 使用自己固定的夹具布局。分支专用副本把直接解界限和初始子矩阵阶数改为 40，磁盘分支另将存储上限降为 1，均从 53 CSF 固定轨道输入启动，核验实际分支。原始源码与默认主构建保留正式参数。两个分支分别在自身布局内对比，不混用 N3 直接解参考。

## 第三版新增验收

- A8 把损坏缓存与测试输出分开。`probe-P.json`、`probe-Q.json` 保存原始节点和加载后的轨道摘要。若某位在插值后未改变有效轨道，继续选择相邻点。各检查组分别写入 `sections.jsonl`，任一失败最终返回非零，独立组仍继续。
- A9 对照正常运行、零缓存预算、16 MiB 工作区上限及额外磁盘预留导致的拒绝，均与相同输入独立冷算逐位比较。测试使用环境变量收紧预算，不会填满文件系统。核对 `workspace.json` 的逐 rank 峰值、释放和拒绝，以及 `stages.json` 的空间观测。缓存工作区预留与 RSS 分列。
- A10 对每份主分片独立重算页摘要，查看 `proof-stats.json` 的文件长度、写入观察量、补读量。独立复核 `CURRENT` 和分页对象，验证首轮保存、受限窗口、损坏页、旧版整文件摘要及重试。旧格式夹具只转换同一构建的授权对象。新增的第 21 项契约为 `binary_stream_writer`。
- 默认参数应保留。请勿在外部设置 `RELATOM_CI_BUFFER_BYTES`、`RELATOM_CI_DISK_RESERVE_BYTES` 或 `RELATOM_CI_WINDOW_TERMS`，驱动仅在对应子进程内注入限制。保持 `lib` 与 `suite` 版本配套，旧版静态库缺少所需接口。若服务器有旧的 `RUST_READER_LIB`，运行时可以显式指定 `--reader ./lib/libcsf_descriptor.a`。
- 请完整保留 `work/full-*.json` 与三个分支的时间戳目录。被拒绝的损坏对象和负例日志是验收证据。大例、冷盘及实际并发压力属于后续 A12，本包不自动执行这些任务。

## 验收内容

- 两套 Ni I 各做固定轨道和 SCF 初猜、串行和 MPI 共八组。SCF 核对 both 停止与完整 WFN、MIX。CI 比较两次独立冷算、首次写入、同核和换核回放的矩阵结构、数值、位移、向量及 MIX，并核对性质文件。N3 参考仅适用于同布局串行或双 rank。其他布局只比较当次同布局冷算。合成核参数只作失效和一致性检查。
- 自动发现和显式角源、无索引和有索引计数、质量和核半径、频率、P/Q 单比特、缺片、损坏、预算、同键锁冲突、未提交代次与清理隔离分别留证。方向索引命中和无索引单项 `CI singleton V` 分列。`--contracts` 另核对单 J 交集、扩充轨道、反序与多代 LBL 索引和缺口。
- 每轮轮换冷算、radial、pairs、all，各自首写到空目录，再从该目录回放。`timing.json` 给出墙钟样本、范围、中位数、首次增量、目标节省和严格回本核数。`trials.json` 汇总资源，逐次 `stages.json` 按 rank 记录 CPU、墙钟、峰值 RSS、逻辑和设备 I/O 以及页校验、跳过和解码。Linux 进程 I/O 会受页缓存、权限和文件系统影响。没有清空 OS 缓存。回本仅指 CI 自建共享对象，另看 `wall.json` 的 spin-angular 和 SCF 耗时。
- 需要 Workflows 归档夹具时附加 `--workflows-root /path/to/relatom-workflows`，可用于 `--full` 或 `--extended`。它在独立副本顺序归档 A、D、A，检查已有结果被替换时拒绝覆盖。私有 Workflows 源码不随包分发，缺省跳过此项。
- 查看各轮 `runs/summary.json`、`run.log`、`contracts.json`、`contracts.log` 和单例 `comparison.json`、`n3.json`、`capacity.json`。请保留首次失败和原始日志。锁及中断残留夹具不能代表多节点并发或真实掉电。

## 服务器已有大算例

另行提供一个只读输入目录，放置 `ci-solver_mpi.toml`、`nucleus.nml` 和由配置中 `conf` 命名的 `_desc.parquet`、`_header.toml`、`.wfn`。串行对应 `ci-solver.toml`。独立配置只保留顶层 conf、可选 `mpi_tmp = "."` 和末尾 `[ci-solver]`，使用全相互作用冷启动，移除旧复用和共享设置。驱动在新目录按 test 前缀复制输入。换核时提供同 Z 的另一份 nucleus.nml，省略则做同核对照。先按实际资源填写路径、ranks 和每轮各策略的缓存字节上限。全套主构建成功后可使用下列形式。

```fish
python3 run.py --no-build --mode mpi --input /path/to/ci-input --target-nucleus /path/to/other/nucleus.nml --ranks 2 --threads 1 --repeats 3 --cache-bytes 8589934592 --timeout 7200
```

外部模式只做 CI 逐位和计时对照。每轮有 8 份独立 CI 计算，另有基准与目标冷算。缓存上限按每个独立根计算，默认 256 MiB，可选对象另按 rank 和类别分摊。需给所有输出、暂存与旧代留空间。若超预算或未命中，保留日志并将该组判为未完成。未经确认请勿清理待分析的目录。

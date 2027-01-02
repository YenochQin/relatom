# Plan 0038 A12 单节点服务器验收

本包固定 RelAtom `d9d06bb` 的生产程序，附加测试驱动和离线制备的 V3 输入。无须联网、下载数据或安装 Rust。所有运行由使用者手动发起。`production` 含实际 Cd 多块计算，**不含** AS6 和 AS3 原始角缓存压力项。原子结果尚待服务器验证。

## 使用

需要 x86-64 Linux、GNU Fortran 16、匹配的 MPI（含 mpifort、mpicc）、cc、CMake、LP64 BLAS/LAPACK、Python 3.11+ 和 NumPy。建议 Open MPI。同一节点独占运行，避免与其他计算争用。使用短的绝对路径，避免空格和冒号。包内 `lib/libcsf_descriptor.a` 和 `lib/rcsfs` 来自 A11。`--reader` 或 `RUST_READER_LIB` 可指定服务器兼容的预编译静态库，链接失败查看 `work/build.log`，不会重建 Rust。不要混用其他版本的库或已有角分片。

以下命令从上传目录开始。解压到新目录。预检只读输入和磁盘信息，构建可留给计算节点自动完成。

```fish
sha256sum -c plan0038-a12.tar.gz.sha256
tar -xzf plan0038-a12.tar.gz
cd plan0038-a12
python3 run.py --stage preflight
```

**已取得单节点资源时**，只启动一个 Python 控制进程。不要在控制器外再套 mpiexec 或 srun。SLURM 下默认用 srun，继承 `SLURM_NTASKS` 和 `SLURM_CPUS_PER_TASK`。非 SLURM 默认 mpiexec，下面的 32 和 1 只是示例。`--jobs` 只控制构建。用同一套参数和目录重发命令可续跑。

```fish
set opts --ranks 32 --threads 1 --jobs 8 --cache-gib 128 --repeats 2
python3 run.py --stage production $opts
```

**通过 SLURM 提交时**，在解压后的包根目录执行。按服务器要求补充分区、时限和内存参数。以下与上面的直接启动方式任选一种。系统要求指定 MPI 插件时可追加 `--launcher "srun --mpi=pmix"`。

```fish
sbatch --nodes=1 --exclusive --ntasks=32 --cpus-per-task=1 job.py --stage production --jobs 8 --cache-gib 128 --repeats 2
```

`--work` 默认是包根下的 `work`。显式指定时应为新空目录。`--cache-root` 默认是其下的 `cache`。可分别放到不同文件系统，两者都应对所有 rank 可见。切换布局、库、探针、缓存路径或预算要换新工作目录。建议将构建与各轮计算放在同一机器类型和相同 MPI 环境。`--repeats` 控制计时轮数，默认 2。增大轮数可追加样本。跨启动或跨节点的配对须从正式计时统计中分开。`--keep` 额外保留成功的重复 Restart，默认保留冷基线、来源和失败分片。

## 任务与规模

| `--stage` | 实际工作 |
| --- | --- |
| `preflight` / `build` | 默认只检清单、九套 Parquet 双向绑定、块长、挂载点和容量。build 再构建 7 个应用和 2 个测试探针，不启动求解器。 |
| `production` | 依次执行 transactions、pilot、ci、properties、sparse、scf。若提供 `--workflows-root`，最后加入 archive。独立项的错误会记录，最终非零返回。 |
| `transactions` | 在独立 Ni I 6 → 53 CSF 子目录中运行串行对照。测试按需表增长、双写者、读者跨换代、发布时注入 ENOSPC、仅对本次创建且已停在发布点的子进程发送 SIGKILL、旧代读取和重算。最多同时有三个串行进程。不会填满磁盘或修改配额。 |
| `pilot` | Cd AS2 四块 40,193 CSF，独立冷算及 all 首写与换核重放。 |
| `ci` | Cd AS3 四块 189,662 CSF，分别验证 radial 和 pairs。每轮给每种策略分配新根，与 off 交错对照。 |
| `properties` | 对 AS3 的 Cd113 冷算与 radial 换核结果运行 hyperfine、isotope 和 isotope-line-shift，逐字节比较四份报告。单独运行会补齐所需 CI。 |
| `sparse` | AS3 的 J=3⁺ 真实行构成 36,000 行来源和三个同规模目标。每目标独立冷算，再交替执行 pairwise 和 sparse。Cd111 同核共同矩阵与整对重叠，Cd113 仅授权映射整对。制备共同矩阵使用原有校验工具及磁盘 SQLite，耗时另计。 |
| `scf` | Cd114 AS3 从同一 initial.wfn 各做一次普通、附 CI 顺序索引的 spin-angular 和 MCDHF。要求两次均达到 both 且迭代轮数、WFN、MIX 一致。使用这次 SCF 的轨道对 Cd113 进行独立 CI 和两种角源导入。 |
| `archive` | 在服务器已有的 Workflows `4a4edb5` 上按 Cd111 → Cd113 → Cd111 检查三次归档和输出被替换后的拒用。传 `--workflows-root` 指向包含 `relatom_script_generator/ci_generation.py` 的仓库根。不携带私有源码。缺少该参数时 production 将此项列为 pending。 |
| `raw` | 可选，AS3 的 all 首写与换核重放。原始角项规模未知，单独给足预算，避免在主任务中隐式写入。 |
| `as6` | 可选，824,343 CSF 单块，只做 Cd111 独立冷算，评估资源后再决定是否继续。 |
| `as6-reuse` | 可选，复用上一步的对照记录，另做 Cd113 冷算、Cd111 radial 首写、Cd113 请求逐出和热重放。含基线共 5 次 CI。 |
| `collect` | 不启动应用，只重新生成结果包。适用于超时、人工中断后或补跑结束。 |

采用默认两轮时，production 的 Cd 部分有 68 次 CI（pilot 14，ci 20，sparse 31，scf 3），另有两套 SCF、两套性质链和独立故障小例。可改成分项提交，保持相同工作路径、MPI 布局和缓存设置。以下示例在已分配的单节点资源内运行，沿用前面设置的 `opts`。

```fish
python3 run.py --stage pilot $opts
python3 run.py --stage ci $opts
python3 run.py --stage sparse $opts
python3 run.py --stage scf $opts
python3 run.py --stage properties $opts
python3 run.py --stage transactions $opts
python3 run.py --stage archive $opts --workflows-root "$HOME/relatom-workflows"
```

### 空间与大例

`--cache-gib` 是**每个新缓存根**的上限，既不是实际用量也不是整个目录的限额。不同策略、轮次和失败尝试均保留。工作盘还要存多份基线、主角分片、共同矩阵及 SQLite。目录容量、内存及作业时限请按节点实际条件配置。

- 以 48 rank 为例，AS2、AS3、单个 36,000 行目标、AS6 的单次 Restart 保守上界约为 2.74、61.00、7.29、3797.29 GiB。AS3 的顺序索引首写另有约 536.12 GiB 的同盘主分片保护量。程序只在对应写入时评估该保护量，不能将它当成实际磁盘用量或整包总量。
- 若缓存与主文件同盘，建议 AS3 主包从有 TiB 级余量的节点开始，并在 pilot 后复核可用空间。AS6 同盘缓存首写需为主分片预留约 3.71 TiB，另需已存结果、缓存和持续增长的空间。分盘可以隔离写入，仍需检查两盘额度。AS6 历史约 362 GiB 的文件是旧角分片，不能据此预测本版 CI 或 all 容量。A12 不默认生成 AS6 角分片。
- 如果安全检查拒绝发布或未实际命中，脚本保留失败，不能把冷算回退记成复用通过。修正资源条件或另设新目录后重试。若主包已在运行，请等待结束再使用同一工作目录。

```fish
python3 run.py --stage as6 $opts --work "$PWD/work-as6"
python3 run.py --stage as6-reuse $opts --work "$PWD/work-as6"
```

## 核验与交回

**请交回 `work/a12-results.tar.gz`** 和可选压力组各自的同名文件。若 SLURM 中止后没有生成，进入原包目录运行下列命令。保留原目录供差异定位。结果包含原始日志、运行时路径及主机信息，适合私下回传。

```fish
python3 run.py --stage collect --work "$PWD/work"
```

- `history/*/status.json`、`summary.json` 与 `runs/*/*/failure.json` 保留历次状态和失败，只有完成的步骤写 `pass.json`。中断后以新目录重做未完成步骤，同一目录拒绝多个控制器。若需要一套完整连续计时，请另开工作目录。
- `data/provenance.json` 记录 Cd114 轨道来源及历史收敛证据。AS3 的块长为 14,672、41,425、61,448、72,117，取根 2、2、2、1。AS6 从 2,117,069 行完整基组抽取第四块，使用完整基组收敛轨道。测试显式开启 Breit、VP、自能至 n=6、NMS 和 SMS，频率缩放为 1e-6。`delta_r2_fm2=0.1534` 是线位移的固定回归输入，同一偶宇称表用作两端，只检数值复现，不作实验谱线或核半径结论。
- 冷算逐行检验有限数、列序、对角、块与 rank，后续按 rank 流式 SHA-256 比对，跳过的仅是经一致性检查的运行 ID。另核对 N3、完整 CIMIX 和每块 CI_SHIFT_BITS。不同核、不同基组和不同 MPI 布局不互作逐位基准。反序组所有共有非对角对均不得直接继承，映射行读取和实际可复用的对数分别记录。
- `*-cost.json` 独立列出首写增量、节省、两次任务净收益和严格回本次数。每次重放无正节省时不推算持续回本。逐出只对本次磁盘根的文件请求 fsync 和 POSIX_FADV_DONTNEED。`evict` 与 `warm` 是操作顺序，需核查逐出错误、设备读量和文件系统特性，不能直接认定冷盘或热缓存。
- 每次任务按 `--sample` 秒（默认 3）抽样活动计算目录和本次缓存根的 st_blocks，按设备合并并记录最小可用空间。另记节点可用内存、驱动所在 cgroup 和各 rank 阶段指标。抽样可能漏掉瞬时峰值，驱动 cgroup 在 SLURM 下可能与计算 step 分离。建议一并提供调度器的内存和 I/O 统计。
- PMPI 探针统计 Bcast、Reduce、Gather、Scatter 非根端以及 Allreduce 各参与端的逻辑载荷及调用累计时间。不包括共享窗口内存访问和实际物理链路流量。若 MPI 实现绕过这些符号或观察到的进程数不足，通信项保留待验，必要时用独立目录加 `--no-probe`。收集与比对时间不计入求解器墙钟。真实硬配额耗尽、节点断电和跨版本基准仍需另验。

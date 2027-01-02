# ci-solver / ci-solver_mpi

用固定径向轨道对目标 CSF 基组执行相对论组态相互作用计算。
准备 `nucleus.nml`、目标基组的 `name_desc.parquet` 与 `name_header.toml`，以及覆盖该基组的
`name.wfn`。新算例由 RCI 程序装配矩阵。MPI 版使用 [MPI 工作目录](workflow.md#mpi-工作目录)。

```fish
"$RELATOM_BIN_DIR/ci-solver"
```

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/ci-solver_mpi"
```

在[单层配置](config.md)中提供 `conf` 和 `[ci-solver]`。冷启动时指定 `breit`、`vacuum_polarization` 和 `self_energy`，启用自能时给出 `self_energy_max_n`。
`zero_first = true` 使用描述符头文件中逐块的零阶 CSF 数，默认全相互作用。
`levels_by_block` 按对称块顺序列出根选择串，每块至少一个根，例如 `["1-2","1"]`。

选择时先显示可用的对称性块，选根后再在 `[configurations]` 核对状态、各块根号和当前分支的修正设置。
`[Configuration interaction]` 保留 CI 块开始、结束和 QED 提示。新装配块列出径向积分计数。
`Matrix` 表示存储的下三角元素数，MPI 显示单个 rank 的最大值。
自能设置 `In Hamiltonian` 与 `After solution` 分别表示装配时纳入或求解后估计。

检查 `name.cisum` 和标准输出的 `[configurations]` 段。MPI 版的摘要和混合系数写至永久 I/O 目录。
后处理时选择 CI 混合系数模式，使用生成的 `name.cimix`
和原来的 `name.wfn`。

## 核质量与质量位移

冷启动时，`normal_mass_shift`、`specific_mass_shift` 分别请求 NMS 和 SMS。核质量为零时两项均关闭。`[configurations]` 中的 `effective_normal_mass_shift` 和 `effective_specific_mass_shift` 是只读报告字段，矩阵头及来源回执使用生效值。普通续算直接恢复原核与原开关。若旧文件的质量非正但仍标有质量修正，请保留原件并在新目录冷算。

<a id="ci-reuse"></a>
## 冷算来源与独立对照

仅全相互作用冷算可使用下列字段。`[ci-solver]` 的 `shared_cache` 为 `off`、`read`（默认）或 `read_write`。`shared_cache_parts` 可选 `pairs`（默认）、`angular`、`radial` 或 `all`。`angular_source` 独立取 `off`、`auto`（默认）或 `explicit`。只有显式模式须给出 `angular_source_path` 目录。串行查找本状态角文件，MPI 自动模式只检查计算临时根和它的 `mpi_tmp` 子目录。缺校验的旧分片不直接读取。冲突来源要求显式选择。

`[spin-angular]` 的 `write_ci_order` 默认关闭。两侧用 `shared_cache_root` 指定相同的持久目录，默认在各自临时根的 `ci-shared-v1`。生成索引或允许 CI 写入时须配套给出正的 `shared_cache_max_bytes`，未给出或为零不会写可选对象。保留主分片和同目录的 `.ci-proof`。使用新的 Rust 库和配套程序。独立回归关闭角源及全部共享，禁用 restart、reuse_matrix、save_matrix_source、LBL 和索引。普通续算不设置新键。

`CI_WORK` 记录直接对、不变对及生成调用数。`CI import` 区分实际读取项与直接单极补项。`CI_PREFIX` 记录跳过、合并和翻转。无数值验收前建议在隔离目录与同版直接冷算对照，详见[实施范围](../docs/plans/plan-0038-ci-isotope-restart.md#a8-a10-implementation)。

缓存占用由同一持久根下的作业协调。只有 `CURRENT` 引用的已封存对象可用。为计算结果和并发发布留出空间后，预算不足会取消可选写入。`.reserve` 是运行中持有文件锁的预留记录，不要手工删除。新写的整对、角项、方向索引和径向表按 256 KiB 校验，旧格式仅在构建、身份和完整摘要都匹配时接受。读到损坏页后不得发布部分结果。

如需计量，在启动程序前设置 `RELATOM_CI_METRICS=1`。`CI_METRIC` 输出分阶段资源，`CI_WORKSPACE` 记录每个 rank 的额度、峰值、释放和拒绝，`CI_PROOF` 报告主角文件构造凭据时的观察字节和补读字节。`RELATOM_CI_BUFFER_BYTES` 只收紧可选工作空间，`RELATOM_CI_DISK_RESERVE_BYTES` 追加保留磁盘字节，`RELATOM_CI_WINDOW_TERMS` 限制单次窗口处理的贡献数，均使用非负十进制整数。通常无需设置。额度是对缓存工作区的约束，不是整个程序的内存或文件系统配额。

## 矩阵续算

`[Output]` 列实际写出的混合、摘要及检查点。完整复用时检查点只列在输入中。
若仅部分 MPI 分片补写，`Updated shards` 给出补写分片数与总数，逐 rank 读取行数仍保留。
在 `[ci-solver]` 中设 `save_matrix_source = true`， 成功发布后才列出 `.source` 和适用的 `.settings`，旧文件存在不会触发报告。

串行检查点为 `name.rci.restart`。MPI 版在每个 rank 的工作目录保存
`name.rci.rankRRR.restart`。保留原描述符及同一次运行产生的检查点，
MPI 要求完整分片和原 rank 布局。续算时在表内设置 `restart = true`、与原矩阵一致的 `self_energy` 和所需的 `levels_by_block`。
续算只接受 `RCI-SER3`（串行）或 `RCI-MPI3`（MPI），在恢复网格和矩阵前核对 [Final 角与矩阵规则](../docs/implemented/design-0034-cache-restart-mcp-names.md#final-identity)。普通续算无需 `.source`。旧检查点必须从原始输入冷启动重建。冷启动前请另存仍需保留的检查点。
[检查点兼容性及恢复内容](../docs/implemented/design-0034-cache-restart-mcp-names.md#rci-重启文件的记录布局与取舍)

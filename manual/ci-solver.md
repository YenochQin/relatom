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

## 矩阵续算

`[Output]` 列实际写出的混合、摘要及检查点。完整复用时检查点只列在输入中。
若仅部分 MPI 分片补写，`Updated shards` 给出补写分片数与总数，逐 rank 读取行数仍保留。
在 `[ci-solver]` 中设 `save_matrix_source = true`， 成功发布后才列出 `.source` 和适用的 `.settings`，旧文件存在不会触发报告。

串行检查点为 `name.rci.restart`。MPI 版在每个 rank 的工作目录保存
`name.rci.rankRRR.restart`。保留原描述符及同一次运行产生的检查点，
MPI 要求完整分片和原 rank 布局。续算时在表内设置 `restart = true`、与原矩阵一致的 `self_energy` 和所需的 `levels_by_block`。
续算只接受 `RCI-SER3`（串行）或 `RCI-MPI3`（MPI），在恢复网格和矩阵前核对 [Final 角与矩阵规则](../docs/implemented/design-0034-cache-restart-mcp-names.md#final-identity)。普通续算无需 `.source`。旧检查点必须从原始输入冷启动重建。冷启动前请另存仍需保留的检查点。
[检查点兼容性及恢复内容](../docs/implemented/design-0034-cache-restart-mcp-names.md#rci-重启文件的记录布局与取舍)

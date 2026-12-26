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

1. 回答是否使用默认设置，再输入状态名。选默认设置时从头装配矩阵。
2. 对新启动的 MPI 算例，按提示选择是否采用描述符的 zero-first 分区。
   全相互作用时回答 `n`，回答 `y` 则使用头文件中逐块的零阶 CSF 数。
3. 按提示选择横向光子相互作用、频率修正、真空极化、质量位移和自能等项。
   记录实际哈密顿量选项，便于比较不同 RCI 结果。
4. 为每个 J/宇称块输入一行有效的块内 ASF 根编号。至少选一个根，单根可输入 `1`，
   连续多个根可用 `1-2` 这样的范围表示法。

选择时先显示可用的对称性块，选根后再在 `[Input]` 核对状态、轨道或续算来源、各块 CSF 数和块内根号。
`[Configuration interaction]` 保留 CI 块开始、结束和 QED 提示。新装配块列出径向积分计数。
`Matrix` 表示存储的下三角元素数，MPI 显示单个 rank 的最大值。
自能设置 `In Hamiltonian` 与 `After solution` 分别表示装配时纳入或求解后估计。

检查 `name.cisum` 和 `name.ci-solver.log`。MPI 版的摘要和混合系数写至永久 I/O 目录，
日志写入 rank 0 的工作目录。后处理时选择 CI 混合系数模式，使用生成的 `name.cimix`
和原来的 `name.wfn`。

## 矩阵续算

`[Output]` 列实际写出的混合、摘要、日志及检查点。完整复用时检查点只列在输入中。
若仅部分 MPI 分片补写，`Updated shards` 给出补写分片数与总数，逐 rank 读取行数仍保留。
`--save-matrix-source` 成功发布后才列出 `.source` 和适用的 `.settings`，旧文件存在不会触发报告。

串行检查点为 `name.rci.restart`。MPI 版在每个 rank 的工作目录保存
`name.rci.rankRRR.restart`。保留原描述符及同一次运行产生的检查点，
MPI 要求完整分片和原 rank 布局。重新启动时先对默认设置回答 `n`，
再对 `Restarting RCI90? (y/n)` 回答 `y`，按提示选择自能设置与所需 ASF 根。
续算只接受 `RCI-SERL`（串行）或 `RCI-DIST`（MPI），并恢复已保存的网格和矩阵设置。旧检查点必须从原始输入冷启动重建。冷启动前请另存仍需保留的检查点。
[检查点兼容性及恢复内容](../docs/implemented/design-0034-cache-restart-mcp-names.md#rci-重启文件的记录布局与取舍)

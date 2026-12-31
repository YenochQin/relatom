# mcdhf / mcdhf_mpi

准备 `nucleus.nml`、描述符文件对、[`name.initial.wfn`](wfn-estimator.md) 和已经生成的
[自旋角系数](spin-angular.md)。状态名、描述符基组与角系数必须匹配。
MPI 版使用 [MPI 工作目录](workflow.md#mpi-工作目录)，并沿用角系数程序的进程数和分片布局。

```fish
"$RELATOM_BIN_DIR/mcdhf"
```

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/mcdhf_mpi"
```

在[单层配置](config.md)中指定 `conf` 和 `[mcdhf]`。按对称块顺序设置 `levels_by_block`，每块至少选择一个根。多根用 `level_weighting` 指定权重方案。
`varied_orbitals` 按更新顺序列出变分轨道，`spectroscopic_orbitals` 选出光谱轨道，`max_iterations` 设置最大迭代次数。
默认 ACCY 为最终网格步长 H 的六次方，`working_tolerance` 可显式覆盖。

默认变分 EOL 采用 `joint`。从第 2 轮起，能量和全部变分轨道在同一轮达标即停止。
用 `stopping_mode` 选择其他停止准则，可取 `joint2`、`fixed` 或 `legacy`。正式程序与诊断程序使用同一套判据。
检查终端的 `SCF stop reason=both` 和摘要中的 `SCF radial DEFCOR=8 start=T6`。
原点两分量独立相对容差为 1e−12，详见[径向设置](../src/apps/mcdhf/README.md#radial-t6)。

在[终端报告](../src/apps/mcdhf/README.md#terminal-report)中，先看 `SCF result` 的停止原因、最差轨道和能量变化。
分块能量表右侧的 `Block` 与 `J/parity` 用于区分不同块中的同号能级。默认只在末尾打印 ASF 主成分和占据数。
逐更新正交化 EOL 的[关联轨道定相](../src/apps/mcdhf/README.md#关联轨道定相)默认使用 `overlap`。复现历史原点规则时设 `correlation_phase = "origin"`。
轨道阻尼默认 `adaptive`，先用相对阻尼，达到[反弹条件](../src/apps/mcdhf/README.md#自适应阻尼恢复)才进入恢复。
在 `[mcdhf]` 设 `detailed_scf = true` 后使用[独立诊断程序](build.md#诊断程序)。省略 `stopping_mode` 时仍按 `joint` 停止。
显式选择 SCF 策略或定相时，在 `[configurations]` 核对 `multiplier_policy`、`orbital_damping` 或 `correlation_phase`。

用 `orbital_damping = "relative"` 关闭反弹恢复。回放旧快照须匹配原阻尼和定相。
只有完成双通过的变分层才向后传递。
方法 3 失败时检查 `SCF radial_failure` 及标准错误，Davidson 失败时另查分块和状态码。
程序在对角化之前可能已经写出 WFN。单有文件或正常退出不能说明双收敛，失败和超限产物仅供诊断或重启。

计算后检查 `name.rmcdhf.summary`、标准输出中的 `[configurations]` 和迭代信息。
`name.wfn` 是优化后轨道，`name.mix` 是 MCDHF 混合系数。
可将结果交给性质程序，也可将 `name.wfn` 交给 [`ci-solver`](ci-solver.md)。

`mcdhf_mpi_diag` 可读取 `spin_angular_trace = true` 和 `spin_angular_verify = true`，分别记录角系数 I/O 与逐位见证。`spin_angular_read_batch` 是 MPI 正式计算和诊断程序共用的读取批量。
[SCF 流程及日志](../docs/implemented/design-0019-rmcdhf-flow-and-state.md) ·
[MPI 分片诊断](../docs/implemented/design-0020-rmcdhf-mcp-io.md)

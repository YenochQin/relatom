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

1. 输入状态名。按需求选择默认或自定义设置。默认设置下仍需选择 ASF 根和优化的轨道。
2. 对程序依次列出的每个 J/宇称块，输入一行有效的块内 ASF 根编号，编号从 1 开始。
   选择多个根时，按提示设置 EOL 权重，所选能级共享优化后的径向轨道。空行或 `0` 都会使该项输入失败。
3. 按更新顺序输入要变分的轨道，随后选择其中的光谱轨道并设置最大 SCF 迭代次数。
   自定义设置可调整光速、径向网格和收敛相关选项。默认 ACCY 随实际网格步长 H 取 H⁶。
   在工作容差提示回答 `n` 保留显示值，回答 `y` 可显式覆盖。复现旧输入时请核对 H 和 ACCY。

默认变分 EOL 采用 `joint`。从第 2 轮起，能量和全部变分轨道在同一轮达标即停止。
沿用原默认输入即可。旧答案文件若显式选择 `joint2`、`fixed`、`legacy` 或指定 ACCY，程序仍按该选择执行。
检查终端的 `SCF stop reason=both` 和摘要中的 `SCF radial DEFCOR=8 start=T6`。
原点两分量独立相对容差为 1e−12，详见[径向设置](../src/apps/mcdhf/README.md#radial-t6)。

在[终端报告](../src/apps/mcdhf/README.md#terminal-report)中，先看 `SCF result` 的停止原因、最差轨道和能量变化。
分块能量表右侧的 `Block` 与 `J/parity` 用于区分不同块中的同号能级。默认只在末尾打印 ASF 主成分和占据数。
如需逐轮数据，在默认设置问题输入 `s`，下一行输入 `joint`，再按原问题继续。

计算后检查 `name.rmcdhf.summary`、`name.rmcdhf.log` 和终端的迭代信息。
`name.wfn` 是优化后轨道，`name.mix` 是 MCDHF 混合系数。
可将结果交给性质程序，也可将 `name.wfn` 交给 [`ci-solver`](ci-solver.md)。

MPI 版可用 `--spin-angular-trace` 写角系数 I/O 日志，或用 `--spin-angular-verify` 写逐位诊断。
[SCF 流程及日志](../docs/implemented/design-0019-rmcdhf-flow-and-state.md) ·
[MPI 分片诊断](../docs/implemented/design-0020-rmcdhf-mcp-io.md)

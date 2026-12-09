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
   自定义设置可调整光速、径向网格和收敛相关选项。若交互修改网格步长 H，
   请同时核对并显式设置 ACCY，程序会在交互修改 H 之前初始化该值。

计算后检查 `name.rmcdhf.summary`、`name.rmcdhf.log` 和终端的迭代信息。
`name.wfn` 是优化后轨道，`name.mix` 是 MCDHF 混合系数。
可将结果交给性质程序，也可将 `name.wfn` 交给 [`ci-solver`](ci-solver.md)。

MPI 版可用 `--spin-angular-trace` 写角系数 I/O 日志，或用 `--spin-angular-verify` 写逐位诊断。
[SCF 流程及日志](../docs/implemented/design-0019-rmcdhf-flow-and-state.md) ·
[MPI 分片诊断](../docs/implemented/design-0020-rmcdhf-mcp-io.md)

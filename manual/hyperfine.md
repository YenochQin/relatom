# hyperfine / hyperfine_mpi

准备 `nucleus.nml`、描述符文件对、`name.wfn` 和选用的混合系数文件。
查看 `nucleus.nml` 中的核自旋、核磁偶极矩和核电四极矩，它们影响超精细常数和矩阵元。

```fish
"$RELATOM_BIN_DIR/hyperfine"
```

按顺序选择默认设置、输入状态名并选择 MCDHF 或 CI 混合系数。
MPI 版交互时只接受默认设置，也可以用命令行选择来源。

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/hyperfine_mpi" name --nonci
mpiexec -n 2 "$RELATOM_BIN_DIR/hyperfine_mpi" name --ci
```

`[Input]` 显示混合来源、网格和块表。
`[Hyperfine structure]` 报告矩阵元计算进度，`[Output]` 分别列出主报告、非对角报告及实际创建的调试文件。
MCDHF 输出 `name.hyperfine` 和 `name.hyperfine.off-diagonal`，CI 输出
`name.cihyperfine` 和 `name.cihyperfine.off-diagonal`。
主报告列出 J > 0 能级的 A、B（MHz）和电子 Landé 因子。
非对角报告还按共同的总角动量 F 给出超精细矩阵元（Hartree）。
比较不同混合文件的非对角元时，应先对齐两端 ASF 的相位。
[超精细常数与非对角矩阵元的验收](../docs/reviews/evidence-0030-hyperfine-constants.md)

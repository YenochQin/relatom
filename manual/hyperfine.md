# hyperfine / hyperfine_mpi

准备 `nucleus.nml`、描述符文件对、`name.wfn` 和选用的混合系数文件。
查看 `nucleus.nml` 中的核自旋、核磁偶极矩和核电四极矩，它们影响超精细常数和矩阵元。

在[单层配置](config.md)中设置 `conf` 与混合来源。`source = "mcdhf"` 选择 `name.mix`，`source = "ci"` 选择 `name.cimix`。

```toml
conf = "name"
mpi_tmp = "mpi_tmp"
[hyperfine]
source = "mcdhf"
```

串行和 MPI 读取相同的表。任选一种方式运行。

```fish
"$RELATOM_BIN_DIR/hyperfine"
mpiexec -n 2 "$RELATOM_BIN_DIR/hyperfine_mpi" -c relatom.toml
```

`[configurations]` 显示混合来源，非默认设置时还显示网格。混合块表见 `[Hyperfine structure]`。
`[Hyperfine structure]` 报告矩阵元计算进度，`[Output]` 分别列出主报告、非对角报告。需要额外调试输出时使用[独立诊断程序](build.md#诊断程序)。
MCDHF 输出 `name.hyperfine` 和 `name.hyperfine.off-diagonal`，CI 输出
`name.cihyperfine` 和 `name.cihyperfine.off-diagonal`。
主报告列出 J > 0 能级的 A、B（MHz）和电子 Landé 因子。
非对角报告还按共同的总角动量 F 给出超精细矩阵元（Hartree）。
比较不同混合文件的非对角元时，应先对齐两端 ASF 的相位。
[超精细常数与非对角矩阵元的验收](../docs/reviews/evidence-0030-hyperfine-constants.md)

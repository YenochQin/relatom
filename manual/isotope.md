# isotope / isotope_mpi

计算各能级的正常质量位移（NMS）、比质量位移（SMS）和场位移电子因子。
在计算目录准备 `nucleus.nml`、描述符文件对、`name.wfn` 和对应的混合系数文件。

```fish
"$RELATOM_BIN_DIR/isotope"
```

串行版先询问默认设置，再读取状态名、混合系数来源。MPI 版支持同样的交互方式，
也可由命令行指定状态名和混合系数来源。

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/isotope_mpi" name --nonci
mpiexec -n 2 "$RELATOM_BIN_DIR/isotope_mpi" name --ci
```

随后根据提示选择场位移模型。对 `Compute higher order field shift electronic factors?`
回答 `n` 使用接触密度路径，回答 `y` 计算高阶 Seltzer 场位移电子因子。
若缺少有效角系数缓存，程序会询问是否保存新生成的缓存。
可选缓存为 `name.isotope.one-body.angular.cache` 和 `name.isotope.two-body.angular.cache`，
用于同一有序 CSF 基组的后续计算。

MCDHF 输出 `name.mcdhf.isotope-shift`，CI 输出 `name.ci.isotope-shift`。
要计算一条谱线的位移，请为上下态分别生成同一来源、同一场位移模型的报告，再运行
[`isotope-line-shift`](isotope-line-shift.md)。
[电子因子验证及算例](../docs/reviews/evidence-0031-isotope-shifts.md)

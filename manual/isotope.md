# isotope / isotope_mpi

计算各能级的正常质量位移（NMS）、比质量位移（SMS）和场位移电子因子。
在计算目录准备 `nucleus.nml`、描述符文件对、`name.wfn` 和对应的混合系数文件。

在[单层配置](config.md)中设置 `conf` 与混合来源。`source = "mcdhf"` 选择 `name.mix`，`source = "ci"` 选择 `name.cimix`。

```toml
conf = "name"
mpi_tmp = "mpi_tmp"
[isotope]
source = "mcdhf"
```

串行和 MPI 读取相同的表。任选一种方式运行。

```fish
"$RELATOM_BIN_DIR/isotope"
mpiexec -n 2 "$RELATOM_BIN_DIR/isotope_mpi" -c relatom.toml
```

配置中 `higher_order_field_shift = true` 计算高阶 Seltzer 场位移电子因子，默认使用接触密度。
`[configurations]` 中的 `higher_order_field_shift` 确认上述选择。进入 `[Isotope shifts]` 后程序分别检查一体和二体缓存，
`save_angular_cache = true` 仅保存新生成的缓存。`[Output]` 列主报告和本次成功写出的缓存。若只补写了一体缓存，
清单中不会出现复用的二体缓存。
可选缓存为 `name.isotope.one-body.angular.cache` 和 `name.isotope.two-body.angular.cache`，
用于同一有序 CSF 基组的后续计算。

串行和 MPI 版使用固定的 **384 个逻辑组** 累加各能级的电子因子和 Seltzer 密度剖面。
组数与 MPI 进程数独立，进程数可以不整除 384。直算、保存和回读共用相同的相邻配对求和顺序。
旧版报告的末位可能变化，只读取 `ISO-1AN2` 和 `ISO-2AN2`。旧缓存按未命中处理。
每组需要 `8 × 根数 × (9 + 剖面点数)` 字节。普通模式的剖面点数为 0。
串行进程和 MPI 根进程各自需要容纳全部 384 组，其他进程只保存分配到的组。

MCDHF 输出 `name.mcdhf.isotope-shift`，CI 输出 `name.ci.isotope-shift`。
两种报告的能量、质量位移、密度和场因子均按 `ES20.9E3` 写出，指数标记为大写 `E`。
拟合残差保留定点小数格式。NMS 积分和 SMS 角系数的调试输出也使用 `E` 指数。
要计算一条谱线的位移，请为上下态分别生成同一来源、同一场位移模型的报告，再运行
[`isotope-line-shift`](isotope-line-shift.md)。
[电子因子验证及算例](../docs/reviews/evidence-0031-isotope-shifts.md)

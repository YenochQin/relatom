# radial-density / radial-density_mpi

准备 `nucleus.nml`、描述符文件对、`name.wfn` 和 `name.mix` 或 `name.cimix`。
MPI 运行时所有进程应能读取同一套输入。

在 [relatom.toml](config.md) 中指定状态及混合来源。`order = 1` 按主导成分匹配自然轨道，`order = 2` 按占据数递减并保留纯轨道，默认值为 2。

```toml
conf = "name"
mpi_tmp = "mpi_tmp"
[radial-density]
source = "ci"
order = 1
```

串行和 MPI 任选其一。

```fish
"$RELATOM_BIN_DIR/radial-density"
mpiexec -n 2 "$RELATOM_BIN_DIR/radial-density_mpi" -c relatom.toml
```

排序确认后，检查 `[configurations]` 的 `order`，然后在 `[Radial density]` 核对混合块表。
`[Radial density]` 按时间间隔显示 CSF 列进度，随后按 κ 分组显示密度矩阵、输出轨道顺序下的占据数和本征向量。
本征向量的每一列按行显示。`[Output]` 列出实际密度报告与自然轨道路径。

| 来源 | 径向密度 | 自然轨道 |
| --- | --- | --- |
| MCDHF | `name.density` | `name.mcdhf.natural-orbitals` |
| CI | `name.cidensity` | `name.ci.natural-orbitals` |

径向密度逐能级输出。自然轨道来自对这些能级按统计权重平均的单电子密度矩阵，使用
[`RAD--WFN`](file-formats.md#径向波函数流) 格式。已有同名密度报告时，
先归档旧报告或换用独立目录。[径向密度及轨道排序说明](../docs/implemented/design-0026-radial-density.md)

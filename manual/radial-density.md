# radial-density / radial-density_mpi

准备 `nucleus.nml`、描述符文件对、`name.wfn` 和 `name.mix` 或 `name.cimix`。
MPI 运行时所有进程应能读取同一套输入。

```fish
"$RELATOM_BIN_DIR/radial-density" name --nonci --order=2
mpiexec -n 2 "$RELATOM_BIN_DIR/radial-density_mpi" name --ci --order=1
```

`--order=1` 按主导成分匹配自然轨道，`--order=2` 按占据数递减并保留纯轨道。
命令行默认使用 `--nonci --order=2`。无参数时按提示选择设置、状态和混合系数来源，
最后回答自然轨道的排序方式 `1` 或 `2`。多个 MPI 进程的交互运行选用默认设置。

| 来源 | 径向密度 | 自然轨道 |
| --- | --- | --- |
| MCDHF | `name.density` | `name.mcdhf.natural-orbitals` |
| CI | `name.cidensity` | `name.ci.natural-orbitals` |

径向密度逐能级输出。自然轨道来自对这些能级按统计权重平均的单电子密度矩阵，使用
[`RAD--WFN`](file-formats.md#径向波函数流) 格式。已有同名密度报告时，
先归档旧报告或换用独立目录。[径向密度及轨道排序说明](../docs/implemented/design-0026-radial-density.md)

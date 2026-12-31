# wfn-estimator

准备 `nucleus.nml` 和 `name_header.toml`。程序从头文件取得轨道表和总电子数。

```fish
"$RELATOM_BIN_DIR/wfn-estimator"
```

在[单层配置](config.md)中指定状态和初猜来源。在默认网格上为全部轨道使用 Thomas–Fermi 初猜的示例如下。

```toml
conf = "name"
[wfn-estimator]
new_add_method = "thomas-fermi"
```

若给出 `previous_wfn`，程序先导入匹配轨道；仅投影时省略 `new_add_method`。使用 `previous_orb` 和 `new_add_orb` 控制选择范围。
可在 `[wfn-estimator]` 指定 `header = "other_header.toml"` 覆盖头文件路径。输出前缀取自 `conf`。
`[configurations]` 列出初猜来源和轨道选择，非默认设置时还列出网格。`[Initial orbitals]` 包含正交化后轨道表。`[Output]` 列出实际写出的初猜和摘要。`wfn-estimator_diag` 还会列出实际写出的调试文件。
检查每条轨道的初猜来源，然后将 `name.initial.wfn` 交给
[`mcdhf` 或 `mcdhf_mpi`](mcdhf.md)。非默认设置下还可检查 `name.wfn-estimator.summary`。
[初猜实现和径向选项](../docs/implemented/design-0023-rwfnestimate-header-input.md)

# wfn-estimator

准备 `nucleus.nml` 和 `name_header.toml`。程序从头文件取得轨道表和总电子数。

```fish
"$RELATOM_BIN_DIR/wfn-estimator"
```

1. 输入状态名 `name`，再选择是否使用默认设置。首次使用可回答 `y` 采用默认核势和网格设置。
2. 选择轨道初猜来源。输入 `1` 导入已有的 RelAtom `.wfn`，输入 `2` 使用 Thomas–Fermi，
   输入 `3` 使用屏蔽氢样，输入 `4` 自定义屏蔽氢样的有效核电荷偏移。选择导入时按提示输入波函数路径。
3. 按提示输入子壳层标签。为全部轨道使用所选来源时输入 `*`。
   可以分批选择来源，例如先导入已有子壳层的波函数，再为新增轨道选一种生成方法。

例如在默认网格上为全部轨道尝试 Thomas–Fermi 初猜，可输入以下问答：

```fish
printf '%s\n' name y 2 '*' | "$RELATOM_BIN_DIR/wfn-estimator"
```

可传入 `--header other_header.toml` 指定头文件路径，程序仍以交互输入的状态名为输出前缀。
网格问答结束后，`[Input]` 汇总头文件、核模型和网格。`[Initial orbitals]` 包含来源选择、
仍缺少的轨道、来源图例和正交化后轨道表。`[Output]` 只列出实际写出的初猜、摘要和调试文件。
检查每条轨道的初猜来源，然后将 `name.initial.wfn` 交给
[`mcdhf` 或 `mcdhf_mpi`](mcdhf.md)。非默认设置下还可检查 `name.wfn-estimator.summary`。
[初猜实现和径向选项](../docs/implemented/design-0023-rwfnestimate-header-input.md)

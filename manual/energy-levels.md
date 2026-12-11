# energy-levels

将一个或多个 `CSF--MIX` 混合文件的能级按绝对总能量归并排序。可以直接给出文件路径：

```fish
"$RELATOM_BIN_DIR/energy-levels" even.cimix odd.cimix --output levels.txt
```

也可以无参数运行，每行输入一个状态名或混合文件路径，以空行或 EOF 结束。
同一状态同时有 `.mix` 和 `.cimix` 时，命令行请给出带后缀的文件名，交互模式会询问来源。

能级表包括输入所给的 ASF 根号、J/宇称、绝对总能量（Hartree）、
相对于本次最低能级的激发能及相邻能级间隔（后两项为 cm⁻¹）。
省略 `--output` 时，能级表随启动信息和输入摘要一起显示在标准输出。
使用 `--output` 时，指定文件只包含能级表，可直接交给下游解析器。
若混合文件附近有对应的 [LSJ 标签](jj2lsj.md)，程序还会显示匹配能级的构型标签。
[完整输出列和标签匹配规则](../docs/implemented/design-0025-rlevels.md)

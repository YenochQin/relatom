# energy-levels

将一个或多个 `CSF--MIX` 混合文件的能级按绝对总能量归并排序。可以直接给出文件路径：

```fish
"$RELATOM_BIN_DIR/energy-levels" even.cimix odd.cimix --output levels.txt
```

也可以无参数运行，每行输入一个状态名或混合文件路径，以空行或 EOF 结束。
同一状态同时有 `.mix` 和 `.cimix` 时，命令行请给出带后缀的文件名，交互模式会询问来源。

能级表包括输入所给的 ASF 根号、J/宇称、绝对总能量（Hartree）、
相对于本次最低能级的激发能及相邻能级间隔（后两项为 cm⁻¹）。
确认所有文件后，`[Input]` 列出各文件的块数、CSF 数、轨道数、电子数和实际读取的标签文件。
默认在 `[Results]` 显示能级表，长构型以 `  | ` 续行。
使用 `--output` 时，终端在 `[Output]` 列路径。指定文件只包含能级表，每个能级一条完整记录，
可直接交给下游解析器。两种模式都以 `Date and Time:` 结束。
若混合文件附近有对应的 [LSJ 标签](jj2lsj.md)，程序还会显示匹配能级的构型标签。
[完整输出列和标签匹配规则](../docs/implemented/design-0025-rlevels.md)

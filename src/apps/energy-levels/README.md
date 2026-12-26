# energy-levels：能级表

`energy-levels` 将一个或多个 MCDHF 或 CI 混合文件中的能级按总能量合并排序。表中列出总能量（Hartree）、激发能和相邻能级间隔（cm⁻¹）。
默认在标准输出显示能级表。使用 `--output FILE` 单独导出能级表，供下游读取。

可提供状态名或 `name.mix`、`name.cimix` 混合文件路径。同一状态同时有两种文件时，命令行须给出具体文件名，交互模式会询问是否使用 CI 文件。
如果有配套的 `name.mcdhf.lsj.labels` 或 `name.ci.lsj.labels`，能级表还会显示匹配到的主要构型标签。缺少标签文件时输出能级和量子数。

[LSJ 标签生成程序](../jj2lsj/README.md) · [输入方式及输出列](../../../docs/implemented/design-0025-rlevels.md)

全部输入确认后，`[Input]` 逐文件显示混合数据摘要。默认 `[Results]` 中的长构型以 `  | ` 续行。导出时 `[Output]` 只列路径，文件内每个能级占一行。两种模式都保留 `Date and Time:`。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 计算流程

1. 校验混合流文件头和对称性块目录，读取各块的根编号和绝对总能量。[混合文件读取](energy_levels_main.f90)
2. 在同一输入文件范围内，用 LSJ 标签记录的块内序号定位候选能级，再核对 $J$、宇称和带符号总能量。表中仍显示混合文件提供的根号。归并所有输入能级并对总能量稳定排序。 [标签匹配、稳定排序](energy_levels_main.f90)
3. 若排序后能量为 $E_i$，则激发能取 $E_i-E_1$，相邻间隔取 $E_i-E_{i-1}$，最低行两项都为零。写表时把这两列从 Hartree 换算为 cm⁻¹。[输出格式](../../../docs/implemented/design-0025-rlevels.md)

## 逐文件计算与数据流程

### 性质与后处理

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`file_identity.c`](file_identity.c) | 比较输入和已有输出文件的设备号与 inode，防止通过硬链接或符号链接覆盖混合文件和标签。 |
| [`energy_levels_main.f90`](energy_levels_main.f90) | 读取一个或多个 `CSF--MIX` 文件，恢复各块的能量偏移，关联可用的 LSJ 标签，再稳定归并能级并写出能量表。 |

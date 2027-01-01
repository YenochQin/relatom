# energy-levels 能级表

`energy-levels` 从 RMCDHF 的 `name.mix` 或 RCI 的 `name.cimix` 读取 `CSF--MIX` 混合流。
原 Suite 命令为 `rlevels`。Suite 默认构建这个独立的 Fortran 程序，安装位置为 `bin/energy-levels`。
在已配置的构建目录中，可以单独构建、测试和安装该程序。

```fish
cmake --build build --target energy-levels
ctest --test-dir build -R '^energy_levels_file_output$' --output-on-failure
cmake --install build --component energy-levels
```

```fish
./build/bin/energy-levels name.mix --output name.level
./build/bin/energy-levels first.cimix second.cimix --output combined.level
```

命令行可以传状态名或混合文件路径。省略参数时，在每次 `Name of state:` 提示下输入一个状态名或路径，空行或 EOF 结束。输入状态名时，程序查找该状态的 `.mix` 和 `.cimix`。只有一种结果时直接读取。两种结果都存在时，交互模式询问是否使用 CI，命令行模式需给出具体文件名。显式文件路径可包含空格。
标准输出显示启动信息、交互提示和每个混合文件的四行计数。对称性块数、CSF 数、轨道数和电子数依次各占一行，等号纵向对齐。
默认在标准输出显示能级表。用 `--output FILE` 将能级表单独导出到指定文件，供解析器读取。
按 [Plan 0015](../archive/plan-0015-program-stdout-adjustments.md)，终端每行最多 80 列。普通能级表与导出内容相同。
超长记录在终端换行，每个续行以两个空格、竖线和一个空格开头。导出时每个能级保留一条完整记录，便于逐行解析。
可以覆盖已有的能级表。若导出路径与本次读取的任一混合文件或 LSJ 标签文件指向同一文件，程序会拒绝导出并保留原文件。
这一检查也适用于通过状态名选择的输入、符号链接和硬链接。
正常结束时在标准输出末尾写出一行 `Date and Time:`。读取或导出失败时，诊断写入标准错误，程序返回非零退出状态。

## 与上游的兼容性

实现基于上游 GRASP `488e875d` 的 `src/tool/rlevels.f90`，原程序由 Xinghong He 编写，G. Gaigalas 增加 LSJ 标记。
程序从能级表读取各对称性块的根编号和绝对总能量，混合系数矩阵可直接跳过。所有输入的总能量按升序合并，简并能级按输入顺序排列。

`Pos` 是混合文件中的块内根编号。`Energy Total` 以 Hartree 输出。`Levels` 是相对于合并表中最低能级的激发能，
`Splitting` 是相对于前一行的能差，两者沿用上游的换算因子 `2 × 109737.31568508 cm⁻¹/Hartree`。
最低能级的两列都为零，没有构型标签时也可直接读取这两列。

`name.mcdhf.lsj.labels` 与 `name.mix` 配对，`name.ci.lsj.labels` 与 `name.cimix` 配对。标签与混合文件同目录。缺少标签文件时输出能级和量子数。
构型列取 `jj2lsj` 或 `jj2lsj_omp` 所列的第一条构型。在对应混合文件内按 `J`、宇称和块内物理根号 `Pos` 匹配，再核对带符号总能量，容差为 `10⁻⁸` Hartree。
例如块内只保存根 1、3 时，标签 `Pos = 3` 对应第二个已存 ASF，能级表仍输出 3。
为兼容按存储序号写出的旧标签，仅当块内所有根号均大于该块已存 ASF 数量时，才允许用序号匹配。输出的 `Pos` 始终来自混合文件。
某个能级缺少匹配标签时，构型列留空。标签位置字段为 `***` 时，该行没有可用于匹配的序号。

CTest 的 `energy_levels_file_output` 使用 `data/test.mix` 和 `data/test.lsj.lbl` 校验能级表、文件导出和输出分流，
并生成临时 `.mix` 与 `.cimix` 文件检查多文件排序、格式错误、简并标签、文件名和错误诊断。

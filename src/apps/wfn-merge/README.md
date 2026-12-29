# wfn-merge

[Plan 0039](../../../docs/plans/plan-0039-wfn-merge.md) 的串行工具提供单文件选择、多源预检和受保护的正交合并。

## 单文件选择

每次读取一个标准 `RAD--WFN` 文件，按映射顺序写出指定轨道。不同优化产生的同名轨道分别运行一次，使用不同的输出名和报告目录。

在 RelAtom 根目录，用已启用 `GRASP_BUILD_SERIAL_APPS` 的构建目录运行。下例假设当前目录有包含 7s 和 8s 的 `CP3s.wfn`。

~~~fish
cmake --build "$build_dir" --target wfn-merge
"$build_dir/bin/wfn-merge" select \
    --input CP3s.wfn \
    --map '7s=12s,8s=13s' \
    --output CP3s-selected.wfn \
    --report-dir cp3s-selection
~~~

## 输入与保真

四个选项各给一次。映射使用小写规范标签，各项以逗号分隔，内部不加空格。允许恒等映射和重排。目标只能改变主量子数，须满足 $n>\ell$。例如 `7d-=12d-` 保持 $\kappa=2$，`7d=12d` 保持 $\kappa=-3$。缺失源键、重复选择、重复目标、通配符和改变 $\kappa$ 的映射都会失败。

程序按本次构建的轨道数和径向点数上限检查整份输入，包括未选列。网格须从零开始并严格递增。元数据、网格及 P/Q 须有限，短列在有效末点之后须补零。程序不要求识别生产求积网格。

输出沿用[标准格式](../../lib/core/radial_wavefunction_format.f90)。共享网格截到选中列的最大有效末点。发布前重读暂存文件，逐位核对网格前缀、能量参数、原点振幅、有效 P/Q，并核对目标键、顺序和末点。整个过程不插值、不归一化、不正交化、不裁尾、不翻转相位。重标号不赋予轨道新的物理能级含义。

## 多源预检与合并

以下两次调用使用相同的原始输入。假设母集含 1s、2p-，两个来源各有一条独立的 7s，目标 header 顺序为 1s、12s、2p-、14s。

~~~fish
"$build_dir/bin/wfn-merge" inspect \
    --base base.wfn \
    --source CP3s.wfn --map '7s=12s' \
    --source CP4s.wfn --map '7s=14s' \
    --header target_header.toml --report-dir check

"$build_dir/bin/wfn-merge" merge \
    --base base.wfn \
    --source CP3s.wfn --map '7s=12s' \
    --source CP4s.wfn --map '7s=14s' \
    --header target_header.toml --report-dir merged --output merged.wfn
~~~

每个 `--source` 必须紧跟一个 `--map`。只导入明确指定的列，同一文件的同一列即使通过别名也只能取一次。来源内可以重排。母列不可覆盖。已由 `select` 改过标签的文件可以按恒等映射导入。

- `inspect` 在内存副本上做同样的数值检查，仅写报告。省略 `--header` 时，`target_checked=false`，槽位按母集、来源和映射顺序排列。
- `merge` 要求目标 header 精确覆盖母集与新增键的并集。不同 κ 可交错，同一 κ 内须先保留母集原序，再按加入顺序排列新列。新增列不能成为闭壳层。程序核对 header 的电子数、闭壳层和容量，WFN 本身无法证明这些声明、同位素或 CSF 身份。
- 两种模式均要求可逐位重建的默认有限核或点核网格。允许有效长度不同，重叠前缀必须逐位相同。拒绝未知网格和跨网格插值。发布预算仅在重建的 590 点有限核和 220 点点核网格标定。其他可识别的网格长度仅允许诊断，报告中 `budget_calibrated=false`。
- 按同 κ 对受保护母列和已接受列做两遍修正 Gram–Schmidt。投影系数同时更新 P、Q 和原点振幅。先用直接求积得到残差范数，再检查秩和放大量。归一化后固定相位、裁尾并复核正交归一。新列保留原能量参数，不代表新解的本征能。具体预算和合成标定见 [Plan 0039 第 7 节](../../../docs/plans/plan-0039-wfn-merge.md#7-分阶段实施)。

## 发布与失败

输出文件和报告目录均须尚不存在，父目录须已存在。程序拒绝覆盖已有文件、硬链接或符号链接。报告目录包含以下文件。

- `mapping.csv` 按目标顺序记录源键、目标键、从 1 开始的源列和目标槽位、κ、能量、原点振幅、末点和重读结果。单文件选择使用组 1。合并时组 0 表示母集，正整数对应各来源。其余表格以 `processing_index` 标识列。投影中途拒绝时映射表给出原始列的数据。
- `projection.csv` 记录各遍系数、重叠、残差、相对保留量、放大量和裁尾影响。未执行的归一化及裁尾数值留空。
- `overlaps.csv` 记录同 κ 的输入、残余和通过检查的输出 Gram 矩阵下三角。`rank.csv` 的组 −1 是整批，其余为各组。按降序列出用原范数缩放后的 Gram 特征值和加权奇异值。谱序号不代表轨道归属。后两种报告和投影表仅用于预检与合并。
- `summary.json` 最后发布，记录版本、映射、输入和输出 SHA-256、列数、网格长度及检查范围。接收 WFN 时须核对 `status=success`、`publication_allowed=true` 和实际文件摘要。缺少完成记录的目录或孤立 WFN 均视为未完成，重试时使用新路径。

退出码 0 表示所请求操作完成，1 表示暂存、复核或发布失败，2 表示命令行错误，3 表示输入或映射错误，4 表示数值拒绝。数值拒绝保留已完成的检查及失败原因，不发布 WFN。错误写到标准错误流。跨文件发布期间发生中断可能留下部分文件。

所有模式的 `ci_ready=false`。尚未验证实际 CSF 绑定、核模型及完整生产重读路径。不能把部分轨道直接交给完整 CI，也不能复用原混合向量。

## 测试

~~~fish
cmake --build "$build_dir" --target wfn-merge test.wfn_merge_readback test.wfn_merge_production
ctest --test-dir "$build_dir" --output-on-failure -R '^wfn_merge_(select|projection)$'
~~~

[独立字节检查](../../../test/wfn_merge/test_select.py)覆盖恒等、子集、重排、不同来源、非法输入和发布失败。[串行读取夹具](../../../test/wfn_merge/readback.f90)按新旧键分别调用生产读取器，对比读取后的能量、末点、原点振幅与 P/Q。[投影回归](../../../test/wfn_merge/test_projection.py)覆盖两种默认网格、近重复方向扫描、秩亏、来源顺序与文件交接，并用[串行生产探针](../../../test/wfn_merge/production_probe.f90)检查合并后的加载漂移。夹具不启动求解。

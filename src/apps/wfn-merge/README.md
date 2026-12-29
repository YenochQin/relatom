# wfn-merge select

[Plan 0039](../../../docs/plans/plan-0039-wfn-merge.md) 第一阶段提供串行的单文件选择和重标号。每次读取一个标准 `RAD--WFN` 文件，按映射顺序写出指定轨道。不同优化产生的同名轨道分别运行一次，使用不同的输出名和报告目录。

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

## 发布与失败

输出文件和报告目录均须尚不存在，父目录须已存在。程序拒绝覆盖已有文件、硬链接或符号链接。报告目录包含以下文件。

- `mapping.csv` 按目标顺序记录源键、目标键、从 1 开始的源列和目标槽位、κ、能量、原点振幅、末点和重读结果。唯一来源组 1 对应摘要中的输入。
- `summary.json` 最后发布，记录版本、映射、输入和输出 SHA-256、列数、网格长度及检查范围。接收方须核对 `status=success` 和实际文件摘要。缺少完成记录的目录或孤立 WFN 均视为未完成，重试时使用新路径。

退出码 0 表示所选列已发布，1 表示暂存、复核或发布失败，2 表示命令行错误，3 表示输入或映射错误。错误写到标准错误流。跨文件发布期间发生中断可能留下部分文件。

本阶段没有 `inspect` 和 `merge`。输出未核对 CSF 或核模型，无正交性保证，`ci_ready=false`。不能把部分轨道直接交给完整 CI，也不能复用原混合向量。

## 测试

~~~fish
cmake --build "$build_dir" --target wfn-merge test.wfn_merge_readback
ctest --test-dir "$build_dir" --output-on-failure -R '^wfn_merge_select$'
~~~

[独立字节检查](../../../test/wfn_merge/test_select.py)覆盖恒等、子集、重排、不同来源、非法输入和发布失败。[串行读取夹具](../../../test/wfn_merge/readback.f90)按新旧键分别调用生产读取器，对比读取后的能量、末点、原点振幅与 P/Q。夹具不启动求解。

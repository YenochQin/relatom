# wfn-estimator 的 header.toml 输入与 TF 初猜保护

普通串行 `wfn-estimator` 通过 RelAtom 的 [Rust 描述符库](design-0001-native-csf-descriptors.md)
读取 RelAtom CSF header TOML。初次实现及 TF 初猜保护的来由见
[故障与迁移记录](../reviews/evidence-0008-rwfnestimate-nan-diagnosis.md)。

## 使用方式

在包含 `nucleus.nml` 的计算目录中运行；以下可执行文件路径按安装位置调整：

```fish
# 在 Name of state 提示处输入状态名，读取 name_header.toml
wfn-estimator

# 显式指定 RelAtom CSF 导出的 header
wfn-estimator --header "configuration_header.toml"

wfn-estimator --help
```

`--header` 只能指定一次，文件路径支持空格和 Unicode。通过交互菜单选择初猜方式，
可读取旧波函数或生成 Thomas–Fermi、屏蔽氢样、自定义 Z 初猜，正交化后写入 `name.initial.wfn`。
从文件导入轨道时，文件名留空将读取该状态已有的 `name.wfn`。启动时须输入状态名。
终端和可选摘要记录实际输入及正交化后的轨道来源和径向参数。[输出字段](../../src/apps/wfn-estimator/README.md)

## Header 契约

必须有 `[header_info]` 中的五个 `header_lines` 字符串及整数 `electron_count`。
例如中性 Ni 的一个最小高角动量轨道表：

```toml
[header_info]
header_lines = [
    "Core subshells:",
    "  1s   2s   2p-  2p   3s   3p-  3p",
    "Peel subshells:",
    "  3d-  3d   4s   6h-  6h   7i-  7i",
    "CSF(s):",
]
electron_count = 28
```

`electron_count` 是 **core + peel 的总电子数**。上例 core 有 18 个电子，
不能把 peel 的 10 个电子作为总数。程序直接用这个总数设置 `NELEC`，供 TF 势使用。
core/peel 轨道顺序保持不变，`SCREENPAR` 继续根据原来的 core 定义计算氢样屏蔽参数。

要求和错误处理：

- 标签行分别为 `Core subshells:`、`Peel subshells:`、`CSF(s):`。
  轨道行可以很长，不按旧文本解析器的定长字符缓冲截断。
- 轨道标签使用 `spdfghiklmn`，最高支持 `l=10`（例如 `11n-`、`11n`）。主量子数必须大于轨道角动量，`s-` 无效。
  core/peel 内部及两者之间不得出现重复的 `(n, kappa)`。
- 空 core、空 peel 都允许，但整个轨道表不能空；轨道总数不得超过配置中的 `NNNW`。
- 电子数必须是正整数、可表示为 suite 整数，并满足
  `core 的满占据电子数 <= electron_count <= 全部列出轨道的容量之和`。
- 缺少字段、类型错误、重复 TOML key、非法轨道及容量越界均以非零状态退出。
  对旧 header 缺少电子数的情况明确提示用新版 RelAtom CSF 重新生成，不从元素名、文件名或
  block 数量推测电子数。

这是原生 TOML 解析，支持注释、多行数组、字符串转义、字面字符串、inline table
等合法语法。`block_info` 和 `conversion_stats` 不参与径向初猜；不扫描 CSF 数据行。
输入入口见 [wfn_estimator_input.f90](../../src/apps/wfn-estimator/wfn_estimator_input.f90)。

## 描述符和 header 的哈希关联

读取 header 不修改文件字节，不重排字段，也不追加电子数，因而不会破坏 RelAtom CSF
描述符记录的 `source_header_sha256`。

该程序只消费 header，未打开描述符 Parquet，所以不会自行检查“这个 header 是否属于
某个给定的描述符”。需要配对验证的流程继续使用 RelAtom CSF 的描述符校验/恢复接口。
若旧 header 缺少 `electron_count`，应使用支持总电子数元数据的 RelAtom CSF 重新导出匹配的
header 和描述符；手工追加字段会改变原始文件的哈希。

## 构建与依赖

按 [RelAtom 构建策略](design-0002-fortran-build-profiles.md) 选择编译器。普通初猜程序属于串行目标。

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC $FC
set build_dir ../temp/tests/suite-rwfn-header-release
cmake -S . -B "$build_dir" \
    -DCMAKE_Fortran_COMPILER="$FC" \
    -DGRASP_BUILD_SERIAL_APPS=ON \
    -DGRASP_FORTRAN_PROFILE=f2018-release \
    -DCMAKE_BUILD_TYPE=Release
cmake --build "$build_dir" --parallel 4
ctest --test-dir "$build_dir" -R wfn-estimator --output-on-failure
```

`wfn-estimator` 通过 `libcore` 链接现有的 `libcsf_descriptor.a`，复用 Rust 的 TOML
解析。只读 header 的 C 接口把有序的 `(n, kappa)`、core 轨道数和总电子数返回给 Fortran。
构建使用 suite 已锁定的 Cargo 依赖，运行时只需提供 header 和初猜所需的常规输入文件。

## 维护测试

- `wfn-estimator_Ni_high_l`、`wfn-estimator_Zn_high_l`：默认有限核网格上，各生成
  `n<=10, l<=6` 的 88 个 TF 轨道；检查有限性、正束缚能、归一化和首次 h/i 无节点。
- `wfn-estimator_header_input` 比较默认与显式 header 路径下的 TF、氢样和自定义 Z 输出；
  覆盖空 core、纯 core、长轨道行、长路径、Unicode 和空格、TOML 语法及输入错误。
  测试也检查 header 哈希，并验证损坏的配套 Parquet 不影响初猜。
- 测试核数据为静态、零自旋的 Ni-58 和 Zn-64，保存于
  [fixtures](../../test/rwfnestimate/fixtures)。它们由上游 `rnucleus` 默认有限核参数生成，
  不需要在 suite 之外安装预处理程序才能运行回归测试。

这些检查覆盖输入契约和初猜数值有效性。Ni/Zn 的实际 MCDHF 活性空间优化、网格收敛和
最终能级精度不由本次测试证明。

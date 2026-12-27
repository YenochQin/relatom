# 自旋角系数二进制解析与 rangular 回归对比

[spin_angular_compare.py](../../scripts/spin_angular_compare.py) 只读 [ANG-CSFS](design-0034-cache-restart-mcp-names.md#ang-csfs)。
使用共享 Python 环境与 NumPy。检查器不运行原子计算。旧通道、旧索引分片及堆序文件不再参与解析或自动选择。
历史测量应使用对应提交的独立工具重放。

排序前配对循环记录由独立检查器 [verify_angular_records.py](../../scripts/verify_angular_records.py) 处理，
见 [排序前记录说明](design-0037-angular-presort-record-check.md)。

## 使用

下列命令从本仓库根目录执行。`reference` 和 `candidate` 是分别保存原版和修改版输出的目录，
各自保留串行 `S.spin-angular` 或同一批次的 `mpi_RRR.spin-angular`。
归档时保留生成自旋角系数的 CSF 输入和行序信息。

```fish
# 完整解析、检查结构，并统计各 T / V(k) 通道。
../relatom-workflows/.venv/bin/python scripts/spin_angular_compare.py inspect /path/to/reference

# 默认零容差，逐项比较每个 CSF 对的角系数贡献。
../relatom-workflows/.venv/bin/python scripts/spin_angular_compare.py compare \
  /path/to/reference /path/to/candidate --json /path/to/comparison.json

# 明确允许浮点差异；这里的阈值只是命令示例，不是物理精度验收标准。
../relatom-workflows/.venv/bin/python scripts/spin_angular_compare.py compare \
  /path/to/reference /path/to/candidate --atol 1e-12 --rtol 1e-10

# 导出 V(k=1) 的前 20 项为 JSON Lines，显示 block、CSF 对、轨道索引和数值。
../relatom-workflows/.venv/bin/python scripts/spin_angular_compare.py dump \
  /path/to/reference --unit 33 --limit 20

# 显式指定串行主文件（同目录有多个状态时必须显式指定）。
../relatom-workflows/.venv/bin/python scripts/spin_angular_compare.py inspect state.spin-angular

# 分散的 MPI 分片按全局 rank 给出路径映射。
../relatom-workflows/.venv/bin/python scripts/spin_angular_compare.py compare \
  --rank-map reference-ranks.json /path/to/reference \
  --candidate-rank-map candidate-ranks.json /path/to/candidate

# 按生成端原始顺序导出贡献记录与结构、通道标记（JSON Lines，系数用 16 位十六进制位模式）。
../relatom-workflows/.venv/bin/python scripts/spin_angular_compare.py export \
  state.spin-angular --records-only --start 1000 --limit 500
```

`reference` 和 `candidate` 可指定串行文件、单状态目录、完整 MPI 分片目录，
或包含全局 rank 到路径映射的 JSON 文件；也可以使用 `--rank-map`、`--candidate-rank-map`
单独指定映射。同目录同时存在多种布局或存在多个新状态主文件时拒绝自动选择。
`export` 先输出 `block`（含稀疏列末端和行号，保留空分区及无贡献对角）和 `channel`
（保留空通道）标记，再输出 `record` 行；每条记录包含 rank、block、channel、label、
全局 CSF 列与行、本地位置、组内序号及系数原始 64 位十六进制位模式。`--start` 和
`--limit` 对筛选后的贡献记录编号生效，并在输出限制后继续校验剩余输入。

`dump` 支持 `--block`、`--label`；`--limit 0` 导出全部匹配项。
预览达到输出数量限制后仍检查所选通道的剩余记录；其他通道须用 `inspect` 检查。
原始系数导出保留重复贡献，不做合并。所有索引采用 Fortran 的 **1 起始**编号，CSF 编号在各 block 内独立。

退出码：`0` 表示有效/比较通过，`1` 表示结构或数值不同，`2` 表示输入、格式或命令错误。
`compare` 和 `inspect` 在标准输出给出 JSON；`--json` 独占创建报告，目标已存在时返回 2 并保留原文件。
`--max-diffs 20` 控制报告中的差异示例数量，不截断扫描和差异计数。

比较前核对内嵌的 V3 Parquet SHA-256。不同 rank 数可以比较全局贡献。
带目录格式记录轨道标签基数。串行通道默认按源码值 215 解码；
两侧必须使用相同的标签基数，改过该常量时显式传入 `--keyorb`。

## 比较语义

1. 比较电子数、轨道数、core、block 数量/标识/CSF 数量、KMAX、DIAG、ICCUT、LFORDR 等已存元数据。
   同时核对各块截断。
2. 解析各块稀疏结构中的列界和行号，将每个局部存储位置还原成 `(column CSF, row CSF)`。
   比较完整稀疏结构，包括没有显式角系数的对角元素。
3. 按 `(通道, block, 积分 LABEL, CSF 对)` 对齐贡献，作为全局物理身份比较。同一对有多个贡献时，默认按值排序后逐项比较，
   保留贡献数量。输出排序和 MPI 进程数变化不会单独造成数值差异。
   报告中的 `physical_status`、`status`、`differences` 和 `channels` 给出这一结果。
   另以 `order_status` 和 `order` 单独报告逐分片原始顺序：按 rank 对每个分片的
   `(block, channel, label, global column, global row, local position, group ordinal, coefficient bits)`
   序列逐项比较，列出每个分片的比较数和差异。rank 布局不同时 `order.status` 为 `not_comparable`。
   两个结果互不替代；任一为 `different` 时 CLI 返回 1。
4. 判据为 `abs(reference-candidate) <= atol + rtol * max(abs(reference), abs(candidate))`。
   默认 `atol=rtol=0` 是数值完全一致；`+0/-0` 相等，不要求二进制字节一致。
   缺失项、额外项和结构差异均算不通过，即使缺失项的数值为零。
5. 若修改后的算法主动合并了同一 CSF 对/积分的多个贡献，可以加 `--sum-duplicates`。
   此模式按值排序后以 float64 求和，再比较每对总系数；报告仍给出原始贡献数量。
   这是不同的验收语义，不能证明每个原始贡献未变，也不能保证后续浮点装配逐位相同。

报告逐通道统计贡献数、匹配数、缺失数、超差数、最大绝对和相对误差；
差异示例定位到 block、T/V(k)、LABEL、轨道索引和两个 CSF 编号。
最大误差覆盖所有匹配项，不仅覆盖超差项；缺失项没有可定义的数值误差。
极端输入的绝对差超出 float64 表示范围时使用字符串输出，避免 JSON 的非法 Infinity。
结构差异与贡献差异分别计数，所以总差异数不等于不同 CSF 对的数量。

## 格式及边界

[分窗解码器](../../scripts/angular_window_data.py)逐窗核对字典槽、行号、目录和物理段，按规范组号还原贡献序列。
离线比较仍可读取历史全局 CSC 基线。生产 MCDHF 和 LBL 仅接受分窗文件。
比较器会在内存中重建分组，适用于能容纳整套数据的小规模回归。

- [文件布局](design-0034-cache-restart-mcp-names.md#ang-csfs)使用固定小端和 184 B 文件头。先读块表，再按偏移读取稀疏结构、段和后置目录。
- 标签、基组 SHA-256、块分区、代次、段长及对齐填充必须符合契约。每组内位置非递减，重复位置保留原始次序。
- 输入须覆盖所有 ranks 和通道。按结构头指定的多极阶数与进程数读取当前通道或分片。
  混放串行与 MPI 文件、缺 rank/文件、截断、尾随数据、计数不符、
  非法索引、重复稀疏位置、缺对角元素、无序积分标签和 NaN/Inf 都会拒绝。
- 保留标准的 MPI 循环列分配、每列对角项位于末尾的格式约定。
  不解析 `tmp.*` 未排序数据、RCI 其他角系数文件、REAL*16 或混合宽度 INTEGER。

## 性能与验证

当前解析器把每个分片的稀疏结构、目录、位置与系数读入 NumPy 数组。峰值内存随全套分片的有效载荷增加。
以下为旧工具的历史验收数据，不能用于估算现行读取器的资源需求。

2026-11-10 的软件验证：

- [回归测试](../../test/test_mcp_compare.py) 覆盖多 block、空通道/空 rank、
  串行与 2/4-rank 等价、8 种端序/记录标记/整数宽度组合、子记录、重排、重复贡献、
  容差、缺失/损坏数据和 CLI；GNU Fortran 实际生成的文件也通过读回。
  2026-12-17 增加 5 项：显式主文件与多状态拒绝、新旧格式同记录比较、逐片原序与全局物理分别报告、
  有序记录导出（空通道、空 rank、重复项、带符号零、区间）、分散 rank 路径映射。
- 本地已有 88 套 Zn I 输出全部解析通过，共读取 1,941 项贡献。
  仓库保存的一对 reference/candidate 小样本比较通过，但该样本的显式角系数通道为空，
  仅作为头部、结构和文件完整性检查证据。
- 合成性能测试：每侧 3,377,250 项系数，合计 117,091,056 字节输入；
  候选侧反转系数顺序。完整解析与比较约 1.07 s，含进程启动约 1.15 s，峰值 RSS 407 MiB。
  本机单次、缓存数据测量，不能推断服务器冷盘、超大实际模型或不同标签分布的性能。

测试入口：

```fish
../relatom-workflows/.venv/bin/python test/test_mcp_compare.py
# CMake 重新配置后可运行；缺 NumPy 时此可选工具测试标记为 skipped。
ctest --test-dir build -R '^mcp_compare$' --output-on-failure
```

这些证据验证解析和对比工具，不代表修改后的 `rangular` 已完成验收。
实际回归仍需用相同的 CSF/轨道顺序和交互设置分别运行原版与候选程序，再比较其完整输出。
自旋角系数一致说明所检查的角系数与稀疏结构一致，不建立完整 SCF/RCI 结果、活性空间收敛或物理精度。

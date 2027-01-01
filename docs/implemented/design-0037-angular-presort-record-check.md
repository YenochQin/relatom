# 排序前角系数发射记录与独立检查器

2026-12-17 · Plan 0023-1 阶段 A（A4/A5）。依据 RelAtom `1e87f38` 及当前工作树。
本实现只增加显式诊断选项和独立 Python 工具，不改变默认生成、排序、最终文件格式或求解路径。

## 生成端记录

[诊断参数](../../src/diagnostics/apps/spin-angular/common/angular_reports.f90)单独保存记录路径。
[块头](../../src/diagnostics/apps/spin-angular/common/angular_block_profile.f90)在分配和可选的父层导入后写出。
[配对操作](../../src/diagnostics/apps/spin-angular/common/angular_pair_operations.f90)在规范化标签前记录每条贡献。
正式程序和诊断程序共用[常规列遍历](../../src/apps/spin-angular/common/angular_generation.f90)及
[串行缓存回放](../../src/apps/spin-angular/serial/angular_pair_cache.f90)。

串行诊断程序 [spin-angular_diag](../../src/diagnostics/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90) 和
[spin-angular_mpi_diag](../../src/diagnostics/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90) 支持

```toml
conf = "case"
mpi_tmp = "mpi_tmp"
[spin-angular]
csf_descriptors = "case_desc.parquet"
header = "case_header.toml"
```

在计算目录把上述配置保存为 `relatom.toml`，按布局选择独立工具。

```fish
"$RELATOM_BIN_DIR/diagnostics/spin-angular_diag" --presort-records NEW_FILE.csv
mpiexec -n 2 "$RELATOM_BIN_DIR/diagnostics/spin-angular_mpi_diag" --presort-records /abs/dir/records.csv
```

MPI 版本沿用 `--timings` 的命名方式：文件名以 `.csv` 结尾时去掉后缀，再为每个 rank
追加 `.rankRRR.csv`；相对路径由各 rank 的当前工作目录解析。串行版本写出给定文件名。
记录文件必须不存在（`status="new"`），与输入、头、计时、复用统计及保留角系数输出名冲突时拒绝执行。
同一次复用运行的前后调用应使用不同的记录文件名；程序不会覆盖已有记录。

[角系数发射记录模块](../../src/diagnostics/apps/spin-angular/common/angular_record_trace.f90) 在配对循环中、
系数已通过阈值和直接单极筛选之后、标签排序与暂存之前，直接写出原始字段。文件为 UTF-8/ASCII
CSV 文本，首行固定为 `# angular-presort-records v1`，随后为列名：

```text
block,column_csf,row_csf,channel,orbital_a,orbital_b,orbital_c,orbital_d,multipole_rank,intra_pair_ordinal,coefficient_bits
```

每个块开始前写一行元数据注释：

```text
# block=1 csf_count=5 rank=0 rank_count=2 orbital_count=7 orbital_radix=215 retained_columns=0 initial_position=0
```

- `block`、`column_csf`、`row_csf` 分别为块号、块内全局 CSF 列和行；`column_csf` 按 rank 循环分配。
- `channel` 为 31（T）或 `32+k`（V(k)）；`multipole_rank` 对 T 为 0，对 V 为 k。
- T 记录原始单电子核返回的 `orbital_a,orbital_b`，`orbital_c=orbital_d=0`；闭核贡献与普通 V 项一样
  记录二电子核返回的原始 `orbital_a,orbital_b,orbital_c,orbital_d,multipole_rank`，包括闭壳层项。
- `intra_pair_ordinal` 在同一 `(block, column_csf, row_csf)` 对内从 1 递增，按发射顺序编号，
  用于区分同标签、同位置的重复贡献。
- `coefficient_bits` 是该 binary64 系数的 16 位十六进制原始位模式（Fortran `Z16.16` 大写输出，
  检查器接受大小写并统一输出小写），因此区分 `+0.0` 与 `-0.0`。
- 复用旧 LBL 列时只有打包标签，历史回放路径把标签解码成规范轨道组合后记录；原生相邻层复用只由
  配对循环生成新增列，元数据中的 `retained_columns` 与 `initial_position` 描述父层保留的本地列前缀
  和起始稀疏位置。父层保留的已排序记录不在新层配对循环中，不写入该记录文件。
- 串行 CSF 对缓存命中路径沿用配对循环，缓存恢复的原始轨道组合和系数同样被记录。

记录只在显式选项下打开；默认不分配记录单元，也不改变计算或排序结果。

## 独立检查器

[verify_angular_records.py](../../scripts/verify_angular_records.py) 对照发射记录和 ANG-CSFS 文件。

```fish
../relatom-workflows/.venv/bin/python scripts/verify_angular_records.py \
    DATASET RECORDS [RECORDS ...] [--full-records FULL ...] [--keyorb 215] [--max-differences 20] [--json REPORT.json]
```

`DATASET` 可指定串行 `.spin-angular` 文件、MPI 分片根目录或 JSON 全局 rank 路径映射；`RECORDS` 可为记录 CSV 文件或包含多个 rank CSV 的目录。
检查器独立执行以下步骤，不调用生产者的标签编码、位置恢复或组遍历实现：

1. 用元数据和 `--keyorb` 检查每个 rank/块/轨道数和 CSF 数，并对每条记录重建规范标签：
   T 用 `min(a,b)×radix+max(a,b)` 并拒绝相等轨道或对角 T；V 先排序 `(a,c)`、`(b,d)` 两密度对再打包，
   拒绝直接单极、字段不一致、越界轨道、非有限系数和超 int32 标签。
2. 验证配对按本地列和行升序连续发射、对内序号从 1 连续；按列遍历并为每列对角和每个有记录的非对角对
   分配稀疏位置。检查旧文件稀疏结构：无贡献对角也必须存在，逐位置核对列与行，复用时核对保留列末端与起始位置。
3. 独立解码旧文件每个 rank/块的有序记录，以完整 `(channel,label,column,row,position,coefficient_bits)`
   多重集比较内容，另外按 `(channel,label,column,row,position)` 比较重复键的发射顺序与位模式。
   报告 `content_status`、`order_status` 与 `status`，没有用求和、容差或浮点相等掩盖差异。
4. 统计排序前 `(rank,block,channel,label,position)` 的重复次数和 `intra_pair_ordinal` 发射顺序，
   输出 `duplicates.key_count`、`record_count`、`max_multiplicity` 及每项明细。
   对原生复用，使用 `--full-records` 传入**同一目标层、同一 rank 布局**独立全算的排序前 CSV。
   检查器核对块元数据和全算稀疏位置，用全算记录补齐保留前缀，新增列仍用本次发射记录。
   两套 CSV 应来自相同描述符和设置，CSV 本身不含基组摘要。
   若缺少全算记录且存在保留列，`coverage=generated_only`，`retained_prefix_status=unverified`，
   即使新增列一致也只返回 `status=incomplete`。重复键统计只覆盖实际核对的记录。
   发射顺序检查仅针对同一重复键，整组存储顺序另用比较器核对。

退出码 `0` 表示内容与顺序都一致，`1` 表示发现差异或覆盖不完整（差异条目最多保留 `--max-differences` 个），
`2` 表示记录或输入错误，或报告文件已存在。比较示例包括：重复键中含 `+0.0`/`-0.0` 和正负有限值时，
交换两项只报告 `order_status=different` 且 `order` 差异为 `reordered`；丢项、合并为一项、
改变为另一有限值、改变 `+0`/`-0` 位、或把贡献挪到另一合法稀疏位置均报告内容缺失/额外项。
记录文件格式错误（顺序、序号、元数据、非有限系数、直接单极、位置/列归属冲突）由异常拒绝。

旧文件解码复用现有独立 Python 解析器 [spin_angular_compare.py](../../scripts/spin_angular_compare.py)；
本次同时修复其 `IndexedShard` 有序导出/顺序比较引用不存在的 `shard.kmax` 的错误，改用数据集的 `kmax`。

## 验证与边界

- [test_angular_record_check.py](../../test/test_angular_record_check.py) 使用合成 ANG-CSFS 夹具验证重复键统计、
  `+0/-0` 位区别、换序、丢项、合并、改值、移动位置和坏记录拒绝。
- [test_presort_records.py](../../test/rangular/test_presort_records.py) 用真实生成器核对全相互作用 T/V 与
  闭壳层贡献、串行 CSF 对缓存复用、一阶/零阶截断以及 MPI 1/2/4 rank（含空分区）。
- [test_presort_lbl.py](../../test/rangular/test_presort_lbl.py) 用 `rcsfs csfs-split` 夹具核对串行/MPI
  旧 LBL 列回放与 MPI 原生相邻层复用；没有 `RCSFS_TEST_CLI` 时该 CTest 跳过（返回 77）。
- 本地 GNU 16.2.1 Release 构建中 `angular_record_check`、`spin-angular_presort_records` 和
  `spin-angular_presort_lbl` 均通过；直接调用检查器验证了索引分片的原序导出。检查器当前把全部分片
  的记录载入 Python 对象后比较，内存随记录数增长；大数据按区间流式导出仍使用比较器的 `export`
  选项，没有把该检查器作为生产热路径。

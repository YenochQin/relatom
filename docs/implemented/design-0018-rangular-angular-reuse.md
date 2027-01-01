# rangular 保守角向系数复用

日期：2026-11-14。基于 `3f82922d2caa4de061c7f62c1b604770d0092847` 的工作树实现。
范围：普通串行 `rangular` 的 V3 描述符计算链，默认关闭。
MPI 不启用此缓存。rangular OpenMP 已移除。实现入口为
[rangular_reuse.f90](../../src/apps/spin-angular/serial/rangular_reuse.f90)，
接入点为 [compute_mcp_angular_coefficients.f90](../../src/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90)。

## 使用

在计算目录的 `relatom.toml` 中指定串行配对缓存额度。

```toml
conf = "name"
mpi_tmp = "mpi_tmp"
[spin-angular]
csf_descriptors = "name_desc.parquet"
header = "name_header.toml"
reuse_cache_mib = 64
```

按状态名运行时可省略两个文件路径。`reuse_cache_mib` 接受 0–4096，默认 0。正值启用块内复用，MPI 程序不接受此项。正式和诊断入口任选其一，统计与计时文件必须尚不存在。

```fish
"$RELATOM_BIN_DIR/spin-angular"
"$RELATOM_BIN_DIR/diagnostics/spin-angular_diag" --reuse-stats reuse.csv --timings timings.csv
```

## 精确等价条件

缓存按 CSF 对建立。V3 输入安装占据、子壳层量子码和累计耦合码后才进入缓存。

1. 按轨道表原顺序构造 bra/ket 的非空轨道并集，仅去掉两侧同时为空的轨道。
   每个位置保存 κ、双方占据数，以及双方完整子壳层状态 `(v,w,2J+1)`。
   同一并集位置在双方是否占据，明确保留共同轨道身份。
2. 包含对角/非对角标志，并严格比较双方的完整角量子码，包括最终 J 及宇称。
   不交换 bra/ket，不按 κ 排序，不重新耦合，不尝试推断相位。
3. 主量子数 n 不进入键。查询使用哈希加开放寻址，但哈希相等并不足以复用：
   必须逐项比较完整轨道键和原始耦合数组。耦合哈希也只用于索引。
4. 未命中调用原 `ONESCALAR` / `RKCO_GG(...,CORD,0,1)`，保存未经自旋角系数后处理的
   T、V 系数序列及抽象轨道编号；命中只恢复浮点值并映射回当前真实轨道编号。
   保持原贡献顺序和重复项，不对系数求和或重新计算浮点运算。
5. 调试输出启用、分配失败、预算不足，或内核返回无法映射的轨道时回退原计算。
   不补全输入中缺失的 CSF，不把同族 CSF 合并为一个混合系数。

现有自旋角系数截断、F0 排除、轨道标签规范化、稀疏结构、排序与写出流程保持原样。
因此输出仍是普通展开的 `mcp.*`，大小不会因为缓存而变小；下游求解器无需修改。
遍历仍访问所有原有 CSF 对。

## 内存与统计

每个对称性块重新建立缓存，处理完立即释放。缓存用固定容量的桶、条目、键和
系数数组；没有逐对动态分配。填满任一数组后停止插入，已存条目仍可命中，未命中
继续调用原内核；不驱逐旧条目，也不把全部 CSF 对索引放入内存。

`reuse.csv` 每块记录：

| 字段 | 含义 |
| --- | --- |
| `pairs` | 实际访问的 CSF 对数，已应用原 DIAG/LFORDR 筛选 |
| `hits` / `misses` | 查询成功 / 需要原内核计算的次数；无系数结果也可以缓存 |
| `bypasses` | 缓存不可用、直接使用原内核的次数 |
| `not_stored` | 未命中后因容量或映射限制未保存的次数 |
| `entries` | 已保存的精确键数量，不是整个块的不同键总数 |
| `probes` | 查询检查过的非空哈希桶数量 |
| `cache_reserved_bytes` | 本块为缓存数组实际分配的存储字节数 |
| `cache_used_bytes` | 桶和耦合哈希，加已使用条目/键/系数的字节数 |
| `cache_limit_bytes` | 用户指定预算 |

复用率定义为 `sum(hits)/sum(pairs)`，不能把条目数直接当成整个计算的唯一模式数。
预算包含每个 CSF 的耦合哈希和桶，但不包含原有 CSF/自旋角系数数组、Fortran 分配器开销、
固定大小局部工作数组或运行库。它是缓存数组预算，不是整个进程的内存上限。

[现有对照程序](../../scripts/compare_rangular_versions.py) 新增
`--candidate-reuse-cache-mib`；每次候选运行保存并校验 `reuse.csv`，汇总到 JSON。
`--reference-timings` 允许支持计时参数的 suite 基准同时记录阶段时间。
Linux/macOS 使用针对当前子进程的 `wait4.ru_maxrss` 测量进程峰值 RSS，统一为字节，
不使用累计的子进程最大值；其他平台报告 unavailable。总墙钟包含最多约 10 ms 的
退出轮询延迟，小于此量级的样本不能用于判断加速。

## 对照与适用边界

```fish
../relatom-workflows/.venv/bin/python scripts/compare_rangular_versions.py \
  --reference /path/to/baseline/diagnostics/spin-angular_diag --candidate /path/to/candidate/diagnostics/spin-angular_diag \
  --csf /path/to/rcsf.inp --descriptors /path/to/name_desc.parquet \
  --header /path/to/name_header.toml \
  --verifier /path/to/csf_descriptor_verify \
  --candidate-reuse-cache-mib 64 --reference-timings --candidate-timings \
  --repeat 3 --output ../temp/tests/angular-reuse-comparison
```

默认零容差，另外检查文件是否字节一致。为隔离复用开关，也可把 reference 和
candidate 指向同一个二进制。对照脚本用 `--csf` 和 verifier 核对原始基组，计算程序读取 V3 文件对。

[专项回归](../../test/rangular/test_reuse.py) 覆盖同 κ 不同轨道、共享轨道/无共享轨道、
不同耦合链与子壳层项、交错轨道顺序、不完整轨道族、相同 J/宇称的相邻块、
一阶相互作用、缓存耗尽、非法参数和已有文件保护。CTest 名为 `spin-angular_reuse`。

收益取决于允许保持顺序的精确等价模式数量、遍历顺序、缓存容量及原内核耗时。
没有径向同族结构时，哈希查询会增加开销，填满缓存也可能错过后来出现的可复用族。
此版本保留显式开关，不能据“可无损复用”推断任意 CSF 数据都会加速。
性能实测与证据见[本轮报告](../reviews/evidence-0009-rangular-reuse-benchmark.md)。

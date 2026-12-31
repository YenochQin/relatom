# spin-angular / spin-angular_mpi

在计算目录准备 `name_desc.parquet` 和配套的 `name_header.toml`。
两版都先询问状态名，第二个问题的含义随版本变化。

分区确定后，`[Input]` 列出基组及相互作用设置。`[Spin-angular coefficients]` 逐块显示
块号、J/宇称、CSF 数、适用的变分截断、非零位置密度和单、双电子系数计数。
`Sorted groups` 为写入的 T 和 V 积分组数，包含保留的父层组。MPI 取各分片之和，
同一积分标签在不同分片可以分别计数。LBL 中的系数生成计数仍只计新增贡献。

`[Output]` 列角数据、日志和本次生成的摘要、计时、排序前记录或复用统计。
`<scratch>` 表示该 rank 的临时根目录，`<rank>` 表示至少三位的进程号。
角分片直接写在临时根目录下，相对路径的 MPI 计时与排序前记录写在编号子目录。

## 串行

```fish
"$RELATOM_BIN_DIR/spin-angular"
```

完整相互作用在 `Full interaction? (y/n)` 处回答 `y`。
若要限制相互作用，回答 `n` 后按对称性块设置截断。
输出 `name.spin-angular`，供 [`mcdhf`](mcdhf.md) 读取。同目录可保存多个状态。

## MPI

先[设置 MPI 工作目录](workflow.md#mpi-工作目录)，再用计划运行 MCDHF 的进程数启动。

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/spin-angular_mpi"
```

在 `Use zero-first partition from descriptor header? (y/n)` 处回答 `n` 计算完整相互作用。
回答 `y` 会使用头文件中的 `[block_info].zero_order_counts`，每个块的零阶 CSF 数须为正且不超过该块的 CSF 数。
全相互作用时首次生成对复用问题回答 `n`。各 rank 在临时根目录生成 `mpi_RRR.spin-angular`。接着以相同状态、基组、进程数和
rank 目录布局运行 [`mcdhf_mpi`](mcdhf.md)。

两版均写 `name.spin-angular.log`。可用 `--csf-descriptors FILE` 与 `--header FILE.toml`
指定输入路径，MPI 版相对路径基于永久 I/O 目录。用 `--help` 查看计时和跨基组复用选项。
[ANG-CSFS 串行文件和 MPI 分片格式](../docs/implemented/design-0034-cache-restart-mcp-names.md)

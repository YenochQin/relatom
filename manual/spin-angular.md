# spin-angular / spin-angular_mpi

在计算目录准备 `name_desc.parquet` 和配套的 `name_header.toml`。
两版均从[单层配置](config.md)读取 `conf` 和 `[spin-angular]`。
配置文件缺失或无效时直接报错，正式版和诊断版都不读取标准输入。
标准输出的 `[configurations]` 列出配置文件名、`conf`、相互作用分区和适用的 MPI 复用选择。
显式选择 `-c FILE` 时，文件路径可包含空格。使用 `--check-config [FILE]` 可单独检查配置。

`[Spin-angular coefficients]` 逐块显示
块号、J/宇称、CSF 数、适用的变分截断、非零位置密度和单、双电子系数计数。
`Sorted groups` 为写入的 T 和 V 积分组数，包含保留的父层组。MPI 取各分片之和，
同一积分标签在不同分片可以分别计数。LBL 中的系数生成计数仍只计新增贡献。

`[Output]` 列角数据和本次生成的摘要、计时、排序前记录或复用统计。
`<scratch>` 表示该 rank 的临时根目录，`<rank>` 表示至少三位的进程号。
角分片直接写在临时根目录下，相对路径的 MPI 计时与排序前记录写在编号子目录。

## 串行

```fish
"$RELATOM_BIN_DIR/spin-angular"
```

默认使用完整相互作用。设置 `zero_first = true` 可从绑定的头文件读取逐块截断。
输出 `name.spin-angular`，供 [`mcdhf`](mcdhf.md) 读取。同目录可保存多个状态。

## MPI

先[设置 MPI 工作目录](workflow.md#mpi-工作目录)，再用计划运行 MCDHF 的进程数启动。

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/spin-angular_mpi"
```

设置 `zero_first = true` 时，头文件中的 `[block_info].zero_order_counts` 每项须为正且不超过对应块的 CSF 数。
全相互作用首层设 `reuse = false`，后续相邻层可开启复用。各 rank 在临时根目录生成 `mpi_RRR.spin-angular`。接着以相同状态、基组、进程数和
rank 目录布局运行 [`mcdhf_mpi`](mcdhf.md)。

可用 配置项 `csf_descriptors` 与 `header`
指定输入路径，MPI 版相对路径基于永久 I/O 目录。串行 `reuse_cache_mib` 控制块内配对缓存，默认关闭。
计时、排序前记录、内存报告和缓存统计使用[独立诊断程序](../src/apps/spin-angular/README.md#正式运行与诊断)。
[ANG-CSFS 串行文件和 MPI 分片格式](../docs/implemented/design-0034-cache-restart-mcp-names.md)

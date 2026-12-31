# 角系数生成、读取与迁移清单

> **现行接口**　计算参数从 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他单层配置。额外跟踪、计时和回放由[独立诊断程序](../../src/diagnostics/README.md)执行。下文涉及旧入口的说明保留对应版本的实现背景。

2026-12-17 · Plan 0023-1 阶段 A 清点，依据 RelAtom `1e87f38` 及当日工作树。
下文记录迁移前的文件名、路径发现、权限、暂存与恢复行为，供历史对照。
后续迁移见[Plan 0036](../archive/plan-0036-shared-binary-stream-writer.md)。现行生成器和 MCDHF 读取器遵循 [ANG-CSFS 布局](design-0034-cache-restart-mcp-names.md#ang-csfs)。

## 生成端

| 入口 | 文件名、路径与发现 | 权限、暂存与失败恢复 |
| --- | --- | --- |
| 串行 [`spin-angular`](../../src/apps/spin-angular/serial/rangular_main.f90) | 状态名最长 127 字符（`calculation_state_files`）。在启动目录读写 `<state>_desc.parquet`、`<state>_header.toml`、`<state>.wfn`、`<state>.rangular.log` 和 `<state>.rangular.dbg`；角系数固定为 `spin-angular.30`、`.31`、`.(32+k)`，由 `connect_mcp_files` 按通道编号打开，不按状态名命名，也不通配发现。临时通道为 `<state>.tmp.NN`。 | 最终通道以 `status="replace"` 打开并先写公共头，随后逐块覆盖写入，失败时可能留下不完整正式文件。串行临时通道以 `status="unknown", position="rewind"` 打开，成功处理后以 `status="DELETE"` 删除；中断或失败可能残留临时文件。`named_angular_output` 拒绝命令行计时/头文件与保留的角系数名冲突。 |
| MPI [`spin-angular_mpi`](../../src/apps/spin-angular/mpi/rangular_mpi_main.f90) | `prepare_mpi_work_directories` 按启动目录的 `disks`、`MPI_TMP` 或缺省 `/scratch/$USER` 解析各 rank 的根目录并进入 `<rank:03d>` 子目录。分片前缀为 `<root>/<rank:03d>/mpi_<rank:03d>`，正式文件为 `.spin-angular-index`；日志写在启动目录，排序临时文件、计时文件和发布暂存写在 rank 工作目录。 | `open_indexed_mcp_writer` 以 `status="new"` 独占创建 `.part-<generation>`，代次由 rank 0 `system_clock` 广播到各 rank。`finish_indexed_mcp` 回填目录和头、刷新、同步、写 `MCPDONE1` 尾标、关闭并再次同步后，各 rank 各自 `rename` 为正式名称；任一 rank 失败会报错退出，不自动回滚或清理 `.part-*`。正式旧分片在改名成功前保留，部分 rank 改名后可能存在跨代或不全的正式集合。 |
| 读取角系数时的 MPI 布局选择 | [`mpi_spin_angular_input_prefix`](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/mpi/mpi_indexed_mcp.f90) 通过集合通信查询所有 rank 的编号目录和平铺路径：全部参与 rank 都没有编号目录分片、且存在平铺分片时才选平铺；否则保持编号目录布局；缺一个 rank 在后续打开时报错。 | 读取器只打开正式 `.spin-angular-index`，忽略 `.part-*` 暂存文件。旧程序输出 `spin-angular.lbl-source`（串行链路各通道）或分片 `.lbl-source` 完成记录，仅作为旧 LBL 来源凭据，须 `complete` 且逐文件 SHA-256 一致。 |
| 旧 LBL 来源记录 | [`lbl_angular_reuse.f90`](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/spin-angular_support/lbl_angular_reuse.f90) 的 `save_lbl_source` 用 `open_receipt`/`publish_receipt` 写 `<prefix>.lbl-source`；准备程序的暂存名为 `.part.<ticks>`，发布为改名。 | `.part.<ticks>` 以 `status="new"` 创建，写完后关闭改名；失败会残留暂存文件。无旧凭据时即使签名、阈值相同也拒绝作为新格式来源。 |

## 求解端

| 入口 | 输入文件名与发现 | 权限和失败行为 |
| --- | --- | --- |
| 串行 [`mcdhf`](../../src/apps/mcdhf/serial/connect_mcp_files.f90) | 固定相对启动目录读取 `spin-angular.30`、`.31`、`.(32+k)`，按通道号推断最大多极阶并核对所有通道齐全；每个通道核查 `MC2` 头、rank/进程数、基组维度和摘要，再读交互标志。日志/输出按 `files_for_state` 写在状态名下。 | 文件以 `status="old"` 只读打开；缺文件、截断、摘要或标志不一致直接终止。不查找新格式文件，也不自动选择暂存或备份。 |
| MPI [`mcdhf_mpi`](../../src/apps/mcdhf/mpi/rmcdhf_mcp_io.f90) | 启动时用 `mpi_spin_angular_input_prefix` 选定一套分片布局，由 [`mpi_mcp_calculation_input`](../../src/lib/mpi/mpi_mcp_calculation_input.f90) 统一校验代次、基组摘要、块分区、秩和截面尺寸。可选 `--spin-angular-trace` 写 `.io.csv`、`--spin-angular-verify` 写 `.bits`、`--spin-angular-read-batch=N` 调整批大小。 | 读取器止于完成尾标；目录和载荷逐项检查，任何缺片、混代、截断或范围错误终止。不读取 `.part-*` 或独立来源文件（旧 LBL 复用入口除外）。 |

## 工具、测试与清理脚本

| 项目 | 当前约定与迁移注意 |
| --- | --- |
| [比较器](../../scripts/spin_angular_compare.py) | 现版本按目录发现旧 `spin-angular.NN` 或 `mpi_RRR.spin-angular-index`；2026-12-17 的 A 扩展已支持显式串行主文件、版本 1 `.spin-angular` 主文件、平铺 MPI 分片、JSON 全局 rank 路径映射、原序 `export` 及逐片顺序/全局物理分开报告。旧 MC2 目录入口保留。 |
| [MPI 输入对照](../../scripts/compare_rangular_mpi_inputs.py) | 要求输出目录不存在；复制输入到 `output/inputs`，把运行 scratch 放在 `--scratch-root`，逐轮比较规范化 MCP 哈希，结束后把 scratch 移入输出目录保留证据。不自动删除历史输出。 |
| [版本对照](../../scripts/compare_rangular_versions.py) | 使用同一描述符/头对两个程序版本运行；角系数解析复用比较器；不清理既有参考目录。 |
| [LBL 准备](../../scripts/prepare_lbl_angular.py) | 要求 `--output` 不存在；在输出父目录用 `.lbl-*` 临时目录写 `block-N.bin`、`.sha256` 与 `provenance.json`，核对源文件摘要前后未变，最后整体改名发布。失败由临时目录清理，既有输出保持不动。只读旧 `.lbl-source` 凭据。 |
| [角系数解析/对照测试](../../test/test_mcp_compare.py) | 使用临时目录与合成二进制夹具；不写仓库数据目录。2026-12-17 新增新格式主文件、显式文件、rank 映射、原序导出和分开报告回归。 |
| [状态工作流测试](../../test/test_state_workflow.py) | 检查串行 `spin-angular.NN` 与 MPI `<rank>/mpi_<rank>.spin-angular-index` 的固定文件名、日志首行状态名、日志保留以及不产生旧通用名 `mcp.30` 等；使用临时工作目录并在结束时由上下文清理。迁移时需同步旧后缀断言，但 `<state>.rangular.log` 与 `.rangular.dbg` 名称和生成规则不随角系数格式迁移改变。 |
| [归档/清理脚本](../../scripts/clean-build-artifacts.sh) | 只清理 `build/`、`build-debug/`、`bin/`、`lib/`；不触碰计算输出、日志或归档。`scripts/archive/` 仅保留历史描述符转换器，不参与当前默认写者。 |

## A 阶段新增诊断选项

2026-12-17 A 后续实现为串行/MPI 生成器增加可选 `--timing-detail`、`--presort-records`，为串行 `mcdhf`
增加可选 `--timings`，并给 MPI trace 增加微阶段行；这些都是默认关闭的诊断工具，不改变旧文件名、协议、
路径发现或默认写者。说明见 [design-0037](design-0037-angular-presort-record-check.md) 与
[design-0038](design-0038-angular-baseline-and-timing.md)。

## 外部项目与迁移边界

- 状态工作流脚本模板、作业提交与 SLURM 编排属于 Workflows 仓库；迁移时在所属仓库更新 `n/y` 交互、清理根目录规则和测试，不在 RelAtom 中复制模板。当前脚本生成和语法检查不授权运行计算或提交作业。
- 旧程序和新程序的生产边界以 Plan 0023-1 第 7–8 节为准：新格式取消整文件/局部内容摘要与 `.lbl-source`，串行不读父层；MPI 只询问一次 `y/n` 并发布每 rank 一份完整主文件。本清单只记录现状，不代表已经切换默认写者或读取路径。

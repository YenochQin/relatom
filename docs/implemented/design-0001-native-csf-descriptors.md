# Rust 原生 CSF 描述符输入

2026-11-22。块索引及文件双向校验基于 Suite `72eaa7b0`、rCSFs `e45b6b3` 工作树。V3 实施基于 Suite `a2ce6c6`，原迁移基于 suite `5806884`、rCSFs `fea061f`。
本地库构建调整基于 suite `80f6e76`：reader 源码复制自 rCSFs
`f17a862d77c45164a6d31ae1e9cfeb4efbd04cf6`，现由 suite 自己保存、编译和维护。
生产迁移已提交为 `8cf6b1d`，`rdensity` 输入补全为 `80f6e76`；已完成的迁移计划由 Git 历史保存。

## 生产输入契约

全部保留的普通 CSF 消费程序直接读取 **V3 descriptor Parquet + 字节匹配的 header TOML**。
计算进程不调用 Python、PyArrow 或 `rcsfs`，不生成 GCSDESC1 或临时 CSF 文本。
旧文本选项和自动回退已删除；GCSDESC1 不再是可接受的生产输入。

| 程序 | CSF 输入 |
| --- | --- |
| `spin-angular`、`spin-angular_mpi` | 输入状态名后读取 `name_desc.parquet` 和 `name_header.toml`；`--csf-descriptors FILE.parquet --header FILE.toml` 可显式指定输入路径 |
| `mcdhf`、`mcdhf_mpi` | 同一状态的描述符文件对、`name.initial.wfn` 和对应自旋角系数；输出 `name.wfn` 及 OL/EOL 的 `name.mix` |
| `ci-solver{,_mpi}`、`gj{,_mpi}`、`hyperfine{,_mpi}`、`isotope{,_mpi}`、`radial-density{,_mpi}`、JJ2LSJ | 状态名 `name` 对应 `name_desc.parquet` + `name_header.toml` |
| `biorthtransform{,_mpi}`、`transition{,_mpi,_phase}` | 初态、末态分别提供上述状态名对应的两套文件 |
| `wfn-estimator` | `name_header.toml` 或 `--header FILE.toml`；只读轨道表和含 core 的 `csf_info.electron_count`，写出初猜 `name.initial.wfn` |

三步使用同一状态名选择描述符和轨道。串行 `spin-angular` 在工作目录写出 `spin-angular.NN`。
`spin-angular_mpi` 在每个 rank 的编号子目录写 `mpi_RRR.spin-angular-index`，`mcdhf_mpi` 以相同基组和 rank 布局读取。
旧 MPI 角系数需用当前生成器重新生成。[MPI 自旋角系数格式和验收](design-0020-rmcdhf-mcp-io.md)
状态名 `name` 对应 `name_desc.parquet` 和 `name_header.toml`。
串行与 MPI 的自旋角系数位置、日志及状态名输入见[计算流程与文件交接](../../manual/workflow.md)。
命名由 [calculation_state_files](../../src/lib/core/calculation_state_files.f90) 管理。
[端到端回归](../../test/test_state_workflow.py) 在同一目录使用两个状态名，分别验证串行和 MPI 的 RMCDHF 到 RCI 流程。回归还检查无效状态名在写出前被拒绝。

直接指定 Parquet 时，省略 `--header` 会从文件名推导。`name_desc.parquet` 和 `name.parquet` 均对应
`name_header.toml`。`spin-angular_mpi` 的相对路径以
serial I/O 目录为基准。其他应用原有状态名及 MPI CPATH 长度限制仍然有效。

`wfn-estimator` 的 header-only 检查只覆盖 header。旧 header 没有电子数时，需要重新生成
配套产物，不能修改 header 后继续搭配旧 Parquet：注释、空白及换行变化也会改变绑定哈希。
完整 CSF reader 要求声明电子数，读取每条 CSF 时核对其物理量。

索引版 V3 的 TOML 首行固定为 `csf_sha256 = "<64 位小写十六进制>"`，以 LF 结束。
它记录最终 Parquet 全文件的 SHA-256。Parquet 中的 `source_header_sha256` 覆盖首行之后的所有 TOML 字节。
`[csf_info]` 使用 `inactive_core` 和 `peel_subshells` 两个有序轨道标签数组，以及含 core 的 `electron_count`。
旧格式需要从原始 CSF 文本或生成配置重新导出。
打开时核对两个哈希及块表覆盖范围。每条 `[[block_info.blocks]]` 记录含物理 `two_j`、`parity`、
零基逻辑 `start_row` 和 `length`。读取器按块序号定位涉及的 row group，截取对应行，可跳块或重读。
旧 V3 文件须从 CSF 文本或生成输入重建。

`spin-angular_mpi` 和新启动的 `ci-solver_mpi` 通过标准输入询问
`Use zero-first partition from descriptor header? (y/n)`。回答 `y` 时，rank 0 读取
`[block_info].zero_order_counts`，按显式块顺序广播为 `ICCUT`。每个计数必须为正且
不超过该块总数。普通读入允许筛选后的块含零个零阶 CSF；这种基组回答 `n` 时可计算完整相互作用。缺少计数的基组可用 `rcsfs zero-first`
重新生成。RCI 在新算例的速度选项之后询问分区，续算沿用 `.rci.restart` 中的设置。

轨道表沿用 RelAtom CSF 的 `spdfghiklmn`，最高为 `l=10`。rangular、新组装矩阵的 RCI、
gj、hyperfine、isotope、radial-density、biorthtransform 和 rtransition 在加载基组时核查自旋角积分项表。
对于 `j ≥ 9/2` 的部分占据子壳层，项表支持一个或两个电子。即使单空穴与单电子有相同的 J，
reader 也按实际电子数判断。超出项表范围时，串行和 MPI 都在计算前以非零状态退出，
诊断给出块、CSF、轨道和占据数。闭壳层沿用闭壳层规则。
径向初猜只读 header，RMCDHF 使用已有自旋角系数，JJ2LSJ 使用自己的 LS 项表。

自旋角系数的块标签占八字节。J 保留至少四个字符的原有宽度，`115/2+` 等长标签也完整写入。
RCI 的能级表、性质程序及 SCF 输出使用相同的 J 格式。

生产 reader 仅接受 `descriptor_version=3`。V2 及更早文件须用支持 V3 的生产器从原始 CSF 重建。
每个 peel 轨道依次存储 `occupation`、`seniority`、`two_j_plus_one` 和
`cumulative_two_k_plus_one`，列名前缀为 `sub{i}_`，从 `i=0` 起。最后两列是
`total_two_j_plus_one` 和 `parity`。各列为必填的逻辑 Int8，Parquet 物理类型为 INT32。
累计码从 1 开始，空壳和满壳继承前一个轨道的累计码，最后一个轨道的累计码等于总 2J+1。
纯闭核只有一条 `[1,+1]`。轨道、行及显式块顺序保持不变，包括相邻同 J/宇称块。

## 代码和所有权

| 层 | 归属/实现 |
| --- | --- |
| V3 格式 | Suite `rust/src/descriptor_transport.rs` 定义本地读取布局，与 RelAtom CSF 的 V3 磁盘契约一致 |
| Rust I/O | 同目录 `descriptor_reader.rs`：同一 header 字节快照的哈希和 TOML 解析、footer/schema/空值检查、目标块有界批次读取，逐行核对电子数、宇称、子壳层态和累计耦合链 |
| C ABI 3 | 同目录 `descriptor_ffi.rs`、库内 `include/rcsfs_descriptor.h`：独立句柄、明确容量的调用方缓冲、状态码及 UTF-8 错误信息。独立的 `rcsfs_descriptor_format_version()` 返回 3 |
| 径向初猜 | [wfn-estimator](design-0023-rwfnestimate-header-input.md) 复用 Rust 的 TOML 解析，通过只读 header 的 C 接口获取轨道表和总电子数 |
| Fortran 适配 | [csf_descriptor_c_bindings.f90](../../src/lib/core/csf_descriptor_c_bindings.f90)、[csf_descriptor_reader.f90](../../src/lib/core/csf_descriptor_reader.f90)：`ISO_C_BINDING`、安装 V3 占据、态、累计耦合和对称性，或仅安装占据 |
| 应用状态 | `csf_basis_input`、`csf_block_input`、`rmcdhf_descriptor_input`；区分性质程序、RCI、自旋角系数已安装状态的生命周期 |
| 双基组 | [csf_basis_merging.f90](../../src/lib/core/csf_basis_merging.f90)：保持两个轨道序列的稳定合并，直接映射数组；顺序冲突明确拒绝，不写/重读 `SLASK` |
| MPI | `mpi_csf_collectives`、`mpi_csf_basis_input`、`mpi_csf_block_input`、`mpi_rmcdhf_csf_input`；root 读取，分配/输入状态先归约，按完整 CSF 列广播，错误非零 Abort |

Rust 从磁量子数投影的行列式计数核对子壳层态。普通内核使用 `w=0`，格式无法唯一确定 `w` 的态会被拒绝。
解码后的 2J、2K 范围为 0–126。64 位文件计数在进入默认 INTEGER 数组前检查。

性质程序剔除全空轨道时同步压缩占据、子壳层态和累计耦合数组。左右基组合并时，
各侧插入的空轨道继承本侧上一轨道的累计码，并保持相对轨道次序、CSF 次序和块前缀。
rangular 和 RCI 从两侧第二个参与轨道开始直接读取工作槽的累计码。JJ2LSJ 同样按轨道读取累计码。
应用的 mixing/径向输入仍须与其实际基组契约一致。

RMCDHF 保留 `SETMCP` 先行，核对 core、轨道数、电子数、CSF 总数、块长度、块标签及 rank 配置。
不覆盖 `csf_counts_by_block(0:...)`，不改变 DIAG/ICCUT/LFORDR，全局 CSF 数在读入期间保持总数。
Rust 逐行验证完整耦合链。RMCDHF 长期保存全基组占据和每块有符号 J/宇称。
EAL 标准权重的 `itjpo`、`ispar` 改由块前缀定位，避免访问未分配的全基组耦合数组。

流关闭后不再读取；重开先释放旧句柄。打开失败清空 source，块读取失败关闭流并使输出数组失效。
Rust panic 不跨 C/Fortran 边界；正常格式/I/O 错误返回状态。abort/OOM 并不是可由 `catch_unwind`
恢复的错误。自有行缓冲有界；Parquet 库还管理 footer、列页和解压缓冲，不能据此宣称固定的总 RSS 上限。

## 构建和运行

reader 的完整构建源码位于 [rust](../../rust/README.md)，
包含 Rust 实现、C 头文件、Cargo manifest/lockfile、测试及原 MIT 许可。
基于 RelAtom `22f48d3` 的构建调整将 Cargo 包移至顶层，保留 Fortran 主程序和 C ABI。
CMake 在配置和构建时校验[共享 Rust 缓存](../../manual/build.md)，默认路径为
`<build>/../.relatom-rust/`。其中 `target/` 保存 Cargo 中间产物，`archives/` 按输入指纹保存静态库。
每个构建链接自己的 `<build>/lib/libcsf_descriptor.a`，安装路径仍为 `<prefix>/lib/libcsf_descriptor.a`。
构建不读取相邻的 `relatom-csf/` 源码目录，不接收外部 reader 静态库，也不自动同步上游源码。
原有 ABI 符号名 `rcsfs_descriptor_*` 保留，零阶计数由额外的查询函数取得。
该库没有 Python、CLI 或 CSF 生成器依赖。
严格 F2018 验收使用 GNU Fortran 16.2。Rust/Cargo 最低版本为 1.99.0，锁文件选择 Arrow/Parquet 59.3.2。
压缩支持包括 ZSTD、Snappy、GZIP、Brotli、LZ4；ZSTD 后端构建使用 C 编译器。

从 suite 根目录（不安装）：

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC $FC
set -gx CARGO_BUILD_JOBS 4
set build_dir ../temp/tests/suite-native-check
./configure.sh --debug --profile f2018-check --build-dir "$build_dir"
cmake --build "$build_dir" --parallel 4
```

CMake 始终以 `--locked` 调用 Cargo，默认允许下载缺失的依赖。
提前准备好依赖缓存后，可用 `-DGRASP_CSF_READER_OFFLINE=ON` 启用 `--offline`。
已有构建目录保留缓存中的选项值。要切换到联网模式，重新配置时传入 `-DGRASP_CSF_READER_OFFLINE=OFF`。
`GRASP_RUST_VERSION` 指定 Rust 发行版的最低版本，默认 1.99.0。
切换工具链时使用新构建目录，并通过 `GRASP_RUSTC` 和 `GRASP_CARGO` 指定对应的编译器和 Cargo。
CTest 优先使用 `rustc` 同目录的 `rustdoc`，也可通过 `GRASP_RUSTDOC` 显式指定。
旧的 `RCSFS_DESCRIPTOR_SOURCE_DIR` / `RCSFS_DESCRIPTOR_LIBRARY` 非空配置会被明确拒绝，
迁移现有缓存时移除这两项，或选择新构建目录。
生产二进制静态包含 reader，运行时不需要 Python、
Rust 工具链或 Arrow C++；仍使用原有 Fortran、MPI、BLAS 和系统运行库。
独立安装验证在 Linux 本机完成。macOS arm64 的构建与专项回归见下文。

```fish
cmake --build build-native --target csf_descriptor_build --parallel 4
ctest --test-dir build-native -R '^csf_descriptor_rust$' --output-on-failure
```

开发测试使用 Python；需要原始 CSF 的测试在测试准备阶段调用独立原生 CLI，计算程序不调用它。
配置这些夹具测试时指定支持 V3 的原生 `rcsfs` CLI。

```fish
cmake -S . -B build-native -DRCSFS_TEST_CLI=/path/to/rcsfs
ctest --test-dir build-native --output-on-failure
```

使用支持 V3 的 `rcsfs` 将原始 CSF 转换为描述符，再运行程序。

```fish
rcsfs convert original.c Zn_odd_AS1_desc.parquet
# 在 Name of state 提示处输入 Zn_odd_AS1
/path/to/suite/build-native/bin/spin-angular
```

## 退役及产物身份

- 原 CSF 文本 reader 已从生产源码/库/应用目标移除。`test/descriptor_oracle/` 保存不安装的历史对照实现，
  包括 `csf_descriptor_verify`；它要求完成标记，不能只凭旧 reader 的退出码判断成功。
- [GCSDESC1 转换器](../../scripts/archive/prepare_csf_descriptors.py) 只作为历史离线工具和旧格式夹具保留。
  生产程序不再接受其输出。旧计时报告描述的是当时的交换格式，不能套用到当前原生 Parquet 路径。
- JJ2LSJ 等用于互操作的文本输出、普通日志，以及核数据、mixing、自旋角系数、径向文件不属于本次删除范围。
  双基组程序之间不再需要文本 CSF 中间产物。
- header 与 Parquet 通过双向哈希绑定。自旋角系数/mixing 仍没有完整的逐 CSF 身份摘要。现有元数据核对不能证明
  任意旧产物与当前行序一致。对照使用固定输入和程序哈希；来源不明的自旋角系数应重新生成。

## 验证记录

2026-11-28，以 Suite `5e5cfe6d` 在 macOS arm64 上复验，GNU Fortran 16.2.0 Check 构建的
40/40 项 V3 专项 CTest 通过，覆盖串行和 MPI 1、2、4 ranks。
[专项验收记录](../reviews/evidence-0014-native-csf-descriptor-validation.md#v3-专项验收2026-11-28) · [接入计划归档](../archive/plan-0006-csf-descriptor-v3-integration.md)

维护测试覆盖原生 reader/C ABI、显式闭核、深层错误清理、全数组/仅占据数组精确对照，
RMCDHF 的实际 SETMCP/加载链路与标准权重，MPI 1/2/4 ranks、单列消息、worker 契约错误、root 输入错误，
以及左右态不同轨道表的多次插入、顺序冲突和无文本的完整变换/跃迁流程。

[V3 计算边界回归](../../test/test_v3_calculation_boundaries.py) 使用 `rcsfs` 生成测试输入，在串行和双进程 MPI
下核对高 j 占据的退出状态、自旋角系数块标签、RCI 混合文件与能级表，以及 gj 的输出。

2026-11-17 原生输入迁移的完整回归结果、基线修正、源码身份和验证边界见
[初次迁移验收记录](../reviews/evidence-0014-native-csf-descriptor-validation.md)。

### V3 数值回归（2026-11-21）

以 [Ni I 输入](../../data/test.c) 的前 7 条 `J=0+` CSF 为基组，保持径向文件、核数据、
轨道顺序和 CSF 行序一致，对照原有本地 V2 Suite 二进制。串行验证采用逐字节相等作为判据，
10 个自旋角系数文件、记录哈密顿矩阵的 `rci.res` 和 `case.cimix` 全部一致。
同一块的最低根为 −1519.217237829888 Hartree。该比较检验描述符迁移对固定基组的影响。

### 内置 reader 构建验证（2026-11-17）

基于 suite `80f6e76` 的建库调整已完成以下检查：

- GNU Fortran 15 Check，串行 + MPI + JJ2LSJ OpenMP：全量编译成功，108/108 CTest 通过。
  新增的 `csf_descriptor_rust` 包含 4 项 Rust 格式、FFI 和生命周期测试。
- Rust fmt、Clippy 全 targets（`-D warnings`）通过；矩阵驱动 8 项测试及 Python Ruff 通过。
- 仅复制当时的 reader 源码目录到隔离源码树，在没有 rCSFs 源码/库的配置中离线构建成功。
- 新 archive 与普通库同在构建 `lib/`，链接命令使用该文件；独立安装前缀下的 `lib/`、
  C 头文件和 MIT 许可均已验证，重复构建不会无故重编译。
- 旧外部 reader 库选项明确拒绝；构建不再依赖外部 reader 路径。

本次未执行完整 24 配置矩阵，也未更新或宣称通过全局历史 Fortran 告警预算。

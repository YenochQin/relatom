# Plan 0040-1 · spin-angular 正式计算与诊断分离

**当前状态**　正式计算与诊断入口已按源码分离。首次重构、16 项形参清理和源码绑定的结果依次见[证据 0155](../reviews/evidence-0155-spin-angular-separation.md)、[证据 0156](../reviews/evidence-0156-spin-angular-interfaces.md)、[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)。
本轮完成 TOML 入口和调用方迁移，验收范围见[证据 0158](../reviews/evidence-0158-application-separation.md)。
`spin-angular` 和 `spin-angular_mpi` 默认读取启动目录的 `relatom.toml`，`-c FILE` 选择另一份单层配置。两种诊断入口也从同一张表获取计算参数。

当前行为以[生成器说明](../../src/apps/spin-angular/README.md#正式运行与诊断)为准。

**当前架构**　正式与诊断程序分别具备可直接编译的串行及 MPI 主程序、块驱动和资源操作。
CMake 选择普通源文件并隔离模块目录。两端共用 CSF 筛选、角代数、标签、排序、LBL 导入、资源授权及分片发布实现。
诊断程序持有计时、排序前记录、缓存统计、分层采样与对象台账。正式程序仍进行输入与容量检查、正常进度报告和错误处理。
[源码与链接检查](../../test/rangular/test_producer_interfaces.py)和[运行对照](../../test/rangular/test_separation.py)分别验证两层边界。
平台相关的 MPI 传输选项和两端共用的容量常量独立于程序用途。

**原设计的基线**　静态审查使用 RelAtom `3d9fd2ebf2437a7aaedfa997cb0bd210f3957371`。第 2 节保留当时的原始行号、问题归因和旧参数名。现行文件、字段及调用方式分别以本节、[单层配置](../../manual/config.md)和[构建入口](../../src/diagnostics/CMakeLists.txt)为准。

其他程序分别制定计划，见[文档索引](../README.md)。

## 1. 目标和完成条件

一次重构解决三个问题。计算人员能从入口读出计算顺序。正式程序在未优化构建中也没有逐对诊断工作。维护人员能用同一份物理算法重现计时、排序前记录和逐 rank 内存事件。

| 层次 | 完成时必须成立 |
| --- | --- |
| 输入 | 串行、MPI、正式和诊断程序只从一份 TOML 读取计算参数。默认文件为 `relatom.toml`，显式指定用 `-c FILE`。缺项或无效输入直接报错。 |
| 源码 | 正式入口、配对循环、稀疏位置、缓存、分窗和发布过程不声明计时器、诊断选项、观测令牌或测试路径，不传入诊断对象，不包含诊断条件编译块。 |
| 构建 | 从不含 `test/` 的发布源码可独立构建正式程序。正式目标不依赖诊断源码、探针、分析脚本或诊断模块文件。打开测试或编译器运行时检查不能改变该目标。 |
| 执行 | 即使关闭优化，也没有逐对诊断分支、空回调、报告计数、计时取样、历史调试广播和仅供观测的系统访问。保留必要的计算计数、失败报告和正常用户输出。 |
| 诊断 | 显式选择诊断程序后可独立开启计时、发射记录、缓存统计或内存报告。诊断程序调用相同的计算和存储过程，测试夹具仅链接测试目标。 |
| 结果 | 同一输入、布局、编译器和数值选项下，对照冻结基线和上一步，角系数逐位一致，授权与失败语义保持一致。真实 MCDHF 对照单独验收。 |

**范围限制**　沿用 Linux 单节点执行条件。保持 V3 描述符、CSF 顺序、分块、核函数、角系数阈值、积分标签编码、窗口格式、MPI 列分配及 LBL 资格。保留现行内存预留和授权规则。此次不改求和顺序、物理模型、窗口算法、MPI 拓扑、求解器或 Rust reader。其他应用的诊断能力和共享库对外接口不得随生成器一起失效。

## 2. 重构前的现状与分类

以下位置按上述基线定位。此前的[分窗与连续 LBL 验收](../reviews/evidence-0132-angular-storage-closeout.md)和[逐 rank 台账证据](../reviews/evidence-0135-rank-memory-ledger.md)用于选择对照项目，不能代替本次验证。

### 2.1 计算路径中的观测

不计 `rangular_profile` 自身，应用源码有 48 处 `stage_clock()` 和 50 处 `record_stage` 或 `record_stage_seconds` 调用。两个计算过程及 `angular_scratch` 合计 16 处详细计时判断。两个计算过程各有 3 处排序前记录判断。两端各有 4 处快照和 3 处块边界观测。以上为静态位置数，无法据此估算加速比。

| 位置 | 当前行为与耦合 | 目标归属 |
| --- | --- | --- |
| [串行入口](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/rangular_main.f90#L52)、[MPI 入口](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/rangular_mpi_main.f90#L70) | 管理计时、快照、记录文件、输出清单。MPI 还在同步前后取时 | 正式入口只编排计算、正常报告和资源退出。诊断程序管理观测寿命 |
| [串行参数](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/rangular_input.f90#L87)、[MPI 参数](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/rangular_mpi_input.f90#L95) | 描述符选项与报告路径共用类型。串行解析时直接打开文件，MPI 在目录就绪后按 rank 打开 | 计算参数与诊断参数分开持有，统一参数校验和文件冲突检查 |
| [串行配对](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90#L116)、[MPI 配对](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90#L131)、[位置分配](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_scratch.f90#L11) | 内核调用前后取时，T/V 写出前检查 trace，位置分配必须传 `stage_total` | 共用配对算法，诊断实现围绕真实操作取时和读取原始字段 |
| [串行缓存](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/rangular_reuse.f90#L190)、[MPI LBL](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/compute_mcp_angular_coefficients_mpi.f90#L102) | 缓存命中、未命中、绕过、未存入、桶探测及 LBL 新旧配对计数混在计算中 | 保留缓存本体。分开处理用户摘要和 CSV 专用统计 |
| [窗口](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_window_writer.f90#L396)、[父层导入](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_window_prefix.f90#L95)、[正式输出](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_output.f90#L161) | 时间戳、流计数快照、峰值和字节分类散布在排序、复制、封口及发布中。未要求计时时仍有部分累加 | 诊断实现统计各阶段，正式实现保留位置、大小、授权和一致性检查 |
| [内存观测](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_lifetime.f90#L27)、[C 观测](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_storage.c#L53) | `detail` 下查堆和 VMA、打印对象大小。关闭仍有模式查询。串行描述符台账也放在此模块 | 诊断程序持有快照和台账，正式路径只持有业务数组与资源决策 |
| [公共构建](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/CMakeLists.txt#L11) | `rangular_support` 直接包含计时、记录和内存观测模块 | 按目标显式列出源文件，验证间接依赖和最终链接 |

### 2.2 历史遗留和测试专用路径

| 项目 | 核对结果 | 处理及防误删条件 |
| --- | --- | --- |
| `input_format_name` | `212bcc6` 引入 MPI 双格式标记，`8cf6b1d` 后固定为 `descriptors` | 删除两个入口的声明和赋值。旧 CSV 的 `storage` 列由诊断实现提供 |
| [串行菜单](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/configure_debug_output.f90#L39)、[MPI 菜单](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/configure_debug_output.f90#L36) | 无条件返回后的问答、LODCSL、调试文件及重试不可达。[MPI 包装](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/configure_debug_output_mpi.f90#L25)仍广播三组固定值 | 先核对所有读者并在各 rank 建立已定义状态，再移除菜单、路径拼接、关闭分支和这三次广播 |
| [共享调试状态](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/relatom_base/debug_output_settings.f90#L11)、[MCP 缓冲](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/mcp_coefficient_output.f90#L38) | 串行显式清零整数开关，MPI 入口未见同等赋值。保存系数前读取 `angular_coefficient_debug_flag` | 按潜在未定义读取处置。先在当前工作树复查初始化链，再分离纯系数写入和其他应用需要的打印。不能依赖加载器将静态存储清零 |
| [串行稀疏摘要](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/write_mcp_sparsity_summary.f90#L26)、[MPI 摘要](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/write_mcp_sparsity_summary_mpi.f90#L41) | `print_details` 路径仍写 `This part not finished` | 移除未完成分支、失效形参及块头调试输出。保留非零元归约、上下界检查、稀疏度 |
| `orbital_swap_count` | 两端双电子分支只赋值、累加，从未消费 | 只移除计数，保留两对轨道交换和打包顺序 |
| [对角模式](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/read_calculation_options.f90#L26)、[MPI 设置](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/read_calculation_options.f90#L25) | 当前两入口都固定 `.false.`，仍进入配对判断、摘要、广播和文件头 | 核对外部设置点后删生成端不可达模式。保留零阶空间之外的对角项、文件头位定义和读者对旧文件的解释 |
| [排序容量](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_output.f90#L28) | 两端写入 `output%sort_capacity`，窗口实际读取 `limits%applied` | 去掉长期保存的冗余字段。保留预算单位换算、最低容量拒绝及诊断值 |
| [描述符余量](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_storage_check.f90#L18) | 写窗、写目录、复制父窗三处均传新增文件数 0。[C 实现](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_storage.c#L17)仍可能遍历 `/proc/self/fd` | 现行调用只查磁盘空间。若无其他使用者，删除多余的参数和 FD 探测。保留 `statvfs`、溢出与实际写失败处理 |
| [从标签反解记录](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_record_trace.f90#L95) | 当前仅[合成探针](../../test/rangular/angular_diagnostics_probe.f90#L34)调用 | 迁入测试夹具，禁止用反解值冒充原始发射字段 |
| [预算模拟路径](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/angular_sort_budget_mpi.f90#L9) | 仅[预算探针](../../test/mpi_memory_budget_probe.f90#L55)传 `prefix` | 测试层读取模拟快照和域身份，再调用相同的授权过程。删除应用接口的测试路径，保留通用采样器供其他测试使用 |

### 2.3 生产必须保留的行为

- 从配置取得状态名、相互作用选择及描述符和头路径，去掉问答。保留原有文件命名和参数语义。日志、按块进度、正常起止时间、稀疏度与排序摘要遵循[运行输出规范](../implemented/design-0046-unified-runtime-output.md)。保留错误上下文和非零退出。共享角向库遇到非法占据、编码和阶数仍须报告，不能按 `debug` 字样批量删除。
- `generated` 既用于摘要又校验贡献总数。串行核对新贡献，MPI 加上 `tiles%retained`。保留各通道计数、结构完整性、必要归约、标签范围、列末端、缺对角和容量检查。
- 保留基组标识、[父层资格核验](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/angular_parent_input.f90#L62)、已复制段的解码校验、代次冲突探测、锁、暂存、回填、封口、分片同步、重开和[发布核验](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/common/angular_output.f90#L227)。生成代次使用的 `system_clock` 与性能计时分开审查。
- [内存管理规范](../implemented/design-0048-adaptive-memory-management.md)及 [Plan 0024](plan-0024-adaptive-memory-management.md)继续决定授权、降级和拒绝。保留自动、固定及旧策略、现有 50% 预留、SLURM 保守基线、排序上限和窗口宽度校验。内存缺口、未知余量和实际分配失败仍须区分。

## 3. 目标设计

### 3.1 唯一参数入口与构建方式

**唯一计算参数来源为一份 TOML。** 跨层计划 `cal.toml` 由工作流展开。计算程序读取当前层的 `relatom.toml`，也接受显式提供的相对或绝对路径。以下命令分别演示正式和诊断程序的调用。

```fish
spin-angular
mpiexec -n 2 spin-angular_mpi -c "one layer.toml"
"$RELATOM_BIN_DIR/diagnostics/spin-angular_diag" -c relatom.toml --timings serial.csv
mpiexec -n 2 "$RELATOM_BIN_DIR/diagnostics/spin-angular_mpi_diag" --presort-records records.csv
```

正式目标保留原名称和安装位置。`RELATOM_BUILD_ANGULAR_DIAGNOSTICS=ON` 单独启用角系数工具，`RELATOM_BUILD_DIAGNOSTICS=ON` 或 `BUILD_TESTING=ON` 启用整套诊断。诊断目标位于 `bin/diagnostics/`，不随常规安装发布。

#### 3.1.1 输入规则

1. 没有 `-c` 时只读启动目录的 `relatom.toml`。指定 `-c FILE` 后只打开该文件。缺路径、重复 `-c`、裸文件名、逐项计算参数和混用旧选项均非零退出。`--help` 和 `--check-config [FILE]` 不启动计算。
2. 使用统一的 TOML 读取接口。正式端只接收已校验的计算设置，诊断端另外接收观测设置。两个版本对同一份计算参数的解释一致。禁止把 TOML 展开成旧命令行或问答文本再交给程序，禁止在配对、窗口或预算循环中重新解析。
3. 配置文件可以包含多个程序的表。当前程序按统一版本规则读取公共设置及本次使用的程序表，不因其他程序的表存在而执行它们或要求其输入文件齐备。缺失必填值、类型错误、重复定义、当前作用域内的未知键和互斥组合必须定位到配置文件和相关项，按统一规范应用默认值。
4. 计算选项不能由环境或标准输入补值。进程布局、线程资源、作业目录和内存策略沿用现有资源管理规则。诊断程序单独解析输出选项，正式程序拒绝这些选项。

#### 3.1.2 与统一配置设计的分工

[统一配置读取器](../../rust/src/application_config.rs)校验顶层 `conf` 和 `[spin-angular]` 表。旧名称仅供迁移核对。程序按当前状态名处理本层，不推断层号。

| 旧输入及位置 | 接入要求 |
| --- | --- |
| [串行状态和全相互作用问答](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/rangular_main.f90#L58)、[MPI 状态和零阶分区问答](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/rangular_mpi_main.f90#L85) | 一次调用解析出唯一的当前层、状态名和相互作用模式。原串行回答“是”表示全相互作用，MPI 回答“是”表示启用零阶分区。迁移须按物理含义匹配，不能直接复制布尔值 |
| `--csf-descriptors`、`--header` | 沿用按状态名定位和显式路径两种数据来源，均由配置决定。检查描述符与头文件的绑定关系，不把程序参数文件当作 CSF 头 |
| [串行逐块输入](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/serial/read_calculation_options.f90#L39)、[MPI 头读取](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/read_calculation_options.f90#L25) | `zero_first` 确定模式。读取配套头中的零阶计数，校验顺序、长度和范围。缺少必要计数时终止。 |
| [MPI 复用问答](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/angular_parent_input.f90#L16)、串行 `--reuse-cache-mib` | `reuse` 仅用于 MPI 全相互作用的父层复用。所有父层分片缺失时明确回退到全算，部分缺失或布局失配时失败。串行 `reuse_cache_mib` 仅控制块内配对缓存。 |
| `--timings`、`--timing-detail`、`--presort-records`、`--reuse-stats` | 仅由诊断程序解析的输出选项。保留计时依赖、串行缓存前提、路径保护与逐 rank 命名。正式程序拒绝这些选项。 |
| 排序与内存设置 | `window_power` 取 1–23，默认 20。`RELATOM_MEMORY_POLICY` 与 `RELATOM_ANGULAR_SORT_MIB` 继续控制授权。`RELATOM_MEMORY_REPORT` 仅在诊断程序产生额外报告。 |

**配置来源。** 工作流逐层写入 `conf`、分区和复用选择。`csf_descriptors`、`header` 指向自定义输入。串行和 MPI 的零阶空间计数均取自绑定头文件的 `block_info.zero_order_counts`，不再接受逐块输入。串行缓存额度为 `reuse_cache_mib`，默认 0。

#### 3.1.3 启动顺序与失败处理

- 串行先校验调用和当前表，核对描述符、头及输出，再发布业务产物。参数与进度写标准输出，错误说明写标准错误。
- MPI 初始化后由 rank 0 在切换工作目录前读取一次配置，先广播状态，再广播经校验的值和必要路径。历史入口见[原 MPI 主程序](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/rangular_mpi_main.f90#L72)。
- 输入文件和输出路径按统一规范解析，保留 MPI 分片和诊断报告各自的目录规则。涉及本地文件、分配或父层检查的失败须统一传播，任何 rank 都不能在其余进程进入集合调用后独自退出。只读输入和配置文件也纳入输出冲突检查。

### 3.2 模块分工与绑定方式

沿用[应用布局](../implemented/design-0047-application-layout.md)的单根目录。以下为拟议分工，文件名按实际过程合并，避免为每个事件增加一个模块。

| 所在目录 | 内容 | 禁止依赖 |
| --- | --- | --- |
| `src/apps/spin-angular/common/` | 计算用类型、配对筛选与发射、稀疏位置、窗口和发布、正式参数与报告 | 诊断状态、测试输入、脚本、CSV 格式 |
| `serial/`、`mpi/` | 入口、描述符装载、调度、缓存或父层复用、正常摘要、必要通信 | 计时器、记录句柄、快照、测试路径 |
| 拟增 `diagnostics/` | 诊断专用参数、计时、原始记录、台账、报告和对计算操作的包装 | 独立物理公式、第二份循环、另一套排序或文件编码 |
| `test/rangular/` 和相关预算测试 | 夹具、错误注入、探针、依赖检查、双版本对照 | 生产运行时依赖测试文件 |
| `scripts/` | 外部采样、解析、基线存档、记录验证和版本比较 | 从正式程序推断未采集的指标 |

**采用编译期静态绑定。** 先把有计算含义的操作从长过程中提取出来。正式目标通过 Fortran `use …, only:` 直接引用原过程，必要时由一个只重导出名字的模块统一绑定。诊断目标为同名接口选择另一份绑定模块，内部将原过程改名导入，围绕它读取输入、取时或记录结果。只在两种绑定确实不同处使用此方法。正式调用不增加空过程、不通过过程指针或多态事件分派。诊断持有者按一次运行、一个 rank、一个块管理状态，块结束清零，失败时关闭已打开的报告。

例如，配对循环始终调用“存入双电子贡献”这一计算操作，传入计算确实需要的原轨道、阶数、系数和位置状态。正式绑定直接指向规范化与写入过程。诊断绑定在交换轨道前取得副本，调用同一过程，并按原发射顺序写记录。不能为诊断额外向每次调用传块号、时间戳或 CSV 单元，可由诊断端在块入口掌握上下文。若同一模块内部直接调用绕过绑定，先按真实计算职责拆开调用者与实现，禁止复制过程正文或用行号替换源文件生成另一套算法。

**先验证最难分离的三处。** S2 在独立目标上同时验证下列三种情况，不能只证明在主程序外包一层可以计时。

| 场景 | 正式绑定 | 诊断绑定与验收 |
| --- | --- | --- |
| V 贡献发射 | 筛选通过后直接处理未经轨道交换的贡献 | 在同一入口取得原始字段。用两对轨道均需交换的样例核对原始记录和正式标签 |
| 缓存桶探测 | 直接调用实际查找过程，返回命中项或插入位置 | 利用当前线性探测的起始桶、最终桶、表长和命中状态还原占用桶数。跨表尾按模计算，命中还要计入最后一个桶。先验证无删除、无跳步、未满表前提，再与原逐次累加值逐对比较 |
| 缓冲扩容 | 区分申请新数组、复制和转移所有权，正式持有者只含计算数据 | 在实际分配及转移处登记新旧数组共存、失败和释放。只在整个扩容结束后采样会漏掉峰值，不能作为等价证据 |

### 3.3 配对和分窗的具体拆分

1. **块调度。** 公共流程保留块初始化、获取已授权的字节额度、准备列和窗口、生成、释放、封窗、核验及摘要。串行保留块内缓存和列尾进度。MPI 保留本 rank 首列、步长、父层前缀、空 rank、首列进度和归约。先消除两端相同的 T/V 处理，再决定哪些外层循环确有相同语义，避免在每个 CSF 对内新增串行/MPI 分派。
2. **配对。** 严格沿用下三角遍历和零阶截断。对角立即占位，非对角在第一个保留贡献时占位且只占一次。保留 `orbital_a == 0` 的提前拒绝，不能读取其余未定义输出。维持先 T 后 V、严格大于阈值、排除直接单极项、原始轨道到规范标签的次序。两个版本共用打包前先核对 MPI 宽整数与串行原表达式的范围及失败行为，不夹带数值修正。
3. **位置和缓存。** 从 `reserve_position` 删除 `staging`，保留位置上限检查和结构追加。缓存键、逐字匹配、满容量回退、轨道重映射、命中与未命中的贡献顺序保持。正式摘要所需的命中数、总对数和保留字节数归缓存管理。桶探测等明细只在诊断版维护，不能为计数重复查表。MPI 全相互作用 LBL 的配对摘要可按本地列序列求和，使用防溢出的整数运算，并与实际访问计数逐块核对。若不满足完整遍历前提则保留原来的正式摘要计数。
4. **分窗。** 保留位置窗宽、稳定排序、字典合并、窄宽目录转换、位置编码、字节对齐、前缀复制和尾窗恢复。用已有排序、建立目录、预检、编码、追加和回填过程分隔计时。只有诊断版维护 `peak/payload/directories` 和流指标差值。正式版计算实时工作集和扩容临时副本以执行 `bytes <= grant`，不得因移除峰值统计放宽检查。
5. **发布。** 以准备、封口、发布、重开校验为独立操作。MPI 同步和错误传播归计算流程，诊断绑定仅测量已有等待。禁止为取时另加 barrier、flush 正式数据流或重复读写。保留代次和发布锁冲突的原有失败语义。

### 3.4 必须追踪到共享库

仅切换应用的 `use` 列表不能证明分离。先从两端入口列出直接和传递依赖，区分链接进来的对象、实际可达过程及其他应用使用的符号。

| 共享实现 | 拆分工作 |
| --- | --- |
| [系数保存](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/mcp_coefficient_output.f90#L38)、[缓冲扩容](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/angular_coefficient_buffer.f90#L23)、`spin_angular` 调用端 | 提取无打印的缓冲写入，保留筛选、扩容、标签和数值顺序。生成器编译到直接写入的实现。其他程序需要的打印留在自己的绑定。异常占据和不支持的张量态继续报错 |
| [流写者](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/binary_stream_writer.f90#L30) | 将 `stream_write_metrics`、时钟和最长写入记录从正式写操作中分离。诊断包住实际写出和冲刷，严格区分逻辑 append 与真正的流写入 |
| [共享 CSF](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/mpi/mpi_shared_csf_descriptors.f90#L6)、[角文件读者](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/angular_reader.f90#L4)、[窗口读者](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/angular_window_storage.f90#L4) | 保留所有权、共享映射、分配、释放、校验。将台账令牌、增长、转移和最终释放观测交给诊断持有者，核对 `move_alloc`、失败回滚及作用域退出 |
| [内存设置](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/memory_settings.f90#L21)、[MPI 协调](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/mpi/mpi_memory_budget.f90#L45)、[排序预算](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/apps/spin-angular/mpi/angular_sort_budget_mpi.f90#L9) | 分离真实采样、决策、报告和模拟输入。正式计算接口不再逐层传 `report_mode`。现有 `open_memory_domain` 用报告模式和策略共同决定是否建域，必须逐组合验证空域、协调结果及错误传播 |
| [台账](https://github.com/YenochQin/relatom/blob/3d9fd2ebf2437a7aaedfa997cb0bd210f3957371/src/lib/core/memory_ledger.f90#L37)、[预算对照](../implemented/design-0048-adaptive-memory-management.md#budget-comparison) | 诊断版复用现有事件协议，按同一份授权快照做旁路对照。禁用额外采样结果反馈、重复计入共享映射或把缺测填成 0 |

优先把纯计算和可选观测拆到不同的源文件和对象中。若同名模块或派生类型布局不同，按目标单独编译受影响的模块及所有依赖其接口的调用者，包括必要的 `core`、`spin_angular`、`mpi_module` 源文件。未受影响的库保持复用。新对象使用独立的模块和归档目录，每个最终程序只解析一种实现，不能借静态库顺序覆盖同名符号。诊断私有模块不安装到公共模块路径。若必须改变公共接口，先补齐所有调用者清单和回归，再单列决策。

## 4. 诊断能力及工具迁移

### 4.1 记录语义

- **计时。** 保留[现有计时工具](../implemented/design-0038-angular-baseline-and-timing.md)可读取的列、单位、负值哨兵、按 rank 文件后缀、路径解析和禁止覆盖行为。配置中启用逐对详细计时须同时指定阶段计时输出。分窗细项目前随普通计时启用，不能仅凭 `storage=detail` 判定开关。记录总包络与独占分项的包含关系，禁止相加重复计算。
- **校正解释。** 现有 `coefficient_buffer_allocation` 包含开块、预算、窗口准备和可能的父层导入。`pair_loop_reuse_cache` 包含未命中后的原始计算。先保留旧行含义并标记为包络。需要独占耗时则增加明确命名的新行和解析测试，不能用原名静默改变含义。[旧说明](../implemented/design-0038-angular-baseline-and-timing.md)涉及通道 30、外排和堆排序的条目按版本注明历史范围，以当前[分窗实现](../../src/apps/spin-angular/README.md)为准。
- **排序前记录。** 遵循[记录协议](../implemented/design-0037-angular-presort-record-check.md)。保留块元数据、原始轨道、通道、配对内序号、重复键次序和系数位模式。覆盖缓存命中恢复的贡献。MPI 原生 LBL 只见新增列，携带 `retained_columns`、`initial_position`。缺少同目标全算证据时明确标为不完整，必须另比正式文件中的父层前缀和尾窗。
- **内存。** 摘要与详细模式分别验收。逐 rank 核对申请、获得、触页、可复用、扩容共存、转移、取消、释放和序号。共享物理页只计一次，各 rank 映射单列。区分逻辑容量、实际驻留、OS 采样和授权字节，不能将各 rank 的独立峰值相加当节点峰值。
- **异常。** 诊断版检查输入、输出、日志、暂存、复用统计、计时和记录之间的路径冲突，包括 rank 后缀展开后的冲突。覆盖文件已存在、无权限、写入失败、关闭失败和部分 rank 失败。记录失败不能报告诊断成功。已发布的有效数据与未完成诊断分开报告。

### 4.2 构建、测试与调用方

常规脚本在本层目录直接调用程序。跨目录调用时用 `-c FILE`，路径按单个参数传递。旧版上游对照只在独立基线测试中保留历史输入。工作流脚本、拆分计划和机器学习配置仍由各自仓库维护。

| 文件或工具 | 迁移要求 |
| --- | --- |
| [应用 CMake](../../src/apps/spin-angular/CMakeLists.txt)、[顶层 CMake](../../CMakeLists.txt)、[布局检查](../../test/test_application_layout.py) | 保留正式目标名及归属。给两套绑定显式源清单，覆盖独立模块目录、并行编译、切换配置、安装清单和无测试源码包。布局测试逐目标核对，禁止通过排除整个目录绕开 |
| [串行 Makefile](../../src/apps/spin-angular/serial/Makefile)、[MPI Makefile](../../src/apps/spin-angular/mpi/Makefile)、[共同依赖](../../src/apps/spin-angular/common/legacy-rangular.mk) | 同步对象清单和依赖，移除旧 Debug 对象。传统入口默认只链接同版本正式归档。诊断构建使用明确的独立目标，不能拾取旧目录的模块文件 |
| [CTest 注册](../../test/CMakeLists.txt)、[MPI 描述符](../../test/rangular/test_mpi_descriptors.py)、[复用测试](../../test/rangular/test_reuse.py)、[连续 LBL](../../test/windowed_lbl.py)、[描述符集成](../../test/test_csf_descriptors.py) | 将混合测试拆成普通计算断言和独立诊断断言。通过目标路径注入对应程序，补查写死目录或程序名的调用。不能因关闭诊断而跳过正式计算覆盖 |
| [排序前检查](../../test/rangular/test_presort_records.py)、[LBL 检查](../../test/rangular/test_presort_lbl.py)、[诊断探针](../../test/rangular/angular_diagnostics_probe.f90) | 原始记录和计时测试仅用诊断目标。探针依赖测试支持库。另对两种可执行文件的正式输出做独立交叉比较 |
| [串行版本比较](../../scripts/compare_rangular_versions.py)、[MPI 输入比较](../../scripts/compare_rangular_mpi_inputs.py)、[基线存档](../../scripts/capture_angular_baseline.py) | 分离纯运行比较和采集报告两种调用。记录实际程序路径、版本、编译选项、输入、布局和开关。分别记录旧版调用和新版 `-c` 调用，保存配置版本及输入标识。缺少要求的诊断程序时明确报错 |
| [阶段分析](../../scripts/analyze_angular_profile.py)、[记录验证](../../scripts/verify_angular_records.py)、[正式文件比较](../../scripts/spin_angular_compare.py) | 保持历史报告可读。验证器继续独立重建标签与位置。求解器 `--timings` 和 `--spin-angular-trace` 维持原有接口，不能全仓替换选项 |

## 5. 实施顺序与退出条件

S0–S6 的源码、输入与调用方迁移已经落地。S7 的本地覆盖范围见[验收记录](../reviews/evidence-0158-application-separation.md)。下表保留分阶段设计及退出条件，不能据此推断已完成所有服务器规模测试。

| 阶段 | 主要工作 | 退出条件 |
| --- | --- | --- |
| S0　冻结基线 | 确认实施时 HEAD、工作树、编译参数、调用方、目标源文件和链接关系。冻结原始问答、旧参数、环境设置、正式输出、诊断样本和错误路径。逐项登记新配置所需的语义。建立按文件和调用点的去向清单 | 每项能归到计算、正常报告、观测或测试。对照器能发现人为改变的单个位、同键顺序及损坏分片。缺少的真实基线单列 |
| S1　清理历史路径 | 先证明整数开关初始化，再清理菜单、广播和未完成输出。逐项处理固定标签、交换计数、对角模式、排序字段、FD 探测及测试接口 | 本阶段先验证旧输入的计算语义和诊断行为，旧问答仅用于迁移对照。共享调用者与格式读者通过定向回归。已删除的路径无调用和构建残留 |
| S2　建立独立目标 | 建立诊断目录、静态绑定、目标私有模块路径和测试支持库。按第 3.2 节验证发射、探测和扩容。并行保留基线入口供迁移 | 无优化下正式样例直接调用计算过程，诊断样例能取得原始字段、准确探测数和共存事件。构建图无交叉导入。若需复制算法或混用模块则停止扩展并修正设计 |
| S3　收敛配对实现 | 提取共用筛选、占位、标签和写入。隔离 `stage_total`、逐对计时、原始记录、缓存明细及共享 MCP 打印。保持两端各自的调度与缓存策略 | 正式配对、占位、缓冲路径不读诊断控制状态。缓存开关、零阶截断、对角保留、重复项和原始记录对照均通过 |
| S4　隔离存储与发布 | 迁移分窗、父层导入、流写入和等待计时。核对所有仅供报告的字段。保留必要的预检、同步及重开核验 | 同布局归一化字节一致。父层完整窗和尾窗、窄宽转换、空分片、错误恢复与流计数对照通过 |
| S5　隔离内存观测 | 分开真实采样和模拟快照，迁移台账、堆观测、预算旁路、逐 rank 输出。为涉及的共享读者和分配过程建立独立绑定 | 相同快照下计算额度、拒绝、回退和共享域行为符合基线。诊断台账对账通过，正式路径无观测令牌及额外采样 |
| S6　迁移入口及工具 | 接入统一 TOML 读取，移除问答与逐项计算选项。同步帮助、脚本、安装和 CTest。 | 四个入口默认读 `relatom.toml`，`-c FILE` 替换默认文件。无效调用不写业务结果，诊断选项只在独立工具有效。 |
| S7　联合验收与切换 | 执行构建、静态、合成、故障、诊断兼容和获得授权的真实基准。通过后切换默认构建目标，复查干净构建与增量升级。将实现规范、验收证据、遗留限制分别登记 | 逐项列完成、失败、跳过、未授权和未验证。任何必需对照缺失时保留待验状态，不切换默认发布 |

**回退方式。** S0 保留只读原始基线，S1 若修复了未定义行为则另存初始化修正后的参考，两者不能互相覆盖。每阶段单独记录变更和输出清单。异常按首个差异定位到块、rank、列、行、通道和贡献序号，先回到上一个通过版本复现。切换失败时使用上一套成对的程序与库，不混用归档、模块或分片，不删除用户的已有计算结果。

## 6. 验收矩阵

### 6.1 构建和结构检查

1. 在工作区 `temp/tests/` 下各用独立目录放置基线、候选、编译临时文件、测试数据和日志。验证 GNU Fortran 16 与匹配的 MPI、BLAS/LAPACK。覆盖串行单独启用、MPI 单独启用、两者同时启用，交叉检查诊断开关和 `BUILD_TESTING`。验证 Release、无优化检查构建及受影响的 [F2018 告警预算](../reference/f2018/evidence-0140-gnu16-windowed-angular.md)。编译器检查模式与程序诊断能力独立。
2. 对照目标清单、`compile_commands.json`、模块搜索路径、链接映射、归档成员和安装目录。禁止正式目标读诊断目录的模块。诊断开启和关闭时都验正式目标。移走诊断与测试目录的临时发布副本应能完成正式构建。用增量切换和干净构建交叉查残留模块。
3. 对正式入口、配对、占位、写窗和共享库实际可达过程做调用关系检查。重点检查 `stage_clock`、`record_stage*`、`angular_record_trace*`、`detailed_stage_timing`、`angular_snapshot`、`angular_boundary`、`memory_ledger`、流指标和旧打印分支。以未优化目标的符号、重定位和必要的反汇编证明没有空调用。单看源码关键词、静态库含有某符号或优化后符号消失均不足以判定。
4. 对照启动和文件访问。旧调试广播消失，正式路径不因观测打开 `fort.99`、CSV 或枚举 `/proc/self/fd`、`/proc/self/maps`。用调用者归因区分 MPI 运行库自行访问、正式预算采样和异常日志。保留分片发布与共享域必要通信。

### 6.2 合成与故障用例

| 组别 | 最低覆盖 | 判据 |
| --- | --- | --- |
| 唯一入口 | 默认文件、显式覆盖、空路径、重复 `-c`、裸文件名、旧选项及含无关文本的标准输入 | 有效配置不读标准输入，旧入口不能改变结果。配置失败无提示等待、无业务输出。 |
| TOML 与路径 | 缺失或不可读文件、语法错误、类型或版本错误、重复键、缺项、无关程序表、含空格路径、相对和绝对路径、输出与配置同名 | 按统一契约校验当前程序，错误可定位。输入和已有输出均不被覆盖 |
| 分层与 MPI 启动 | 多层选择不明确、首层、相邻层、跳层、零阶分区与复用冲突、rank 工作目录不同、根进程读取失败、单 rank 路径失败 | 不猜测层或父层。各 rank 使用相同计算设置，失败一致退出且无挂起 |
| 配对 | 全相互作用、零阶截断、对角先占位、无贡献、T 拒绝、V 首次占位、直接单极、阈值两侧与相等、交换轨道、同键同位置重复、负零位模式夹具 | 原序、位置、标签、阶数和位模式逐项核对。负零测试在记录夹具执行，不改变正式筛选 |
| 缓存与并行 | 串行关缓存、命中、未命中、容量不足及回退。MPI 1、2、4 rank，含空 rank、非均分列、多块、父层整窗和部分尾窗、相邻层全算与复用 | 新旧贡献合计、摘要、父层身份、复用范围和失败条件一致。不同布局按逻辑列重建后比 |
| 分窗与发布 | 小窗、默认窗、段边界、窄宽目录切换、大偏移、空间不足、残留锁、损坏头尾、混合代次、截断、部分 rank 发布失败 | 有效文件可重开，坏数据拒绝。不得发布虚假成功，保留既有恢复语义 |
| 内存 | 固定快照覆盖 `auto/fixed/report`、已知与未知余量、受限 cgroup、SLURM 基线、零列、扩容失败、报告模式不一致 | 同一快照逐项比必需量、授权、来源、缺口与回退。真实运行的动态余量不强求绝对字节相同 |
| 诊断 | 全关、各项单开、合法组合、缺少必要配置、旧 CSV、逐 rank 文件、失败清理 | 只生成所请求的记录，字段、次数、作用域和解释可核对。计时值只查合法性与范围，不要求耗时逐位相同 |

从现有 `angular_sparse_storage`、`windowed_csc_*`、`spin-angular_pair_coefficients`、`spin-angular_mpi_descriptors`、`spin-angular_reuse`、`spin-angular_lbl_reuse`、`angular_diagnostics`、`spin-angular_presort_*`、`angular_record_check`、`angular_profile_analysis`、`memory_budget`、`mpi_memory_budget_*`、`memory_ledger` 和 `descriptor_input_*` 建立迁移表。按实际配置列出注册数、运行数与跳过原因。临时缺少 MPI、描述符工具或诊断目标不能算通过。

### 6.3 文件、下游和性能证据

- **输入等价。** 冻结原有计算控制和初始文件。正式程序无参数启动，诊断程序显式传入含空格的文件路径。比较分片、各块截断、复用选择、收敛轨迹和下游结果。
- **同布局。** 分别比较原始基线、上一阶段、正式候选、诊断全关及诊断开启的同一输入。先完整验证每份 ANG-CSFS 的头、块表、长度、头尾代次一致及分片集合，再用[已有归一化方法](../../scripts/compare_rangular_versions.py#L201)仅排除两处运行代次。其余字节必须一致，保留原文件摘要和归一化摘要。出现差异时解码定位，不能用近似能量覆盖文件差异。
- **跨布局。** 串行与 MPI、不同 rank 数分开比较。重建全局列、行、通道、标签、重复项顺序及系数 64 位模式。物理分片偏移和 rank 元数据按各自布局验证。故意改变窗口宽度的对照也按逻辑记录验收。
- **真实对照须另行授权。** 优先复用已有小型多块输入和[连续层全算与复用案例](../reviews/evidence-0132-angular-storage-closeout.md#job-214)的设计。先确认输入可得、程序、环境、选根、初始轨道、精度与 rank 布局，再固定其余条件，仅替换角系数生产者。用相同 MCDHF 读者核对逐轮收敛、停止轮次、目标根能量、混合向量和径向 P/Q，报告首个有差异的位置及位模式。相位或根次序解释与原始逐位结果分列。合成检查通过不能推断实际收敛或物理精度。
- **性能。** 相同机器、布局、编译选项、输入和缓存条件下交错重复运行原版默认、正式候选及诊断全关。使用外部计时与采样，分别报告总墙钟、离散程度、峰值内存、I/O 和必要通信。详细计时及记录导出的成本单列。先查可重复退化及其原因，不预设收益百分比，不以诊断版的内计时替代正式程序实测。
- **证据归档。** 在 `docs/reviews/` 登记版本、构建矩阵、命令、输入标识、预期、实际结果、限制、失败和复现方法。私有路径与原始输出仅保存在本地实验记录。更新两端 README、工具说明、[排序前记录规范](../implemented/design-0037-angular-presort-record-check.md)、[计时规范](../implemented/design-0038-angular-baseline-and-timing.md)、[内存规范](../implemented/design-0048-adaptive-memory-management.md)及索引，保留历史链接和原结果的版本条件。

## 7. 切换前的决策与暂停条件

1. `relatom.toml` 为启动目录内的唯一默认文件，显式配置只用 `-c FILE`，不叠加其他文件。新增字段先在统一配置中定义和校验，再接入正式流程。
2. 如果共享库拆分需要重复维护物理代码、重新解释旧格式、改变内存授权或扩大到其他应用的行为变更，暂停相应阶段，先提交范围与证据说明。其他相互独立的清理可继续。
3. 构建依赖、位模式、授权、失败恢复、诊断兼容和真实下游验收分别记账。有任何未解释的差异，保留可复现样本和上一通过版本，暂不切换默认发布。

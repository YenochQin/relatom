# Plan 0041 · 单层 relatom.toml 参数与读取规范（已结项）

**状态**　2027-01-01 已验收并归档。RelAtom `f5327ee` 和 Workflows `aa69b79` 完成了[输入、分片与续算验收](#input-acceptance)和[完整 SCF 对照](#scf-acceptance)。当前有效用法见[配置手册](../../manual/config.md)。原计划 97 个字段路径中退役 4 个，保留 93 个，另有 9 个补列路径。

**目标**　用户维护 [cal.toml](../../../relatom-workflows/dev_docs/cal-v3/cal.toml)，作业脚本在每层开始前生成一份 [relatom.toml](../../../relatom-workflows/dev_docs/cal-v3/relatom.toml)。各程序读取顶层 `conf` 和自己的表。脚本负责执行顺序，程序无需解析 LBL 计划。

**核对基线**　原设计从 Workflows `75255e3` 的 `dev_docs/cal-v3/README.md` 迁入，依据 Workflows `a6fe0b1` 和 RelAtom `3d9fd2e` 的交互入口整理。按 RelAtom `f5327ee` 的 Rust 校验、Fortran 取值和实际调用位置复核。现行用法见[配置手册](../../manual/config.md)，程序分离历史见[实施归档](../archive/plan-0040-application-separation-completed.md)。[生成器](../../../relatom-workflows/relatom_script_generator/generate_scripts.py)和[模板](../../../relatom-workflows/relatom_script_generator/templates/)仅作上下文。这里不判定生成器能否产生每个高级选项。

| 程序 | 本层读取 | 主要职责 |
| --- | --- | --- |
| `spin-angular_mpi` | [spin-angular](#spin-angular) | 选择 CSF、零阶分区和角系数复用 |
| `wfn-estimator` | [wfn-estimator](#wfn-estimator) | 继承父波函数、补充新增轨道、写初猜 |
| `mcdhf_mpi` | [mcdhf](#mcdhf) | 选根、权重、变分轨道、SCF 和径向控制 |
| `ci-solver_mpi` | [ci-solver](#ci-solver) | 冷启动、重启、物理修正和矩阵复用 |
| `jj2lsj_omp` | [jj2lsj](#jj2lsj) | 选取已有 ASF，生成 LSJ 展开与标签 |
| `hyperfine_mpi` | [hyperfine](#hyperfine) | 选择超精细计算使用的混合系数 |
| `isotope_mpi` | [isotope](#isotope) | 选择混合系数、场位移模型与角系数缓存 |
| `energy-levels` | [仅命令行](#energy-levels) | 一个或多个混合文件生成能级表 |

## 实现核对结果

按完整路径计数。顶层 `conf` 计一次。共用键按各程序分别计，网格按四个叶子键计。`revisions` 本身与每轮可填的九个字段分别计。移除两个程序各自的两项旧字段后，以下统计不含枚举值、命令行参数和后文补列的 9 项。

| 范围 | 生产 | 仅校验 | 仅诊断 | 未接入 | 核对重点 |
| --- | ---: | ---: | ---: | ---: | --- |
| 顶层 | 1 | 0 | 0 | 0 | 所有程序共用完整状态名 |
| spin-angular | 4 | 0 | 0 | 0 | 复用和 ZF 互斥 |
| wfn-estimator | 24 | 0 | 0 | 0 | 只读投影、补缺、逐轮修订均有分支 |
| mcdhf | 30 | 0 | 3 | 0 | 停止准则与详细诊断分离 |
| ci-solver | 14 | 0 | 0 | 0 | 重启与矩阵复用分开 |
| jj2lsj | 10 | 1 | 0 | 0 | `default_settings` 控制合法组合，实际读取展开字段 |
| hyperfine | 1 | 1 | 0 | 0 | MPI 仅允许默认设置 |
| isotope | 3 | 1 | 0 | 0 | MPI 仅允许默认设置，两项性质开关独立 |
| **合计** | **87** | **3** | **3** | **0** | **93 个路径** |

- **生产**　Rust 接受有效组合，并能追到正式程序的取值及用途。按分支生效的字段仍标作生产。此判断只覆盖代码连接，不证明结果精度。
- **仅校验**　键有约束或报告作用，未找到独立的计算分支。两项性质程序的 MPI 入口显式拒绝 `false`。
- **仅诊断**　`detailed_scf`、`spin_angular_trace`、`spin_angular_verify` 允许在 `mcdhf_mpi_diag` 中启用。正式程序拒绝启用这些输出。
- **未接入**　当前参数表没有完全缺失解析分支的参数。主动退役的旧选项另见[迁移说明](#debug-audit)。

### 证据与检查范围

1. [Rust 入口及诊断隔离](../../rust/src/application_config.rs#L1031) 读取顶层状态名和当前表，[Fields::finish](../../rust/src/application_config.rs#L35) 拒绝表内剩余键。[程序分派](../../rust/src/application_config.rs#L615) 区分 MPI 与串行。[Fortran 文件入口](../../src/lib/core/config_file.f90)、[字段访问](../../src/lib/core/application_config.f90) 和 [MPI 广播](../../src/lib/mpi/mpi_application_config.f90) 负责传递。程序参数以各节列出的读取位置为准。
2. 退役前的历史核对中，Rust 读库的 8 项 `application_config` 单元测试通过。另用同一源码的 `relatom_read_config` 直接核对 62 组输入，37 组按预期接受，25 组按预期拒绝。正例覆盖原表全部路径及文末补列的 9 个路径。对 6 段 TOML 示例逐程序检查，片段补上 `conf`，修订片段另补初始 TF 方法。负例包括生产入口启用诊断、投影字段冲突、权重数量不符、重启混入冷启动项和性质 MPI 非默认设置。
3. 以上历史检查覆盖解析器及其返回状态。旧选项已改为拒绝测试，详见 [Rust 测试](../../rust/src/application_config.rs) 和 [入口检查](../../test/CMakeLists.txt)。文件是否可读、分片身份、实际块数、轨道选择及屏蔽常数数量仍依赖运行数据。

## 读取约定

| 顶层字段 | TOML 类型 | 缺省 | 含义 | 实现状态 |
| --- | --- | --- | --- | --- |
| `conf` | 字符串 | 必填 | 当前层完整状态名，例如 `"e1_cv1_as2"`。写在第一个表之前。所有程序共用，不能在程序表内重新定义。 | 生产 |

- **文件名**　`conf` 是不含扩展名的文件前缀，按现有 [状态名校验](../../src/lib/core/calculation_state_files.f90) 限制为 1–127 字节，不含点、路径分隔符、空格和控制字符。`calculation.conf` 中的基础名、AS 编号、ZF 和重算后缀已由脚本合成。程序不再追加层号。例如 `e1_cv1_zfas3_tight`。
- **输入范围**　每次调用只读自己的表，忽略其他程序表。要求本次调用的表存在。只写实际执行的程序。程序表内未知键、类型错误、缺少必填值或相互矛盾的选项应报出完整键名及 `conf`，停止该次调用。TOML 模式不再回到交互提问。MPI 由 rank 0 解析，先同步成功或失败状态，再分发输入。
- **类型**　布尔值只用 `true` 和 `false`。实数对应 Fortran `real64`，须有限。数组保持输入顺序，禁止静默截断文件名、根选择串或轨道串。缺省栏的“必填”指生成后的配置。标为“脚本”的值沿用当前 Workflows 的选择，或由本草案约定，不能当成 Fortran 已有的隐式值。
- **默认设置**　[Fields::settings](../../rust/src/application_config.rs#L190) 在省略 `default_settings` 时按有效字段推导，显式 `true` 与需要非默认设置的字段冲突时拒绝。MPI 性质程序走固定分支。生产程序读取启动目录的 `relatom.toml`，可用 `-c FILE` 指定其他文件。旧问答和逐项命令行选项仅作历史对照，不作为回退输入。
- **路径**　脚本先准备好工作文件。相对输入路径以对应程序的数据目录为准，沿用 MPI 的永久目录和启动目录规则。`nucleus.nml` 仍提供核参数。`run_*`、`work_dir`、跨层规则、SLURM 资源、环境变量、步骤检查点以及 CSV 转换选项留在脚本侧。
- **范围**　本计划只核对上列脚本入口。跃迁、双正交、独立 `gj`、核数据生成等程序另有配置，未纳入统计。Rust 的 `rcsfs zero-first` 在执行 `spin-angular` 前准备 CSF。

### 状态名派生的文件

| 用途 | 按 `conf` 构造的文件名 |
| --- | --- |
| 本层有效 CSF | `<conf>_desc.parquet` 和 `<conf>_header.toml`。校验描述符与 header 的绑定。无需再读 raw 文件名。 |
| 初猜 | `<conf>.initial.wfn`，由估算器写出，MCDHF 读取 |
| 优化后波函数 | `<conf>.wfn`，供下一层、CI 或性质程序使用 |
| 混合系数 | `source = "mcdhf"` 取 `<conf>.mix`，`source = "ci"` 取 `<conf>.cimix`。两个文件都存在时仍按 `source` 选择。 |
| 能级表 | `<conf>.level` 或 `<conf>.cilevel`，由脚本给出输出路径 |

## spin-angular

对应 [MPI 启动与复用](../../src/apps/spin-angular/mpi/angular_mpi_run.f90#L55)、[零阶计数](../../src/apps/spin-angular/mpi/read_calculation_options.f90)、[文件名解析](../../src/apps/spin-angular/common/angular_arguments.f90)、[MPI 描述符读取](../../src/apps/spin-angular/mpi/rangular_mpi_input.f90) 和 [父层分片检查](../../src/apps/spin-angular/mpi/angular_parent_input.f90#L19)。

| 字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `zero_first` | 布尔 | `false` | 是否从当前 CSF header 读取零阶分区。启用时输入必须已重排并带有各块零阶计数。 | 生产 |
| `reuse` | 布尔 | `false` | MPI 全相互作用下请求跨层复用，实际值为 `run%previous`。`zero_first = true` 时允许省略或填 `false`，拒绝 `true`。 | 生产 |
| `csf_descriptors` | 字符串 | 当前层描述符 | `resolve_files` 读取文件名。相对路径基于 MPI 永久目录。 | 生产 |
| `header` | 字符串 | 按有效描述符配对 | 设置替代 header 路径，使用时仍核对描述符绑定。 | 生产 |

`cal.toml` 中的 `spin-angular_reuse` 仅允许脚本尝试复用。首个执行层写 `reuse = false`。后续只对同次拆分且带 LBL 元数据的相邻层启用。上一层分片全部缺失时重新计算，部分缺失或校验失败时停止。不要把同层断点续算当作跨层复用。

## wfn-estimator

对应 [Rust 来源校验](../../rust/src/application_config.rs#L224)、[状态名和 header](../../src/apps/wfn-estimator/wfn_estimator_run.f90#L43)、[入口](../../src/apps/wfn-estimator/wfn_estimator_main.f90)、[文件选项](../../src/apps/wfn-estimator/wfn_estimator_input.f90)、[来源与修订顺序](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90)、[读取已有轨道](../../src/apps/wfn-estimator/estimate_from_saved_orbitals.f90) 和 [屏蔽氢](../../src/apps/wfn-estimator/estimate_hydrogenic_orbitals.f90)。

| 字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `previous_wfn` | 字符串 | 无父文件 | 读取已暂存的父波函数。LBL 首层为 AS0，之后为上层优化结果。显式指定的文件不存在时停止。 | 生产 |
| `previous_orb` | 字符串 | `"*"` | 要从父文件继承的子壳层，按 `(n, κ)` 匹配。无父文件时省略。 | 生产 |
| `new_add_method` | 字符串 | 见下文 | 新增轨道的初猜方法。普通 LBL 由脚本明确写入，CI 仅投影时省略。 | 生产 |
| `new_add_wfn` | 字符串 | `""` | `new_add_method = "file"` 时必填非空文件名。其他方法留空或省略。 | 生产 |
| `new_add_orb` | 字符串 | `"*"` | 对尚未初始化的指定轨道应用新增方法。`"*"` 覆盖所有仍缺的轨道。 | 生产 |
| `z_shift` | 实数 | 仅方法 4 必填 | 对选中轨道的屏蔽核电荷统一加上该值。 | 生产 |
| `allow_hydrogenic_fallback` | 布尔 | `false` | 仅 file 或 TF 路径，TF 后仍缺轨道时允许再尝试方法 3。 | 生产 |
| `header` | 字符串 | `<conf>_header.toml` | `start` 读取输入头文件，检查保留文件名并交给 `load_radial_header`。 | 生产 |
| `revisions` | 表数组 | 空 | 非默认模式下按顺序重新估算指定轨道。每轮的字段见下文。 | 生产 |
| `default_settings` | 布尔 | 自动 | 由网格、光速或非空修订推导。非默认时打开估算摘要。 | 生产 |

本表还支持 [光速与网格字段](#grid-debug)。`previous_orb` 和 `new_add_orb` 沿用 [子壳层选择语法](../../src/lib/core/subshell_label_selection.f90)。它们控制初猜来源，独立于 SCF 的 `varied_orbitals`。

| `new_add_method` | 原菜单 | 顺序 |
| --- | --- | --- |
| `"file"` | 1 | 先读 `new_add_wfn`。按现有 LBL 规则，选中范围仍缺的轨道用 TF 补齐。 |
| `"thomas-fermi"` | 2 | Thomas–Fermi 初猜。当前 LBL 脚本无补充文件时采用。 |
| `"hydrogenic"` | 3 | 屏蔽氢初猜。 |
| `"shifted-hydrogenic"` | 4 | 屏蔽氢并使用 `z_shift`。 |

**区分补缺和仅投影。** 生成的文件只要需要补缺，就显式写 `new_add_method`。只给 `previous_wfn` 而省略方法表示只读已有轨道，缺轨道时报错。CI 的临时估算目录中，父文件名是 `source.wfn`。无父文件的单层初猜必须给出新增方法。正常初始化不覆盖已读轨道，轨道齐全后结束补缺，再按原程序正交化。

**AS2 使用补充文件。** 计划中的 `rwfn_estimate_file` 由脚本暂存，只有本层实际使用的文件名进入配置。下面是替换 AS2 估算器表的片段。

```toml
[wfn-estimator]
previous_wfn = "e1_cv1_as1.wfn"
previous_orb = "*"
new_add_method = "file"
new_add_wfn = "rwfn_estimate.wfn"
new_add_orb = "*"
allow_hydrogenic_fallback = false
```

### 可选的逐轮修订

每个 `[[wfn-estimator.revisions]]` 先把 `orbitals` 指定的轨道标为未初始化，再按本轮参数补齐。只影响该集合。[estimate_round](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90#L68) 使用按 1 起算的修订序号读取各轮字段。下面的片段需附在已有估算器主表之后。

| 修订字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `orbitals` | 字符串 | 必填 | 非空且能匹配的子壳层选择串。 | 生产 |
| `previous_wfn`、`previous_orb` | 字符串 | 同主表 | 本轮可重新从文件读取指定轨道。 | 生产 |
| `new_add_method`、`new_add_wfn`、`new_add_orb`、`z_shift`、`allow_hydrogenic_fallback` | 同主表 | 同主表 | 本轮用同一套初猜规则，未指定的来源不从上一轮继承。 | 生产 |
| `screening_constants` | 实数数组 | 条件必填 | 修订中实际走方法 3 或 4 时，按选择顺序为每个仍未初始化的轨道提供一个屏蔽常数。无父文件且直接走屏蔽氢时解析阶段即要求提供。其他路径在确实进入屏蔽氢分支时由 `cfg_reals` 核对数目。首次初始化沿用程序自动屏蔽值。 | 生产 |

```toml
[[wfn-estimator.revisions]]
orbitals = "5s"
new_add_method = "thomas-fermi"
new_add_orb = "5s"
```

## mcdhf

对应 [Rust SCF 校验](../../rust/src/application_config.rs#L312)、[取值与覆盖](../../src/apps/mcdhf/common/scf_config.f90)、[启动与相位解析](../../src/apps/mcdhf/common/scf_job.f90#L39)、[MCDHF 入口](../../src/apps/mcdhf/mpi/rmcdhf_mpi_main.f90)、[SCF 策略](../../src/apps/mcdhf/common/scf_policy.f90)、[EOL 与轨道分类](../../src/apps/mcdhf/mpi/read_eol_average_options_mpi.f90)、[权重](../../src/apps/mcdhf/mpi/read_eol_level_weights.f90) 和 [径向及迭代选项](../../src/apps/mcdhf/mpi/read_scf_options_mpi.f90)。程序读取 `<conf>.initial.wfn`。本表也支持 [光速与网格字段](#grid-debug)。

### 根、权重和轨道

| 字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `levels_by_block` | 字符串数组 | 必填 | 依描述符的实际对称块顺序，每块一项。每块至少选一个根。 | 生产 |
| `level_weighting` | 字符串 | `"standard"`（脚本） | 多根时 `"equal"`、`"standard"`、`"user"` 分别对应菜单 1、5、9。单根自动取单位权重，跳过菜单。 | 生产 |
| `level_weights` | 实数数组 | user 多根时必填 | 按各块展开后的选根顺序，每根一个正数。由原例程归一化。 | 生产 |
| `varied_orbitals` | 字符串 | 必填 | 本层实际变分轨道，保持更新顺序。脚本已补齐相对论伙伴并跨层去重。缺键被拒绝，显式空串表示冻结全部轨道。 | 生产 |
| `spectroscopic_orbitals` | 字符串数组 | `[]` | 变分轨道中的光谱轨道。空数组对应空回答。原程序跳过固定轨道。 | 生产 |
| `max_iterations` | 整数 | `100` | 正整数，对应 `maximum_scf_iterations`。`scf_overrides` 将 EOL 初始化的临时值 24 替换为配置值或 100。 | 生产 |
| `default_settings` | 布尔 | 自动 | `read_scf_settings` 读取，传入 `nondefault_options_flag` 和配置报告。SCF 策略、停止准则和定相可与默认径向设置并存。 | 生产 |

**MCDHF 和 CI 共用的根选择。** 例如 `["1-3,5", "2"]` 表示第一块选 1、2、3、5，第二块选 2，共五根。编号从 1 开始。逐块复用 [块检查](../../src/lib/core/block_level_selection.f90) 和 [选择串解析](../../src/lib/core/level_selection_parser.f90)，保留 `options%initial_order(block_csf_count)` 上限、工作区尺寸及 MCDHF 混合文件偏移检查。输入顺序同时决定权重和混合阻尼的对应关系。

### SCF 策略与诊断

| 字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `multiplier_policy` | 字符串 | `"smooth"` | 另可选 `"hybrid"`、`"sum"`。 | 生产 |
| `orbital_damping` | 字符串 | `"adaptive"` | 另可选 `"relative"`、`"consecutive"`、`"fixed=0.25"` 形式。固定权重范围为 0 ≤ w < 1。 | 生产 |
| `extra_updates` | 字符串或整数 | `"scaled"` | 另可选 `"extended"` 或非负整数。对应额外更新次数的初始策略。 | 生产 |
| `radial_protection` | 字符串 | `"standard"` | `"guarded"` 开启保护。 | 生产 |
| `correlation_phase` | 字符串 | 程序自动判断 | 可显式给 `"overlap"` 或 `"origin"`。省略时等 EOL 和正交化设置确定后再调 `resolve_default_phase`。非 EOL 或未逐次正交化时取 origin，其余取 overlap。 | 生产 |
| `detailed_scf` | 布尔 | `false` | 由 [select_detail](../../src/diagnostics/apps/mcdhf/common/scf_detail.f90) 读取。生产版拒绝 true，不自动切换程序。 | 仅诊断 |
| `stopping_mode` | 字符串 | `"joint"` | 可取 `"legacy"`、`"joint"`、`"joint2"`、`"fixed"`。停止准则与详细诊断互相独立。 | 生产 |

### 径向控制与正交化

| 字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `working_tolerance` | 实数 | 最终 `transformed_grid_step` 的六次方 | 在设置网格之后应用显式覆盖。改变步长时建议在生成文件中显式写出目标容差。 | 生产 |
| `relative_extremum_cutoff` | 实数 | `0.05` | 大分量节点计数的相对极值截断，必须大于 0。 | 生产 |
| `radial_methods` | 字符串数组 | 由轨道分类决定 | 固定四项，对应方法 1 到 4，各项为轨道选择串，空串跳过。光谱轨道初始为 1，其余为 3。仅修改变分轨道。 | 生产 |
| `suppress_radial_inversion` | 字符串 | 按轨道分类 | 指定额外不强制首振荡为正的轨道。初始时关联轨道为 true，光谱轨道为 false。原循环只对选中轨道置 true。 | 生产 |
| `orbital_damping_factor` | 实数 | 无显式初始阻尼 | 显式值须满足 0 < abs(x) < 1。正值可随收敛减小，负值保持幅值。区别于策略 `orbital_damping`。 | 生产 |
| `damping_orbitals` | 字符串 | 全部变分轨道 | 仅给定 `orbital_damping_factor` 时适用。对应现有程序的一组阻尼值和轨道选择。 | 生产 |
| `mixing_damping_factors` | 实数或实数数组 | 全零 | 标量供所有选中根共用，数组长度须等于选中根数。 | 生产 |
| `orbital_updates_per_scf_iteration` | 整数 | `initial_extra_updates` | 显式覆盖初始策略的计算结果。scaled/extended 遇到关联变分轨道时初值为 0，纯光谱变分时分别为轨道数整除 4 和该值加 4。 | 生产 |
| `minimum_radial_solver_iterations` | 整数 | `3` | 正整数。[径向试算](../../src/apps/mcdhf/common/radial_trial_steps.f90#L58) 设置 `trial%limit = max(此值, 3*n)`，这是迭代上限的下界，不强制每次都迭代到该数目。 | 生产 |
| `enforce_orbital_orthogonality` | 布尔 | `true` | true 在轨道估算后立即正交化，false 在 SCF 轮末进行。影响默认相位。 | 生产 |
| `orthogonalization_order` | 整数 | `1` | 1 按更新顺序，2 按自洽程度排序。 | 生产 |

### MPI 角系数读取

[生产版分批读取](../../src/apps/mcdhf/mpi/rmcdhf_mcp_io.f90) 与[诊断版日志选项](../../src/diagnostics/apps/mcdhf/mpi/rmcdhf_mcp_io.f90#L28) 分开实现。读取批量传给[矩阵装配](../../src/apps/mcdhf/mpi/assemble_hamiltonian_block.f90)和[密度收缩](../../src/apps/mcdhf/mpi/mcp_density_contractions.f90)。

| 字段 | 类型 | 缺省 | 对应选项 | 实现状态 |
| --- | --- | --- | --- | --- |
| `spin_angular_read_batch` | 整数 | `65536` | 每批记录数为 1–262144，正式版通过 TOML 取值。 | 生产 |
| `spin_angular_trace` | 布尔 | `false` | `--spin-angular-trace`，记录读取过程。 | 仅诊断 |
| `spin_angular_verify` | 布尔 | `false` | `--spin-angular-verify`，启用校验。只读 SCF 回放时两种日志选项均不能开启。 | 仅诊断 |

<a id="grid-debug"></a>

## 光速与网格字段

两程序各自读取自己的值，使用 [Fields::grid](../../rust/src/application_config.rs#L207) 和 [apply_grid](../../src/lib/core/radial_config.f90)。[估算器](../../src/apps/wfn-estimator/read_calculation_options.f90#L28)和 [MCDHF](../../src/apps/mcdhf/mpi/read_scf_options_mpi.f90#L49) 分别应用本程序的核模型默认值。CI 仅复用光速字段。网格参数不会从另一个表自动继承。

| 字段 | 类型 | 缺省 | 含义 | 实现状态 |
| --- | --- | --- | --- | --- |
| `speed_of_light_au` | 实数 | `vacuum_speed_of_light_au` | 正数，光速，原子单位。 | 生产 |
| `grid.radial_grid_scale` | 实数 | 点核 `exp(-65/16)/Z`，有限核 `2.0e-6/Z` | 正数，径向网格尺度，Bohr。公式按实数求值。 | 生产 |
| `grid.transformed_grid_step` | 实数 | 点核 `0.0625`，有限核 `0.05` | 正数，变换坐标步长，无量纲。 | 生产 |
| `grid.asymptotic_grid_step` | 实数 | `0.0` | 非负渐近步长，Bohr。0 表示指数网格。 | 生产 |
| `grid.radial_point_count` | 整数 | 点核 `min(220,max_radial_points)`，有限核 `max_radial_points` | 网格点数。至少 3 点，上限取当前构建参数。 | 生产 |

生成器可用 `grid.transformed_grid_step = 0.05` 这样的 TOML 点号键。先应用核模型默认值，再应用给出的网格字段，最后确定容差。估算器始终从最终步长计算容差，只有 MCDHF 接受单独的 `working_tolerance`。

<a id="debug-audit"></a>

### 旧调试菜单迁移

- 移除 `wfn-estimator.debug`、`wfn-estimator.debug_file`、`mcdhf.debug` 和 `mcdhf.debug_file`。此前同样支持菜单的串行性质程序及跃迁程序也停用这两个键。当前程序表出现旧键即报错，包括空的 `debug = []`。删除旧键后按需选择独立诊断入口。
- 不再设置 GRASP 逻辑数组、广播旧调试位或打开旧输出单元。旧的径向文本图、迭代打印、势展开、性质与跃迁细项等不再提供。不把旧设置自动映射到其他输出。
- 原 `lodcsl`、`hamiltonian`、`t_coefficients`、`v_coefficients` 在估算器或 MCDHF 中只设置标志。角系数生成可使用[排序前记录](../implemented/design-0037-angular-presort-record-check.md)，矩阵平移前后数值可用[逐位核验](../../src/diagnostics/apps/mcdhf/common/angular_verification.f90)。这些机制保留各自的记录时点、索引和文件格式。

## ci-solver

对应 [Rust 条件校验](../../rust/src/application_config.rs#L446)、[修正项赋值](../../src/apps/ci-solver/common/ci_config.f90)、[CI 选根](../../src/apps/ci-solver/mpi/read_ci_mixing_coefficients_mpi.f90)、[入口](../../src/apps/ci-solver/mpi/rci_mpi_main.f90)、[冷启动选项](../../src/apps/ci-solver/mpi/read_ci_options.f90)、[重启分支](../../src/apps/ci-solver/mpi/connect_ci_restart_file.f90)、[分片核验](../../src/apps/ci-solver/mpi/read_ci_restart.f90) 和 [矩阵复用](../../src/apps/ci-solver/common/rci_matrix_reuse.f90)。CI 使用单独的配置。脚本只将实际选定层的输入写入当前文件。

| 字段 | 类型 | 缺省或条件 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `restart` | 布尔 | `false` | true 走已保存矩阵分片的重启分支。核验失败立即停止。 | 生产 |
| `levels_by_block` | 字符串数组 | 必填 | 与 MCDHF 同一选根语法。脚本先解析 CI 覆盖项，程序只读最终数组。 | 生产 |
| `self_energy` | 布尔 | 两条路径均必填 | 冷启动决定是否估算自能，重启必须与保存值一致。 | 生产 |
| `default_settings` | 布尔 | 自动 | 冷启动通常为 true。重启或给出光速时自动为 false。重启分支直接由 `restart` 选择。 | 生产 |
| `speed_of_light_au` | 实数 | 冷启动，真空光速 | 正数，原子单位。 | 生产 |
| `zero_first` | 布尔 | 冷启动，`false` | 使用 header 的零阶分区，与 MCDHF 的 spin-angular 阶段分开。 | 生产 |
| `breit` | 布尔 | 冷启动必填 | 是否加入横向光子相互作用。 | 生产 |
| `transverse_photon_frequency_scale` | 实数 | 冷启动，省略为 `1.0` | 接受有限数。仅开启 Breit 时影响横向相互作用，脚本示例显式使用 `1e-6`。 | 生产 |
| `vacuum_polarization` | 布尔 | 冷启动必填 | 是否加入真空极化。 | 生产 |
| `normal_mass_shift` | 布尔 | 冷启动，`false`（脚本） | 是否在 CI 哈密顿量中加入 NMS。 | 生产 |
| `specific_mass_shift` | 布尔 | 冷启动，`false`（脚本） | 是否在 CI 哈密顿量中加入 SMS。 | 生产 |
| `self_energy_max_n` | 整数 | 冷启动且启用自能时必填 | 0–8，按主量子数截断。关闭自能时不写。 | 生产 |
| `save_matrix_source` | 布尔 | `false` | 保存可供其他计算复用的矩阵来源。 | 生产 |
| `reuse_matrix` | 字符串 | 省略为不复用 | 读取复用目录，路径相对于启动目录。 | 生产 |

最后两个字段仅适用于无 prerun 的全相互作用冷启动，与 `restart` 的分片恢复分开。Rust 在重启时拒绝冷启动专用字段。ZF 下拒绝 `save_matrix_source = true` 或指定 `reuse_matrix`。运行时 `bind_matrix_run` 仍检查适用条件。CI 重启仍需原基组、布局兼容的全部分片和相同的 MPI 进程数。跳过输入覆盖及波函数估算，保留后处理需要的 `.wfn`。

### 冷启动与性质计算示例

```toml
conf = "e1_cv1_as3"

[ci-solver]
restart = false
levels_by_block = ["1-5", "1-4", "1-8", "1-6", "1-7", "1-2", "1-2"]
zero_first = false
breit = true
transverse_photon_frequency_scale = 1e-6
vacuum_polarization = true
normal_mass_shift = false
specific_mass_shift = false
self_energy = true
self_energy_max_n = 3

[jj2lsj]
source = "ci"
unique_labeling = true

[hyperfine]
source = "ci"

[isotope]
source = "ci"
higher_order_field_shift = false
save_angular_cache = false
```

重启时将上例的求解器表完整替换为下列内容，保持顶层 `conf` 和需要的后处理表。原矩阵已确定的物理选项不再从 TOML 重设。

```toml
[ci-solver]
restart = true
self_energy = true
levels_by_block = ["1-5", "1-4", "1-8", "1-6", "1-7", "1-2", "1-2"]
```

## jj2lsj

对应 [Rust 组合检查](../../rust/src/application_config.rs#L481) 和 [jj2lsj_conversion.f90](../../src/apps/jj2lsj/jj2lsj_conversion.f90#L1362) 的状态名、唯一标记和展开选项。输出前缀按来源区分 `<conf>.mcdhf.lsj` 和 `<conf>.ci.lsj`。

| 字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `source` | 字符串 | 必填 | `"mcdhf"` 或 `"ci"`。 | 生产 |
| `unique_labeling` | 布尔 | `true`（脚本） | 是否生成唯一标记。独立于 `default_settings`。 | 生产 |
| `default_settings` | 布尔 | 自动 | Rust 推导并校验组合，显式 true 与非默认展开参数冲突时报错。Fortran 直接读取各项，不按此键切换计算。 | 仅校验 |
| `all_levels` | 布尔 | `true` | 是否处理所有已存 ASF。 | 生产 |
| `levels_by_block` | 字符串数组 | `all_levels = false` 时必填 | 与混合文件的块顺序对齐。按块内**已存 ASF 的位置**选择，空串表示跳过该块，至少选择一个能级。同块重复位置去重，按混合文件顺序转换。 | 生产 |
| `max_omitted_percent` | 实数 | `1.0` | 允许遗漏组分的百分数，非负。数值 1.0 表示 1%。 | 生产 |
| `coefficient_threshold` | 实数 | `0.005` | 展开计算时的系数截断。原提示建议小于允许遗漏百分数除以 100。 | 生产 |
| `reporting_weight_threshold` | 实数 | `0.001` | 打印组分时的权重截断。即使遗漏百分数为零仍有效。 | 生产 |
| `write_csf_list` | 布尔 | `false` | 是否写 CSF 列表。 | 生产 |
| `write_ls_expansion` | 布尔 | `false` | 是否写 LS 展开。 | 生产 |
| `d_shell_label_convention` | 整数 | `1` | 0 为 seniority，1 为 Nielson–Koster 索引。 | 生产 |

`max_omitted_percent = 0.0` 时，按原程序使用 `angular_tolerance**2`，并强制输出 CSF 列表和 LS 展开。此时省略 `coefficient_threshold`、`write_csf_list` 和 `write_ls_expansion`。例如求解器某块选择根 1 和 5，该块混合文件中第二个已存 ASF 对应原根 5，jj2lsj 应选位置 2。

## hyperfine

[load_property_state](../../src/lib/mpi/mpi_calculation_state.f90) 统一读入状态与混合来源，[hyperfine_mpi_run](../../src/apps/hyperfine/mpi/hyperfine_mpi_run.f90#L47) 用该来源读取混合块。

| 字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `source` | 字符串 | 必填 | `"mcdhf"` 选 `.mix`，`"ci"` 选 `.cimix`。 | 生产 |
| `default_settings` | 布尔 | `true` | MPI 只支持 true，通常省略。核矩等仍从 `nucleus.nml` 读取。 | 仅校验 |

现有程序同时写主报告和非对角报告。无需另设非对角开关。CSV 使用超精细报告中的 gJ 数据，独立 gj 程序不参与此步骤。

## isotope

[isotope_mpi_run](../../src/apps/isotope/mpi/isotope_mpi_run.f90#L49) 读取来源并向计算例程传递场位移选项。[缓存逻辑](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90#L96) 分别处理一体和二体缓存。

| 字段 | 类型 | 缺省 | 读取与校验 | 实现状态 |
| --- | --- | --- | --- | --- |
| `source` | 字符串 | 必填 | `"mcdhf"` 或 `"ci"`，与 hyperfine 使用相同的来源规则。 | 生产 |
| `default_settings` | 布尔 | `true` | MPI 只支持 true，通常省略。下方两个选项独立生效。 | 仅校验 |
| `higher_order_field_shift` | 布尔 | `false`（脚本） | false 使用接触密度，true 计算高阶场位移电子因子。 | 生产 |
| `save_angular_cache` | 布尔 | `false`（脚本） | 有效缓存自动复用。仅在一体或二体缓存需要重建时决定是否保存新缓存。 | 生产 |

独立 isotope 作业只需顶层 `conf` 和 `[isotope]`。该表不含 AS 列表、工作目录、重算后缀或 `run_isotope`。

## energy-levels

**已实现，按设计无 TOML 表。** [energy-levels](../../src/apps/energy-levels/energy_levels_main.f90) 保留命令行接口。没有 `[energy-levels]` 表，也不读取 `relatom.toml`。脚本从当前层状态名和求解阶段拼出位置参数及 `--output FILE`。每次只传一次输出选项。

```fish
energy-levels --output e1_cv1_as2.level e1_cv1_as2.mix
energy-levels --output e1_cv1_as3.cilevel e1_cv1_as3.cimix
```

## 源码已有、原表未列的参数

以下 9 个路径已在本次核对的入口中找到，单独列出，不计入现有 93 项。额外的串行专属选项不在此范围。

| 程序表 | 字段 | 类型、缺省和范围 | 读取位置 |
| --- | --- | --- | --- |
| spin-angular | `window_power` | 整数，20，1–23 | [分窗顺序](../../src/apps/spin-angular/common/angular_window_core.f90#L53) |
| mcdhf、ci-solver | `davidson_profile` | 字符串，`"default"` 或 `"compact"`，后者将额外子空间列数设为 40 | [求解器尺寸](../../src/lib/core/solver_dimensions.f90#L36) |
| mcdhf | `density_mode` | 字符串，`"block"` 或 `"direct"`，默认 block | [密度收缩](../../src/apps/mcdhf/common/contraction_budget.f90#L27) |
| mcdhf | `potential_index` | 字符串，默认 `"both"`，另有 scan、lookup、bitmap | [势索引](../../src/apps/mcdhf/common/potential_index_data.f90#L32) |
| jj2lsj | `serial`、`post_serial` | 布尔，均为 false。前者限制行处理和后处理，后者单独限制后处理 | [行线程数](../../src/apps/jj2lsj/jj2lsj_report.f90#L24)、[后处理](../../src/apps/jj2lsj/jj2lsj_postprocessing.f90#L27) |
| isotope | `index_method`、`index_budget` | MPI 字符串，分别为 d1（默认）或 d2、legacy（默认）或 shared | [直接计算索引](../../src/apps/isotope/mpi/isotope_direct_rows.f90#L42) |

## LBL 层间替换与核对示例

AS1 使用下列完整输入。`e1_cc1as0.wfn` 已由脚本暂存为 `e1_cv1_as0.wfn`。本次关闭 isotope，因此没有对应表。

```toml
# 作业生成的 AS1 输入示例。所有程序共用这个状态名，文件名相对于作业工作目录。
conf = "e1_cv1_as1"

[spin-angular]
zero_first = false
reuse = false

[wfn-estimator]
previous_wfn = "e1_cv1_as0.wfn"
previous_orb = "*"
new_add_method = "thomas-fermi"
new_add_wfn = ""
new_add_orb = "*"

[mcdhf]
levels_by_block = ["1-5", "1-4", "1-8", "1-6", "1-7", "1-2", "1-2"]
level_weighting = "standard"
varied_orbitals = "4s,4p,4p-,4d,4d-,4f,4f-"
spectroscopic_orbitals = []
max_iterations = 100
detailed_scf = false
orbital_damping = "adaptive"
radial_protection = "standard"
correlation_phase = "overlap"

[jj2lsj]
source = "mcdhf"
unique_labeling = true

[hyperfine]
source = "mcdhf"
```

AS1 完成后，AS2 使用以下完整输入。目标根、SCF 设置和后处理来源仍然显式保留。

```toml
conf = "e1_cv1_as2"

[spin-angular]
zero_first = false
reuse = false

[wfn-estimator]
previous_wfn = "e1_cv1_as1.wfn"
previous_orb = "*"
new_add_method = "thomas-fermi"
new_add_wfn = ""
new_add_orb = "*"

[mcdhf]
levels_by_block = ["1-5", "1-4", "1-8", "1-6", "1-7", "1-2", "1-2"]
level_weighting = "standard"
varied_orbitals = "5s,5p,5p-,5d,5d-,5f,5f-,5g,5g-"
spectroscopic_orbitals = []
max_iterations = 100
detailed_scf = false
orbital_damping = "adaptive"
radial_protection = "standard"
correlation_phase = "overlap"

[jj2lsj]
source = "mcdhf"
unique_labeling = true

[hyperfine]
source = "mcdhf"
```

| 当前层 | 顶层 `conf` | `wfn-estimator.previous_wfn` | `mcdhf.varied_orbitals` |
| --- | --- | --- | --- |
| AS1 | `e1_cv1_as1` | `e1_cv1_as0.wfn` | `4s,4p,4p-,4d,4d-,4f,4f-` |
| AS2 | `e1_cv1_as2` | `e1_cv1_as1.wfn` | `5s,5p,5p-,5d,5d-,5f,5f-,5g,5g-` |
| AS3 | `e1_cv1_as3` | `e1_cv1_as2.wfn` | `6s,6p,6p-,6d,6d-,6f,6f-,6g,6g-,6h,6h-` |

### 发布和续算

1. 从固定的计算计划独立生成本层完整文件，依次应用通用值、本层覆盖和当前状态派生值。先检查本层可用输入、目标根及复用条件。在同目录写临时文件，解析校验通过后原子替换 `relatom.toml`。同一工作目录只允许一个作业写入。
2. 本层所有程序使用同一份文件。程序不修改配置。只有求解、选定后处理和输出检查全部成功并写入完成标记，脚本才可发布下一层。失败或下一层准备未完成时，保留当前文件。正常结束后保留末层配置。
3. 续算以已验证的步骤记录和产物为依据。校验状态名与本层有效配置，不能仅凭文件存在就跳过某一步。若参数已改变，停止并提示显式重算。重算首层可指定父波函数，后续层继承本次带后缀的优化结果。
4. 当前脚本的 CI 波函数投影在临时子目录运行。脚本用 `-c` 指向同一份配置， `previous_wfn = "source.wfn"` 等工作文件相对于其实际运行目录解析。

### 读取端验收用例（已核对）

| 输入或场景 | 应核对的行为 |
| --- | --- |
| AS1、AS2 顺序执行 | 展开的变分轨道、父文件及输出名与上表一致。AS1 中断时不发布 AS2。 |
| 单层从 TF 初猜或只读文件投影 | 前者允许无父文件，后者缺轨道时不能使用 TF 或屏蔽氢。 |
| 非连续根、单根、user 权重 | 根顺序、最高根、归一化权重和已存 ASF 位置与原问答路径一致。 |
| 省略相位、显式 overlap、开关详细 SCF | 核对最终相位、停止准则和诊断状态，特别检查省略与显式值的区别。 |
| ZF 与复用冲突、缺少所需的 header 或分片 | 在求解之前报告错误，不改写已完成结果。 |
| CI 冷启动及重启 | 核对频率缩放、NMS/SMS、自能截断及重启确认。分片不一致时停止。 |
| 同一前缀同时有两种混合文件 | 三个后处理程序各自按 `source` 取文件。检查输出后缀和对应态。 |
| MPI 输入错误 | 所有 rank 一致退出，避免部分进程等待标准输入或集体通信。 |

### 移除旧菜单后的对照（前期记录）

- [x] [GNU 16.2.1 逐文件清单](../reference/f2018/evidence-0160-gnu16-debug-removal.md)覆盖 16 个 Check/Audit 组合，共 25,436 项编译。相对[上次清单](../reference/f2018/evidence-0159-gnu16-application-separation.md)，删除 42 份旧诊断源码，新增一份进程上下文模块。每组移除 3 条实数比较和 1 条类型转换告警，均来自旧径向绘图例程。另有 5 个告警位置随测试源码移动，语句及告警内容未变。未增加告警。本次矩阵仅做构建和告警核对，测试为选定回归。

- [x] 对估算器、MCDHF、gj、hyperfine、isotope、radial-density、transition 和 transition_phase 的串行正式及诊断入口调用 `--check-config`。16 组有效输入通过，48 组含旧键的输入均被拒绝。21 个独立诊断程序的符号表未发现原调试模块或打印例程。
- [x] 在 GNU Fortran 16.2.1 的 Check 构建下，对照 `c306c0e` 诊断版、本次正式版与本次诊断版。[两电子夹具](../../test/test_rmcdhf_mcp_paths.py)使用 Z = 28、两个 MPI 进程、每进程单线程，选 0+ 和 1− 各一根并等权，仅变分 1s。两轮后能量为 −774.686229923655 和 −488.68431618285064 Eh。三路初猜、混合文件、最终径向波函数逐字节一致。两套诊断版每个 rank 的矩阵位记录和排序前角系数 CSV 也逐字节一致。三路均达到两轮上限，未达到收敛。
- [x] 用 [Ni 固定输入](../../data/test_header.toml) 和已有 MCDHF 混合系数，对照上述三路串行运行。gJ、超精细主报告及非对角报告、高阶同位素位移、径向密度、自然轨道、M1/E2 跃迁表及带符号矩阵元表共八个输出逐字节一致。该对照不评价物理准确度。

## 结项验收

- [x] 覆盖错误输入、角系数及 CI 分片身份、检查点保护和续算。
- [x] 用原问答版、当前正式版及诊断版核对 SCF 从初猜到停止的全过程，包括更新顺序、选根、能量、混合系数和径向 P/Q。

验收版本为 RelAtom `f5327ee`、Workflows `aa69b79`，对照基线为改用 TOML 之前的 RelAtom `3d9fd2e`。旧、新源码分别在独立目录构建，采用 GNU Fortran 16.2.1、F2018 Check、Open MPI 5.0.11、OpenBLAS、rcsfs 4.3.4。下述专门对照使用单机 2 个 MPI 进程，每进程单线程，估算器与 jj2lsj 串行运行。只使用仓库小样本及派生的隔离副本。未提交集群作业。

<a id="input-acceptance"></a>

### 1. 输入、分片身份和续算

选定的 RelAtom CTest **57/57**、Workflows pytest **638/638** 通过，无跳过。前者包括配置读入、错误退出、分片复用、CI 重启、SCF 停止及性质计算。后者来自 `test_cal_v3.py`、`test_grasp_job_layout.py`、`test_rci_scripts.py`、`test_isotope_scripts.py`、`test_zero_first_scripts.py` 和 `test_grasp_generation_preflight.py`。脚本夹具使用模拟调度环境。以下另列真实程序的核对结果，测试数不代表不同物理模型的数量。

| 场景 | 判据与实测结果 |
| --- | --- |
| 配置和实际输入 | 在已完成结果的副本上分别注入 ZF 与复用冲突、缺 header、迭代上限误填布尔值和第二块根越界。四项均非零退出，未进入 SCF 迭代。越界例的第二块只有 1 个 CSF，实际请求根 2。首次构造该例时替换未命中，实际仍为合法根 1，该次排除，重新解析确认输入后再测。 |
| 角系数分片 | 分别用错误 rank、同基组另一代次、缺一个分片、截短一字节、重排 CSF 后的错误基组复核。五项均在迭代前拒绝。上述九项均保持原始初猜、最终 `.wfn`、`.mix` 和摘要内容不变，保留故障注入后仍存在的分片内容。见[分片边界用例](../../test/test_rmcdhf_mcp_paths.py)和[复用校验](../../test/rangular/test_lbl_angular.py)。 |
| 估算与投影 | 无父文件时从 TF 初猜开始。只读投影限定 `previous_orb = "1s"` 时报告缺轨道，未写 `.initial.wfn`，未调用 TF 补缺。使用同一父文件并改为 `"*"` 后成功，父文件摘要不变。 |
| MPI 错误传播 | 配置类型错误非零退出，实际数据不兼容时 MPI 整体终止。检查均设超时，未出现其他 rank 等待用户输入或停在集合通信。见[默认和显式路径测试](../../test/test_toml_entry.py)。 |
| CI 重启身份 | [串行及双进程用例](../../test/test_rci_restart.py)覆盖完整与可恢复的部分矩阵、缺失或截断记录、CSF 排序变化、不同运行代次、自能开关和跨 rank 截断不一致。重排与混代被拒绝，既有 `.cimix` 和未损坏分片受保护。合法部分矩阵可补写。 |
| CI 物理参数 | 原两电子样本的 1− 块仅含一个 CSF，双进程 CI 按每块至少一个 CSF/rank 的限制拒绝。保留该负例。正例改用[Ni 固定输入](../../data/test_header.toml)，块大小 81、172、270、265、254，根列表 `["1-2","1","1-3","1","1-2"]`。冷启动打开 Breit、真空极化、NMS、SMS 和自能，频率缩放 `1e-6`，自能截止 `n=2`。重启只给根列表、`restart=true` 和 `self_energy=true`。两份分片内容不变，9 根的 `.cimix` 逐字节相同。 |
| 同一状态的两种混合文件 | Ni 的 `.mix` 与 `.cimix` 内容不同。对 jj2lsj、hyperfine、isotope 分别取 mcdhf 和 ci 两种来源。先让两文件共存，再仅用无效数据替换未选文件。6 组对照均成功，所选来源的标签、超精细主报告、同位素因子报告分别逐字节不变，后缀正确。 |

#### 真实两层 LBL 的故障注入

用[生成器](../../../relatom-workflows/relatom_script_generator/generate_scripts.py)从 v3 计划生成同一条链的连续运行和续算作业。通过本地启动器将脚本中的 `srun` 映射到 `mpiexec -n 2`，实际使用新构建的角系数、估算器、MCDHF、jj2lsj、energy-levels 和 Workflows CSV 程序。故障由启动器在指定求解器调用前返回 79 注入，验证的是程序步骤恢复，不模拟求解器进程内部状态。

输入取下节双块夹具的 0+ 块。用同一次 `rcsfs csfs-split` 切出 `1=2s` 和 `2=2s,2p`，得到 3、4 个 CSF。AS0 为该夹具 TF 初猜。两层选根 1、2 等权，按层分别优化 1s、2s，启用步骤续算和相邻层复用。

1. 连续运行两层均在第 5 轮以 `both` 停止。AS2 读取 `test_as1.wfn`，复用 6 对，新增计算 4 对。
2. 对照作业在 AS1 完成角系数和初猜后、启动求解器前中断。当前配置保持 `test_as1`，无完成标记，也没有发布 AS2。把 `max_iterations` 从 100 改为 99 后重试，发布器拒绝并保留被改动的文件，未再调用 MPI 程序。
3. 恢复原配置，完整分片通过同层检查，AS1 不重建角系数。AS1 完成后才切换到 AS2。第二次中断时 AS1 已标记完成，AS2 尚未完成。
4. 移走 AS2 的 rank 1 分片后再次续算。脚本废弃失效检查点并重建 AS2 全部分片，实际配置 `reuse = false`。AS1 的原结果未被改写。两层分别仍为 5 轮 `both`，末层配置保留在工作目录。
5. 连续运行与续算的每层初猜、最终波函数、混合文件、能级表、LSJ 标签、能级 CSV 和径向 CSV 共 **14 份**产物逐字节一致。脚本级补充覆盖见[分层配置与错位保护](../../../relatom-workflows/tests/test_cal_v3.py)、[步骤恢复与重算](../../../relatom-workflows/tests/test_grasp_job_layout.py)和 [CI 重启预检](../../../relatom-workflows/tests/test_rci_scripts.py)。

<a id="scf-acceptance"></a>

### 2. 完整 SCF 对照

以[两电子夹具](../../test/test_rmcdhf_mcp_paths.py)的 `make_basis` 和 [Z = 28 核参数](../../data/nucleus.nml)为起点。0+ 块含 1s²、1s 2s、2s²、(2p₁/₂)²，1− 块含 1s 2p₁/₂。变分轨道均列为光谱轨道。每组用同一对 V3 描述符和 header，分别从 TF 开始生成初猜和角系数。旧版用交互输入 `s → joint → y`，新版分别使用正式和详细诊断入口。最大迭代次数统一为 100，使用原有 `joint` 判据，不调整阈值。网格步长 0.05，工作容差为 `1.5625000000000009e-8`。

| 输入与更新顺序 | 选根和权重 | 三路停止结果 | 末轮各根总能量（Eh，按块与根顺序） | 最大轨道误差 |
| --- | --- | --- | --- | ---: |
| 仅 1s²，优化 1s | 单根，权重 1，跳过权重菜单 | 第 6 轮 both | −774.6916165424963 | 1.31312e−9 |
| 双块，优化 1s | 两块各选根 1，等权 | 第 4 轮 both | −774.6862304521828，−488.6843156541699 | 1.40759e−8 |
| 双块，按 2p−、1s 更新 | 两块各选根 1，等权 | 第 5 轮 both | −774.6860790936454，−488.77094508654335 | 4.84442e−9 |
| 双块，优化 1s | 0+ 选 1、3，1− 选 1，user 权重 2、1、1 | 第 5 轮 both | −774.6904406379056，−194.83032006163194，−488.6785255018084 | 4.38102e−9 |

**对照方法与结果**

- 三路逐轮核对实际更新顺序、打印的能量和权重、停止原因与轮次。显式指定 `overlap` 和 `joint` 以及省略这两个字段的双块等权对照得到相同结果。可读取策略的快照均为 `smooth / adaptive / scaled / joint / overlap`。轨道更新顺序与磁盘上的基组顺序分别检查。
- 旧版和新版诊断入口启用 `RELATOM_SCF_CAPTURE`，核对第 0 轮及每个后续完整轮次的 `.ready`、上下文记录的文件摘要、逐根能量、残差、SCF 判定、轨道试解和定相记录。四组正常收敛对照共 24 个快照时点。正式版按其实际输出核对逐轮日志和最终文件，不要求生成诊断快照。
- 使用[混合文件读取器](../../test/mixing_stream.py)和[径向读取器](../../test/rmcdhf/compare_rwfn.py)独立解码。比较块的 2J、宇称、根编号、向量分量，以及按 `(n,κ)` 排列的全部轨道大、小分量。三路初猜和最终 `.mix`、`.wfn` 逐字节一致。新旧诊断路径每个快照的这两个文件也逐字节一致。最大绝对差 `ΔE = Δc = ΔP = ΔQ = 0`，没有翻转相位或重排向量。
- 非连续选根归一化为 0.50、0.25、0.25。指定 jj2lsj `levels_by_block = ["2",""]` 时只输出 0+ 的原始根 3，标签文件与旧问答版逐字节一致。[配置探针](../../test/config_probe.f90)另核对选择 `[1,2,5,2]` 对应的最高根 `[5,2]` 及 user 权重顺序。

**保留的非收敛对照**

| 用例 | 三路观测 | 验收含义 |
| --- | --- | --- |
| 0+ 前三个 CSF，仅选根 1，优化 1s | 第 100 轮 `limit`。能量通过，轨道误差 6.37200e−7，大于容差。 | 不能凭能量或程序退出码认定收敛。比较到第 100 轮，末态及快照逐字节一致。 |
| 双块等权，按 2s、1s 更新 | 第 4 轮第 1 个更新中 2s 的方法 1、2 均失败，最终为 `invalid_trial`。 | 三路都未报告成功。前 3 个完整轮次及初始快照一致。失败后的文件不作为有效末态。 |

**结项边界**　两项验收均通过。失败与达到上限的对照只验证退出行为一致性。结果限定在上述样本、编译配置和并行布局，不证明其他原子模型的物理准确度、跨布局逐位一致性或真实集群调度行为。

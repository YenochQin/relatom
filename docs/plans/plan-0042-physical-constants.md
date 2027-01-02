# Plan 0042 · 物理常数、单位换算与相对论派生量统一管理

**2027-01-02 · 联合阶段 0–8 已完成，B3 已冻结。** [修正版 B0](#corrected-b0)为有效基准。[固定量](#stage-2)、[单位换算](#stage-3)与[运行时光速](#stage-4)已分别迁移和验收。[阶段 5 共享物理公式](#stage-5)已验收并冻结 B1。[阶段 6 径向基础设施](plan-0043-radial-kernels-and-reciprocals.md#stage-6)已验收。[阶段 7.1](#stage-7-1)、[7.2](#stage-7-2)、[7.3](#stage-7-3)与[7.4](#stage-7-4)已完成，[8.1 逆幂直接读列](#breit-inverse-integration)已纳入 B3。[8.2](#stage-8-2)、[8.3](#stage-8-3)、[8.4](#stage-8-4) 和 [8.5](#stage-8-5) 已完成隔离实验，[8.6 Isotope](#stage-8-6) 和 [8.7 Transition](#stage-8-7) 已通过[联合验收并冻结 B3](#stage-8-acceptance)。见[联合顺序](#joint-sequence)和 [B0–B3](#joint-baselines)。

**当前范围。** 统一管理物理常数、单位换算和相对论派生量。原复审（R1–R15）中按分母固定程度推广倒数乘法的建议收窄为[物理常数复用](#stage-9)。阶段 9 只核查常数及其使用，取消普通变量的除法改乘法实验。阶段 0–8 的算式选择、实测位差和冻结基准保持不变。

**职责。** 0042 负责常数定义、消费者核查和阶段 11 的版本决策。[0043](plan-0043-radial-kernels-and-reciprocals.md#scope-decisions)独立管理径向缓存、性能证据和生产接入。缓存容量评审不阻塞常数核查。

**审查基线**　RelAtom `13c0bb212f42bbfdec9fb4df67fabf9948930470` 加审查时的工作树改动，含 [Plan 0038](plan-0038-ci-isotope-restart.md) 进行中的 CI 工作。检索范围为 `src/` 下 15 个应用目录、共享库和诊断代码，共 991 个 Fortran 源文件。初审计数按源码位置，未证明所有等价表达式均已识别。链接指向审查时的实现。实施前记录实际修订与本地差异，尤其复核 CI 恢复路径。

**联合复审。** 复核时为 `098566292ff8965aac624b0e7a027c684a0a86f5` 加工作树差异，`src/` 下有 992 个 Fortran 源文件。原审查计数保留为历史记录。冻结 B0 时另存已跟踪差异、参与构建的未跟踪文件清单与内容摘要，复查 CI 复用和 Transition 路径。按模块和过程名重新定位行号，不能仅用 HEAD 代替实际源码。原单篇复审 R1–R15 与联合复审编号分开，联合复审的处理位置见第 6 节。

## 1. 目标与边界

[固定物理常数](../../src/lib/relatom_base/physical_constants.f90)、[数学常数](../../src/lib/relatom_base/mathematical_constants.f90)和[通用单位换算](../../src/lib/relatom_base/atomic_unit_conversions.f90)均由基础库提供。[共享计算状态](../../src/lib/relatom_base/atomic_calculation_state.f90#L5-L12)只读重导出原有常数与换算名称。计算光速仍由各入口读取。

- 保留 `speed_of_light_au` 的配置键、缺省行为以及各入口的网格、精度和核模型初始化顺序。原子单位下记真空光速为 $c_0=1/\alpha_0$，计算光速为 $c$。允许 $c\ne c_0$。频率换算另用以 cm/s 表示的光速。
- 保留点核与有限核、静止核与有限质量核、初态与末态、真实核电荷与有效电荷的独立语义。原有模型系数、积分截断、迭代容差和[数值保护](../../src/lib/relatom_base/numeric_constants.f90)各归原模块。
- 本计划不改变电子关联模型、角筛选、求和算法或输入规范。历史分析脚本中的归档换算约定单独标识，例如 [SCF-D](../../scripts/compare_scf_stopping.py#L22)，不得批量改写旧结果。

**网格边界（R14）。** [性质程序](../../src/lib/core/property_radial_grid.f90#L26-L30)、[MCDHF](../../src/apps/mcdhf/serial/read_scf_options.f90#L53-L57)、初猜、双正交、跃迁与 [CI](../../src/apps/ci-solver/serial/read_ci_options.f90#L53) 各自选择默认网格，另有[波函数网格识别](../../src/apps/wavefunction-quality/radial_grid_identification.f90#L40)。登记 $\exp(-65/16)/Z$、$2×10^{-6}/Z$ 及其使用条件。沿用 [Design 0003](../implemented/design-0003-shared-grid-parameters.md) 管理容量与网格，保留各入口的点数、步长及 ACCY 初始化顺序，不将这些数值策略并入物理常数。

## 2. 固定常数与换算差异

| 量 | 当前证据 | 迁移要求 |
| --- | --- | --- |
| Rydberg 与 Hartree 波数 | [基础库](../../src/lib/relatom_base/atomic_unit_conversions.f90#L16-L20)和 [energy-levels](../../src/apps/energy-levels/energy_levels_main.f90#L3-L6) 共用 219474.63137016。[isotope-line-shift](../../src/apps/isotope/isotope_line_shift_main.f90#L49-L56) 保留 219474.63136320，原注释标为 CODATA 2018 | 差值为 0.00000696 cm⁻¹/Hartree。历史值仅供谱线程序使用，版本归属待核 |
| 质量 | [基础库](../../src/lib/relatom_base/physical_constants.f90#L21) 取电子质量 5.48579909070×10⁻⁴ u。[NMS scaling law](../../src/apps/isotope/isotope_line_shift_main.f90#L310-L326) 独立使用 1822.888485 | 两值不严格互逆。保留 scaling law 的旧除法，分别核对算符 NMS 和经验估计。保留核质量零表示静止核的语义 |
| 频率与能量 | 同一 NMS 分支使用 29.9792458、29979.2458、0.12398419739，分别将 cm⁻¹ 转为 GHz、MHz、meV。[meV 转 GHz](../../src/apps/isotope/isotope_line_shift_main.f90#L50) 取 241.798926 | 列出每条换算链的单位、方向、来源和舍入。保留旧分支，先比较再合并 |
| 数学常数 | [数学常数](../../src/lib/relatom_base/mathematical_constants.f90#L7) 用 $4\arctan(1)$。[核径向矩](../../src/apps/isotope/isotope_line_shift_main.f90#L1170) 用 3.14159265359 | 已共用数学常数，历史核矩路径保留短值，核对径向矩和迭代次数 |
| 电子反常磁矩 | [gj](../../src/apps/gj/common/write_lande_g_factors.f90#L51-L58)、[hyperfine 串行](../../src/apps/hyperfine/serial/calculate_hyperfine_matrix_elements.f90#L323-L326)和 [MPI](../../src/apps/hyperfine/mpi/calculate_hyperfine_matrix_elements_mpi.f90#L397-L400) 三处使用 0.001160 | 已统一为 `electron_magnetic_anomaly` 并保留原近似。增加有效数字属于阶段 11 的物理变更 |

**目标换算关系。** 令 $K=2R_\infty$ 表示每 Hartree 对应的波数，$C$ 表示 cm/s 光速，$B$ 表示以 cm 计的 Bohr 半径。以下关系用于核对量纲和目标常数集。迁移时逐项核查机器值，不能据此重排原表达式。

| 换算 | 关系与使用点 |
| --- | --- |
| 能量、频率 | 每 Hartree 对应 $KC$ Hz、$KC×10^{-6}$ MHz、$KC×10^{-9}$ GHz 和两倍 Rydberg 能量的 eV 值。cm⁻¹ 到 meV 用每 Hartree 的 meV 数除以 $K$。保留 [Einstein A/B](../../src/lib/relatom_base/atomic_unit_conversions.f90#L29-L33) 的 CGS 约定及[跃迁波长](../../src/apps/transition/common/radiative_line_strengths.f90)的 Å 单位 |
| 质量位移 | [串行](../../src/apps/isotope/serial/calculate_isotope_shifts.f90#L107-L120)与 [MPI](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90) 的原子单位因子乘电子质量的 u 数值，再依次乘 $K$ 和 $C$ 得 Hz u。分别覆盖 leading、相对论修正和 total，保留各输出单位 |
| 长度、面积、密度 | 每 fm 对应 $10^{-13}/B$ Bohr，逆向因子记为 $b$。每 barn 对应 $10^{-24}/B^2$ 平方 Bohr，电子密度转 fm⁻³ 仍除以 $b^3$。见[密度拟合](../../src/apps/isotope/common/fit_electron_density.f90#L62)和[核因子](../../src/apps/hyperfine/common/hyperfine_nuclear_factors.f90#L26-L35) |
| 磁矩 | 现有磁性算符约定下，核磁子因子为 $m_e/(2m_pc_0)$。核自旋、核磁偶极矩和电四极矩仍由 hyperfine 组合，保留 $I=0$ 提前返回及 $I\ge1$ 的四极分支 |

### 2.1 精确单位尺度

阶段 3 在 `atomic_unit_conversions` 中按单位定义命名下表各量。十进制尺度由单位定义精确给出，不随 CODATA 版本变化。binary64 仍有表示和运算舍入，结构迁移沿用原字面值、乘除方向及运算位置。若后续优化固定尺度，按第 6.1 节单独对照。

| 名称与值 | 使用位置和约束 |
| --- | --- |
| `angstrom_per_cm = 1.0e8_real64` | [真空波长](../../src/apps/transition/common/radiative_line_strengths.f90)用该尺度除以 cm⁻¹ 波数得到 Å。保留先取频率绝对值再计算波数的次序。若出现多个调用点，再提取 `vacuum_wavelength_angstrom` |
| `mhz_per_ghz = 1000.0_real64` | [GHz 转 MHz](../../src/apps/isotope/isotope_line_shift_main.f90#L1050-L1056)乘该尺度，[MHz u 读回 GHz u](../../src/apps/isotope/isotope_line_shift_main.f90#L1140-L1153)的基线仍使用同一尺度作除数。[千分比](../../src/apps/isotope/isotope_line_shift_main.f90#L909)的 1000 另按统计含义保留 |
| `hz_to_ghz = 1.0e-9_real64` | [isotope 串行](../../src/apps/isotope/serial/calculate_isotope_shifts.f90#L107-L120)与 [MPI](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90#L138-L151) 在 Hz u 结果末端缩放 NMS 和 SMS 的各列，另查[场移拟合](../../src/apps/isotope/common/fit_electron_density.f90#L62)中的原乘法位置 |
| `hz_to_mhz = 1.0e-6_real64` | 同一 SMS 输出的 MHz u 分支和 [hyperfine 的 Hartree 转 MHz](../../src/apps/hyperfine/common/hyperfine_nuclear_factors.f90#L26)共用。保留先从波数转 Hz 再乘尺度的顺序 |

### 2.2 常数登记表（R13）

在配套文档中逐量登记符号、Fortran 名称、十进制值或精确表达式、kind、单位、来源及版本、精度、依赖项、所有者、可变性、消费者、兼容用途与验证方法。类别分为参考物理常数、精确单位定义、数学常数、固定派生换算量、运行时派生物理量、模型经验系数、历史兼容常数。下面给出首批条目，实施前补齐源版本及各构建的位型记录。生产定义保留在 Fortran 中，无需运行时数据库。

| 符号与名称 | 值或依赖（real64） | 来源、归属与验证 |
| --- | --- | --- |
| $1/\alpha_0$ · `inverse_fine_structure_constant` | 137.035999139，无量纲 | [现有参考值](../../src/lib/relatom_base/physical_constants.f90#L10)，原始出版版本待核。固定量，核对 $c_0$ 和默认计算光速位型 |
| $1/c$ · `inverse_speed_of_light_au` | 本次原子单位光速的倒数 | 配置或恢复值，经唯一入口构造。检查默认、自定义和连续重建后的径向积分 |
| $1/c^2$ · `inverse_speed_of_light_squared` | 由同一 $c$ 派生 | 记录选定的求值式和适用范围，用径向尾部及 P/Q 对照验证 |
| 历史谱线波数因子 | 219474.63136320 cm⁻¹/Hartree | 第 2 节的 isotope-line-shift 特例，保留原精度并单独复核谱线结果 |

## 3. 模块归属与数据流

前两项在阶段 2 落地，第三项在阶段 3 落地，其余为后续目标。遵循[应用与库边界](../implemented/design-0047-application-layout.md)，基础库不依赖 Core、MPI 或应用。

| 归属 | 职责 |
| --- | --- |
| `relatom_base/mathematical_constants` | 用 `real(real64), parameter` 提供 π 及实际共享的倍数、平方 |
| `relatom_base/physical_constants` | 从 Core 移入无状态定义。提供精细结构常数及倒数、真空光速、CGS 光速、Bohr 半径、电子与质子质量、电荷、约化 Planck 常数、Rydberg 量及现用磁矩近似。每项附单位、数值来源、版本和精度 |
| `relatom_base/atomic_unit_conversions` | 仅依赖固定常数。公开带单位的换算量或保留求值顺序的纯函数。历史特例限制在使用它的应用内 |
| `relatom_base/relativistic_parameters` | 持有唯一受保护的运行时实例，统一生成光速及其派生量。`atomic_calculation_state` 不再保留第二份光速 |
| `core/dirac_parameters`、`core/fermi_nucleus`、`core/magnetic_observables` | 共享轨道指数、核分布和磁性公式。与 MPI、文件读取和报错策略解耦 |
| `ci-solver/common/qed_parameters` 与 isotope 专用模块 | 应用内共用自能、真空极化及同位素专用换算。拟合表与模型分支留在各自模型中。isotope 的目标归属见第 3.2 节 |

已更新 CMake 源清单和模块依赖。原有状态模块通过 `use, only` 重导出同一实体。阶段 3 完成调用复扫后移除了 `initialize_physical_constants` 和旧的可写存储。机器常数、网格及核模型仍按原顺序初始化。

### 3.1 联合阶段 2–4 的消费者迁移清单

实施前按符号登记定义、导入（含改名与重导出）、赋值、计算、序列化和恢复位置，记录旧来源、目标模块、调用路径和验证结果。下表补充第 2、4、5 节的调用点。各阶段结束时重扫生产、诊断和测试源码，核对新增、遗漏及残留引用，逐项说明仍保留的局部定义、兼容导入和历史数值。

| 阶段与符号 | 迁移对象 | 核对内容 |
| --- | --- | --- |
| 2 · `pi` | [complex_gamma](../../src/lib/core/complex_gamma.f90#L12-L48)、[nonnegative_atan2](../../src/lib/core/nonnegative_atan2.f90#L12-L36)、场移径向积分[标量](../../src/apps/isotope/common/field_shift_radial_integral.f90)和[向量](../../src/apps/isotope/common/field_shift_radial_integral_vector.f90) | 对数、反射公式、负角归一化及两条密度路径的 $4πr^2$ 分母。机器精度和指数范围仍由原状态提供 |
| 3 · `einstein_a_au_to_si` | [跃迁截断](../../src/apps/transition/common/transition_output_cutoff.f90#L14-L39)及[线强与跃迁率](../../src/apps/transition/common/radiative_line_strengths.f90) | 筛选与报告使用相同尺度，按第 5.4 节核对条目集合 |
| 3 · `electron_mass_u`、`femtometer_to_bohr` | [核数据输入](../../src/lib/core/nucleus_data_input.f90#L14-L37) | 核质量除以电子质量，两个 Fermi 长度乘 fm 到 Bohr 因子。核对传给核势的实际值 |
| 3 · `hartree_to_ev`、`hartree_to_wavenumber_cm` | [SCF 能量](../../src/apps/mcdhf/common/write_scf_energies.f90#L16-L82)、[CI 能级](../../src/apps/ci-solver/common/rci_level_energies.f90#L17-L71)、CI 分块求解[串行](../../src/apps/ci-solver/serial/solve_hamiltonian_blocks.f90#L212-L213)与 [MPI](../../src/apps/ci-solver/mpi/solve_hamiltonian_blocks.f90#L210-L211) | 各输出分支的 Hartree 原值、eV 与 cm⁻¹ 换算及格式 |
| 4 · `speed_of_light_au`，MCDHF | [非对角积分](../../src/apps/mcdhf/common/apply_off_diagonal_integrals.f90#L44-L65)、[变分源项](../../src/apps/mcdhf/common/build_variation_source_term.f90#L26)、[结合能](../../src/apps/mcdhf/common/orbital_binding.f90#L42-L75)、[轨道乘子](../../src/apps/mcdhf/common/orbital_multiplier.f90#L34)、[乘子场](../../src/apps/mcdhf/common/orbital_multiplier_fields.f90#L61)、[乘子源项](../../src/apps/mcdhf/common/multiplier_source.f90#L20)、[径向势](../../src/apps/mcdhf/common/radial_potential_terms.f90#L76) | 复核 $2c$、$2c^2$ 的求值路径。网格、占据和轨道依赖项保持局部，固定光速因子按第 4.4 节优化 |
| 4 · `speed_of_light_au`，其他应用 | [Breit 核](../../src/apps/ci-solver/common/build_breit_bessel_kernels.f90#L65)、[NMS](../../src/apps/isotope/common/normal_mass_shift_radial_integral.f90)、[SMS 第二项](../../src/apps/isotope/common/specific_mass_shift_radial_integral_2.f90)与[第三项](../../src/apps/isotope/common/specific_mass_shift_radial_integral_3.f90)、[径向尾部](../../src/apps/wfn-estimator/integrate_radial_tail.f90#L41-L67) | 核对能差、反冲项与局部有效电荷。尾部比较连续除法和共享倒数两种路径 |

**入口及报告（R11）。** 审查时 `src/` 有 21 处显式调用 `initialize_physical_constants`。按正式和诊断、串行和 MPI 列出调用及导入，覆盖 jj2lsj、radial-density、wfn-merge 和各性质程序。删除初始化前逐项核对。检查[径向配置记录](../../src/lib/core/radial_config.f90#L14)、[CI 报告条件](../../src/apps/ci-solver/common/ci_report.f90#L16-L17)、[初猜输出及溢出格式](../../src/apps/wfn-estimator/write_input_summary.f90#L39-L40)、[SCF 摘要](../../src/apps/mcdhf/common/rmcdhf_input_summary.f90#L73)、CI [串行](../../src/apps/ci-solver/serial/write_input_summary.f90#L84)与 [MPI](../../src/apps/ci-solver/mpi/write_input_summary.f90) 摘要。输出原始 $c$，保留记录条件和精度。另查 [Klarsfeld–Maquet 自能](../../src/apps/ci-solver/common/klarsfeld_maquet_self_energy_factor.f90#L80-L81) 的 $Z/c$ 及对数。

初审另有 5 个 Fortran 测试入口，阶段 2 结束时增至 8 个。阶段 3 已移除全部 21 个正式及诊断调用、8 个 Fortran 测试调用和外部安装夹具中生成的调用。见[安装验证](../../test/test_base_install.py)。

### 3.2 构建、独立编译与安装升级（R2–R4）

- **R2**　更新正式和诊断目标以及[独立容量测试的编译顺序](../../test/standard_grasp/alternate_capacity.py#L20-L45)。每个新增的 `use` 依赖须先生成对应的模块文件。检查其他手工源码清单，分别验收全新构建、增量构建、替代网格与轨道容量。
- **R3**　从 [Core 源清单](../../src/lib/core/CMakeLists.txt#L126)迁出后，将旧 `core/physical_constants.mod` 纳入[退役模块规则](../../cmake/RetiredFortranModules.cmake#L210)。在隔离旧构建树和已有安装前缀上验证升级，扩展[安装测试](../../test/test_base_install.py#L31-L55)，确认编译器只找到新接口，外部 Fortran 调用者能编译、链接和运行。若暂留初始化兼容过程，由上层适配模块提供，禁止基础常数模块反向依赖计算状态。
- **R4**　[isotope-line-shift](../../src/apps/isotope/CMakeLists.txt#L1-L5) 只链接 Core 与 Base。[串行和 MPI](../../src/apps/isotope/CMakeLists.txt#L33-L70) 分别编译应用公共源。通用尺度归 Base，报告策略归 isotope，谱线专用旧系数与 scaling law 留在谱线目标。确有三个目标共同使用的专用逻辑时，建立单独的共享库并显式链接。分别检查只构建谱线程序、启用串行和启用 MPI 的组合。

### 3.3 测试赋值与独立参考（R1、R12）

**R1**　审查时有 6 个 Fortran 测试文件直接写拟固定量，13 个直接写计算光速，两组有重叠。改成 `parameter` 或 `protected` 时同步迁移测试，不保留生产可写后门。阶段 2 处理固定量，阶段 3 处理换算量。计算光速赋值在阶段 4 再改用统一入口或显式局部对象。

| 现有测试 | 保留的验证能力 |
| --- | --- |
| [Bessel 比例](../../test/transition_bessel.f90#L16-L28)、[跃迁截断](../../test/transition_rate_cutoff.f90) | 保留 1.25 的工作与真空光速比例。通过纯函数传入尺度 8 进行截断边界测试，并单独验证生产换算值 |
| [氢样极限](../../test/f2018/hydrogenic_limits.f90#L36-L39)、[CI 矩阵摘要](../../test/f2018/rci_matrix_summary.f90#L40-L63) | 独立核对 π。摘要格式和根号测试使用真实能量换算，换算位型由基础库测试独立验证 |
| 核数据[串行](../../test/f2018/nucleus_data_probe.f90#L16-L17)及 [MPI](../../test/f2018/nucleus_data_mpi_probe.f90#L20-L21) | 已使用原始 u、fm 夹具，独立核算真实原子单位值，检查串行和各 rank 的读取结果 |

**R12**　生产定义、独立回归值、历史归档值、测试人工值和诊断公式分开管理。保留 [Landé](../../test/test_lande_factors.py#L90)、[质量与场移](../../test/test_isotope_shifts.py#L22)、[HFS](../../test/test_hyperfine_constants.py#L130)、[跃迁](../../test/test_radiative_transitions.py#L21-L22)及[原点指数](../../test/rwfnestimate/default_grid.py#L108)的独立参考，禁止直接用生产输出生成期望值。核实[精细结构比较脚本](../../test/rmcdhf/compare_fine_structure.py#L12)所用 219474.6313705 的历史来源。阶段 11 单独评审参考值变动，保留旧版本可复现性。

## 4. 运行时相对论参数

### 4.1 唯一构造入口

**所有权（R5）。** `relativistic_parameters` 模块公开值类型 `relativistic_parameters_t`，当前计算只持有一个 `protected, public` 实例 `relativity`。公开只读使用的分量，外部可直接读取和传给 `intent(in)`，不可改写共享实例或其分量。唯一更新入口 `initialize_relativity(c)` 先校验、在局部构造完整对象，再一次性替换实例。失败须终止本次初始化，不能继续使用上次状态。局部测试值按实参传入。固定 $\alpha_0$ 由 `physical_constants` 提供，运行时倒数只从原始 $c$ 派生。

| 分量 | 统一定义和用途 |
| --- | --- |
| `speed_of_light_au` | 原始 $c$，用于物理输入、输出及序列化 |
| `inverse_speed_of_light_au` | $q=1/c$，在本次参数有效期内保持固定，供重复缩放使用 |
| `speed_of_light_squared` | $c^2=c×c$，供能量与径向方程使用 |
| `inverse_speed_of_light_squared` | $q_2=1/c^2$，阶段 4 登记构造式及可用性，原连续除法不变。阶段 8 对照 $q×q$ 与 $1/(c×c)$，按实际消费者确定求值式 |
| `twice_speed_of_light`、`twice_speed_of_light_squared` | $2c$、$2c^2$，供实际复用的径向和能量项使用。$c/c_0$ 由 transition 在循环外派生 |

**范围保护（R6）。** [配置层](../../rust/src/application_config.rs#L78-L94)检查有限正值。有限正数的平方、倒数、两倍及倒数平方仍可能越界。常规范围一次生成上述量。用指数范围等安全判据在求值前识别危险项，按分量记录可用性，不能先触发浮点异常再检查。对不可用或下溢失真的派生量在进入内核前选择原式，禁止把占位值、零倒数或无穷当作可用系数。只有实际必需且原路径也无法合法计算时才按原程序的错误策略处理。覆盖极小、极大有限正值、次正规数和越界邻点，避免因无关字段收窄可接受输入。

- 复核 10 处配置赋值。MCDHF、CI、transition、biorthtransform 各有串行和 MPI 两处，另有 [wfn-estimator](../../src/apps/wfn-estimator/read_calculation_options.f90#L30-L42) 与[性质程序共享入口](../../src/lib/core/property_radial_grid.f90#L21)。同时覆盖 [wfn-merge](../../src/apps/wfn-merge/orbital_readback.f90#L99) 的真空缺省路径。各程序保留输入顺序，最终值确定后再构造。
- [CI 写入](../../src/apps/ci-solver/common/rci_restart_records.f90#L121-L127)和[恢复](../../src/apps/ci-solver/common/rci_restart_records.f90#L255-L270)以原始量为准。先读入临时值，校验后重建对象，确保首次使用前已生效。不同 $c$ 连续恢复时不得沿用上次派生值。
- MPI 沿用现有输入或通信路径，各 rank 用相同原始量构造并核对位型。线程并行区只读。禁止循环内惰性写入、动态分配或字符串查找。
- [MCDHF 能量估算](../../src/apps/mcdhf/common/estimate_orbital_energy.f90#L29-L53)、[原点解](../../src/lib/core/radial_origin_solution.f90#L49)、[初猜求解](../../src/apps/wfn-estimator/solve_homogeneous_radial_equation.f90#L64-L71)、[Dirac 系数](../../src/lib/core/radial_dirac_coefficients.f90#L38-L40)、[单电子积分](../../src/lib/core/one_electron_radial_integral.f90#L55)和[试探步上界](../../src/apps/mcdhf/common/radial_trial_steps.f90#L57)逐项迁移。保留 $E/c$、$h/(2c)$ 等依赖轨道或网格的局部中间量。
- [跃迁 Bessel 参数](../../src/apps/transition/common/transition_level_pairs.f90)用带符号频率除以 $c$，[线强](../../src/apps/transition/common/radiative_line_strengths.f90)用 $c_0$，[算符](../../src/apps/transition/common/single_particle_transition_element.f90)及 [Bessel 表](../../src/apps/transition/common/transition_bessel_table.f90)保留 $c/c_0$ 的幂次。用原乘除顺序作基线，对照第 4.4 节的比例预计算。

### 4.2 电荷与轨道指数

**初末态边界（R10）。** [Transition](../../src/apps/transition/serial/read_transition_options.f90#L43-L46) 和 [Biorthtransform](../../src/apps/biorthtransform/serial/biorthtransform_main.f90#L69) 现各读取一份核数据。首版共享本次核模型和相对论对象，初末态分别传入轨道、量子数和电子基组。不要根据[初末态核字段声明](../../src/lib/relatom_base/atomic_calculation_state.f90#L22-L26)推断存在两份已初始化核输入。将来有独立核输入需求时再扩展。切换同位素须重建依赖核模型的量。

- `asymptotic_charge(Z,N)` 共用 [MCDHF](../../src/apps/mcdhf/common/estimate_orbital_energy.f90#L37) 和 [Thomas–Fermi](../../src/apps/wfn-estimator/thomas_fermi_screening.f90#L26) 的 $Z-N+1$，区别于离子电荷 $Z-N$。
- `nuclear_coupling` 和 `squared_nuclear_coupling` 显式接收电荷与相对论对象。真实 $Z$、渐近电荷及[有效电荷](../../src/lib/core/dirac_coulomb_radial_orbital.f90#L46)分别传入。记录原先直接除法和先取倒数再乘的路径。联合阶段 5.1 保留各调用方的求值顺序。阶段 9 核查电荷取值、光速来源和临界等号语义，保留各调用方原判定。
- `coulomb_exponent` 计算 $\sqrt{\kappa^2-(Z/c)^2}$。`orbital_origin_exponent` 对有限核返回 $|\kappa|$，仅点核使用上述根式。不得把有限核分支套用到一般 Coulomb 能量估算。纯计算接口返回状态，由调用方保留文件诊断、MPI 退出及原有临界等号语义。

统一以下七处轨道原点指数实现，另查 [wfn-merge 的临界预检](../../src/apps/wfn-merge/orbital_readback.f90#L103) 与估算器的回退分支。

| 读取或生成路径 | 审查位置 |
| --- | --- |
| 共享库 | [串行](../../src/lib/core/radial_wavefunction_records.f90#L40-L50)、[MPI](../../src/lib/mpi/mpi_radial_wavefunction_reader.f90#L44-L56) |
| 初猜 | [wfn-estimator](../../src/apps/wfn-estimator/generate_initial_radial_wavefunctions.f90#L43-L57) |
| transition | [初态](../../src/apps/transition/common/transition_initial_wavefunction_input.f90#L41-L56)、[末态](../../src/apps/transition/common/transition_final_wavefunction_input.f90#L41-L56) |
| biorthtransform | [初态](../../src/apps/biorthtransform/common/biorthogonal_initial_wavefunction_input.f90#L61-L71)、[末态](../../src/apps/biorthtransform/common/biorthogonal_final_wavefunction_input.f90#L58-L68) |

### 4.3 SCF Snapshot 序列化兼容性

MCDHF 诊断程序从[当前计算状态](../../src/diagnostics/apps/mcdhf/common/scf_snapshot.f90#L8-L9)生成控制记录。[恢复时](../../src/diagnostics/apps/mcdhf/common/scf_snapshot.f90#L199-L210)校验清单后，使用当前输入重新生成控制记录并与旧文本[逐行比较](../../src/diagnostics/apps/mcdhf/common/scf_snapshot.f90#L171-L182)。这条路径不从快照覆盖当前核电荷或光速，不能套用 CI 读回并赋值的流程。

- 保留 [六字段记录](../../src/diagnostics/apps/mcdhf/common/scf_snapshot.f90#L152-L154)的 `(6es26.17e3)` 格式和顺序，即 `nuclear_charge`、`speed_of_light_au`、`working_tolerance`、`radial_grid_scale`、`transformed_grid_step`、`asymptotic_grid_step`。前两项取原始 binary64 值，禁止从倒数反推光速或用真空值替换自定义值。
- 保持 `RELATOM-EOL-1`、`.context` 的记录布局、[SHA-256 摘要生成](../../src/diagnostics/apps/mcdhf/common/scf_snapshot.f90#L103-L118)与恢复校验。现有记录不追加派生量。
- 阶段 0、1 均保存默认和自定义光速快照。阶段 4 用新版回放兼容的默认光速快照，核对控制记录、密度、势、乘子和诊断结果。[串行](../../src/diagnostics/apps/mcdhf/serial/rmcdhf_main.f90#L45-L46)与 [MPI](../../src/diagnostics/apps/mcdhf/mpi/rmcdhf_mpi_main.f90#L39-L40) 回放均要求默认输入。自定义光速只核对采集数据和入口拒绝行为；用默认输入读取自定义快照应在控制记录比较时拒绝。另测核电荷不匹配和清单损坏。

[串行回放](../../src/diagnostics/apps/mcdhf/serial/run_scf_iterations.f90#L69-L86)和 [MPI 回放](../../src/diagnostics/apps/mcdhf/mpi/run_scf_iterations_mpi.f90#L80-L98)在更新混合、检查密度、可选 Hamiltonian 评估和输出场量后释放资源并返回。完整 SCF 轨迹必须从同一初始轨道独立冷算，逐轮核对迭代、停止原因和最终结果。无需扩展快照续算功能。

**适用范围。** 上述兼容性针对保持原算式的迁移与逐位验收通过的 S1。光速更新、核势重建和 CI 直接恢复须按 [0043 第 5 节](plan-0043-radial-kernels-and-reciprocals.md#lifetime)使旧对象失效。执行 [0043 身份限制](plan-0043-radial-kernels-and-reciprocals.md#identity-gate)时，S2 及后续改变求值规则的实验先隔离冷算，影响 SCF 的异位版本不得回放旧快照。重新开放须先升级快照身份并验证拒绝混代。

### 4.4 固定分母与性能优化（R6、R8、R15）

<a id="stage-9"></a>
**阶段 9 · 常数及派生量核查（待开展）。** 以 B3 为对照，按第 2.2 节登记表检查定义、导入、局部重算、恢复及输出。逐项记录调用位置、物理含义、单位、定义来源、求值顺序和处置理由。列明共用定义、历史兼容值、独立诊断和待核实项，移交阶段 11。核查以清单为交付，不要求改写算式或生成新基准。

- **按分母的物理含义划界。** 分子 $x$ 可以随轨道或网格点变化。若分母是本次计算的 $c$，允许复用 $q=1/c$ 计算 $xq$。同理可复用 $c^2$、$2c$、$2c^2$ 和 $q_2$。检查派生量的可用范围和实际构造顺序，不能假定 $q^2$ 与 $1/(c×c)$ 逐位相等。分母是网格步长、半径、轨道权重、行列式或角归一化因子时，即使局部不变也不据此改写。
- **核对光速来源。** 固定精细结构常数 $\alpha_0=1/c_0$ 与运行时 $q$ 分别管理。核查默认、自定义及恢复后的光速，区分真实、渐近和有效电荷。点核原点指数允许根式为零，轨道试探能量使用严格上界，[wfn-merge](../../src/apps/wfn-merge/orbital_readback.f90#L103) 的点核预检拒绝等号。保留有限核分支。
- **保留敏感路径。** [8.5 的反例](#stage-8-5)中波数仅差 1 ULP 就跨过清零阈值，Breit 波数继续直接除以 $c$。8.2–8.5 未采用的替换不重新排期。若另行改变常数求值顺序，按第 6.1、7 节隔离验证分支和下游性质，允许有依据的微小舍入差异。尚未确定统一物理容差。

**历史对照。** B1 保留原求值顺序。下表记录阶段 7–8 的原始评估范围，采用情况见[阶段 8 联合验收](#stage-8-acceptance)。表中比较项不作为阶段 9 的任务。

| 对照位置 | 原评估方案 | 风险和观测 |
| --- | --- | --- |
| [MCDHF 非对角积分](../../src/apps/mcdhf/common/apply_off_diagonal_integrals.f90#L42-L73) | 0043 S1 逐点缓存原式 $1/[h(r'_i/r_i)]$ 和核势除以 $c$ 的结果。网格项虽随点变化，但可跨轨道复用。S2 再对照势乘 $q$ | 检查两个交换源项、径向 P/Q、SCF 轨迹和总耗时。区分原式缓存和算式重排的收益 |
| [跃迁径向算符](../../src/apps/transition/common/single_particle_transition_element.f90) | 预计算 $r=c/c_0$ 及 $r^2$，比较 $(xc)/c_0$ 与 $xr$。保留带符号频率和各自的光速约定 | 核对双规范振幅、抵消敏感的弱线、筛选集合及跃迁总耗时 |
| [初猜尾部](../../src/apps/wfn-estimator/integrate_radial_tail.f90#L41-L43) | 同时需要 $E/c$ 和 $E/c^2$，比较两次除法、连续乘 $q$ 与分别乘 $q,q_2$ | 此处在径向循环外。核对衰减常数、幂指数和波函数，按实测收益决定是否重排 |
| [Breit 波数](../../src/apps/ci-solver/common/build_breit_bessel_kernels.f90#L59-L68)、质量反冲、$Z/c$ 与 QED | 区分重复缩放、仅缓存未命中时的计算和一次性前因子。可复用系数移至相应作用域 | 检查临界根式、缓存、矩阵、NMS/SMS 和 QED 分项。以实际调用频率排序 |

保留原表达式作为对照。涉及临界分支、相消、极端量级或可变分母时，不作机械替换。若倒数乘法改变临界区合法性或使中间结果失真，局部回退到原判定或原算式。沿用[现有编译约束](../../cmake/FortranProfiles.cmake#L25)，不启用全局 fast-math，也不引入低精度近似倒数。

**独立诊断（R8）。** [径向诊断入口](../../src/diagnostics/apps/mcdhf/common/scf_radial_assessment.f90#L70)传入同一原始光速。[残差计算](../../src/diagnostics/apps/mcdhf/common/radial_equation_defects.f90#L24-L46)以 `light_speed` 和局部 `c` 传递，在[区间](../../src/diagnostics/apps/mcdhf/common/radial_equation_defects.f90#L80-L81)与[导数](../../src/diagnostics/apps/mcdhf/common/radial_equation_defects.f90#L117)两处独立计算 $2c^2$ 和除法。保留这些独立表达式作交叉验证，登记为有意保留的重复公式。快照可恢复与完整 SCF 数值验收分别报告。

### 4.5 CI 冷算、恢复与跨语言兼容（R7）

- [冷算](../../src/apps/ci-solver/serial/read_ci_options.f90#L36-L39)取配置或默认光速。[Restart 配置](../../rust/src/application_config.rs#L446-L455)不走同一校验分支。恢复时先检查记录读取状态，再独立校验保存的 $c$ 有限且为正。覆盖零、负值、NaN、无穷及截断记录。串行与 MPI 均须在写头、建立复用身份、初始化积分表和装配矩阵前确定最终值，见[执行顺序](../../src/apps/ci-solver/serial/rci_main.f90#L117-L135)。
- 阶段 2–5 的结构迁移保持原始字段顺序、字节布局和精度，禁止序列化整个派生类型或追加倒数字段。交叉检查 [Rust 头偏移与缓存键](../../rust/src/ci_store.rs#L369-L443)、[Python 重打包](../../scripts/prepare_rci_matrix.py#L295-L305)及[矩阵校验](../../scripts/verify_rci_restart_matrix.py#L126-L128)。用旧文件、当前冷算、完整及部分恢复分别检查头解析、矩阵和下游本征对。
- [共享缓存入口](../../src/apps/ci-solver/common/ci_shared.f90#L41-L57)与普通 Restart 分开测。逐类记录物理可复用性、格式兼容性、现有策略是否授权、实际命中和结果一致性。Rust 部分角缓存和径向缓存的键包含可执行文件摘要，重编译可能自然失效。不得放宽 Plan 0038 授权来追求命中率。若优化改变矩阵或积分位型，先核实数值身份能否隔离，禁止新旧行混装。若现有格式无法安全隔离，暂缓该路径上线并单独评审版本迁移。

**两个决策点。** 冷算在写 Restart 头之前确定数值算法及身份，恢复按已验证的身份执行。表命中及 MPI 一致性确定后只选择缓存容量。不得因额度不足在写头之后改用其他算式。具体顺序、无缓存等价路径与终止条件见 [0043 第 5.1 节](plan-0043-radial-kernels-and-reciprocals.md#capacity)。

## 5. 共享物理公式

### 5.1 Fermi 核模型

[核 Coulomb 势](../../src/lib/core/nuclear_coulomb_potential.f90#L34-L42)与 [CI 核电荷密度](../../src/apps/ci-solver/common/build_nuclear_charge_distribution.f90#L32-L37)均求同一归一化因子。设 $r_{1/2}$ 为半密度半径，$a$ 为弥散参数，$x=a/r_{1/2}$。共享有限核对象保存同单位的两个长度、比值、平方、立方及原点交错级数，按原式计算

$$
D=1+\pi^2 x^2-6x^3 S_3(-r_{1/2}/a),\qquad
\rho_0=\frac{3Z}{4\pi D r_{1/2}^3}.
$$

保留独立计算 $r_{1/2}/a$ 的舍入点。势使用 $Z/D$，密度使用 $\rho_0$。点核跳过全部有限核除法。共享[表面厚度](../../src/apps/isotope/isotope_line_shift_main.f90#L932) $t=4a\ln3$ 和[逆换算](../../src/apps/isotope/isotope_line_shift_main.f90#L1179)，保留[拟合外半径](../../src/apps/isotope/common/fit_electron_density.f90#L19)中的半厚度。形变核径向矩积分、拟合与迭代仍归 isotope。

**MPI 与不完整核输入。** [MPI 核输入](../../src/lib/mpi/mpi_nucleus_input.f90#L22-L44)仅由 rank 0 调用串行读取器，随后广播已换算的质量、长度和其他核字段。广播完成后各 rank 用相同单位的参数构造所需派生量，避免仅在 rank 0 构造或重复换算。分别核对原始广播字段、归一化及势的位型。区分核类别与电荷、完整 Fermi 参数、已求值核势与密度三个层次。[wfn-merge 回读](../../src/apps/wfn-merge/orbital_readback.f90#L98-L106)仅掌握电荷与网格类别，计算原点指数不要求完整核对象。CI 恢复沿用已保存的势。网格、核势及光速的失效遵循 [0043 第 5 节](plan-0043-radial-kernels-and-reciprocals.md#lifetime)。

**质量与电荷分布（R9）。** [核数据读取](../../src/lib/core/nucleus_data_input.f90#L22-L37)用 `nuclear_mass_number` 是否为零选择点核或有限核，用 `nuclear_mass_u` 是否为零选择静止或有限质量。分别覆盖点核静止、点核有限质量、有限核静止、有限核有限质量四种组合。前一维核对势与原点指数，后一维核对反冲开关和质量因子。[resolve_ci_mass](../../src/apps/ci-solver/common/ci_config.f90#L24-L51) 保留非有限值检查、静止核冷算禁用反冲、冲突恢复拒绝、倒数溢出保护及有效开关报告。仅在需要质量修正时计算逆质量。

### 5.2 磁性与同位素可观测量

- 为 gj 和 hyperfine 提供 `calculate_lande_g_factor`。输入 $2J+1$、磁矩阵元 $M$ 和反常项矩阵元 $M_a$。对 $J>0$ 计算 $N_J=\sqrt{1/[J(J+1)]}$、$g_J=c_0N_JM$ 和 $\delta g_J=a_eN_JM_a$。逐项返回原值、修正及总值。保留 $J=0$ 的处理和原有矩阵元约定，禁止对零角动量求倒数。
- 同位素位移分别核对算符质量因子、经验 NMS、质量倒数差、上下能级差和同位素顺序。GHz、MHz、meV 三条路径对同一输入检查单位、符号和舍入。
- [未拟合接触项](../../src/apps/isotope/isotope_line_shift_main.f90#L852-L866)使用 4.9210908105 或其 GHz 缩放值。[拟合路径](../../src/apps/isotope/common/fit_electron_density.f90#L192-L201)显式组合 $2\pi Z/3$、原点密度与单位因子。先核查输入是否包含角向归一化、$Z$、密度单位和频率换算，再用相同密度比较首项。等价性未证实前保留两条路径，分别验收高阶矩和拟合输出。

**混合单位报告。** [串行](../../src/apps/isotope/serial/calculate_isotope_shifts.f90#L119-L120)和 [MPI](../../src/apps/isotope/mpi/calculate_isotope_shifts_mpi.f90#L150-L151)按 leading SMS 的绝对值选择整行单位。已在 [isotope 应用层](../../src/apps/isotope/common/isotope_mass_shift_report.f90)共享 `sms_mhz_output_limit_hz_u`，保留绝对值小于或等于 $10^8$ Hz u 时输出 MHz u、超过时输出 GHz u 的规则。此阈值只控制显示。NMS 仍输出 GHz u。

用正负两侧的边界值及相邻可表示值测试选择分支，特意让 total 与 leading 落在阈值两侧。检查三列的数值、格式和单位标签。让 [isotope-line-shift](../../src/apps/isotope/isotope_line_shift_main.f90#L1140-L1153) 读取同一报告中交替出现的 MHz u 和 GHz u 行，逐行归一到 GHz u 后再转换目标单位。保留未知单位报错，分别核对报表舍入前后的结果。

### 5.3 CI 自能与真空极化

[逐能级自能](../../src/apps/ci-solver/common/build_qed_self_energy.f90#L67-L70)和[自能积分表](../../src/apps/ci-solver/common/self_energy_integral_tabulation.f90#L44-L47)共享 $F_{\mathrm{SE}}Z_{\mathrm{eff}}^4/(\pi c^3)$ 的最后一步。有效电荷、占据、截断及拟合模型仍由调用方提供。以原除法为基线。若系数反复使用，按第 4.4 节评估局部预计算，不向全局对象加入 QED 专用高次幂。

[二阶](../../src/apps/ci-solver/common/build_second_order_vacuum_polarization.f90#L37-L59)和[四阶真空极化](../../src/apps/ci-solver/common/build_fourth_order_vacuum_polarization.f90#L39-L60)共享 $2c_0$ 等真空量，各自保留阶数、点核与有限核前因子。非默认光速下单独核对自能使用 $c$、真空极化使用 $c_0$。改变这一约定需另行论证。

### 5.4 Einstein A 换算与跃迁筛选

[输出截断](../../src/apps/transition/common/transition_output_cutoff.f90#L23-L39)直接使用 Einstein A 换算值。保持正速率分支先乘末态统计权重再除初态权重的次序，再用速率绝对值乘尺度，与截断值作大于或等于比较。存在 Babushkin 速率时两种规范都必须通过，沿用主速率确定的尺度。

阶段 3 核对正负速率、不等统计权重、单规范与双规范。覆盖换算后低于、等于和高于截断值，以及仅一种规范通过的情况。按初末态和多极类型比较保留与舍弃的条目集合，再比较保留条目的跃迁率。阶段 11 若更新换算因子，单列因边界移动而增删的跃迁。

<a id="joint-sequence"></a>
## 6. 联合实施顺序与退出条件

本表是两份计划的统一顺序。阶段号为联合编号，0043 的 S0–S4 是工作批次。原 0042 阶段 1 拆为 2、3，原阶段 2 对应 4，原阶段 3、4 合入 5，原阶段 5 对应 11。各子项独立构建、记录改动范围、比较前一验收版本及冻结基线，保留首差和未覆盖路径。阶段 0–8 已完成工程验收。9–11 待实施，后续计算与提交作业须另行授权。

| 联合阶段 | 主责 | 交付与退出条件 |
| --- | --- | --- |
| 0 冻结 · 已完成 | 0042 准备、0043 S0 | 封存原始代码、常数位型、输入、运行环境、旧快照及同布局独立冷算，核对比较器和内核计数。原版保留，见[基线记录](#corrected-b0) |
| 1 边界 · 已完成 | [0043 S0](plan-0043-radial-kernels-and-reciprocals.md#boundary) | 确认正阶逆幂读取补点，限制物理缩放上界，增加满支撑及换网格回归。重冻修正版 B0 并复测 S0，未改变求积与物理常数 |
| 2 固定常数 · 已完成 | [0042 验收](#stage-2) | 固定量只读化、迁移消费者与测试、核对增量编译和安装升级。保留五项换算的过渡入口。相对修正版 B0 的 8 组同布局对照与 4 组压力对照均为 0 ULP |
| 3 单位换算 · 已完成 | [0042 验收](#stage-3) | 统一通用单位换算、串行与 MPI 质量位移报告。隔离历史谱线值，移除初始化入口，分别对照修正版 B0 和阶段 2 |
| 4 相对论参数 · 已完成 | [0042 验收](#stage-4) | 迁移 10 处配置及其余缺省、诊断和恢复入口，核对范围保护、MPI、CI 原始字段及快照回放。保持每处原算式，单独运行完整 SCF |
| 5 共享公式 · 已完成 | [0042 验收](#stage-5) | 5.1 电荷和原点指数，5.2 核模型与广播后构造，5.3 磁性、同位素及 QED 公共公式。分项通过第 7 节跨程序回归，冻结 B1 |
| 6 派生量基础设施 · 已完成 | [0043 S1 验收](plan-0043-radial-kernels-and-reciprocals.md#stage-6)、[0024](plan-0024-adaptive-memory-management.md) | 分开网格生成与派生量准备，验证代次、手工网格、生命周期、实验容量和 MPI 共同回退。先验证原式与零新增容量 |
| 7.1 Breit 正幂 · 已完成 | [0043 验收](plan-0043-radial-kernels-and-reciprocals.md#stage-7-1) | 独立缓存，保留原除法，按字节上限整列回退 |
| 7.2 SCF 因子 · 已完成 | [0043 验收](plan-0043-radial-kernels-and-reciprocals.md#stage-7-2) | 两张表独立失效，保持原式，默认关闭 |
| 7.3 有界 Bessel 核 · 已完成 | [0043 验收](plan-0043-radial-kernels-and-reciprocals.md#stage-7-3) | 保留四槽及两道频率门槛，独立有界后备区，默认关闭 |
| 7.4 幂列评估 · 已完成 | [0043 验收](plan-0043-radial-kernels-and-reciprocals.md#stage-7-4) | 保留独立表，新增舍入回归。B2 已冻结 |
| 8 固定分母 | 0043 S2 | [已验收并冻结 B3](#stage-8-acceptance)。采用 8.1、光速派生量管理和 8.6–8.7 的固定量复用。保留 8.2–8.5 的敏感除法。阶段 9 未开始 |
| 9 常数核查 | [0042 第 4.4 节](#stage-9) | 核对常数来源、单位、派生量、消费者和敏感例外。取消 0043 S3 普通变量算式实验，不生成 B4 |
| 10 生产接入 | [0043 S4](plan-0043-radial-kernels-and-reciprocals.md#production)、[0038](plan-0038-ci-isotope-restart.md#n3-identity)、0024 | 分项决定生产范围、资源授权和数值身份。对选定组合重新验收，未通过的候选继续隔离。记录实际生产基准 |
| 11 常数版本决策 | 0042 | 以阶段 10 实际接入版本为独立对照。核实来源、版本、精度和旧换算路径，先逐项后组合评估，单列复用与历史复现影响。可以决定保留现值，不与算式或身份迁移一同测量 |

联合复审追踪：R1–R2 见第 4.4、6 节，R3–R6 见 0043 的边界、生命周期和生产接入，R7 见第 4.3 节，R8–R12 见第 5.1 节及 0043 的失效清单，R13 见第 7 节，R14–R15 见 0043 的计量与范围保护，R16–R17 见阶段 11 及页首修订记录。

<a id="joint-baselines"></a>
<a id="61-b0b4-统一基线与验收"></a>
### 6.1 B0–B3 统一基线与验收

| 基线 | 唯一含义 | 对照用途 |
| --- | --- | --- |
| B0 | 以[阶段 1 正式修正版](#corrected-b0)的同布局首轮冷算作为后续对照 | 原版与预验收候选仅供追溯。修复不计入优化收益 |
| [B1](#stage-5) | 阶段 5 完成结构迁移，物理常数和求值路径不变 | B1 对 B0 检查结构迁移 |
| [B2](#stage-7-4) | 阶段 7 完成逐位一致的原式复用，沿用 7.3 求解路径 | B2 对 B1 测缓存增量，另对 B0 |
| [B3](#stage-8-acceptance) | 已冻结的阶段 8 正式默认配置冷算 | 分别对修正版 B0、B1、B2 记录位差，对 8.1 检查新增位差 |
| B4（原计划，未生成） | 原拟用于阶段 9 敏感内核组合，随该实验取消 | 不作为阶段 10 或 11 的前置条件 |

B3 是本机工程回归基准，生产接入仍按阶段 10 评审。对实际选定的组合重新测量，阶段 11 以该版本单独对照常数变更，保留 B0–B3 原定义。

| 对照 | 记录与判据 |
| --- | --- |
| 结构迁移 | B1 对 B0、B2 对 B1 及其逐项增量均以同工具链、同布局逐位一致为目标。记录常数原式、编译期折叠与运行时值、binary64 十六进制位型和 ULP。基线本身不可重复时先定位波动，不以扩大容差代替调查 |
| 性能 | 按上表配对， 每次只改一组表达式。在相同硬件、编译参数、线程绑定、MPI 布局、输入和缓存条件下交替重复测量。检查优化报告和汇编中的除法、乘法及向量化。记录调用次数、内核和阶段耗时、完整作业墙钟时间、中位数与离散程度、内存及迭代次数。只对兼容版本分开统计冷算和命中，区分每步提速与迭代数变化 |
| 差异传播 | B3 与 B2、修正版 B0 比较。后续变更分别与实际起点和修正版 B0 比较。记录首差、差异数、最大 ULP、绝对差与适用时的相对差。追踪原点指数、核势、密度、径向积分、矩阵结构和顺序、目标根、残差、混合系数、P/Q 及第 7 节各性质。近零量和强抵消项重点看绝对差。相位或近简并混合另作态匹配分析，保留原始比较 |
| 选择实现 | 以可重复的实际效率收益为依据。若变化只涉及可解释的末位舍入，且满足事先按基线重复性与既有物理精度要求确定的分项判据，可以采用更快实现。逐位差异本身不否决优化。无法分辨收益时优先简单且数值风险低的实现，保留共享定义 |
| 暂停与回退 | 新浮点异常、临界分支翻转、根身份或收敛状态变化、矩阵结构或跃迁集合改变、性质精度无依据、差异无法归因或复用身份冲突时，暂停受影响的替换，定位后重新验证。不得仅凭总能量差小或孤立乘法更快放行 |

跨布局分开报告。只在同条件交错测量中报告配对差与离散度，不将不同批次的独立中位数差相加推算总收益。

**缓存与恢复。** 参照[现有复用身份](../implemented/design-0034-cache-restart-mcp-names.md)和 [Plan 0038](plan-0038-ci-isotope-restart.md#n3-identity)，仅对符合 [0043 身份边界](plan-0043-radial-kernels-and-reciprocals.md#identity-gate)的版本执行第 4.5 节恢复对照。异位优化的数值与性能验收不自动授予生产复用资格。阶段 11 区分纯报告换算与影响波函数、积分或矩阵的变更。后者须能判别原始物理输入与数值约定，无法确认时拒绝混用。

<a id="corrected-b0"></a>
### 6.2 阶段 0–1 实施与冻结记录

**版本。** 原版取 `0985662` 加当时工作树。正式修正版取 `4820fec6c378f13e8fa908a11f5913f86e9972ea` 加冻结时的工作树差异。以归档内 `meta/source.sha256` 及实际二进制为准。核对 1,982 项输入，除文档和回归测试外，相对原版的生产源码差异只有 [Hartree 正阶缩放](../../src/lib/core/hartree_yz_functions.f90#L117-L129)。先冻结构建输入和验收结果，再回填本文。未合并其他优化。

| 本地留存对象 | 压缩包 SHA-256 |
| --- | --- |
| 阶段 0 原始 B0 | `945a9deca4baed876a965aaab51e4b1b68836fda3acf8d93a8a984543bc1382f` |
| 阶段 1 独立验证与修正候选 | `97bed925812d9ce7b6fe32435181399b0b2ef0e2dd2b4f8d42887727b11a5bf1` |
| 阶段 1 修正版 B0，后续有效 | `24882ae284877f1cdb4ee015890633f77ca90cda06c9d1c9a659558997bc4bee` |

**对照口径。** GNU Fortran 16.2.1 Release `-O2`、OpenBLAS LP64、Open MPI 5.0.11。Ni I 53 和 1042 CSF，各有固定轨道和 SCF 后轨道、串行和双 rank，数学库与 OpenMP 各一线程。按归档 `runs/{53,1042}/{fixed,mpi,scf,mpiscf}/r1` 选取同布局参考，`r2` 为 R0 独立复跑。跨版本只忽略已核验的角生成号与 Restart 运行号。完整和部分续算使用副本。保留所有失败和负例，具体边界见 [0043 验收记录](plan-0043-radial-kernels-and-reciprocals.md#boundary)。

- `reports/cross.csv` 与 `logs/finalcheck.log` 记录原版对修正版、修正版独立复跑、修正版隔离计数各 8/8 通过。每套比较 184,680 个矩阵项、24 个求解位移、56 个目标能量及 8,728 个混合分量，最大差 0 ULP。最大 CI 残差二范数约 $7.11×10^{-13}$ Eh。历史 N3 对照另有 8/8 通过。16/16 组完整与部分续算逐字节复现本轮矩阵分片和 CIMIX。
- 53 例首轮 4f 方法 1 到达内部上限后改用方法 2，第 17 轮以 `both` 停止；1042 例为第 7 轮。双 rank 的 53 例首轮诊断行顺序有差异，同轮内容及重复次数一致。WFN（含 P/Q）、MIX、CIMIX、SCF 摘要及六组可比的 HFS、同位素与线移报告逐字节一致。固定 MPI 只跑 CI。1042 串行另验能级、gJ、径向密度、自然轨道和 M1/E2。性质比较限文件输出精度。
- `reports/constants.csv` 中 45 项位型复核一致，其中 21 项取自生产常数或初始化值，其余为探针表达式和历史字面值。修正版 1042 例的默认光速和 137.0 共 32 组快照核对载荷摘要，跨版逐项比较 WFN、MIX 和剔除角分片摘要后的控制数据。默认光速串行和双 rank 均完成本版 sweep-1 回放。串行自定义配置被入口拒绝，默认配置读自定义快照因光速不同在控制记录 4 被拒绝。未验证自定义 MPI 回放成功。
- 仅确认指定环境的程序复现和边界修正。未验证跨编译器、不同布局逐位一致或实验物理精度。本节为阶段 1 记录，阶段 2 的结果见下一节。

<a id="stage-2"></a>
### 6.3 阶段 2 实施和验收记录

**2027-01-02，范围限固定量。** 源修订为 `4820fec6c378f13e8fa908a11f5913f86e9972ea` 加工作树。主验收从[修正版 B0](#corrected-b0)复制独立源码，只叠加本阶段的 56 个代码、构建和测试路径（含迁出与新建文件）。归档中的 `meta/stage2.patch` 摘要为 `4189cbd33cb766e616e78236e5181f29da1c9b1f3c21271f599c9984ec6ebac0`。构建输入和结果先封存，文档随后回填。此为 B0 到 B1 之间的一次结构迁移。

| 落点 | 实施边界 |
| --- | --- |
| [physical_constants](../../src/lib/relatom_base/physical_constants.f90#L8-L30) | 以 B0 的 GRASP 参考字面值为准，定义真空精细结构常数及倒数、真空光速、CGS 量、电子与质子质量、Rydberg 量与反常磁矩近似。保留四个 `reference_*` 兼容名。原始出版版本及是否更新留到阶段 11 |
| [mathematical_constants](../../src/lib/relatom_base/mathematical_constants.f90#L7-L10) | π 取原式 `4*atan(1)` 的 real64 结果。两倍、四倍和平方分别沿用加法、乘 4 和自乘。核分布与核势保留原有乘积顺序。谱线程序的核径向矩单独使用 [legacy_moment_pi](../../src/apps/isotope/isotope_line_shift_main.f90#L1169-L1170) |
| Core 过渡入口（阶段 2 历史） | 当时 `physical_constants_initialization` 及 `radial_operations` 暂供调用，五项换算仍在运行时按原式赋值。阶段 3 已移除该过渡接口，见[现行用法](#stage-3) |
| [测试](../../test/f2018/library_modules.f90#L16-L48) | 17 项编译期量和 5 项初始化换算对照独立 binary64 参考，保留自定义光速。氢样测试独立核对 π；Bessel 夹具通过改变工作光速得到 1.25 的比例。核数据探针使用真实换算并由 Python 独立推导预期值。原有人工 Einstein A 与能量输出换算夹具在阶段 3 迁移 |

**构建与集成。** GNU Fortran 16.2.1、Release `-O2`、OpenBLAS LP64、Open MPI 5.0.11。主对照使用 B0 同一 Rust 静态库。全新构建、已有 Core 模块目录升级、[外部安装与旧接口清理](../../test/test_base_install.py)、[790 点及 149 轨道独立编译](../../test/standard_grasp/alternate_capacity.py)均通过。初次工作树快照的 CI Rust 代码缺 `release_buffers` 和 `release_block`，未修改该并行工作。后续快照配套方法齐备后重新构建，另做同一批 CI 改动下的迁移前后对照。最新一次集成构建只核对构建，数值结论限于实际参加对照的两套快照。

**验收结果。** 在同一布局比较 53、1042 CSF 的固定轨道与 SCF 后轨道，串行及双 rank 各自对照。仅排除角分片代次和 Restart 运行号。

- 迁移版对修正版 B0、迁移版同二进制复跑、工作树集成前后及集成版对 B0 各 8/8 通过。每套含矩阵 184,680 项、行位移 4,380 项、分片对角和 36 项、求解位移 24 项、56 个目标根能量和 8,728 个混合分量，最大差 0 ULP。最大 CI 残差二范数约 $7.11×10^{-13}$ Eh。另有 [0043 满支撑回归](plan-0043-radial-kernels-and-reciprocals.md#boundary) 4/4 通过。
- WFN（含 P/Q）、MIX、CIMIX、SCF 摘要及适用的 HFS、同位素和谱线报告逐字节一致。SCF 逐轮核对行内容与次数，53 与 1042 例分别在第 17 和 7 轮达到 `both`。固定 MPI 只做 CI。1042 串行的能级、gJ、密度、自然轨道和 M1/E2 也与 B0 一致。16/16 组完整和部分恢复逐字节复现本版冷算结果。
- B0 登记的 45 项位型全部匹配，含探针表达式和旧字面值。核验 32 组快照，逐项比较载荷及排除角分片摘要后的控制记录。默认光速的串行和 MPI 本版回放通过，保留第 4.3 节自定义光速回放限制。
- 选测 CTest 共 43 项，42 项通过。唯一失败 `f2018_library_source_style` 与 B0 的 20 条诊断逐字节一致，来自 `ci_cache_io` 的 19 个接口和 `angular_screening` 的 1 个接口。应用源码风格检查通过。未声称全套 CTest 通过或物理精度改善。
- 阶段 2 本地证据包 SHA-256 为 `88676ffda2f67e5180b1894d9a0e4a2d9b4fc3aad0c32d404a07ea33bf537a6e`。见 `logs/summary.log`、`reports/phase2-*.csv`、`reports/live-*.csv`、`reports/constants.csv` 和 `logs/ctest*.log`。阶段 3 未启动。

<a id="stage-3"></a>
### 6.4 阶段 3 实施和验收记录

**2027-01-02 · 范围限单位换算。** 以[阶段 2](#stage-2)隔离源码为底稿，叠加 58 个代码、构建和测试路径。另取工作树集成快照，覆盖同期 CI 变更。工作期间 HEAD 从 `4820fec` 前进到 `2b7cb13`，按实际源码清单识别构建。主对照与 B0、阶段 2 使用同一 Rust 库，集成前后使用各自配套的同一新版库。未改工作光速、输入配置、网格初始化、求解器、缓存身份或文件协议。B0 保持有效，阶段 3 验收时尚未启动阶段 4。

**调用迁移。** [atomic_unit_conversions](../../src/lib/relatom_base/atomic_unit_conversions.f90) 提供 15 个编译期换算量和 3 个逐元素函数。移除旧 Core 过渡模块及其初始化过程。外部调用方应删除旧 `use` 和 `call initialize_physical_constants`，直接导入所需换算量并重新编译。原状态模块的五个换算名称只读重导出。旧构建目录和安装前缀均清理失效的模块文件。

| 路径 | 保持的数值行为 |
| --- | --- |
| [能量和频率](../../src/lib/relatom_base/atomic_unit_conversions.f90#L10-L20) | 通用程序共用 219474.63137016 cm⁻¹/Hartree。Einstein A/B 保留 CGS 表达式，波长仍为 10⁸ 除以波数。截断保留正速率权重顺序、包含等号和双规范同时通过的条件 |
| [核输入](../../src/lib/core/nucleus_data_input.f90#L23-L38)和 [HFS](../../src/apps/hyperfine/common/hyperfine_nuclear_factors.f90#L20-L35) | 零质量仍选静止核，正质量除以电子质量。核磁子与约化磁偶极矩分别保留原式，后者先乘 0.5 和电子质量，再除以质子质量与真空光速的乘积 |
| [质量位移](../../src/apps/isotope/common/isotope_mass_shift_report.f90) | 先在原子单位中形成 leading、total−leading、total，分别依次乘电子质量、Hartree 波数、cm/s 光速，再对整行缩放。只由 leading 的绝对值决定 SMS 单位，阈值 10⁸ Hz u 包含等号。串行与 MPI 共用实现 |
| [电子密度拟合](../../src/apps/isotope/common/fit_electron_density.f90#L61-L63)和[谱线后处理](../../src/apps/isotope/isotope_line_shift_main.f90#L49-L56) | 密度仍除以 Bohr 体积，场移因子仍按原先顺序从 GHz 尺度开始相乘。谱线局部以 `legacy_*` 保留 219474.63136320、1822.888485、241.798926、三种 NMS 波数换算和两种接触项字面值。meV 接触项仍最后除以旧频率因子，逐行 MHz u 读回仍除以 1000。保留短 π 和独立千分比 |

**同布局回归。** GNU Fortran 16.2.1、Release `-O2`、OpenBLAS LP64、Open MPI 5.0.11，沿用 Ni I 53 与 1042 CSF、固定及 SCF 后轨道、串行及双 rank。每次从独立目录冷算。各行分别统计，不把重用的基准重复计作不同物理样本。

| 对照 | 每套通过 | 矩阵项 | 根能量 | 混合分量 | 求解位移 | 最大差 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 阶段 3 对修正版 B0、对阶段 2、同版复跑 | 各 8/8 | 184,680 | 56 | 8,728 | 24 | 0 ULP |
| 集成版对 B0、对阶段 2、对同源迁移前版本 | 各 8/8 | 184,680 | 56 | 8,728 | 24 | 0 ULP |
| 阶段 3 满支撑对 B0、对阶段 2 | 各 4/4 | 180,308 | 36 | 7,668 | 20 | 0 ULP |

- 常规冷算最大 CI 残差二范数约 $7.11×10^{-13}$ Eh。逐轮核对 SCF 行内容与次数，53、1042 例仍在第 17、7 轮达到 `both`。WFN（含 P/Q）、MIX、CIMIX、适用的 HFS、同位素及谱线输出逐字节一致，固定 MPI 仅跑 CI。16/16 组完整与部分恢复逐字节复现本版冷算结果。32 组快照核对载荷和控制记录，默认值回放与自定义光速限制同阶段 2。
- 1042 串行另核对能级、gJ、密度、自然轨道和 M1/E2 CSV。三版的 45 项登记位型全部相同（31 个生产参数、9 个历史字面值、5 个探针表达式）。独立探针的 516 个核因子、256 个拟合及残差值、4,097 个质量位移换算值与 432 个截断判断合计 5,301 项，三版逐位一致。混合 MHz u/GHz u 记录覆盖三种输出单位、两种混合来源、相对论开关与拟合开关，共 24 套报告逐字节一致。
- [换算位型](../../test/f2018/library_modules.f90#L17-L58)、[SMS 边界](../../test/ris4/mass_shift_units.f90)、[跃迁边界](../../test/transition_rate_cutoff.f90)等 34 项串行和 10 项 MPI CTest 全通过。全新构建、增量升级、安装调用和替代容量通过。初次隔离副本脚本误改 CI 选根导入，修正脚本后重新构建通过。单独运行共享库风格检查，仍有两个基准中相同的 20 条既有诊断。未运行全套 CTest，未据此评价实验精度或加速。
- 阶段 3 本地证据包 SHA-256 为 `6289e718e9bd2ceaf0fd407974c0e45d9e21df174c6f64b0017bd3374465ae4b`。查阅 `meta/phase3.patch`、`meta/isolated.sha256`、`meta/live.sha256`、`reports/results.csv`、`logs/compare.log`、`logs/unitprobe.log` 及两份 CTest 日志。

<a id="stage-4"></a>
### 6.5 阶段 4 实施和验收记录

**2027-01-02 · 运行时光速。** 从[阶段 3](#stage-3)的隔离源码开始，只叠加 82 个代码、构建与测试路径。另在 `2b7cb13` 加同期 CI 开发的工作树取迁移前后快照，核对差异为同一批 82 个路径。主对照沿用 B0 的 Rust 库，集成对照共用与当前 CI 源码配套的库。阶段 4 验收时尚未进入阶段 5，B1 当时未冻结。

**接口迁移。** [relativistic_parameters](../../src/lib/relatom_base/relativistic_parameters.f90) 持有进程内唯一受保护实例。移除 `atomic_calculation_state` 中的可写光速。外部调用方应改用 `initialize_relativity(c)` 和 `relativity%speed_of_light_au` 并重新编译。10 处配置、wfn-merge 真空缺省、CI 恢复和 13 个原直接赋值测试均已迁移。估算器只在读取最终配置后初始化一次。配置键和真空默认值不变。

- 纯读取函数返回按原式生成的 $q=1/c$、$c×c$、$q×q$、$c+c$、$(2×c)×c$。倒数平方只登记位型，连续除法保持原样。保留 $E/c$、$h/(2c)$、单电子积分负系数的符号顺序和 $x×c/c_0$。跃迁只将原有括号中的 $c/c_0$ 提至对应循环前。未重写核耦合、临界根式或 QED 公式。
- 先检查有限正值，在局部对象按分量检查范围，最后整体替换。不可安全预计算时，只有请求该量才执行原式。首轮陷阱测试发现最小次正规数的 $c+c$ 也可触发下溢，已跳过次正规输入的两倍预计算。[边界回归](../../test/f2018/relativity_state.f90)覆盖极值、阈值两侧、回退和连续切换。开启 invalid、zero、overflow、underflow 陷阱复测通过，外部直接写分量的编译负例按期拒绝。极端光速仅验证初始化及指定回退，不保证所有物理内核可处理。
- [MPI 核对](../../src/lib/mpi/mpi_relativity.f90)在计算选项确定或 CI 恢复后比较 6 个 binary64 位型和 5 个可用标志，不调用回退。核对数据仅用于进程间检查。[CI 记录](../../src/apps/ci-solver/common/rci_restart_records.f90)只写原始光速，读入临时量并检查读状态、有限性和正值，完成头读取后重建。[SCF 快照](../../src/diagnostics/apps/mcdhf/common/scf_snapshot.f90)保持六字段格式和校验语义。Rust 与 Python 仍读取同一原始字段，未修改文件、配置或缓存协议。

**逐位对照。** GNU Fortran 16.2.1、Release `-O2`、OpenBLAS LP64、Open MPI 5.0.11。Ni I 53 和 1042 CSF，固定轨道与独立 SCF，串行和本机双 rank 各自对照。主回归关闭共享复用和角数据导入。下表按每套独立统计。

| 对照 | 通过 | 矩阵项 | 根能量 | 混合分量 | 求解位移 | 最大差 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 阶段 4 对修正版 B0、对阶段 3、同版复跑 | 各 8/8 | 184,680 | 56 | 8,728 | 24 | 0 ULP |
| 集成版对修正版 B0、对阶段 3、对同源迁移前版本 | 各 8/8 | 184,680 | 56 | 8,728 | 24 | 0 ULP |
| 满支撑对修正版 B0、对阶段 3 | 各 4/4 | 180,308 | 36 | 7,668 | 20 | 0 ULP |

- 常规冷算最大 CI 残差二范数约 $7.11×10^{-13}$ Eh。逐轮 SCF 行内容与次数一致，53 例保留 4f 内层回退，第 17 轮达到 `both`，1042 例第 7 轮达到 `both`。WFN（含 P/Q）、MIX、CIMIX 及适用的 HFS、同位素和线移文件逐字节一致。固定轨道 MPI 仅测 CI。1042 串行另核对能级、Landé、密度、自然轨道及跃迁 CSV。报表一致只覆盖输出精度。
- 16/16 组完整和部分恢复重现本版冷算分片及 CIMIX。另以 $c=137.0$ 在三版分别冷算 53 CSF，两种布局各自逐位一致。新版从三版各自截去末三行的副本恢复，6/6 复现原分片与 CIMIX。[恢复测试](../../test/f2018/rci_restart_position.f90)还检查预先更换光速后的重建。零、负数、NaN、无穷及截断字段在两布局均被拒绝。双 rank 同一运行中光速不同的分片也被拒绝，未改写原分片。
- 32 份默认与自定义快照核对载荷、控制记录及摘要，角分片哈希分别验证。新版回放两个旧版本默认首轮快照，两种布局共 4 次，每次匹配 16 条密度、590 条场和 3 条乘子记录。自定义回放入口、默认配置读自定义快照、核电荷不匹配、损坏清单均按预期拒绝。完整轨迹来自独立冷算。
- 另在 53 CSF 串行私有缓存比较 5 组与各自禁用缓存的冷算。阶段 3 写入后新版未命中，按当前身份回退。新版写入后同版读取验证 pairs 和 angular，Slater、Breit1、Breit2 均命中。切换到 137.0 后仅验证到 angular，三类径向均未命中。五组矩阵及本征对均逐位一致。保持 0038 的授权与预算，不据此推断其他缓存路径。
- 45 项常量和表达式位型与两基准一致。8 次运行时输入的六项位型与原式一致。最终全新构建、39 项串行与 10 项 MPI CTest、安装调用和替代容量通过。应用风格通过，共享库仍有两基准相同的 20 条既有诊断。未跑全套 CTest，未评估跨编译器重现性、实验精度或速度。
- 本地证据包 SHA-256 为 `bb25a50f3e59707d3a380e82ec2ee3313008dae95bfc73edf21d7f5a8333f0af`。查阅 `meta/phase4.patch`、`meta/isolated.sha256`、`meta/control.sha256`、`meta/live.sha256`、`reports/speed.csv`、`reports/results.csv`、`logs/compare.log`、`logs/cross*.log`、`logs/bad*.log`、`logs/ctest.log` 及 `logs/ctest-mpi-final.log`。

<a id="stage-5"></a>
### 6.6 联合阶段 5 实施、验收与 B1 冻结

**2027-01-02 · B1 已冻结。** 使用 [阶段 4](#stage-4) 隔离源码和修正版 B0 的 Rust 静态库。5.1、5.2 分步增量构建并分别保存程序和结果，5.3 全新构建。以 5.3 的同布局首轮冷算为 B1，后续 S1 同时对照 B1 和修正版 B0。正式工作树为 `2b7cb13` 加本地改动。另以同期 CI/Rust 源码和配套库集成构建。37 个不同的代码、构建和测试路径在隔离版、集成快照和正式工作树逐文件一致。阶段 5 验收时尚未进入联合阶段 6。

**5.1 电荷、耦合与原点指数。** [coulomb_parameters](../../src/lib/relatom_base/coulomb_parameters.f90) 显式接收电荷及所需的光速参数。Thomas–Fermi 保留减去 $N-1$，MCDHF 保留加上整数 $-N+1$。直接除法和预先求逆后相乘使用不同入口。有效电荷、核电荷和渐近电荷仍由各调用方提供。串行与 MPI 基组、估算器、跃迁及双正交初末态共七处共用原点指数。有限核取绝对值，点核允许根号内为零。能量估算保持严格小于和原回退，wfn-merge 保留临界预检。文件诊断及 MPI 退出仍由调用方处理。

**5.2 Fermi 核模型。** [fermi_nucleus](../../src/lib/core/fermi_nucleus.f90) 从同单位的完整参数构造局部值。串行读取或 MPI 广播完成后，由实际需要核势或密度的过程构造，不引入持久缓存。点核跳过有限核构造，CI 恢复直接使用记录中的势。比值与反向比值各自做除法，复用平方、立方和原点级数的定义。核势保留先求带符号修正再相加，密度保留原减法和乘法次序。表面厚度、半厚度及逆换算也各自按原式计算。

**5.3 磁性、同位素和 QED。** [lande_factors](../../src/lib/core/lande_factors.f90) 统一 gj 和串行、MPI 超精细程序的归一化、原值、反常修正及总值。零角动量不取倒数，保留原输出筛选。[谱线程序](../../src/apps/isotope/isotope_line_shift_main.f90) 共用上下能级波数差和未拟合接触项缩放，保留质量顺序、经验 NMS、单位与拟合路径。[qed_scaling](../../src/apps/ci-solver/common/qed_scaling.f90) 统一两处自能末步，仍除以 $\pi c^3$。二阶、四阶真空极化共用 $c_0+c_0$，各阶各核型前因子不变。未引入倒数乘法替换。

**同布局逐位对照。** GNU Fortran 16.2.1、Release `-O2`、OpenBLAS LP64、Open MPI 5.0.11，OpenMP 和 BLAS 各一线程。Ni I 53 和 1042 CSF，固定轨道及独立 SCF、串行和本机双 rank。主回归关闭共享缓存及角数据导入。每项分别与表中每个参考版本比较，不跨布局汇总位差。

| 版本 | 参考 | 常规 | 满支撑 | 最大差 |
| --- | --- | ---: | ---: | ---: |
| 5.1 | 修正版 B0、阶段 4 | 各 8/8 | 各 4/4 | 0 ULP |
| 5.2 | 修正版 B0、阶段 4、5.1 | 各 8/8 | 各 4/4 | 0 ULP |
| 5.3 即 B1 | 修正版 B0、阶段 4、5.2 | 各 8/8 | 各 4/4 | 0 ULP |
| 工作树集成版 | 修正版 B0、阶段 4、B1 | 各 8/8 | 未另跑 | 0 ULP |

- 每套常规对照 184,680 个矩阵项、56 个根能量、8,728 个混合分量和 24 个求解位移。每套满支撑分别为 180,308、36、7,668、20。最大 CI 残差二范数约为 $7.11×10^{-13}$ 和 $7.34×10^{-13}$ Eh。各步同一程序两次常规冷算也均为 0 ULP。首次 5.1 复制时链接尚未结束，整轮剔除，采用链接完成后逐文件核对并重跑的 `51a`。
- SCF 逐轮行内容和次数一致，53 例保留 4f 内层回退，第 17 轮达到 `both`，1042 例第 7 轮达到 `both`。WFN 含 P/Q、MIX、CIMIX 和适用的 HFS、同位素和线移文件逐字节一致。固定轨道 MPI 仅测 CI。1042 串行另查能级、Landé、密度、自然轨道及跃迁 CSV。报表只证明输出精度。
- 每步 16/16 组完整与部分恢复重现本版分片和 CIMIX，各查 32 份默认及自定义快照。B1 另回放两个旧版本的默认首轮快照，两布局各匹配 609 条密度、场和乘子记录。三版 $c=137.0$ 的 53 CSF 冷算结果同布局逐位一致，6 组旧版及当前截断分片恢复通过。私有缓存 5 组与各自冷算一致，阶段 4 到 B1 径向未命中，同版同光速三类命中，改变光速后三类未命中。未改变 0024 额度或 0038 身份及授权。
- 四种核类别与质量组合均核对 Thomas–Fermi 初猜文件和独立固定轨道 CI。静止核关闭两种反冲，有限质量保留请求。[MPI 核输入测试](../../test/f2018/nucleus_data_mpi_probe.f90) 按位比较广播字段、两种归一化和三个采样点的势。[公式回归](../../test/f2018/shared_physics.f90) 另测临界等号、超临界、有限核、厚度与磁性等。
- 三版独立探针的 9,540 项逐位一致，包括两种光速下点核和有限核各 590 点的势、电荷密度、二阶与单列四阶真空极化，以及 100 个自能末步样本。改变光速后真空极化不变，自能随计算光速变化。另从实际轨道和网格检查最高主量子数 3 和 8 的 124 个自能表项，含 28 个零值。未单独导出全部逐能级占据权重。
- 45 项常量与表达式登记、5,301 项换算与拟合探针逐位一致。24 组混合单位报告和 12 组实算报告覆盖 GHz、MHz、meV、拟合开关和两种质量顺序，各版本输出一致。径向密度已含 $1/(4\pi r^2)$。对 $Z=28$ 的 32 个相同原点密度样本，历史 GHz 接触项和拟合首项最大相对差约 $4.45×10^{-12}$，属于原有公式差异。保留两路，不能把首项当作含高阶矩的总拟合因子。
- 52 项串行与 12 项 MPI 筛选回归通过，覆盖估算、双正交、波函数合并及质量检查、核输入、QED、跃迁、HFS、同位素、安装和替代容量等。应用风格通过，共享库风格仍有两个基准相同的 20 条既有诊断。未运行全套 CTest，未评估跨环境重现性、实验精度或加速。历史波数、质量比、接触项、meV 及各波数换算值仍限谱线程序使用。常数版本选择留给阶段 11。

**冻结材料。** 本地 B1 证据包 SHA-256 为 `53422728a01dd292a86e1165618248d444605371b4e9b8cbe57ade0eb21dc680`，清单 18,199 项。根目录 `runs` 中同布局的 `r1` 是 B1，`51a`、`52`、`53` 各自保存 `reports/results.csv` 和 `logs/compare.log`。另见 `meta/isolated.sha256`、`meta/live.sha256`、`reports/live.csv`、`reports/contact.csv`、`probe`、`logs/seal.log`。源码补丁 51、52、53 按实施顺序排列，54 仅是补充测试。

<a id="stage-6"></a>
### 6.7 联合阶段 6 实施和验收记录

**2027-01-02 · S1 基础设施已完成。** [0043 第 6.4 节](plan-0043-radial-kernels-and-reciprocals.md#stage-6)统一保存实施细节、计量口径及证据包摘要。运行时光速、网格与核势分别维护代次。常规初始化和直接恢复均先清旧状态，CI 保留原始网格和已保存势。原四槽在复用前核对输入，串行与 MPI 使用同一失效规则。正式程序新增表容量为零，非零整列和分配失败只在独立测试验证。不修改求值规则、授权或文件身份。

相对修正版 B0 和 B1 各 8 组常规、4 组满支撑、12 组 Breit 变体均为 0 ULP。16 组恢复与 32 份快照通过，串行与 MPI 去重后共 64 项筛选回归通过。阶段 6 验收时 B1 保持冻结，尚未开始阶段 7。

<a id="stage-7-1"></a>
### 6.8 联合阶段 7.1 实施和验收记录

**2027-01-02 · Breit 正幂缓存通过独立实验。** [0043 第 6.5 节](plan-0043-radial-kernels-and-reciprocals.md#stage-7-1)记录源码、容量、逐阶命中、耗时、内存和证据包。只在 CI 第 1、2 组预表复用直接整数幂，保留零阶和全部直接除法。没有把 Core 的递推幂列作为等价数据源。默认上限零，实验上限每 rank 128 KiB。

相对修正版 B0、B1 和阶段 6 各 8 组常规、4 组满支撑和 12 组 Breit 变体均为 0 ULP。两例固定轨道的预表偏移、键和值逐字节一致。Ni I 53、1042 CSF 每 rank 分别计费 42,768、33,344 B。相对阶段 6，串行 CI 总耗时配对中位降幅分别为 15.64%、8.43%，双 rank 为 4.26%、2.87%。结果限本机冷算，生产采用待阶段 10 评审。7.1 验收时尚未实施 7.2，B2 未冻结。

<a id="stage-7-2"></a>
### 6.9 联合阶段 7.2 实施和验收记录

**2027-01-02 · 两张 MCDHF 表已完成实验验证，默认关闭。** [0043 第 6.6 节](plan-0043-radial-kernels-and-reciprocals.md#stage-7-2)记录构造及刷新条件、逐位对照、内存和计时。网格表沿用原有导数比和步长，核势表直接除以计算光速。光速或核势变化只使第二列失效。未改变乘除次序或引入倒数乘法。

Ni I 相对修正版 B0、B1 和 7.1 分别为常规 8/8、满支撑 4/4，最大 0 ULP。¹¹⁴Cd I AS2 四版均在第 28 轮达到 `both`，WFN、MIX、摘要及逐轮输出一致。590 点时每 rank 计费 9,800 B。Ni I 53 CSF 的非零调用回放耗时降低 6.04%，完整程序未显示稳定收益。保留实验路径，默认启用待阶段 10 评审。7.2 验收时尚未进入 7.3，B2 未冻结。

<a id="stage-7-3"></a>
### 6.10 联合阶段 7.3 实施和验收记录

**2027-01-02 · 有界 Breit Bessel 核缓存通过实验验收。** [0043 第 6.7 节](plan-0043-radial-kernels-and-reciprocals.md#stage-7-3)保存逐阶计数、计费、交错计时及证据包。只在缺失的 CI 第 1、2 组预表填充时启用扩展区。保留原四槽、工作光速直接除法、两道频率门槛、级数与递推顺序。命中将波数和两条核数组一起恢复到原槽。转收缩前释放，类型 3–6 沿用原路径。

Ni I 对修正版 B0、B1、7.2 各 8 组常规、4 组满支撑及 12 组 Breit 变体均为 0 ULP。三基准及两种实验容量的预表逐字节一致。容纳当前秩全部候选时，53 和 1042 CSF 的 CI 总耗时配对中位降幅分别为串行 39.35%、26.72%，双 rank 9.59%、7.46%。仅容纳 3–4 个条目时预表变慢。默认关闭，阶段 10 再评审生产容量。7.3 验收时尚未进入 7.4，B2 当时未冻结。

<a id="stage-7-4"></a>
### 6.11 联合阶段 7.4 实施与 B2 冻结

**2027-01-02 · 保留独立幂表，B2 已冻结。** [0043 第 6.8 节](plan-0043-radial-kernels-and-reciprocals.md#stage-7-4)记录逐列位型、负对照、共享原型、计时及资源口径。Core 的乘法下一阶与 Breit 的直接整数幂在两例均有最大 2 ULP 差异。仅共享直接幂时计算结果逐位一致，但每 rank 只少分配 42,408 或 32,984 B，另需 84 B 有效标志，未缩小 Core 固定表。32 对 CI 总耗时中原型仅 12 对更快。求解器保留 7.3 原式与独立生命周期，新增[单位脉冲回归](../../test/f2018/breit_power_cache.f90#L94-L139)。

B2 相对修正版 B0、B1 和 7.3 各 8 组常规、4 组满支撑和 12 组 Breit 变体均为 0 ULP。Ni I 53、1042 CSF 的固定轨道 CI 相对 B1 的累计耗时降幅分别为串行 46.05%、20.30%，双 rank 12.27%、6.56%。这些收益来自此前的缓存组合。B2 以独立重建的首轮同布局冷算为准，实验容量与 7.3 一致，未变更生产默认值。证据包内的 `meta/B2.json` 记录源文件、构建产物、输入与结果身份。

<a id="stage-8-1"></a>
### 6.12 联合阶段 8 首项 · Breit 逆幂隔离实验

下文记录隔离版结果。后续正式实现见[第 6.21 节](#breit-inverse-integration)。

**2027-01-02 · 完成差异定位与性能筛选，保留 B2。** [0043 实验记录及证据索引](plan-0043-radial-kernels-and-reciprocals.md#stage-8-1)覆盖逐次倒数、缓存并复制、缓存并直接读取三种实现。仅在独立副本中改动 Breit Hartree Z 正阶归一化。光速及派生量、共享公式、正式源码和默认预算未变。

对修正版 B0、B1、B2 分别按同布局核对。8 组常规冷算的 56 个目标能量逐位一致，202/184,680 个矩阵项和 4,074/8,728 个混合分量发生位差。原始 P/Q、SCF 收敛和态对应关系未变。高精度 HFS、同位素因子及部分跃迁率有差异。直接读列在两例固定轨道串行 CI 中分别节时 7.20%、3.57%，双 rank 总耗时收益尚不稳定。

本项通过隔离与可重复性检查，未达到逐位等价。尚无预先约定的分项物理容差，保留直接读列候选供复核。继续执行 0024 的原有授权及 0038 的身份隔离要求，实验产物禁止用于生产恢复。S2 其余项待评估，未冻结 B3，未进入阶段 9。

<a id="stage-8-2"></a>
### 6.13 联合阶段 8.2 · Breit 有限频率平方倒数

**2027-01-02 · 暂保留原式。** [0043 实施与验收](plan-0043-radial-kernels-and-reciprocals.md#stage-8-2)在 B2 上独立增加平方倒数列，并在 8.1 上复用二阶逆幂。每进程分别新增 4,712 B、0 B。两版各对修正版 B0、B1、B2 和 8.1 做 32 组同布局比较。8 组常规的 56 个目标能量均逐位相同。单项对 B2 有 24 个矩阵项改变，混合分量相同。组合对 8.1 有 17 个矩阵项、529 个混合分量改变，部分 HFS 和同位素因子有位差。

末轮串行单项总节时 0.88%、0.55%，叠加 8.1 后增量为 0.51%、0.30%，均有变慢轮次。保留 8.1 单项供后续筛选，8.2 暂不纳入组合。正式代码、运行时光速、预算、数值身份和 B2 均未变。B3 未冻结，未进入阶段 9。

<a id="stage-8-3"></a>
### 6.14 联合阶段 8.3 · Breit 剩余级数固定分母

**2027-01-02 · 暂保留原除法。** [0043 实施与验收](plan-0043-radial-kernels-and-reciprocals.md#stage-8-3)在 B2 和 8.1 上分别预计算正负偏移的 128 项倒数。只改级数项的除法，每进程载荷 47,104 B，从原 Bessel 实验预算内扣费。对修正版 B0、B1、B2、8.1 和 8.2 两个版本共完成 384 次同布局对照。常规 56 个目标能量逐位相同。单项相对 B2、组合相对 8.1 分别改变 84、96 个矩阵项及 1,319、3,064 个混合分量，部分高精度性质和跃迁率也有变化。

实际插桩样本的停止项数相同，临界夹具中有 50/3,678 个样本提前或延后一项。常规串行级数重放节时 23%–26%，约 1 ms，完整 CI 未显示稳定加速。暂不纳入 B3，继续保留 8.1 单项。正式求解器、共享常数、光速、预算和 B2 未变，B3 未冻结，未进入阶段 9。

<a id="stage-8-4"></a>
### 6.15 联合阶段 8.4 · MCDHF 轨道占据权重

**2027-01-02 · 暂保留原除法。** [0043 实施与验收](plan-0043-radial-kernels-and-reciprocals.md#stage-8-4)分别验证对角项、选中组、共用倒数和分阶段重用同一标量。主候选接 B2 或 8.1 CI，对照修正版 B0、B1、B2、8.1 和 8.2、8.3 的单项及组合结果，共 96 次同布局比较。四组 Ni I 的收敛轮次、方法与节点不变。目标能量在 1042 CSF 双 rank 的 SCF 和 CI 均有 9 个改变，最大 2 ULP。Cd I AS2 四 rank 均第 28 轮收敛，7 个 SCF 目标能量中 1 个相差 1 ULP，混合分量最大绝对差 3.23e−10。

每个活动游标增加 8 B。主候选在 Ni I 两例串行分别慢 0.26%、0.43%，双 rank 分别慢 0.16%、快 0.25%。没有稳定收益，暂不纳入 B3。正式代码、共享常数、光速、预算及持久化身份未变。B2 保持冻结，未进入阶段 9。

<a id="stage-8-5"></a>
### 6.17 联合阶段 8.5 · 光速与径向网格量

**2027-01-02 · 保留原除法。** [0043 实施与验收](plan-0043-radial-kernels-and-reciprocals.md#stage-8-5)在独立副本评估核势、光速与步长因子、Breit 波数和初猜尾部，核对修正版 B0、B1、B2 及 8.1–8.4 可比结果。Ni I 常规固定轨道 CI 与 B2 逐位相同。SCF 优化后，28 个 SCF 根中 19 个、28 个 CI 根中 9 个改变，最大 2 ULP。Cd I AS2 第 28 轮达到原停止条件，1/7 个根相差 1 ULP。

**波数须保留原求值顺序。** 53 CSF 定向冷算在光速 137、频率比例 `6.942758817455025e-10` 下，乘倒数使波数低 1 ULP 并跨过 Bessel 清零阈值。闭壳位移导致 5 个绝对能量偏移约 4.96e−5 Eh。独立复跑重现，原判定附近恢复除法后本例逐位相同。临界样本与常规结果分开验收。没有稳定端到端收益，暂不纳入 B3。正式源码、参数身份、默认预算和 B2 未改，未进入阶段 9。

<a id="light-speed-consumers"></a>
### 6.18 正式工作树中的光速派生量接入

沿用 [relativistic_parameters](../../src/lib/relatom_base/relativistic_parameters.f90) 管理运行时光速和派生量。Dirac 网格系数读取 `twice_speed_of_light()`，单电子质量项读取 `twice_speed_of_light_squared()`。原点解、MCDHF 轨道能量上界及初猜求解器使用 `square_first=.true.`，在缓存不可用时保留先平方后加倍的历史顺序。初猜求解器在匹配循环外取得上界常量。未增加缓存字段，MPI 位型记录和持久化格式不变。

保留 [8.5](#stage-8-5) 的敏感除法，尤其是 Breit 波数。接入后的联合验收见[第 6.22 节](#stage-8-acceptance)。

<a id="stage-8-6"></a>
### 6.19 联合阶段 8.6 · Isotope 固定分母与径向幂

按 [8.5 后的派生量接入原则](#light-speed-consumers)，直接在串行和 MPI 共用的预表入口构造本次计算的步长平方、光速与步长乘积、半径平方、场移密度分母和两个负整数幂。光速来自当前运行时对象，圆周率来自数学常数模块。质量反冲和场移保留原除法，不改变核模型、采样点与积分顺序。见 [0043 实施范围](plan-0043-radial-kernels-and-reciprocals.md#stage-8-6)。

接入时未单独验收。后续结果见[阶段 8 联合验收](#stage-8-acceptance)。

<a id="stage-8-7"></a>
### 6.20 联合阶段 8.7 · Transition 光速缩放和多极因子

[跃迁块入口](../../src/apps/transition/common/transition_level_pairs.f90)在首个有效能级对准备本块的[多极因子](../../src/apps/transition/common/transition_radial_factors.f90)。从运行时对象取得 $c$，从物理常数模块取得 $c_0$。Bessel 列复用 $(c/c_0)^l$，电跃迁小分量乘积复用 $(c/c_0)^2$。保留交叉项先乘 $c$ 再除以 $c_0$，不在默认光速下跳过这两步。带符号波数和谱线强度各自沿用工作光速与真空光速。

见 [0043 实施范围](plan-0043-radial-kernels-and-reciprocals.md#stage-8-7)。已接入串行和 MPI 共用代码。渐近展开清零修复和回归结果见[阶段 8 联合验收](#stage-8-acceptance)。

<a id="breit-inverse-integration"></a>
### 6.21 联合阶段 8.1 · Breit 逆幂直接读列正式接入

**接入后通过[阶段 8 联合验收](#stage-8-acceptance)。** 采用[隔离实验](#stage-8-1)中的 view 方案。串行与 MPI 在缺失的 Breit 预表中按阶交错存放正幂和逆幂。命中时直接乘逆幂列，未命中时按相同的先求整数幂、再取倒数的顺序计算。原点、零阶、补点、光速、频率分支及 Core Hartree 幂表不变。[0043 接入记录](plan-0043-radial-kernels-and-reciprocals.md#breit-inverse-integration)说明容量、回退和文件兼容性。

原实验相对修正版 B0、B1、B2 的 56 个常规目标能量逐位一致，但矩阵、混合系数和部分性质有位差。为隔离新旧算式，CI 六字身份的第五字由 3 调整为 7，纯角身份不变。旧 CI 检查点、来源矩阵和共同子矩阵不能改标复用。8.1 隔离包只作为历史证据。

接入时未单独验收。后续结果见[阶段 8 联合验收](#stage-8-acceptance)。

<a id="stage-8-acceptance"></a>
### 6.22 联合阶段 8 整体验收与 B3 冻结

**2027-01-02 · 通过本机工程回归验收。** [0043 详细记录](plan-0043-radial-kernels-and-reciprocals.md#stage-8-acceptance)覆盖 8.1 逆幂直接读列、派生量统一管理、8.6 Isotope、8.7 Transition 及 CI 身份标志 7。修复跃迁渐近展开未逐点清零的问题。24 项串行和 7 项 MPI 筛选测试通过。

正式默认构建的 32 组 Ni I 冷算逐一对修正版 B0、B1、B2 和 8.1 归档检查。56 个常规、36 个满支撑及 140 个变体目标能量均逐位一致。相对三份冻结参考，常规 202/184,680 个矩阵项和 4,074/8,728 个混合分量改变，与 8.1 既有位差相符。8.1 同布局矩阵和 CIMIX 数值及高精度性质均被复现。Cd I AS2 四进程第 28 轮收敛，轨道和混合文件一致。旧版与新版本的 12 组检查点双向拒用和 16 组同版完整及部分恢复均通过，旧矩阵需重新冷算。

B3 的参考入口为 `plan0043-B3.KRanUQVt/meta/B3.json`。新旧使用相同 Bessel 扩展额度时，串行逆幂实现有稳定节时。B3 默认关闭该扩展，直接对启用 4 MiB 扩展的 B2 则慢 59.60%、33.88%。冻结范围仅为本机工程回归，未改变生产内存授权或物理精度标准，未进入阶段 9。

## 7. 数值验收矩阵

沿用 [Plan 0035](plan-0035-mcdhf-observable-validation.md) 的分项评价。固定相同物理态、基组、轨道、核数据、算符选项和输出单位。串行和 MPI 各自与同布局基线比较，优先读取未格式化数据。区分原始位型、态匹配后的物理差异与最终报表舍入。单独核对旧版与新版 `.wfn`、`.mix` 的读写及下游消费者，不能用报告文本一致代替未格式化数据比较。

| 路径 | 必查输出 |
| --- | --- |
| wfn-estimator、wfn-merge、biorthtransform | 轨道能量、原点指数、节点、初末态径向 P/Q、正交性及临界输入的拒绝行为 |
| 核数据输入 | 核质量的电子质量单位值、静止核标志、Fermi 半密度半径与弥散参数的 Bohr 值、核势及下游 P/Q |
| MCDHF | SCF 迭代轨迹、停止原因、收敛状态、目标能量、混合系数、轨道能量和 P/Q。保留原有未收敛对照 |
| MCDHF 诊断快照 | 六字段文本、清单摘要校验、旧快照回放的密度、势、乘子及诊断结果、核电荷或光速不匹配及清单损坏的拒绝路径 |
| CI-Solver | 矩阵结构与元素、目标本征值、混合系数、残差、逐项自能及二阶和四阶真空极化贡献。对获准版本比较独立冷算与恢复 |
| energy-levels、transition | 总能差、激发能、相邻间隔、波数、真空波长（Å）、线强、振子强度、跃迁率及两种规范结果。逐条核对第 5.4 节截断边界和跃迁集合 |
| gj、hyperfine | 同一态的磁矩阵元、未修正及修正后的 $g_J$、反常项、磁偶极 A、电四极 B。覆盖 $J=0$ 和核自旋分支 |
| isotope、isotope-line-shift | NMS、SMS 及各自修正、原点密度、核径向矩、场移因子、质量位移和总线移。区分拟合与未拟合，检查 SMS 阈值、串行与 MPI 混合单位报告的逐行读回及 GHz、MHz、meV 输出 |
| radial-density | 通过[共享网格入口](../../src/apps/radial-density/common/read_radial_density_input.f90#L19)核对径向电子密度、自然轨道和积分电子数 |
| wavefunction-quality、wfn-merge | [默认网格识别](../../src/apps/wavefunction-quality/radial_grid_identification.f90#L47-L78)、重复探测、网格切换、仅有核类别时的投影与回读 |
| nucleus、jj2lsj | 核输入写读和原始单位，移除旧初始化后的正式、诊断及测试构建和既有输出 |

结项记录须分别说明构建和接口检查、数值复现、物理收敛与准确度。仅有总能量一致不能证明性质量安全。若只完成阶段 2–5，明确列出仍在使用的历史常数和阶段 11 的待决事项。

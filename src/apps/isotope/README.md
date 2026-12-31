## ISOTOPE: A program for relativistic isotope shift calculations - official development version

[公共实现](common/) · [串行实现](serial/) · [MPI 实现](mpi/) · [构建入口](CMakeLists.txt)

### Abstract
Spectral lines from different isotopes display a small separation in energy, commonly referred to as the line isotope shift. The program ris 4 (Relativistic Isotope Shift) calculates normal and specific mass shift parameters as well as field shift electronic factors from relativistic multiconfiguration Dirac–Hartree–Fock wave functions. These quantities, together with available nuclear data, determine isotope-dependent energy shifts. Using a reformulation of the field shift, it is possible to study, in a model-independent way, the atomic energy shifts arising from changes in nuclear charge distributions, e.g. deformations.

### ISOTOPE executables

In the [terminal report](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射), `[Isotope shifts]` shows progress.
`[Output]` lists the factor report and only the caches written in this run.
Both executables read `[isotope]` from [relatom.toml](../../../manual/config.md) or the file selected with `-c FILE`. `isotope_mpi` rejects nondefault radial settings with a nonzero status.
For `isotope-line-shift`, check the sources and active options in `[configurations]`.
The line table goes to the `.fi` or `.cifi` file listed in `[Output]`.

`isotope` is the serial program and `isotope_mpi` distributes the matrix-element
calculation across MPI ranks. Both read `nucleus.nml`, `name_desc.parquet`,
`name_header.toml`, `name.wfn`, and either `name.mix` or `name.cimix`. They
write `name.mcdhf.isotope-shift` for MCDHF or `name.ci.isotope-shift` for CI.
These per-state reports are the inputs to [isotope-line-shift](#isotope-line-shift). The optional
`name.isotope.one-body.angular.cache` and `name.isotope.two-body.angular.cache`
can be reused across mixing vectors and field models on the same ordered CSF basis.
Both programs check only these two names. The [ISO-1ANG and ISO-2ANG streams](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#isotope-stream)
use fixed-width little-endian fields without Fortran record markers. Serial and MPI
runs can exchange files across rank counts. Regenerate earlier caches from the original inputs. The header is 104 bytes.
One-body pairs are stored in columns and empty pairs are omitted. For missing or incompatible caches the program asks whether
to save the recomputed coefficients. Each file is replaced independently after
a successful write.

Serial and MPI runs use [384 fixed groups](common/isotope_fixed_groups.f90). Column
`c` belongs to group `mod(c-1,384)`. Rank `mod(group,P)` owns the group for
a distributed traversal with P ranks. Saving either cache runs both operators
on rank zero. Each path uses the same [one-body contraction](common/field_shift_contraction.f90)
and [SMS contraction](common/sms_contraction.f90). Rank zero gathers the group sums
in place and uses the serial adjacent-pair tree before fitting. The new summation
order and consistent one-body screening can change earlier results in the last bits.

### isotope-line-shift

`isotope-line-shift` reads the two states' ISOTOPE reports and an `nucleus.nml` file in the working
directory. Optional LSJ labels use `name.mcdhf.lsj.labels` or `name.ci.lsj.labels`.
`isotope-line-shift` reads electronic factors from `name.mcdhf.isotope-shift` or `name.ci.isotope-shift`. It writes
`<state1>.<state2>.fi` or `<state1>.<state2>.cifi`. It uses the unit on each
converted NMS and SMS row and reports differences in the requested GHz, MHz,
or meV units. A missing or unsupported mass-shift unit is an input error.
Both report writers use `ES20.9E3` for energies, mass terms, densities and field factors.
The reader requires an uppercase `E` in each of these 20-column fields, including
both the atomic-unit and converted NMS/SMS rows. Regenerate reports containing
`D` or `d` exponents before running `isotope-line-shift`. The fixed-point fit
residual is separate from these fields.

`isotope-line-shift` orders levels by energy and reports the line shift of the heavier
isotope minus that of the lighter isotope. Enter the mean-square charge-radius
difference as isotope 1 minus isotope 2. Swapping the masses therefore also
requires reversing the sign of that input. In contact-density mode the field
shift is linear in the radius difference. Fitted reports also support a
quadratic term or a sum over four Fermi radial moments. A truncated required
section, mismatched level or unsupported unit stops the calculation before
the output report is opened. [Validation and numerical example](../../../docs/reviews/evidence-0031-isotope-shifts.md)

The linear-dependence discrepancy is reported as `NaN` when its normalization denominator is zero.

[Build `isotope-line-shift`](../../../manual/build.md) · [Program manual](../../../manual/isotope-line-shift.md)

### 计算流程

1. `isotope` 和 `isotope_mpi` 在给定基组、混合向量及径向轨道上预计算轨道对的接触密度、径向矩、NMS 和反冲径向积分。以一体、二体角系数与径向表相乘，再与态的混合系数收缩，得到各级电子因子。MPI 版本对 CSF 对分工并归约各级结果。[串行位移计算](serial/calculate_isotope_shifts.f90) · [MPI 位移计算](mpi/calculate_isotope_shifts_mpi.f90)
2. Seltzer 路径额外累计近核密度随 $r$ 的剖面，用 $\rho(r)=p_0+p_2r^2+p_4r^4+p_6r^6$ 拟合，并把各项换算成与核径向矩差对应的电子因子。报告同时记录质量位移及场位移所需的数据。[Seltzer 密度收缩](common/calculate_seltzer_field_shift_factors.f90) · [电子密度拟合](common/fit_electron_density.f90)
3. `isotope-line-shift` 读两态报告，统一每行的质量位移单位，按能级配对取得上下态因子差。质量项结合核质量倒数差，场位移项按选用的径向矩或半径模型计算，最终报告分项及线位移。[谱线同位素位移](isotope_line_shift_main.f90)

### 逐文件计算与数据流程

以 Suite `72eaa7b0` 为基线，按当前工作树中的应用源码和 CMake 清单核对。

#### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`property_debug_output.f90`](../../diagnostics/lib/core/property_debug_output.f90) | 初始化诊断位，读取允许的非默认诊断选择，按需连接 `.dbg` 单元，供输入、积分与结果检查使用。 |
| [`prepare_isotope_calculation.f90`](common/prepare_isotope_calculation.f90) | 程序入口读取同位素数据后，此过程通过径向设置生成网格、差分表和核势，再读取径向波函数供所有位移算符使用。 |
| [`read_mixing_blocks.f90`](common/read_mixing_blocks.f90) | 读取状态对应的 `CSF--MIX`，逐块提取根编号、$J$、宇称、绝对能量和本征向量，将其按 CSF 偏移铺到共享数组，供各算符按态收缩。 |
| [`isotope_main.f90`](serial/isotope_main.f90) | 选择 MCDHF／CI，装入状态基组、核和径向数据，再读各级混合向量，调用 ISOTOPE 的电子因子计算并输出每态报告。 |
| [`isotope_mpi_main.f90`](mpi/isotope_mpi_main.f90) | 由 rank 0 解析设置并打开报告，集体读入描述符基组。载入径向、核和混合数据后调用 MPI 位移计算。 |

#### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`first_spin_angular_factor.f90`](common/first_spin_angular_factor.f90) | 用 bra 的反号 $\kappa$ 对应轨道角动量及双方的 $j$ 构造 Racah 重耦合，返回第一个 SMS 自旋约化因子。 |
| [`second_spin_angular_factor.f90`](common/second_spin_angular_factor.f90) | 用 ket 的反号 $\kappa$ 对应轨道角动量构造另一重耦合，返回第二个 SMS 自旋约化因子。 |

#### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`field_shift_radial_integral.f90`](common/field_shift_radial_integral.f90) | 在径向网格下标 10、12、14 计算轨道对密度 $(P_aP_b+Q_aQ_b)/(4\pi r^2)$。用偶次插值外推到 $r=0$。 |
| [`field_shift_radial_integral_vector.f90`](common/field_shift_radial_integral_vector.f90) | 把同一个轨道对的 $(P_aP_b+Q_aQ_b)/(4\pi r^2)$ 逐点写入近核网格数组，从第二个网格点开始，供 Seltzer 拟合路径收缩。 |
| [`interpolate_electron_density.f90`](common/interpolate_electron_density.f90) | 解三点的偶次多项式插值问题，用常数项估计原点电子密度。 |
| [`normal_mass_shift_radial_integral.f90`](common/normal_mass_shift_radial_integral.f90) | 差分求 $P,Q$ 的径向导数，积分导数乘积和由 $l,\kappa$ 决定的径向项，再按相对论核电场项增加修正，返回领先项与完整 NMS 积分。 |
| [`specific_mass_shift_radial_integral_2.f90`](common/specific_mass_shift_radial_integral_2.f90) | 调用两个自旋角因子，按其权重组合 $P_aQ_b,Q_aP_b$ 与核反冲径向因子，再求积得到第二项。 |
| [`specific_mass_shift_radial_integral_3.f90`](common/specific_mass_shift_radial_integral_3.f90) | 构造小分量乘积与径向核因子的被积函数，在共同有效区间积分得到第三项。 |
| [`vinti_radial_integral.f90`](../../lib/core/vinti_radial_integral.f90) | 由 `core` 提供。对径向分量求导，用两轨道 $\kappa$ 推导的角因子构造 ${1}/{r}$ 项，在共同有效网格上积分出 Vinti 因子。 |

#### 性质与后处理

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`calculate_field_shift_factors.f90`](common/calculate_field_shift_factors.f90) | 用一电子标量角系数与轨道接触密度、普通质量位移和径向矩相乘，生成 CSF 对的矩阵元，再乘各态混合系数并累加至能级。 |
| [`calculate_field_shift_factors_mpi.f90`](mpi/calculate_field_shift_factors_mpi.f90) | 按固定组分派列，通过占据预筛后生成矩阵元并调用共用一体收缩。 |
| [`calculate_isotope_shifts.f90`](serial/calculate_isotope_shifts.f90) | 预制各轨道对的接触密度、径向矩、普通质量位移和反冲积分表。按选项重算或读取一／二体角系数，收缩为各级 NMS、SMS 和场位移因子，必要时拟合近核密度并写单位换算结果。 |
| [`calculate_isotope_shifts_mpi.f90`](mpi/calculate_isotope_shifts_mpi.f90) | 协调缓存选路和组分配，在 rank 0 合并全部组后拟合并写报告。 |
| [`calculate_seltzer_field_shift_factors.f90`](common/calculate_seltzer_field_shift_factors.f90) | 在标量一体矩阵元之外，把轨道密度剖面按角系数累加成 CSF 对的近核径向密度，再按各级混合系数收缩到 `level_electron_density_profiles`。 |
| [`calculate_seltzer_field_shift_factors_mpi.f90`](mpi/calculate_seltzer_field_shift_factors_mpi.f90) | 在分配的 CSF 对上累加各级近核网格密度、接触密度、NMS 和径向矩，形成供统一拟合的 rank 局部剖面。 |
| [`sms_contraction.f90`](common/sms_contraction.f90) | 逐项计算领先与反冲修正径向乘积，复用相邻同一 CSF 对的混合权重，累加各级领先及完整 SMS。 |
| [`calculate_specific_mass_shift.f90`](common/calculate_specific_mass_shift.f90) | 按原序生成秩一角项，按需写缓存，再交给共用 SMS 收缩例程。 |
| [`calculate_specific_mass_shift_mpi.f90`](mpi/calculate_specific_mass_shift_mpi.f90) | 循环分派 CSF 列，预筛占据差，将本 rank 的秩一项交给共用 SMS 收缩例程。 |
| [`fit_electron_density.f90`](common/fit_electron_density.f90) | 选取可信的近核网格，先用三点外推确定 $\rho(0)$，再用加权最小二乘拟合剩余 $r^2,r^4,r^6$ 项。将密度系数换算成 $F_0,F_2,F_4,F_6$，并计算拟合偏差与有效高阶贡献。 |
| [`isotope_line_shift_main.f90`](isotope_line_shift_main.f90) | `isotope-line-shift` 读两份态报告和同位素数据，逐行识别 NMS／SMS 单位并统一换算，按能量及能级配对取上下态电子因子差。由核质量倒数差求质量位移，以核径向矩差或输入半径模型求场位移。输出合计和线性偏离指标。 |

#### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`open_isotope_shift_angular_cache.f90`](common/open_isotope_shift_angular_cache.f90) | 按算符类别找 `.isotope.one-body.angular.cache` 或 `.isotope.two-body.angular.cache`，先探测底层流可读性，再检查 `-1` 结束记录及其后的版本、基组摘要、算符、轨道标签基数和筛选阈值。通过后回卷供读取，缺失、不完整或不匹配时重算。 |
| [`open_summary_file.f90`](common/open_summary_file.f90) | 按状态和混合文件类型建立电子因子报告的输出单元，交给电子因子例程写入。 |
| [`read_field_shift_factors.f90`](common/read_field_shift_factors.f90) | 读取缓存的 CSF 对和单电子角系数。重建接触密度、NMS 和径向矩的矩阵元，再用当前混合系数得到能级值。 |
| [`read_field_shift_factors_mpi.f90`](mpi/read_field_shift_factors_mpi.f90) | 按列所属逻辑组取缓存的一体角系数，以对应轨道积分组装局部的 $\rho(0)$、NMS 和径向矩贡献。 |
| [`read_seltzer_field_shift_factors.f90`](common/read_seltzer_field_shift_factors.f90) | 复用缓存一体角系数并同时重建每个 CSF 对的径向密度剖面，收缩到能级后交给拟合。 |
| [`read_seltzer_field_shift_factors_mpi.f90`](mpi/read_seltzer_field_shift_factors_mpi.f90) | 按列所属逻辑组筛选缓存条目，重建本地一体矩阵元和近核密度剖面，按态累加等待归约。 |
| [`read_specific_mass_shift.f90`](common/read_specific_mass_shift.f90) | 顺序读取 ISO-2ANG 的角项并调用共用 SMS 收缩例程。 |
| [`read_specific_mass_shift_mpi.f90`](mpi/read_specific_mass_shift_mpi.f90) | 扫描 ISO-2ANG，仅将所属列的角项交给共用 SMS 收缩例程。 |

#### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`isotope_fixed_groups.f90`](common/isotope_fixed_groups.f90) | 管理组存储、列归属、各组的累加数组及固定配对树。 |
| [`isotope_group_collectives.f90`](mpi/isotope_group_collectives.f90) | 核对分配预算并以 MPI_Gatherv 收集各组原始位型。 |
| [`field_shift_contraction.f90`](common/field_shift_contraction.f90) | 统一一体整对筛选、混合权重和逐级累加。 |
| [`isotope_shift_options.f90`](common/isotope_shift_options.f90) | 声明各能级的接触密度、径向矩，以及首项和完整 NMS／SMS 的结果数组，供角向收缩及报告共用。 |

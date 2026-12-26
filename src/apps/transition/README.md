# transition：辐射跃迁

`transition` 计算选定能级间的电、磁多极辐射跃迁，给出跃迁能量、Einstein `A` 系数、
加权振子强度 `gf` 和线强度 `S`。电多极跃迁可采用 Coulomb 和 Babushkin 规范。

程序读取 `nucleus.nml`、初态和末态的描述符文件对，以及 `biorth/<初态>/<末态>/<mcdhf|ci>/` 中的两侧轨道和混合流。同态时直接读取原始 `.wfn` 与 `.mix` 或 `.cimix`。
[路径与校验规则](../../../docs/reviews/evidence-0033-output-file-formats.md#有序态对交接与跃迁报告)

[双正交变换程序](../biorthtransform/README.md) · [带符号矩阵元版本](../transition_phase/README.md) · [MPI 版本](../transition_mpi/README.md)

`[Transition]` 按多极和块对报告进度。`[Output]` 列出跃迁 CSV，完整命中角缓存时不列缓存路径。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 跃迁 CSV

唯一的跃迁参数文件是 `A.B.mcdhf.transition.csv` 或 `A.B.ci.transition.csv`。列名和顺序与 RelAtom Kit 的
`TransitionLoader.to_dataframe()` 读取常规报告所得的 18 列表格一致。CSV 每条通过当前筛选的谱线写一行，
按发射方向记录上下能级，保留计算的数值精度。`energy` 单位为 cm⁻¹，`transition_rate_C` 和
`transition_rate_B` 为 s⁻¹，`wavelength_vacuum_angstrom` 为 Å。`wavelength_air_angstrom` 留空。
电跃迁的一行包含 C、B 两套数据。磁跃迁用 `_B` 列存放 `A`、`gf` 和 `S`，`_C` 列留空，
并由 `transition_type` 区分（如 `M1`）。没有谱线通过筛选时，CSV 只写表头。

串行、phase 和 MPI 版的旧 Makefile 都从 `GRASP` 指定的 RelAtom 构建目录或安装前缀读取静态库和 Fortran 模块。用 `FC` 或 `FC_MPI` 选择与库兼容的编译器，用 `LAPACK_LIBS` 提供 LP64 BLAS/LAPACK 参数。[共享构建规则](../../lib/legacy-application.mk)

启用 `GRASP_BUILD_SERIAL_APPS` 时，构建 `transition_serial` 会同时构建 `transition_common`。从任一子库目录安装都会更新两个归档和对应的 Fortran 模块，并清理已退役的模块。仅 MPI 构建可以独立安装 `transition_common`。若现有前缀的串行归档仍含旧文本报告、角系数缓存或 CSF 权重输出过程，须用启用串行应用的构建升级该前缀。

三版共用角系数生成、能级配对、振幅收缩和 CSV 写出。升级后用新 `.mod` 重新编译调用方。旧 Makefile 记录所用跃迁模块的路径和内容校验和，同秒发生接口更新时也会重编译。只更新跃迁归档时会复用接口相同的对象重新链接。

## 计算流程

普通串行和 phase 入口共用同一驱动，相位开关控制 CSV 的矩阵元列和文件名。跨态计算在加载轨道前校验交接清单，并持有读锁直至报告写完。[串行驱动](../../lib/transition_serial/transition_serial_driver.f90)

1. 将初、末态描述符基组映射到共同轨道顺序，读入径向轨道，并按请求的电或磁多极准备各 CSF 块对的角系数。[基组合并](../../lib/transition_serial/merge_transition_csf_bases.f90) · [多极角系数](../../lib/transition_common/transition_angular_generation.f90)
2. 对每对选定能级恢复各自的块能量偏移，求跃迁频率并据此制备球 Bessel 核。对一组规范或磁算符，振幅是 $\sum_{I,F}c_F^fc_I^i\sum_{ab}A_{FI,ab}\,R_{ab}(\omega)$，其中 $A$ 是单电子角系数，$R$ 是相应径向积分。[径向矩阵元](../../lib/transition_common/single_particle_transition_element.f90) · [态间收缩](../../lib/transition_common/transition_csf_contraction.f90)
3. 平方振幅并将它与多极阶、频率及简并度因子结合，将得到的 `A`、`gf` 和 `S` 写入 CSV。[辐射参数](../../lib/transition_common/radiative_line_strengths.f90) · [CSV 输出](../../lib/transition_common/transition_line_report.f90)

## 逐文件计算与数据流程

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`load_final_transition_basis.f90`](../../lib/transition_serial/load_final_transition_basis.f90) | 加载末态描述符，保存电子数、闭核、块前缀和轨道编码。安装用于合并的另一套 CSF 数据。 |
| [`load_initial_transition_basis.f90`](../../lib/transition_serial/load_initial_transition_basis.f90) | 加载初态描述符，保存其闭核、块前缀、轨道、占据和累计耦合数组，以便载入另一态后仍能访问原始 CSF。 |
| [`map_merged_orbitals.f90`](../../lib/transition_common/map_merged_orbitals.f90) | 对合并后的轨道表逐项匹配原初、末态轨道，建立公共索引到两套径向数组槽位的映射。 |
| [`merge_transition_basis_records.f90`](../../lib/transition_serial/merge_transition_basis_records.f90) | 调用共享基组合并器，在内存中统一轨道、重映射占据与耦合。无法合并时打印两态名和错误原因并终止。 |
| [`merge_transition_csf_bases.f90`](../../lib/transition_serial/merge_transition_csf_bases.f90) | 依次加载两套描述符基组并连接基组归并例程，让后续张量角计算按共同轨道顺序访问两套态。 |
| [`transition_final_wavefunction_input.f90`](../../lib/transition_common/transition_final_wavefunction_input.f90) | 按 $(n,\kappa)$ 匹配末态 RAD--WFN 记录，将 $P,Q$ 按文件中的格点索引复制到末态数组，并保存能量、原点参数及有效末格点。 |
| [`transition_initial_wavefunction_input.f90`](../../lib/transition_common/transition_initial_wavefunction_input.f90) | 校验初态 RAD--WFN 头，按 $(n,\kappa)$ 匹配记录。复制 $P,Q$ 样本并保存能量、原点参数及有效末格点。 |
| [`read_multipole_options.f90`](../../lib/transition_serial/read_multipole_options.f90) | 读取由空格、逗号或分号分隔的电／磁多极词元。整数的绝对值给出阶数，符号给出算符宇称，并可将 M1/E2 限于异 $J$ 态。 |
| [`calculation_state_files.f90`](../../lib/core/calculation_state_files.f90) | 读取初态与末态状态名，按顺序交给文件加载和跨态输出路径解析。 |
| [`read_transition_mixing_coefficients.f90`](../../lib/transition_common/read_transition_mixing_coefficients.f90) | 读取已定位的初、末态混合块，分别提取各级编号、对称性、平均能量、本征值和 CSF 向量。 |
| [`read_transition_options.f90`](../../lib/transition_serial/read_transition_options.f90) | 读入核参数与电／磁多极选项，初始化共同径向网格，再装入两态轨道并打印同 $\kappa$ 轨道对的径向重叠。 |
| [`rtransition_main.f90`](../transition/rtransition_main.f90) | 调用共享串行驱动，选择常规的 18 列跃迁 CSV。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`sort_transition_angular_coefficients.f90`](../../lib/transition_common/sort_transition_angular_coefficients.f90) | 生成排序索引和各积分标签的起止位置，对相同初末轨道对归组，保存每组的 CSF 对与角因子记录。 |
| [`transition_angular_generation.f90`](../../lib/transition_common/transition_angular_generation.f90) | 遍历指定初末对称块的 CSF 对，按所选多极的秩、宇称生成单电子张量角系数。按打包轨道对排序保存供积分收缩。 |

### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`build_transition_bessel_functions.f90`](../../lib/transition_common/build_transition_bessel_functions.f90) | 在共同网格计算球 Bessel 函数。电多极用 $L-1,L,L+1$，磁多极用 $L$。小自变量用幂级数，超出适用区间后用正弦、余弦展开。 |
| [`calculate_biorthogonal_overlap.f90`](../../lib/transition_serial/calculate_biorthogonal_overlap.f90) | 对每对同 `κ` 的初末轨道，在共同有效的径向区间计算重叠并逐对打印。 |
| [`single_particle_transition_element.f90`](../../lib/transition_common/single_particle_transition_element.f90) | 由合并轨道索引定位初末 $P,Q$，与需要的球 Bessel 阶次及相对论角因子组合后求积。电多极返回 Coulomb 和 Babushkin 振幅，磁多极返回相应磁振幅。 |

### 性质与后处理

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`transition_strengths.f90`](../../lib/transition_common/transition_strengths.f90) | 遍历多极和初末态对称块，读取两侧混合系数及角记录。 |
| [`transition_level_pairs.f90`](../../lib/transition_common/transition_level_pairs.f90) | 应用能级选择规则，恢复块偏移求能级差并收缩振幅。MPI 在此归约振幅，由根进程生成谱线。 |
| [`transition_csf_contraction.f90`](../../lib/transition_common/transition_csf_contraction.f90) | 按轨道积分分组求单电子径向矩阵元，把每条角系数乘以初、末态相应 CSF 混合系数的乘积，累加到级间振幅，按需打印主要贡献。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`transition_angular_cache.f90`](../../lib/transition_common/transition_angular_cache.f90) | 核对 [TRN--ANG](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#angular-streams) 文件头中的基组摘要、多极代码、J 筛选及进程布局，并检查首块头、长度与完成标记。旧格式、截断或身份不符的角缓存会重算。 |
| [`radiative_line_strengths.f90`](../../lib/transition_common/radiative_line_strengths.f90) | 按多极阶、频率和上下能级简并度计算各规范的 A、gf 与 S，并应用跃迁率阈值。 |
| [`transition_line_report.f90`](../../lib/transition_common/transition_line_report.f90) | 按发射方向写 CSV。相位入口在每条谱线的末两列记录带符号矩阵元。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`resize_transition_coefficient_arrays.f90`](../../lib/transition_common/resize_transition_coefficient_arrays.f90) | 按所选操作为角系数和相关 CSF 记录数组分配、扩容或释放，维持同一容量边界。 |
| [`resize_transition_integral_arrays.f90`](../../lib/transition_common/resize_transition_integral_arrays.f90) | 同步分配、扩容或释放角系数与配对的初、末态块内 CSF 索引数组。 |
| [`resize_transition_label_arrays.f90`](../../lib/transition_common/resize_transition_label_arrays.f90) | 管理角系数排序时的打包标签及关联索引缓冲容量。 |
| [`resize_transition_matrix_arrays.f90`](../../lib/transition_common/resize_transition_matrix_arrays.f90) | 同步管理打包轨道对标签、系数偏移及矩阵工作数组。偏移存放每个积分组之前的系数数目，末尾偏移给出总数。 |

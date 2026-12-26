# transition_phase：带符号跃迁矩阵元

`transition_phase` 计算电、磁多极跃迁，并在 CSV 中额外写出带符号的跃迁矩阵元。
其大小为线强度的平方根，符号取自计算得到的跃迁振幅。电多极跃迁分别输出
Coulomb 和 Babushkin 规范的值。

输入与 `transition` 相同，包括 `nucleus.nml`、两态的描述符文件对及双正交轨道和混合系数。
程序生成 `initial.final.mcdhf.transition.phase.csv` 或 `initial.final.ci.transition.phase.csv`。
在[常规跃迁表的 18 列](../transition/README.md#跃迁-csv)后追加 `matrix_element_C` 和 `matrix_element_B`。
磁多极矩阵元填写 `matrix_element_B`，`matrix_element_C` 留空，由 `transition_type` 标明多极类型。

[基本跃迁程序与输入文件](../transition/README.md) · [矩阵元输出实现](../../lib/transition_common/transition_line_report.f90)

双态跃迁读取与 `transition` 共用的有序态对目录。同态跃迁直接读取对应态的原始轨道和混合流。
[路径与校验规则](../../../docs/reviews/evidence-0033-output-file-formats.md#有序态对交接与跃迁报告)

`[Transition]` 使用串行跃迁的块对报告。`[Output]` 以 `Phase CSV` 标识带符号矩阵元文件，仅在写出角缓存时列其路径。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 计算流程

普通串行和 phase 入口共用同一驱动，相位开关控制 CSV 的矩阵元列和文件名。跨态计算在加载轨道前校验交接清单，并持有读锁直至报告写完。[串行驱动](../../lib/transition_serial/transition_serial_driver.f90)

1. 读取初末态描述符与双正交波函数，装配多极角记录和轨道对径向积分。对选定的能级对分别收缩得到电跃迁两规范或磁跃迁的带符号振幅。[入口](../transition_phase/rtransition_phase_main.f90) · [振幅计算](../../lib/transition_common/transition_strengths.f90)
2. 用原振幅的符号与线强 $S$ 构造 $\operatorname{sgn}(M)\sqrt{S}$，将带符号矩阵元写入 CSV。[带相位的输出实现](../../lib/transition_common/transition_line_report.f90)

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
| [`rtransition_phase_main.f90`](../transition_phase/rtransition_phase_main.f90) | 调用共享串行驱动，启用带符号矩阵元的两个输出列。 |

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
| [`transition_level_pairs.f90`](../../lib/transition_common/transition_level_pairs.f90) | 应用能级选择规则，恢复块偏移求能级差并收缩振幅。 |
| [`transition_csf_contraction.f90`](../../lib/transition_common/transition_csf_contraction.f90) | 按轨道积分分组求单电子径向矩阵元，把每条角系数乘以初、末态相应 CSF 混合系数的乘积，累加到级间振幅，按需打印主要贡献。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`transition_angular_cache.f90`](../../lib/transition_common/transition_angular_cache.f90) | 核对 [TRN--ANG](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#angular-streams) 文件头中的基组摘要、多极代码、J 筛选及进程布局，并检查首块头、长度与完成标记。旧格式、截断或身份不符的角缓存会重算。 |
| [`radiative_line_strengths.f90`](../../lib/transition_common/radiative_line_strengths.f90) | 按多极阶、频率和上下能级简并度计算各规范的 A、gf 与 S，并应用跃迁率阈值。 |
| [`transition_line_report.f90`](../../lib/transition_common/transition_line_report.f90) | 按发射方向写 CSV，在每条谱线的末两列写带符号矩阵元。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`resize_transition_coefficient_arrays.f90`](../../lib/transition_common/resize_transition_coefficient_arrays.f90) | 按所选操作为角系数和相关 CSF 记录数组分配、扩容或释放，维持同一容量边界。 |
| [`resize_transition_integral_arrays.f90`](../../lib/transition_common/resize_transition_integral_arrays.f90) | 同步分配、扩容或释放角系数与配对的初、末态块内 CSF 索引数组。 |
| [`resize_transition_label_arrays.f90`](../../lib/transition_common/resize_transition_label_arrays.f90) | 管理角系数排序时的打包标签及关联索引缓冲容量。 |
| [`resize_transition_matrix_arrays.f90`](../../lib/transition_common/resize_transition_matrix_arrays.f90) | 同步管理打包轨道对标签、系数偏移及矩阵工作数组。偏移存放每个积分组之前的系数数目，末尾偏移给出总数。 |

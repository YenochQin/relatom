# transition_mpi：并行辐射跃迁

`transition_mpi` 将角系数和跃迁振幅计算分配给多个 MPI 进程，给出电、磁多极跃迁的
能量、跃迁率、振子强度和线强度。

程序读取 `nucleus.nml`、初态和末态的描述符文件对，以及 `biorth/<初态>/<末态>/<mcdhf|ci>/` 中的两侧轨道和混合流。同态时直接读取原始 `.wfn` 与 `.mix` 或 `.cimix`。
rank 0 在启动目录生成唯一的跃迁参数文件 `A.B.mcdhf.transition.csv` 或 `A.B.ci.transition.csv`。
[常规跃迁表格式](../transition/README.md#跃迁-csv) · [路径与校验规则](../../../docs/reviews/evidence-0033-output-file-formats.md#有序态对交接与跃迁报告)

[并行双正交变换程序](../biorthtransform_mpi/README.md) · [串行跃迁程序](../transition/README.md)

`[Transition]` 的共享进度由 rank 0 打印。`[Output]` 列出跃迁 CSV。写出缓存时按进程目录列分片模板，部分重建另列 `Shards written`。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 计算流程

1. 广播初末态、CI 模式与多极设置，协调基组合并。各 rank 关联自己的角记录，使用同一频率和径向网格获得单电子径向矩阵元。[MPI 主程序](../transition_mpi/rtransition_mpi_main.f90) · [多极径向内核](../../lib/transition_common/single_particle_transition_element.f90)
2. 局部角系数与各态混合系数及径向积分收缩，形成电跃迁两个规范或磁跃迁振幅的局部和。每对能级的带符号振幅通过 `MPI_ALLREDUCE` 求和，rank 0 用总振幅计算线强和跃迁率并写出 CSV。 [MPI 振幅归约](rtransition_mpi_main.f90) · [能级配对及报告](../../lib/transition_common/transition_level_pairs.f90)

## 逐文件计算与数据流程

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`load_final_transition_basis.f90`](../transition_mpi/load_final_transition_basis.f90) | 加载末态描述符，保存电子数、闭核、块前缀和轨道编码。安装用于合并的另一套 CSF 数据。 |
| [`load_initial_transition_basis.f90`](../transition_mpi/load_initial_transition_basis.f90) | 加载初态描述符，保存其闭核、块前缀、轨道、占据和累计耦合数组，以便载入另一态后仍能访问原始 CSF。 |
| [`map_merged_orbitals.f90`](../../lib/transition_common/map_merged_orbitals.f90) | 对合并后的轨道表逐项匹配原初、末态轨道，建立公共索引到两套径向数组槽位的映射。 |
| [`merge_transition_basis_records.f90`](../transition_mpi/merge_transition_basis_records.f90) | 确定共同轨道顺序，由 rank 0 重排初态和末态的描述符并发布合并后的共享基组。无法合并时打印两态名和错误原因并终止。 |
| [`merge_transition_csf_bases.f90`](../transition_mpi/merge_transition_csf_bases.f90) | 将两侧描述符读入各自的共享池，发布合并基组后释放两个输入池。 |
| [`transition_final_wavefunction_input.f90`](../../lib/transition_common/transition_final_wavefunction_input.f90) | 按 $(n,\kappa)$ 匹配末态 RAD--WFN 记录，将 $P,Q$ 按文件中的格点索引复制到末态数组，并保存能量、原点参数及有效末格点。 |
| [`transition_initial_wavefunction_input.f90`](../../lib/transition_common/transition_initial_wavefunction_input.f90) | 校验初态 RAD--WFN 头，按 $(n,\kappa)$ 匹配记录。复制 $P,Q$ 样本并保存能量、原点参数及有效末格点。 |
| [`read_multipole_options.f90`](../transition_mpi/read_multipole_options.f90) | 把 `E1`、`M2` 等词元解析成同时编码阶数和宇称的整数，拒绝不可识别的输入，并读取 M1/E2 是否限于异 $J$ 态。 |
| [`mpi_calculation_state.f90`](../../lib/mpi/mpi_calculation_state.f90) | 读取初态与末态状态名，按顺序交给文件加载和跨态输出路径解析。 |
| [`read_transition_mixing_coefficients.f90`](../../lib/transition_common/read_transition_mixing_coefficients.f90) | 读取已定位的初、末态混合块，分别提取各级编号、对称性、平均能量、本征值和 CSF 向量。 |
| [`read_transition_options.f90`](../transition_mpi/read_transition_options.f90) | 广播可选的光速和网格设置，选择电／磁多极，装入两态径向轨道并计算跨态重叠。 |
| [`rtransition_mpi_main.f90`](../transition_mpi/rtransition_mpi_main.f90) | 由 rank 0 取得状态名和设置并广播，准备初末基组与轨道，各 rank 在本地临时目录处理角数据。归约跃迁振幅后由 rank 0 在启动目录写 CSV。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`sort_transition_angular_coefficients.f90`](../../lib/transition_common/sort_transition_angular_coefficients.f90) | 生成排序索引和各积分标签的起止位置，对相同初末轨道对归组，保存每组的 CSF 对与角因子记录。 |
| [`transition_angular_generation.f90`](../../lib/transition_common/transition_angular_generation.f90) | 遍历指定初末对称块的 CSF 对，按所选多极的秩、宇称生成单电子张量角系数。按打包轨道对排序保存供积分收缩。 |

### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`build_transition_bessel_functions.f90`](../../lib/transition_common/build_transition_bessel_functions.f90) | 在共同网格计算球 Bessel 函数。电多极用 $L-1,L,L+1$，磁多极用 $L$。小自变量用幂级数，超出适用区间后用正弦、余弦展开。 |
| [`calculate_biorthogonal_overlap.f90`](../transition_mpi/calculate_biorthogonal_overlap.f90) | 逐对计算同 `κ` 的初、末轨道径向重叠，积分上限取两条轨道有效网格的较短者。 |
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
| [`transition_line_report.f90`](../../lib/transition_common/transition_line_report.f90) | rank 0 按发射方向写出常规的 18 列跃迁 CSV。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`resize_transition_coefficient_arrays.f90`](../../lib/transition_common/resize_transition_coefficient_arrays.f90) | 按所选操作为角系数和相关 CSF 记录数组分配、扩容或释放，维持同一容量边界。 |
| [`resize_transition_integral_arrays.f90`](../../lib/transition_common/resize_transition_integral_arrays.f90) | 同步分配、扩容或释放角系数与配对的初、末态块内 CSF 索引数组。 |
| [`resize_transition_label_arrays.f90`](../../lib/transition_common/resize_transition_label_arrays.f90) | 管理角系数排序时的打包标签及关联索引缓冲容量。 |
| [`resize_transition_matrix_arrays.f90`](../../lib/transition_common/resize_transition_matrix_arrays.f90) | 同步管理打包轨道对标签、系数偏移及矩阵工作数组。偏移存放每个积分组之前的系数数目，末尾偏移给出总数。 |

# transition：辐射跃迁

`transition` 默认读取启动目录的 [relatom.toml](../../../manual/config.md)，`-c FILE` 选择其他配置。本页额外的计时、跟踪和逐项核验使用[独立诊断入口](../../diagnostics/README.md) `transition_diag`。

[公共实现](common/) · [串行实现](serial/) · [MPI 实现](mpi/) · [构建入口](CMakeLists.txt)

`transition` 计算选定能级间的电、磁多极辐射跃迁，给出跃迁能量、Einstein `A` 系数、
加权振子强度 `gf` 和线强度 `S`。电多极跃迁可采用 Coulomb 和 Babushkin 规范。

程序读取 `nucleus.nml`、初态和末态的描述符文件对，以及 `biorth/<初态>/<末态>/<mcdhf|ci>/` 中的两侧轨道和混合流。同态时直接读取原始 `.wfn` 与 `.mix` 或 `.cimix`。
[路径与校验规则](../../../docs/reviews/evidence-0033-output-file-formats.md#有序态对交接与跃迁报告)

[双正交变换程序](../biorthtransform/README.md) · [带符号矩阵元版本](serial/phase.md) · [MPI 版本](mpi/README.md)

`[Transition]` 按多极和块对报告进度。`[Output]` 列出跃迁 CSV，完整命中角缓存时不列缓存路径。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

<a id="multipole-selection"></a>
## 多极请求与选择定则

三个入口使用[同一解析器](common/transition_multipoles.f90)。在 `[transition]` 中给出 `multipoles = ["E2","M1"]` 等数组，各项为大写 E 或 M 加一位 1–9 的数字，按首次出现顺序去重。`m1_different_j` 和 `e2_different_j` 分别控制是否只计算不同 J 间的跃迁。

程序在探测角缓存或打开 CSV 前核对两侧混合文件和基组。[块目录](common/transition_basis_blocks.f90)根据总 J 三角条件、算符宇称和异 J 限制确定允许的块对。每个块对只遍历一次本进程需要生成的 CSF 对。通过占据检查后，各允许阶数共用一次耦合准备，独立求值、排序并写入各自的角缓存。全部角数据准备完成后按请求顺序逐类型收缩。某类型没有允许块对时，终端报告一次选择定则禁戒或选项筛空，保留该类型历史缓存。全部跳过时成功结束，不创建或覆盖 CSV。目录中的已有 CSV 可能属于上次运行。存在允许块对但没有谱线通过能隙或跃迁率筛选时，本轮 CSV 只有表头。

## 单类型角缓存

每个多极独立复用。调整请求顺序、增减其他类型或更改其他类型的异 J 限制，不会使当前类型失效。串行和 phase 共用相同布局。MPI 的进程数和 rank 都须匹配。命中前按块检查全片。旧格式或结构不符时只重算受影响的片。关闭保存后仍读取有效缓存，未命中只使用无名流，已有文件保持不变。升级后首次运行可能重建旧缓存。详见[二进制布局和检出边界](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#angular-streams)。

## 发布与失败恢复

先探测全部有效类型，只为未命中类型打开写者。保存时在目标目录封存临时片并取得读句柄。所有进程确认全部角数据准备成功后，才按有效请求顺序逐类型汇总计数并替换目标。关闭保存时，未命中只移交无名流的读取句柄。使用[并行入口](mpi/README.md)时，各 rank 确认全部类型发布成功后才开始收缩。

程序将原有合并 CSV 写到同目录私有文件，全部计算和关闭成功后才替换旧报告。若中途失败，重跑可复用已发布且通过校验的片。进程被强制终止时可能留下带随机后缀的临时文件。重跑不会把这些文件当作缓存或自动删除其他进程的文件。各片与报告分别发布，整组文件没有原子提交保证。

## 跃迁 CSV

唯一的跃迁参数文件是 `A.B.mcdhf.transition.csv` 或 `A.B.ci.transition.csv`。列名和顺序与 RelAtom Kit 的
`TransitionLoader.to_dataframe()` 读取常规报告所得的 18 列表格一致。CSV 每条通过当前筛选的谱线写一行，
按发射方向记录上下能级，保留计算的数值精度。`energy` 单位为 cm⁻¹，`transition_rate_C` 和
`transition_rate_B` 为 s⁻¹，`wavelength_vacuum_angstrom` 为 Å。`wavelength_air_angstrom` 留空。
电跃迁的一行包含 C、B 两套数据。磁跃迁用 `_B` 列存放 `A`、`gf` 和 `S`，`_C` 列留空，
并由 `transition_type` 区分（如 `M1`）。没有谱线通过筛选时，CSV 只写表头。

串行入口的旧 Make 规则位于 [serial/](serial/)，标准入口使用 `make`，相位入口使用 `make -f Makefile.phase`。MPI 入口使用 [mpi/Makefile](mpi/Makefile)。三者都从 `GRASP` 指定的 RelAtom 构建目录或安装前缀读取静态库和 Fortran 模块。用 `FC` 或 `FC_MPI` 选择与库兼容的编译器，用 `LAPACK_LIBS` 提供 LP64 BLAS/LAPACK 参数。[共享构建规则](../../lib/legacy-application.mk)

启用 `GRASP_BUILD_SERIAL_APPS` 时，构建 `transition_serial` 会同时构建 `transition_common`。从任一子库目录安装都会更新两个归档和对应的 Fortran 模块，并清理已退役的模块。仅 MPI 构建可以独立安装 `transition_common`。若现有前缀的串行归档仍含旧文本报告、角系数缓存或 CSF 权重输出过程，须用启用串行应用的构建升级该前缀。

三版共用角系数生成、能级配对、振幅收缩和 CSV 写出。升级后用新 `.mod` 重新编译调用方。旧 Makefile 记录所用跃迁模块的路径和内容校验和，同秒发生接口更新时也会重编译。只更新跃迁归档时会复用接口相同的对象重新链接。

<a id="pair-staging"></a>
## 排序前的暂存设置

三个入口均可用 `[transition]` 的 `batch_size` 设置每个进程当前块对的暂存容量。默认 8192，每个容量单位为一条单项记录的 24 字节，共 192 KiB。接受非负十进制整数，0 强制每个非空对直接写入私有流。只在角缓存未命中、需要生成时读取该选项。MPI 各 rank 独立暂存。每块将进程总容量按本地缺失且允许的类型数均分，余数按请求顺序分配。分不到容量的类型直接溢写。

含 n 项的 CSF 对占 `12 × (1+n)` 字节，仍按初末行号、项数、全部标签、全部权重排列。首次需要时分配缓冲。恰好填满时继续驻留，下一对放不下才排空，单对过大则整对直接写入。申请尾批内存失败时该块改为直接落盘。首次溢写才打开无名 scratch，每个溢写的类型另用 16 KiB 写缓冲。回放时先读文件，再读内存尾批。完全驻留时不创建排序前临时文件。

此设置不限制稳定排序的整块输出数组，也不改变最终角缓存的保存选项和文件格式。关闭保存且未命中时，收缩仍会读取最终角流。

诊断入口设置 `RELATOM_TRANSITION_WORK=1` 后，标准错误流按 rank、初末块号报告实际访问对数、公共准备对数和联合类型数。逐类型报告求值数、发射项数及排序写出计时（`sort_ticks / ticks_per_second` 为秒）。没有待生成项的类型或没有本地行的块不进入计时。串行 rank 标为 −1。

## 计算流程

普通串行和 phase 入口共用同一驱动，相位开关控制 CSV 的矩阵元列和文件名。跨态计算在加载轨道前校验交接清单，并持有读锁直至报告写完。[串行驱动](serial/transition_serial_driver.f90)

1. 将初、末态描述符基组映射到共同轨道顺序，读入径向轨道，并按请求的电或磁多极准备各 CSF 块对的角系数。[基组合并](serial/merge_transition_csf_bases.f90) · [多极角系数](common/transition_angular_generation.f90)
2. 对每对选定能级恢复各自的块能量偏移，求跃迁频率并据此制备球 Bessel 核。对一组规范或磁算符，振幅是 $\sum_{I,F}c_F^fc_I^i\sum_{ab}A_{FI,ab}\,R_{ab}(\omega)$，其中 $A$ 是单电子角系数，$R$ 是相应径向积分。[径向矩阵元](common/single_particle_transition_element.f90) · [态间收缩](common/transition_csf_contraction.f90)
3. 平方振幅并将它与多极阶、频率及简并度因子结合，将得到的 `A`、`gf` 和 `S` 写入 CSV。[辐射参数](common/radiative_line_strengths.f90) · [CSV 输出](common/transition_line_report.f90)

## 逐文件计算与数据流程

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`load_final_transition_basis.f90`](serial/load_final_transition_basis.f90) | 加载末态描述符，保存电子数、闭核、块前缀和轨道编码。安装用于合并的另一套 CSF 数据。 |
| [`load_initial_transition_basis.f90`](serial/load_initial_transition_basis.f90) | 加载初态描述符，保存其闭核、块前缀、轨道、占据和累计耦合数组，以便载入另一态后仍能访问原始 CSF。 |
| [`map_merged_orbitals.f90`](common/map_merged_orbitals.f90) | 对合并后的轨道表逐项匹配原初、末态轨道，建立公共索引到两套径向数组槽位的映射。 |
| [`merge_transition_basis_records.f90`](serial/merge_transition_basis_records.f90) | 调用共享基组合并器，在内存中统一轨道、重映射占据与耦合。无法合并时打印两态名和错误原因并终止。 |
| [`merge_transition_csf_bases.f90`](serial/merge_transition_csf_bases.f90) | 依次加载两套描述符基组并连接基组归并例程，让后续张量角计算按共同轨道顺序访问两套态。 |
| [`transition_final_wavefunction_input.f90`](common/transition_final_wavefunction_input.f90) | 按 $(n,\kappa)$ 匹配末态 RAD--WFN 记录，将 $P,Q$ 按文件中的格点索引复制到末态数组，并保存能量、原点参数及有效末格点。 |
| [`transition_initial_wavefunction_input.f90`](common/transition_initial_wavefunction_input.f90) | 校验初态 RAD--WFN 头，按 $(n,\kappa)$ 匹配记录。复制 $P,Q$ 样本并保存能量、原点参数及有效末格点。 |
| [`read_multipole_options.f90`](serial/read_multipole_options.f90) | 读取由空格、逗号或分号分隔的电／磁多极词元。整数的绝对值给出阶数，符号给出算符宇称，并可将 M1/E2 限于异 $J$ 态。 |
| [`calculation_state_files.f90`](../../lib/core/calculation_state_files.f90) | 读取初态与末态状态名，按顺序交给文件加载和跨态输出路径解析。 |
| [`read_transition_mixing_coefficients.f90`](common/read_transition_mixing_coefficients.f90) | 读取已定位的初、末态混合块，分别提取各级编号、对称性、平均能量、本征值和 CSF 向量。 |
| [`read_transition_options.f90`](serial/read_transition_options.f90) | 读入核参数与电／磁多极选项，初始化共同径向网格，再装入两态轨道。串行诊断程序另行打印同 $\kappa$ 重叠。 |
| [`rtransition_main.f90`](serial/rtransition_main.f90) | 调用共享串行驱动，选择常规的 18 列跃迁 CSV。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`transition_pair_staging.f90`](common/transition_pair_staging.f90) | 按完整 CSF 对暂存，首次溢写才开私有流。依次回放落盘前缀和驻留尾批。 |
| [`sort_transition_angular_coefficients.f90`](common/sort_transition_angular_coefficients.f90) | 发射时按轨道对计数，按原序单遍稳定散布，核对组末游标和总项数。 |
| [`transition_matrix_workspace.f90`](common/transition_matrix_workspace.f90) | 按块头中的组数复用标签与偏移数组。K 组保留 K+1 个零基偏移，末项为贡献总数，空块保留一个零。 |
| [`transition_angular_generation.f90`](common/transition_angular_generation.f90) | 遍历指定初末对称块的 CSF 对，按块级允许表联合生成单电子张量角系数。按打包轨道对排序保存供积分收缩。 |

### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`build_transition_bessel_functions.f90`](common/build_transition_bessel_functions.f90) | 在共同网格计算球 Bessel 函数。电多极用 $L-1,L,L+1$，磁多极用 $L$。小自变量用幂级数，超出适用区间后用正弦、余弦展开。 |
| [`calculate_biorthogonal_overlap.f90`](../../diagnostics/apps/transition/serial/calculate_biorthogonal_overlap.f90) | 串行诊断程序对每对同 `κ` 的初末轨道计算重叠并逐对打印。 |
| [`single_particle_transition_element.f90`](common/single_particle_transition_element.f90) | 由合并轨道索引定位初末 $P,Q$，与需要的球 Bessel 阶次及相对论角因子组合后求积。电多极返回 Coulomb 和 Babushkin 振幅，磁多极返回相应磁振幅。 |

### 性质与后处理

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`transition_strengths.f90`](common/transition_strengths.f90) | 遍历多极和初末态对称块，读取两侧混合系数及角记录。 |
| [`transition_level_pairs.f90`](common/transition_level_pairs.f90) | 应用能级选择规则，恢复块偏移求能级差并收缩振幅。MPI 在此归约振幅，由根进程生成谱线。 |
| [`transition_csf_contraction.f90`](common/transition_csf_contraction.f90) | 按轨道积分分组求单电子径向矩阵元，把每条角系数乘以初、末态相应 CSF 混合系数的乘积，累加到级间振幅，按需打印主要贡献。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`transition_angular_cache.f90`](common/transition_angular_cache.f90) | 核对 [TRN--ANG](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#angular-streams) 版本 2 的单类型身份和有序轨道、分块、rank 布局。命中前检查全部块和文件尾。旧片与结构损坏片按保存选项重算。 |
| [`radiative_line_strengths.f90`](common/radiative_line_strengths.f90) | 按多极阶、频率和上下能级简并度计算各规范的 A、gf 与 S，并应用跃迁率阈值。 |
| [`transition_line_report.f90`](common/transition_line_report.f90) | 按发射方向写 CSV。相位入口在每条谱线的末两列记录带符号矩阵元。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`resize_transition_integral_arrays.f90`](common/resize_transition_integral_arrays.f90) | 同步分配、扩容或释放角系数与配对的初、末态块内 CSF 索引数组。 |

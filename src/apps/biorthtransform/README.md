# biorthtransform：轨道双正交变换

`biorthtransform` 为分别优化的初态和末态准备辐射跃迁输入。它将两套径向轨道变换为
双正交轨道，并对混合系数做相应的补偿变换，以保持各自的多电子态。

程序读取 `nucleus.nml`，以及每个态的 `name_desc.parquet`、`name_header.toml`、`name.wfn`
和 `name.mix` 或 `name.cimix`。变换产物写入 `biorth/<初态>/<末态>/<mcdhf|ci>/`，由两侧轨道和混合流以及完成清单组成。同态跃迁直接用原始轨道和混合流。 [路径与校验规则](../../../docs/reviews/evidence-0033-output-file-formats.md#有序态对交接与跃迁报告)
可选的 `name.biorth.angular.cache` 保存角向数据。复用时校验文件头中的基组摘要、κ 分组和所选 J。身份不匹配时重算。关闭保存时，通过临时文件传递重算的角记录。

[rtransition](../transition/README.md) · [rtransition_phase](../transition_phase/README.md) · [MPI 版本](../biorthtransform_mpi/README.md)

串行和 MPI 版的旧 Makefile 都从 `GRASP` 指定的 Suite 构建目录或安装前缀读取静态库和 Fortran 模块。用 `FC` 或 `FC_MPI` 选择与库兼容的编译器，用 `LAPACK_LIBS` 提供 LP64 BLAS/LAPACK 参数。[共享构建规则](../../lib/legacy-application.mk)

从本侧 CSF 提取活跃子壳的整数占据，补偿前释放完整基组。仅非对角转移进入 [`BIO-COLS` 二进制流](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#bio-tran)。读取器核对基组摘要、对齐的 64 位计数、块和组偏移表。旧缓存自动重建。
空转移组仍执行占据补偿。缓存身份不符、记录截尾或含对角标签时，程序从本侧输入重新生成。

每次对一个 κ 组排序，按标签从小到大写出。排序按原序散布索引，同一轨道对内的求和顺序与发射顺序一致。
`RELATOM_ANGULAR_SORT_MIB` 可指定每个进程排序工作数组的正整数 MiB 上限。默认 auto 模式还会检查本进程可观测的内存余量。
预算不足时报告块号、组号和所需字节数并停止。排序仍要求整组驻留。[工作区与验证](../../../docs/archive/plan-0023-2-biorthogonal-angular-storage.md#stable-counting-sort)

`RELATOM_BIORTH_BATCH` 控制每个 κ 组的暂存批量及补偿阶段的读取窗口，以记录为单位，默认 4096，最小为 1。
超过批量时按发射顺序将 bra、ket、标签和权重四列分批写入私有流。完整组能放入读取窗口时复用三列数据，否则按目标子壳需要的区间读取。
每次保存使用分片专用的 `.lock` 和 `.part.cols`。中断后再次保存时持锁清理专用暂存文件，保留锁文件和旧版数字后缀文件。

初末态相同时，`[Input]` 提示复用原来的轨道和混合文件，省略变换阶段和 `[Output]`。异态变换成功后列出两侧产物、manifest 和新写出的缓存。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

## 计算流程

1. 将两态径向轨道插值到共同网格，按 $\kappa$ 分组。计算跨态重叠 $S_{ab}=\int(P_a^{i}P_b^{f}+Q_a^{i}Q_b^{f})\,dr$。[壳层准备](prepare_biorthogonal_subshells.f90) · [轨道重叠](calculate_orbital_overlap_matrix.f90)
2. 对每个组取两边共同大小的方块，求逆后作 UL 分解并组合成两侧旋转 $C_i,C_f$，使 $C_i^{\mathsf{T}}SC_f=I$。组大小不同的情况下，用共同子空间从多出来的轨道中消去跨态重叠。[轨道旋转](transform_orbital_sets.f90)
3. 分别处理初、末态的 CI 向量：先按惰性／活跃壳占据施加对角缩放，再用角系数和非对角轨道变换项累加一体转移及其高阶项。相应变换后的轨道及系数共同交给跃迁计算。[CI 系数反变换](transform_ci_coefficients.f90) · [径向文件写出](../../lib/biorthogonal_common/write_transformed_radial_wavefunctions.f90)

## 逐文件计算与数据流程

以 Suite `72eaa7b0` 为基线，按当前工作树中的应用源码和 CMake 清单核对。

标记为「保留源码」的文件未直接列入本目录的 CMake 目标源清单。

### 流程与输入

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`configure_radial_grid.f90`](configure_radial_grid.f90) | 按核模型设置 `RNT`、`H`、`HP`、点数和精度。在非默认模式读取覆盖值，为两套轨道建立共同插值网格。 |
| [`copy_state_csf_data.f90`](../../lib/biorthogonal_common/copy_state_csf_data.f90) | 把共享基组的 CSF 和轨道计数和 $n,\kappa,l,2j$ 及标签复制到指定态的专用数组，以便后续加载另一态。 |
| [`load_merged_csf_basis.f90`](load_merged_csf_basis.f90) | 加载指定状态的原生描述符基组及块信息。按加载阶段释放旧占据／耦合数组或保留相应状态映射，供双正交角系数处理。 |
| [`biorthtransform_main.f90`](biorthtransform_main.f90) | 装入初末态的描述符、径向波函数与重叠网格，按 $\kappa$ 配对后求跨态重叠。变换轨道，再逐态求反变换后的混合系数，写出 `.biorth.wfn` 与 `.biorth.mix`／`.biorth.cimix`。 |
| [`biorthogonal_final_wavefunction_input.f90`](../../lib/biorthogonal_common/biorthogonal_final_wavefunction_input.f90) | 同样验证并扫描末态径向文件，按末态轨道顺序保留成功匹配的记录，对其 $P,Q$ 执行末态插值。 |
| [`biorthogonal_initial_wavefunction_input.f90`](../../lib/biorthogonal_common/biorthogonal_initial_wavefunction_input.f90) | 读初态 `RAD--WFN`，按量子数匹配轨道，保存能量和原点参数，再把初态大小分量插值至工作网格。 |
| [`select_biorthogonal_symmetries.f90`](select_biorthogonal_symmetries.f90) | 在公共模块校验初末态名后，处理同名计算并询问是否继续。若只变换特定 $J$，把用户的 `2J` 转成程序的 `2J+1` 选择列表。 |
| [`read_state_mixing_coefficients.f90`](read_state_mixing_coefficients.f90) | 打开态的混合文件并按指定块取得电子、轨道和态维数、能量偏移、目标根及 CSF 向量，供反变换器使用。 |

### 矩阵与角向系数

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`build_subshell_transformation_matrix.f90`](../../lib/biorthogonal_common/build_subshell_transformation_matrix.f90) | 将轨道变换矩阵分解为 $LU$。CI 反变换矩阵的严格下三角取自 $I-L$，含对角的上三角取自 $U^{-1}$。 |
| [`combine_upper_lower_factors.f90`](../../lib/biorthogonal_common/combine_upper_lower_factors.f90) | 翻转输入方阵的索引，将 UL 分解转为可复用的 LU 分解，再翻回并解包因子供两侧轨道旋转。 |
| [`factor_lower_upper.f90`](../../lib/biorthogonal_common/factor_lower_upper.f90) | 无主元交换地分解 $A=LU$。下三角 $L$ 按行打包，上三角 $U$ 按列打包，两者均含对角，且 $L$ 的对角为 1。 |
| [`invert_banded_matrix.f90`](../../lib/biorthogonal_common/invert_banded_matrix.f90) | 用平面旋转将矩阵三角化，计算行列式，并以最小和最大绝对对角元之比判断奇异性。通过检查后回代求逆。 |
| [`invert_dense_submatrix.f90`](../../lib/biorthogonal_common/invert_dense_submatrix.f90) | 原地求左上方子矩阵的逆。标量直接取倒数，其余调用平面旋转求逆，奇异时经输入错误处理路径退出。 |
| [`prepare_biorthogonal_mcp.f90`](prepare_biorthogonal_mcp.f90) | 为选定态重新装入 CSF 数据，初始化阶乘表，生成或复用双正交一体角记录，再用记录和变换矩阵反变换态向量。 |
| [`prepare_biorthogonal_subshells.f90`](prepare_biorthogonal_subshells.f90) | 收集两态的 $\kappa$ 值并建立对称组，检查两态轨道排序是否同为正序或同为逆序。生成原轨道、组内顺序与闭核／活跃分区间的映射，为方阵重叠和不等维变换准备索引。 |
| [`transform_orbital_sets.f90`](transform_orbital_sets.f90) | 各 $\kappa$ 组取共同方块重叠 $S$，把 $S^{-1}$ 作 UL 分解，得到满足 $C_i^{\mathsf T}SC_f=I$ 的轨道旋转。额外轨道以共同子空间的投影消去重叠，再按两侧变换矩阵更新 $P,Q$ 及反变换所需数据。 |
| [`write_biorthogonal_mcp.f90`](write_biorthogonal_mcp.f90) | 遍历选择的 $J$ 块及 CSF 对，生成子壳间的一体角系数。收集轨道对、CSF 左右索引和系数，排序后写入或复用 `.biorth.angular.cache`。 |

### 径向积分与轨道

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`calculate_orbital_overlap_matrix.f90`](calculate_orbital_overlap_matrix.f90) | 在共同有效网格上对初末轨道计算 $\int(P_iP_f+Q_iQ_f)\,dr$，按两侧的轨道编号填入跨态重叠矩阵。 |
| [`calculate_subshell_overlap.f90`](calculate_subshell_overlap.f90) | 在指定 $\kappa$ 组和指定轨道范围内分别重算所需的跨态重叠，输出组内小矩阵供旋转处理。 |
| [`final_state_radial_integral.f90`](../../lib/biorthogonal_common/final_state_radial_integral.f90) | 对末态轨道对应用径向幂权与网格 Jacobian 求积，返回末态重叠或径向矩。 |
| [`initial_state_radial_integral.f90`](../../lib/biorthogonal_common/initial_state_radial_integral.f90) | 在初态两个轨道共同有效区间上对 $r^p(P_aP_b+Q_aQ_b)$ 求积，返回指定幂次的初态径向重叠。 |
| [`interpolate_final_orbital.f90`](../../lib/biorthogonal_common/interpolate_final_orbital.f90) | 对末态径向函数选择插值节点和误差控制，用 Aitken 递推计算两分量，更新归一化、原点系数与有效网格。 |
| [`interpolate_initial_orbital.f90`](../../lib/biorthogonal_common/interpolate_initial_orbital.f90) | 为初态目标径向点定位附近已知节点，以 Aitken 表同步插值 $P,Q$。监测相邻阶变化、归一化并设置初态有效尾部。 |

### 性质与后处理

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`biorthogonal_occupations.f90`](../../lib/biorthogonal_common/biorthogonal_occupations.f90) | 为指定子壳计算依赖该 CSF 占据的对角变换幂，逐能级把这个比例作用到对应的混合系数。 |
| [biorthogonal_staging.f90](../../lib/biorthogonal_common/biorthogonal_staging.f90) | 分 κ 收集记录，按需开私有暂存流。 |
| [mcp_coefficient_storage.f90](../../lib/biorthogonal_common/mcp_coefficient_storage.f90) | 根据目标子壳索引定位轨道对，按原序读取贡献区间并累加。 |
| [`read_biorthogonal_mcp.f90`](read_biorthogonal_mcp.f90) | 逐块读取原混合向量和已整理角记录，按 $\kappa$ 组应用反变换，用原根、能量和块维数写出变换后的 `.biorth.mix`／`.biorth.cimix`。MPI 的共享混合输出由 rank 0 写。 |
| [`transform_ci_coefficients.f90`](transform_ci_coefficients.f90) | 先累乘满占据惰性壳上的对角因子，再逐活跃子壳应用依赖占据的缩放及非对角转移。将逐阶转移按逆阶乘相加，构造补偿轨道旋转后的 CI 向量。 |

### 存储与输出

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`open_biorthogonal_angular_cache.f90`](open_biorthogonal_angular_cache.f90) | 校验角缓存的完成记录、来源基组、κ 分组、所选 J 及进程布局，打开可复用缓存或为重算准备输出。[共享缓存格式](../../lib/biorthogonal_common/biorthogonal_angular_cache.f90) |
| [`print_matrix_symmetry.f90`](../../lib/biorthogonal_common/print_matrix_symmetry.f90) | 读取打包三角存储，按起止索引逐行输出矩阵，供 LU 分解诊断。 |
| [`sort_biorthogonal_mcp.f90`](../../lib/biorthogonal_common/sort_biorthogonal_mcp.f90) | 按打包轨道对标签做稳定计数排序。同键贡献保持本地发射顺序，按组写入从零开始的边界数组及三列贡献。 |
| [`write_matrix.f90`](../../lib/biorthogonal_common/write_matrix.f90) | 按给定子矩阵范围格式化打印工作区，供重叠、分解和变换矩阵诊断使用。 |
| [`write_transformed_radial_wavefunctions.f90`](../../lib/biorthogonal_common/write_transformed_radial_wavefunctions.f90) | 分别按 `RAD--WFN` 写初、末态 `.biorth.wfn`，保存变换后的大、小分量、能量、原点参数和对应的径向格点。 |

### 支持例程

| 源文件 | 计算或数据处理步骤 |
| --- | --- |
| [`combine_vectors.f90`](../../lib/biorthogonal_common/combine_vectors.f90) | 按两个给定比例合并等长实数组，用于累计 CI 转移展开项。 |
| [`find_integer_extremum.f90`](../../lib/biorthogonal_common/find_integer_extremum.f90) | 根据模式在指定整数向量中返回最大或最小元素，非法模式停止并给出错误。 |
| [`multiply_submatrices.f90`](../../lib/biorthogonal_common/multiply_submatrices.f90) | 按模式计算两块实矩阵的乘积，支持直接相乘、左矩阵转置或右矩阵转置。 |

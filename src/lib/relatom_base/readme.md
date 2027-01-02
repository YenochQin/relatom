# RelAtom 基础库

`relatom_base` 为应用和计算库提供公共数据与基础接口，生成 `librelatom_base.a`。每个 `.f90` 文件对应一个同名模块。库和模块的旧名对照见[命名迁移表](../../../docs/implemented/design-0006-shared-library-naming.md)。

[轨道与 CSF 基组](orbital_csf_basis.f90)、[径向网格](radial_grid_state.f90)、[径向波函数](radial_wavefunctions.f90)和[本征态展开](eigenstate_expansions.f90)等模块保存调用方填充的数据。[BLAS/LAPACK 接口](blas_lapack_interfaces.f90)声明外部例程的 LP64 调用约定。

## 常量、单位与共享状态

- [物理常数](physical_constants.f90)和[数学常数](mathematical_constants.f90)提供编译期 real64 参数。`vacuum_speed_of_light_au` 是真空值 $1/\alpha_0$。[共享计算状态](atomic_calculation_state.f90)重导出原有只读名称。
- [运行时相对论参数](relativistic_parameters.f90)由 `initialize_relativity(c)` 在输入或恢复完成后整体更新。调用方从该模块导入 `relativity`，读取 `relativity%speed_of_light_au` 或调用 `relativity%inverse_speed_of_light_au()` 等纯函数。外部不得改写实例。旧调用方须迁移原状态模块的光速读写并重编译。序列化只保存原始计算光速。
- [机器常量](../core/machine_constants.f90)仍从 LAPACK 的 `DLAMCH` 取得。[单位换算](atomic_unit_conversions.f90)集中提供 Hartree、频率、长度、面积、体积、磁矩和 Einstein 系数的只读换算量。质量及约化磁矩的函数保留原输入相关乘除次序。外部程序须删除旧物理常数初始化调用，直接导入 `atomic_unit_conversions` 并重编译。
- 核输入将质量从 u 转为电子质量，将 Fermi 半密度半径和弥散度从 fm 转为 Bohr。核自旋以 $\hbar$ 为单位，磁偶极矩用核磁子，电四极矩用 barn。核势数组在活动网格上保存 $-rV_{\rm nuc}$，点核对应常量 $Z$。 [核输入](../core/nucleus_data_input.f90) · [同位素属性](isotope_properties.f90) · [核势状态](nuclear_potential_state.f90)
- 这些模块的状态属于各自进程。应用负责初始化和分配所需数组。活动径向网格包含原点，网格构造另填十个工作点。径向波函数按网格点和轨道索引，跃迁调用方为初、末态保留各自的数组。混合系数按根连续存放，能量恢复时将相应的平移量加到本征值上。 [径向网格](radial_grid_state.f90) · [径向波函数](radial_wavefunctions.f90) · [本征态展开](eigenstate_expansions.f90)

## 数组与积分接口

### 每个 MPI rank 负责的 Slater 积分数

[distributed_slater_integrals.f90](../../apps/ci-solver/common/distributed_slater_integrals.f90) 的 `rk_local_count(n, myid, nprocs)` 计算当前 rank 负责求值的条目数。[`tabulate_slater_integrals`](../../apps/ci-solver/common/tabulate_slater_integrals.f90) 将 $N$ 个积分条目按 $i=1,\ldots,N$ 编号，并将第 $i$ 个条目分配给 $\operatorname{mod}(i,P)$，其中 $P$ 是 MPI 进程数。令 $N=qP+s$，$0\le s<P$，则 rank $r$ 的任务数为

$$
N_r=q+
\begin{cases}
1 & 1\le r\le s,\\
0 & \text{其余 rank}
\end{cases}
\qquad
q=\left\lfloor\frac{N}{P}\right\rfloor.
$$

余下的 $s$ 个条目从 rank 1 开始分配。比如 $N=10$、$P=4$ 时，rank 0 到 3 分别计算 $2,3,3,2$ 个条目，合计 10 个。函数要求 $N\ge0$、$P\ge1$ 且 $0\le r<P$。`tabulate_slater_integrals` 在每个 rank 上仍为全部 $N$ 个条目分配缓存。

### 数组所有权与扩容

应用用 Fortran 的 `allocate` 和 `deallocate` 管理工作数组。能级选择列表按解析进度复制有效序号，SCF 势系数表把轨道标签和对应的系数成对扩容。新数组准备好后，`move_alloc` 将其交给原变量。 [能级选择](../core/level_selection_parser.f90) · [SCF 势系数](../core/potential_coefficient_storage.f90)

自旋角系数生成器的缓冲和暂存由[应用公共层](../../apps/spin-angular/common/)管理。

### 编译期容量

[cal_constants.f90](cal_constants.f90) 定义径向数组容量 $N_{\max}=590$、轨道容量 $W_{\max}=127$ 和轨道索引打包进制 215。派生容量为

$$
N_{\mathrm{work}}=N_{\max}+10,\qquad
W_1=W_{\max}-1,\qquad W_2=W_{\max}-2.
$$

[grasp_parameters.f90](grasp_parameters.f90) 直接转导这些常量。实际径向网格点数由 [radial_grid_state.f90](radial_grid_state.f90) 中的 `radial_point_count` 保存。

## 专用库查找表的读取公式

### jj 项代码的低三组数字

[subshell_term_multiplicities.f90](../spin_angular/subshell_term_multiplicities.f90) 和 [high_j_subshell_term_data.f90](../spin_angular/high_j_subshell_term_data.f90) 保存整型项代码。调用方 [RUMTJJ](../spin_angular/jj_subshell_term_decoding.f90) 以 100 为进制读取代码 $T$ 的最低三组，得到两倍准自旋 $2Q$、两倍 seniority $2v$ 和两倍总角动量 $2J$。

$$
2Q=\left\lfloor\frac{T}{100^2}\right\rfloor\bmod100,\qquad
2v=\left\lfloor\frac{T}{100}\right\rfloor\bmod100,\qquad
2J=T\bmod100.
$$

例如 `mt(3) = 10203` 解码为 $(2Q,2v,2J)=(1,2,3)$。$2j=9$ 的独立表 `mt9` 使用外部项索引 $t=301,\ldots,306$，数组下标为 $t-300$。

### LS–jj 变换系数

[ls_jj_subshell_terms.f90](../../apps/jj2lsj/ls_jj_subshell_terms.f90) 定义 LS 子壳层项及系数记录 `ls_jj_me`。具体的系数表在 [jj2lsj 的数据模块](../../apps/jj2lsj/ls_jj_coefficients_low_j.f90)等文件中。[转换器](../../apps/jj2lsj/jj2lsj_conversion.f90) 匹配记录中的量子数，再将整数域 `coefficient_prefactor`、`ratio_numerator`、`ratio_denominator` 分别作为倍率 $a$、分子 $n$、分母 $d$ 还原实数系数。

$$
C_{\mathrm{LS},jj}=a\sqrt{\frac{n}{d}}.
$$

例如记录 $(-1,2,3)$ 对应 $-\sqrt{2/3}$。$f^7$ 分支先分别对分子和分母开平方，再相除。

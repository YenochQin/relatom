# GRASP MPI 支持库

这里的 Fortran 模块为 GRASP 的 MPI 程序提供运行状态、输入广播、工作目录管理和稀疏本征求解所需的操作。CMake 目标为 `mpi_module`。以下公式对应当前源码，径向插值和正交化的公共例程也附有源码链接。

| 功能 | 源码 |
| --- | --- |
| 初始化、进程状态、消息和归约 | [mpi_runtime.f90](mpi_runtime.f90)、[mpi_state.f90](mpi_state.f90)、[mpi_utilities.f90](mpi_utilities.f90) |
| 应用计时 | [run_timer.f90](../core/run_timer.f90) |
| MPI 主机、目录与 CSF 进度 | [mpi_run_logging.f90](mpi_run_logging.f90) |
| 工作目录与输入错误 | [mpi_work_paths.f90](mpi_work_paths.f90)、[mpi_change_directory.f90](mpi_change_directory.f90)、[mpi_current_directory.f90](mpi_current_directory.f90)、[mpi_make_directory.f90](mpi_make_directory.f90)、[mpi_io_errors.f90](mpi_io_errors.f90) |
| 组态状态函数（CSF）完整基组、RCI 分块读取和 RMCDHF 输入 | [mpi_csf_basis_input.f90](mpi_csf_basis_input.f90)、[mpi_csf_block_input.f90](mpi_csf_block_input.f90)、[mpi_rmcdhf_csf_input.f90](mpi_rmcdhf_csf_input.f90)、[mpi_csf_collectives.f90](mpi_csf_collectives.f90) |
| 核参数与径向波函数输入 | [mpi_nucleus_input.f90](mpi_nucleus_input.f90)、[mpi_radial_wavefunction_file.f90](mpi_radial_wavefunction_file.f90)、[mpi_radial_wavefunction_reader.f90](mpi_radial_wavefunction_reader.f90) |
| 角系数分片与 RCI 复用校验 | [mpi_mcp_calculation_input.f90](mpi_mcp_calculation_input.f90)、[mpi_reuse_checksum.f90](mpi_reuse_checksum.f90) |
| 稀疏矩阵乘法和 Davidson 初始向量 | [mpi_sparse_matrix_product.f90](mpi_sparse_matrix_product.f90)、[mpi_initial_eigenvectors.f90](mpi_initial_eigenvectors.f90) |

## MPI 运行日志

串行、OpenMP 和 MPI 应用使用 `core` 中的 `run_timer` 记录开始时间、结束时间和总墙钟时间。
`start_mpi_application` 和 `initialize_mpi_runtime_with_status` 在 MPI 初始化后由 rank 0 记录开始时间。
`finish_mpi_application` 在集体 `MPI_Finalize` 返回后，由 rank 0 打印结束时间、总墙钟时间和完成消息。
启停例程之间用 `integer(int64)` 传递开始时的时钟计数。

`Participating nodes:` 汇总主机数、MPI rank 总数和每台主机上的 rank 数。配置 rank 本地工作目录的程序还会报告
启动目录、rank 0 的串行 I/O 目录和并行 I/O 根目录。所有 rank 的路径值相同时显示一行，多个路径按相同值归并并标注
适用的 rank，例如 `0-2,4`。`prepare_mpi_work_directories` 使用 rank 0 广播的顶层 `mpi_tmp` 作为共用根目录，以启动目录解析相对路径，并创建和进入当前 rank 的工作目录。永久 I/O 目录为启动目录。详见 [MPI 工作目录](../../../manual/workflow.md#mpi-工作目录)。编号使用全局 rank，至少三位，例如 `000`、`001`、`1000`。

| 使用临时目录的程序 | 写入各自 rank 子目录的文件 |
| --- | --- |
| `spin-angular_mpi` | 角系数分片在临时根目录。诊断程序的相对路径计时和排序前记录保存在各 rank 子目录 |
| `mcdhf_mpi` | 角系数读取跟踪和位模式诊断 |
| `ci-solver_mpi` | 各 rank 的 CI 续算文件及源记录 |
| `biorthtransform_mpi`、`transition_mpi` | 双正交一体角系数缓存、跃迁多极角系数缓存 |

程序以该工作目录为基准打开 rank 本地文件。需要显式路径时，使用 `mpi_scratch_directory(startup_directory, scratch_root, rank)` 取得同一目录，即使配置的是相对根目录也可在切换工作目录后使用。角系数和 SCF 的主日志写在启动目录。

[`csf_progress_reporter`](../core/csf_progress.f90) 供按 CSF 顺序计算的串行和 MPI 应用复用。
每个块或块对创建一个新的报告器，在进入本地 CSF 行或列时调用 `report(phase, block_index, csf_index, csf_count)`。
MPI 版本仅在 rank 0 调用并传入 `distributed=.true.`。跃迁计算还传入 `final_block_index`，输出初态块到末态块的配对。
`gj`、`hyperfine` 和 `isotope` 遍历整个基组，可省略 `block_index`，按基组总数报告。
首次调用立即打印，后续调用按该块的 CSF 总数和本地墙钟时间节流。

| 块内 CSF 总数 | 两次进度输出的最短间隔 |
| --- | --- |
| 1–999 | 1 秒 |
| 1,000–9,999 | 5 秒 |
| 10,000–99,999 | 10 秒 |
| 100,000 及以上 | 20 秒 |

## 角系数分片与 RCI 复用校验

[正式程序和诊断程序](../../apps/spin-angular/mpi/README.md)共用[分片验证](mpi_angular_shards.f90)、[共享 CSF 映射](mpi_csf_storage.f90)和[节点授权](mpi_memory_domain.f90)。各 rank 在临时根目录写 `mpi_RRR.spin-angular.part`，按块顺序写稀疏结构、系数段和目录。所有 rank 在写尾标前核对载荷，关闭后同步并分别发布为 `mpi_RRR.spin-angular`。读取时只接受 [ANG-CSFS](../../../docs/implemented/design-0034-cache-restart-mcp-names.md#ang-csfs)，核对代次、基组摘要和块分区。

跨基组 RCI 复用时，rank 0 核对整个矩阵块的摘要，再向各 rank 分发对应行的摘要。各工作进程读取分给自己的行并独立复核。

## 对称稀疏哈密顿量乘法

`multiply_mpi_sparse_matrix` 用一个实对称稀疏哈密顿量 $H\in\mathbb{R}^{N\times N}$ 作用于一批向量 $B\in\mathbb{R}^{N\times M}$，得到 $C=HB$。设进程数为 $P$，Fortran 列号 $j$ 从 1 开始，则第 $j$ 列分配给编号从 0 开始的 rank $(j-1)\bmod P$。每个 rank 按列连续存放上三角非零元。第 $j$ 列的末位置 $e_j$ 由 `stored_segment_end_offsets(j)` 给出，并存放 $H_{jj}$。该列在本地数组中的起始位置为

$$
s_j=
\begin{cases}
1, & j\le P,\\
e_{j-P}+1, & j>P.
\end{cases}
$$

每个 rank 的局部结果 $C^{(p)}$ 从零开始。对所属列 $j$ 和每个输入向量 $k$，先累加对角元。对同列每个已存的非对角元 $H_{ij}$（$i<j$），`sparse_dot_scatter` 同时累加两个对称贡献。

$$
\begin{aligned}
C^{(p)}_{jk} &\gets C^{(p)}_{jk}+H_{jj}B_{jk}
    &&\text{for the diagonal},\\
C^{(p)}_{jk} &\gets C^{(p)}_{jk}+H_{ij}B_{ik},\\
C^{(p)}_{ik} &\gets C^{(p)}_{ik}+H_{ij}B_{jk}
    &&\text{for each stored } i<j.
\end{aligned}
$$

`allreduce_mpi_real_sum` 用 `MPI_Allreduce` 将 $NM$ 个元素逐项求和，每个 rank 得到完整的乘积。

$$
C_{ik}=\sum_{p=0}^{P-1} C^{(p)}_{ik}
      =\sum_{j=1}^{N} H_{ij}B_{jk}.
$$

`allreduce_mpi_integer_sum` 将同样的逐元素求和用于整数。`reduce_mpi_real_sum_to_root` 和 `reduce_mpi_real_max_to_root` 用 `MPI_Reduce` 在 rank 0 接收逐元素求和或 $\max_p x^{(p)}_i$。[非对角元累加实现](../core/sparse_dot_and_scatter.f90)

[四个归约过程](mpi_utilities.f90)直接用调用方的数组接收结果，避免在每个进程的栈上再创建等长数组。
`MPI_Allreduce` 在所有 rank 使用 `MPI_IN_PLACE`。`MPI_Reduce` 仅在 rank 0 使用
`MPI_IN_PLACE`，其他 rank 保留本地输入，并传入 MPI 会忽略的单元素接收缓冲区。
例如 1,093,303 个双精度 Slater 积分的临时副本需要 8,746,424 字节，已超过 8 MiB。
[MPI 接口测试](../../../test/f2018/mpi_contracts.f90)覆盖该长度、零长度及各 rank 的结果。

## Davidson 初始本征向量

`estimate_mpi_initial_eigenvectors` 取 $H$ 的左上主子矩阵 $A=H_{1:n,1:n}$，其中 $n=\min(N,n_{\mathrm{limit}})$。各 rank 将所负责列的元素写入长度为 $n(n+1)/2$ 的打包数组。上三角列内第 $i$ 行的一基索引为

$$
\operatorname{idx}(i,j)=\frac{j(j-1)}{2}+i,\qquad 1\le i\le j\le n.
$$

对这些打包数组求全局和后，各 rank 对相同的 $A$ 调用 `DSPEVX`，按本征值索引选择最低的 $h$ 个本征对。传给 LAPACK 的绝对容差取 `2*dlamch("S")`。

$$
A u_k=\lambda_k u_k,\qquad
k=1,\ldots,h,\qquad
\lambda_1\le\cdots\le\lambda_h.
$$

每个 $u_k$ 在末尾补零到长度 $N$，作为 Davidson 的起始向量。`basis_vectors` 先按 Fortran 列顺序保存向量，再保存本征值。设 $W$ 为该一维数组，则

$$
\begin{aligned}
W_{(k-1)N+i}
  &=\begin{cases}
      (u_k)_i, & 1\le i\le n,\\
      0,       & n<i\le N,
    \end{cases}\\
W_{Nh+k} &= \lambda_k,\qquad 1\le k\le h.
\end{aligned}
$$

## CSF 描述符共享内存

`allocate_shared_csf` 为每个 MPI 共享内存域分配一份数组。同域只有一个 rank 的情况下使用普通进程内存。全局 rank 0 将描述符直接读入数组，`publish_shared_csf` 把内容发送给其他域的代表，再同步域内读者。所有调用者结束读取后调用 `release_shared_csf`，集中解除描述符视图和释放窗口。 [共享内存实现](mpi_shared_csf_descriptors.f90)

`shared_csf_pool` 支持同一进程同时持有独立的窗口实例。每个显式加载的基组保有自己的标识和块边界。绑定切换描述符视图，对应的轨道表和对称块元数据由调用方安装。释放其他池不会改变当前绑定。窗口由调用方在 MPI 结束前集体释放。

`spin-angular_mpi` 和 `ci-solver_mpi` 按对称性块共享三类描述符。`mcdhf_mpi` 在 SCF 中共享全基组的占据数。`gj_mpi`、`hyperfine_mpi`、`isotope_mpi` 和 MPI 电子密度路径共享只读全基组。`transition_mpi` 分别读取初态和末态，rank 0 重排并发布合并后的基组，随后释放两个输入池。`biorthtransform_mpi` 逐侧复用一个池，每侧角系数就绪后释放该池。

## 径向波函数的近原点指数、插值与正交化

`read_mpi_radial_wavefunction_records` 按主量子数 $n$ 和相对论角量子数 $\kappa$ 匹配广播的轨道记录。设核电荷数为 $Z$，原子单位下的光速为 $c$。`orbital_origin_exponents` 用以下公式，点核分支在根号内为负时调用 `finalize_mpi_runtime`。

$$
\gamma_\kappa=
\begin{cases}
|\kappa|,& \text{finite nucleus},\\[2pt]
\sqrt{\kappa^2-(Z/c)^2},& \text{point nucleus}.
\end{cases}
$$

随后，每个 rank 调用 `interpolate_radial_orbital` 将径向大分量 $P(r)$ 和小分量 $Q(r)$ 插值到当前网格。对目标半径 $r$，记按插值程序选取的源节点为 $x_1,x_2,\ldots$。对任一分量 $f$，Aitken 插值表以 $T_{m,1}(r)=f(x_m)$ 起始，递推式为

$$
T_{m,j}(r)=
\frac{
 (x_m-r)T_{j-1,j-1}(r)-(x_{j-1}-r)T_{m,j-1}(r)
}{x_m-x_{j-1}},\qquad 2\le j\le m.
$$

第 $m$ 轮估计取 $f_m=T_{m,m}(r)$。两分量均非零时，分别计算相对改变量 $|(f_m-f_{mathrm{prev}})/f_m|$，其中 $f_{mathrm{prev}}$ 为上次保存的估计，初值为零。两者均小于 `working_tolerance` 时接受结果。插值最多使用 13 个节点，节点总数不足时以源网格长度为限。随后 `interpolate_radial_orbital` 用 `integrate_weighted_radial_overlap` 的径向积分归一化两个分量。

$$
\begin{aligned}
\langle i,j\rangle
  &=\int_0^\infty \bigl[P_i(r)P_j(r)+Q_i(r)Q_j(r)\bigr]\,\mathrm{d}r,\\
(P_i,Q_i)&\gets \frac{(P_i,Q_i)}{\sqrt{\langle i,i\rangle}}.
\end{aligned}
$$

积分在源码中用离散求积实现，两个轨道的积分上限取它们当前记录的末网格索引的较小值。所有轨道都加载后，`orthogonalize_radial_orbitals` 按原有顺序逐一去掉当前轨道在先前同 $\kappa$ 轨道上的投影。每次用刚更新的当前轨道重新计算重叠。相同的投影系数也用于原点系数 $a_i$。

$$
(P_i,Q_i,a_i)
 \;\gets\;
(P_i,Q_i,a_i)-\langle i,j\rangle(P_j,Q_j,a_j),
\qquad j<i,\quad\kappa_j=\kappa_i.
$$

对发生投影的轨道，例程按更新后的范数重新缩放两个分量和原点系数，再从径向尾部逐点检查 $|P_i(r)|<0.01\,\mathrm{accy}$。满足条件的尾点将两个分量都置零。[插值](../core/radial_orbital_interpolation.f90) · [径向重叠](../core/weighted_radial_overlap.f90) · [Schmidt 正交化](../core/radial_orbital_orthogonalization.f90)

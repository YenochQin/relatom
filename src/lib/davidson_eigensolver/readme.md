# Davidson 本征求解器

`solve_davidson_eigenpairs` 使用分块 Davidson 迭代，求实对称矩阵 $A$ 谱端的若干本征对。调用方给出 $A$ 的对角元，把正交归一的初始向量按列放入工作区，并提供对一批列向量执行 $AV$ 的回调 `davidson_matrix_vector_operator`。完整矩阵的存储由调用方负责。本文按 RelAtom `4272dea` 后的 Plan 0021 D5–D9 及统一配置核对。 [入口源码](davidson_eigensolver.f90)

| 文件 | 过程 | 职责 |
| --- | --- | --- |
| [davidson_callbacks.f90](davidson_callbacks.f90) | `davidson_matrix_vector_operator`、`davidson_basis_check` | 定义矩阵乘法和可选的基向量检查接口 |
| [davidson_eigensolver.f90](davidson_eigensolver.f90) | `solve_davidson_eigenpairs` | 执行矩阵乘法回调和对角预条件 |
| [davidson_solver_control.f90](davidson_solver_control.f90) | `control_davidson_solver` | 选择谱端、划分工作区、调度并打包结果 |
| [davidson_initial_subspace.f90](davidson_initial_subspace.f90) | `initialize_davidson_subspace` | 扩充初始子空间并构造首个投影 |
| [davidson_orthonormalization.f90](davidson_orthonormalization.f90) | `orthonormalize_davidson_vectors` | 对新增列执行两遍改进 Gram–Schmidt |
| [davidson_projected_matrix.f90](davidson_projected_matrix.f90) | `update_davidson_projected_matrix` | 追加上三角打包投影矩阵的列 |
| [davidson_iteration.f90](davidson_iteration.f90) | `iterate_davidson_solver` | 求解投影本征问题，扩展或重启子空间并回写结果 |
| [davidson_convergence.f90](davidson_convergence.f90) | `check_davidson_convergence` | 检查 Ritz 值变化和最新基列上的系数，排序待处理态 |
| [davidson_residual_expansion.f90](davidson_residual_expansion.f90) | `expand_davidson_residuals` | 计算 Ritz 残差及预条件右端项 |
| [davidson_subspace_restart.f90](davidson_subspace_restart.f90) | `restart_davidson_subspace` | 保留谱端 Ritz 向量并压缩子空间 |
| [davidson_basis_transform.f90](davidson_basis_transform.f90) | `transform_davidson_basis` | 按行暂存结果并原地右乘系数矩阵 |

## 生产配置

`ci-solver`、`ci-solver_mpi`、`mcdhf` 和 `mcdhf_mpi` 每次启动创建一份
[`davidson_options`](../core/solver_dimensions.f90)。MPI 由 rank 0 在启动目录读取 TOML，广播各进程共用的求解设置。
同一份配置用于选根预检、初猜、工作区分配和各块求解。矩阵与混合系数的文件格式不变。

| 参数 | 默认值 | 紧凑模式 |
| --- | ---: | ---: |
| 直接对角化的最大阶数 | 2000 | 2000 |
| 冷初猜前导子矩阵的最大阶数 | 2000 | 2000 |
| 额外子空间列数 | 80 | 40 |
| 每根基础迭代预算 | 200 | 200 |
| 本征值变化、系数筛选、残差容差 | `1e-17`、`1e-9`、`1e-9` | 同默认值 |
| 内存模式扩展宽度 | 1 | 1 |

`[ci-solver]` 或 `[mcdhf]` 中省略 `davidson_profile` 或设为 `"default"` 均使用默认配置。将以下一行加入对应的程序表，额外列数即为 40。其他值在选根及打开混合输出之前报错。

```toml
davidson_profile = "compact"
```

正式求解器在返回前用原始矩阵算子核验本征对。独立的[迭代诊断](../../diagnostics/lib/davidson_eigensolver/davidson_iteration.f90)记录初始、重启和最终残差。两种实现共用[子空间更新和结果形成](davidson_steps.f90)，不向正式过程传入打印或检查开关。

记 $N$ 为当前块的阶数，$m$ 为最高请求根号。$N\le2000$ 时使用直接解，单 CSF 块保留平凡解。
大块从前 2000 行列构造冷初猜。MCDHF 可以复用完整且有效的旧列。
例如选根 1、30 时 $m=30$，工作区与迭代预算按前 30 根估算。CI 磁盘模式一次最多扩展 $m$ 列。
输入层限制 $m\le\min(N,2000)$，同时检查工作区可寻址性。

- 子空间上限 $L=\min(N,2m+c)$，默认 $c=80$，紧凑模式 $c=40$。
- CI 迭代上限 $\max(200m,\lfloor N/10\rfloor)$。MCDHF 每次块求解上限 $\min(200m,N)$。
  两者均独立于外层 SCF 轮数。
- 实数主工作区为 $(2N+2L+11)L+m$ 个双精度元素。MPI 由 rank 0 保存完整子空间，
  工作进程另持结果区和批次缓冲。超限不会自动切换配置。紧凑模式可能增加重启次数或导致限步。
- 求解器测试探针可通过 `Davidson profile=` 记录启动配置。MCDHF 和 CI 的常规配置段不显示该项。`Davidson order=` 记录每个迭代块的实际维度、扩展宽度、
  预算和容差。这里的 `initial_limit` 是冷初猜上限。是否使用旧列见 `Davidson warm start=`。
  `RELATOM_DAVIDSON_CHECKS` 只控制独立诊断。

此前 4000 阶配置允许选择第 2001–4000 根。现在两种模式都在选根时拒绝超过 2000 的根号。
额外列数控制迭代子空间容量，不会扩大可选根号范围。四位根号的输出格式继续保留。
边界调整依据见 [Zn I 固定 CI 矩阵重放](../../../docs/reviews/evidence-0053-zn-i-as2-ci-rediagonalization.md)和
[完整 MCDHF 对照](../../../docs/reviews/evidence-0054-zn-i-as2-mcdhf-davidson.md)。

上述三项容差用于 Davidson 迭代。初猜 LAPACK `DSPEVX` 的 `ABSTOL` 仍沿用各存储路径的设置。
配置统一不保证不同数学库和 MPI 归约顺序下逐位相同。另见[统一配置初版记录](../../../docs/reviews/evidence-0052-unified-davidson-options.md)。

## 目标本征对与工作算子

设 $N$ 为 `matrix_order`，$L$ 为 `subspace_limit`，$k$ 为当前子空间列数。原矩阵的本征值按升序编号。设 $a$ 和 $b$ 分别为请求序号的最小值和最大值。若范围起点有效，`control_davidson_solver` 用闭区间 $[a,b]$ 生成目标序号。否则读取 `selected_pair_indices`，遇到首个非正项时停止。

为使投影求解始终从低端取值，设 $\sigma$ 为谱端符号，$j$ 为原本征对序号，$j'$ 为内部序号，$m$ 为 `spectrum_end_pair_count`。数值 $m$ 计算从所选谱端到最远目标的跨度，`selected_pair_count` 则记录实际选择的本征对数。

$$
(\sigma,j',m)=
\begin{cases}
(+1,j,b), & a+b-1\le N,\\
(-1,N-j+1,N-a+1), & a+b-1>N.
\end{cases}
\qquad
\widehat A=\sigma A .
$$

以下的 Ritz 值 $\theta_i$ 属于 $\widehat A$，索引 $i$ 使用内部顺序。高端求解将工作区内的目标序号改写为 $N-j+1$。回调始终计算原矩阵 $A$ 的作用，初始化和迭代在把结果写入工作投影前应用 $\sigma$。 [目标选择与结果打包](davidson_solver_control.f90)

## 稀疏初猜与初始子空间

CI 和 MCDHF 的常用内存路径使用上三角稀疏列，列末项为对角元。核心初猜过程用 64 位累计偏移取前导主子矩阵并按上三角打包。串行乘法回调把每个存储的非对角元贡献加到两个对称位置。MPI 回调按 rank 轮转分列，再归约局部乘积。 [核心初猜](../core/sparse_eigensolver_initial_basis.f90) · [串行稀疏乘法](../core/sparse_symmetric_matvec.f90) · [MPI 稀疏乘法](../mpi/mpi_sparse_matrix_product.f90)

调用方也可提供已有初猜。`initialize_davidson_subspace` 计算这些初始列的 $Ab_j$，取上一批矩阵乘积中所需的前几列正交化，作为下一批初始基。`control_davidson_solver` 传入的目标初始列数为 $m+1$，实际扩充受子空间容量限制。令 $B_{\rm batch}$ 为上一批基的相应列，$\operatorname{MGS}_2(V;Q)$ 表示将 $V$ 相对已有列 $Q$ 做两遍正交归一化，则新增基列为

$$
B_{\rm new}=\operatorname{MGS}_2(A B_{\rm batch};Q).
$$

直接初始化时，零初猜对应 $b_1=\mathbf 1/\sqrt N$。公开入口 `solve_davidson_eigenpairs` 要求调用方提供至少一个初猜。初始化结束时，依次应用谱端符号并构造第一份投影。[初始子空间源码](davidson_initial_subspace.f90)

### 两遍改进 Gram–Schmidt

对于每个已有的单位参考列 $q_i$，逐次从新增列 $v_j$ 去掉投影。随后依次归一化每个新列，并用归一化后的新列更新其后各列。下面的更新在两遍中各执行一次，归一化要求被处理的列具有非零范数。

$$
v_j\leftarrow v_j-q_i(q_i^{\mathsf T}v_j),
\qquad
q_j=\frac{v_j}{\sqrt{v_j^{\mathsf T}v_j}} .
$$

已有列包括给定约束和当前子空间基。第一遍保留可归一化的微小方向。第二遍的输入已归一化，若投影后范数小于或等于 $N\epsilon$，或任一遍得到的范数小于或等于浮点类型的最小正规数，就选取在已有基上投影最小的坐标单位向量，对其做两遍正交化，再归一化。这样一批线性相关的修正向量也能构造正交的扩展基。[正交化源码](davidson_orthonormalization.f90)

## 投影和收敛判定

令 $B=[b_1,\dots,b_k]$ 为当前正交基，$W=\widehat A B$ 为已缓存的算子乘积。追加基列时只补算对应的新投影列。按列排列的上三角打包下标从 1 开始。

$$
S=B^{\mathsf T}W,\qquad
S_{ij}=b_i^{\mathsf T}W_{:j},\qquad
\pi_U(i,j)=i+\frac{j(j-1)}2,\quad i\le j .
$$

`iterate_davidson_solver` 将打包投影复制给 `DSPEVX`，求指定数量的低端投影本征对。设 $c_i$ 为投影空间的系数，则全空间近似向量为

$$
S c_i=\theta_i c_i,\qquad x_i=Bc_i .
$$

[投影源码](davidson_projected_matrix.f90) · [主迭代源码](davidson_iteration.f90)

`check_davidson_convergence` 用 Ritz 值变化 $\Delta_i$ 和最近一批基列上的绝对系数最大值 $g_i$ 决定残差检查的顺序。当所有 $\Delta_i<\varepsilon_E$ 时，主迭代将全部目标态直接送交残差检查。否则按下式计算 $g_i$，其中 $s$ 为提交给该过程的新增列数。即使 $s=0$，也使用最后一个系数。

$$
\Delta_i=|\theta_i-\theta_i^{\mathrm{old}}|,
\qquad
g_i=\max_{\ell=k-\max(1,s)+1,\ldots,k}|(c_i)_\ell| .
$$

系数筛选后，主迭代先按 $g_i$ 降序处理 $g_i\ge\varepsilon_C$ 的目标态，再补上其余目标态。若全部通过系数筛选，则按选择次序检查全部残差。`screening_passed` 记录 Ritz 值或系数筛选的结果，`residuals_converged` 记录实际残差检查的结果。子空间尚未达到全空间阶数时，只有全部目标态的全空间残差范数都低于阈值才接受当前解。 [优先级筛选](davidson_convergence.f90) · [主迭代](davidson_iteration.f90)

### CI 逐根残差日志

在 RelAtom `7a53c5b` 基础上，`solve_davidson_eigenpairs` 新增可选参数 `report_residuals`，默认关闭。[串行 CI](../../apps/ci-solver/serial/diagonalize_hamiltonian_block.f90) 和 [MPI CI](../../apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90) 的 Davidson 路径打开此选项，MPI 仅由 rank 0 输出。串行 MCDHF 沿用默认值。MPI MCDHF 在详细输出或下述检查开启时报告残差。

`Davidson initial` 记录首轮，`Davidson restart` 记录子空间压缩后的保留列数，`Davidson final` 记录返回的近似解，包括达到迭代上限（状态码 `2048`）的情况。同一轮只输出一组，最终结果优先。每组逐根写入标准输出并刷新。这里的 `restart` 指迭代内部的子空间重启，与从磁盘恢复 Hamiltonian 矩阵行相互独立。

`iter` 为迭代序号，`subspace` 为当前基列数，`root` 为块内按原谱升序编号的根。CI 从第一个根求到最高选定根，日志也包含中间根。`residual` 为全空间残差二范数，`below_tol` 表示本轮该根的残差严格小于 `tol`。即使本轮只扩展一个方向，诊断仍会用缓存的基向量和算子乘积计算各根残差，不增加矩阵乘法回调次数。

### MPI CI 与 MCDHF 的统一迭代

[共用 MPI 驱动](../mpi/mpi_davidson.f90) 在每个块建立独立的求解上下文。rank 0 调用原有的 `solve_davidson_eigenpairs`，负责初猜求根、投影、预条件、两遍正交化、选根、重启和停止决定。串行库仅提供可选的 [Davidson 上下文接口](davidson_callbacks.f90)，不依赖 MPI。每次求解单独保存反向通信状态。回调可以使用独立工作区发起本地串行求解。MPI 回调仍须保持所有进程的集合通信顺序一致。

所有 rank 使用 `MPI_COMM_WORLD`。rank 0 发布请求类型、序号、块号、阶数和批宽，并广播连续的 $Nq$ 个双精度数。各 rank 用同一批输入执行原存储回调，回调内部仅做一次乘积求和。初始的 $m$ 列和随后补足的列都经过这条路径。只有 rank 0 持有完整 $B,W$，工作进程使用当前批次缓冲区和结果区。每个正式批次的额外输入载荷为 $8Nq$ 字节。通信长度以 64 位计算，超过 MPI 单次计数时分段。原串行工作区偏移仍须能由默认整数表示。

`Davidson final` 报告从缓存得到的残差。串行入口在迭代成功后，用原算子重新计算整个跨度的乘积，并逐一检查请求根的 $\|Hx_i-\lambda_i x_i\|_2$。高端求解使用反射后的列号和恢复原符号的本征值。若范数非有限或未严格低于 `residual_tolerance`，返回 `-1004`。这一批乘积复用打包结果后的工作区，磁盘算子需额外扫描一次。

MPI 驱动通过自身协议复核全部返回根，输出 `Davidson verified`，串行入口跳过重复复核。两条路径均将复核乘法与正式乘积计数分开。限步返回的近似值保留在求解器工作区，应用不会把它们写入结果或交给 SCF。

### MPI 诊断

`mcdhf_mpi_diag` 与 `ci-solver_mpi_diag` 的 rank 0 读取 `RELATOM_DAVIDSON_CHECKS` 并统一发布开关。设为 `1` 时，前 100 轮输出 `Davidson check`、逐根残差和 `Davidson Ritz`。Ritz 值属于平移后的 Hamiltonian，`abs_delta` 是同序号 Ritz 值相对上一轮的绝对变化量，首轮为 `NA`。诊断关闭时不重算缓存。

[批次检查](../../diagnostics/lib/mpi/mpi_davidson_checks.f90) 独立广播 rank 0 的参考副本。每条 `Davidson batch` 记录实际送入乘法的批宽、最大列差二范数和逐位比较结果。失败时 `first_mismatch_col` 为批内一基列号，`rank` 为首个不一致的进程。MCDHF 还在密度更新入口检查各 rank 最终消费的能量和系数。

令 $J$ 为 `first_col` 至 `subspace` 的列。首轮和压缩前后检查全部当前列，普通扩展检查新增列及其与现有列的交叉项。

| 字段 | 量及解释 |
| --- | --- |
| `rank_diff` | 正式发送批次与参考副本的最大列差。压缩后保留列未重新发送，`after_restart` 标为 `NA` |
| `orth_error` | rank 0 的 $B^T B-I$ 涉及 $J$ 的元素的最大绝对值 |
| `projection_skew` | rank 0 的 $B^T W-W^T B$ 涉及 $J$ 的元素的最大绝对值，独立计算两个方向 |
| `cache_error` | $\|W(:,J)-\widehat A B(:,J)\|_2$，单列取向量二范数，多列取最大奇异值 |

每个受检列通过独立的缓存检查请求重算一次。磁盘模式会重新定位并读矩阵。该计数见 `diagnostic_products`，不计入正式乘法。rank 0 另需暂存 $N\times\#J$ 个双精度差值。重算沿用同一乘法实现，检验的是缓存一致性。Hamiltonian 元素和输出本征对需要独立参照。

## 残差修正与对角预条件

`expand_davidson_residuals` 利用同一组 Ritz 系数计算原始残差及其二范数。

$$
r_i=Wc_i-\theta_i Bc_i,\qquad
\rho_i=\sqrt{r_i^{\mathsf T}r_i}.
$$

若 $\rho_i<\varepsilon_R$，该候选态跳过扩展，保留扩展槽给下一个候选态。否则用相邻 Ritz 值间隔 $\gamma_i$ 与 $\rho_i$ 比较，决定沿 $x_i$ 方向修正残差的幅度 $\eta_i$。此幅度使用当前 Ritz 值与上轮 Ritz 值的差 $\Delta_i$。

$$
\gamma_i=
\begin{cases}
|\theta_2-\theta_1|, & i=1,\\
\min(|\theta_i-\theta_{i-1}|,|\theta_{i+1}-\theta_i|), & i>1,
\end{cases}
\qquad
\eta_i=
\begin{cases}
\sqrt{\Delta_i\,\rho_i}, & \gamma_i>\rho_i,\\
\min(\Delta_i,\sqrt{\Delta_i}), & \gamma_i\le\rho_i .
\end{cases}
$$

$$
u_i=r_i-\eta_i x_i .
$$

$u_i$ 是预条件右端项。`expand_davidson_residuals` 对每轮新增列数同时施加 `expansion_block_size` 和剩余子空间容量 $L-k$ 两个上限。[残差扩展源码](davidson_residual_expansion.f90)

`iterate_davidson_solver` 传给对角预条件器的原谱坐标值是 $\lambda_i^{\rm prec}=\sigma(\theta_i-\delta_i)$，其中 $\delta_i$ 是 `preconditioner_shifts(i)`，在当前 `expand_davidson_residuals` 中为每个新增候选赋值为零。令 $D$ 为以 $A_{jj}$ 为对角元的对角矩阵。`solve_davidson_eigenpairs` 对第 $j$ 个分量计算

$$
t_{ji}=D_{jj}-\lambda_i^{\rm prec},
\qquad
(z_i)_j=
\begin{cases}
(u_i)_j/t_{ji}, & |t_{ji}|>10^{-6},\\
10^6(u_i)_j, & |t_{ji}|\le 10^{-6}.
\end{cases}
$$

`solve_davidson_eigenpairs` 逐分量计算局部分母，调用方传入的对角数组始终只读。返回迭代后，$z_i$ 相对已有基和约束正交归一化，再由回调计算新增列的算子乘积。[预条件源码](davidson_eigensolver.f90) · [迭代调度](davidson_iteration.f90)

## 子空间重启与结果

重启保留列数 $d$ 至少覆盖目标跨度 $m$。容量允许时给后续扩展预留三列。
实际向 DSPEVX 请求的列数 $q$ 还要满足末根的间隔计算。令 $k$ 为本轮投影阶数。

$$
d=\max\!\left(m,\min\!\left(\max\!\left(\left\lfloor\frac L2\right\rfloor,2m\right),L-3\right)\right),
\qquad q=\begin{cases}
\max(\min(k,d),m+1),&k<N,\\
\min(k,d),&k=N.
\end{cases}
$$

当 $k<N$ 时，第 $m+1$ 个 Ritz 值用于计算第 $m$ 根的最近间隔，即便这列不保留到重启后。
完整空间无需扩展。工作区必须满足 $m\le q\le k$，返回前逐列检查向量范数和残差的有限性，
拒绝零范数向量。最终残差直接在已变换的算子乘积列中计算，无需第 $m+1$ 个临时乘积列。

当 $k=L$ 且继续迭代时，`restart_davidson_subspace` 取最近一次投影求解中前 $d$ 个 Ritz 系数 $C_d=[c_1,\ldots,c_d]$。程序同步压缩基和算子乘积，在新基中直接将投影置为对角矩阵，并把投影本征向量设为单位阵。

$$
B'=BC_d,\qquad
W'=WC_d,\qquad
S'=\operatorname{diag}(\theta_1,\dots,\theta_d),\qquad
C'=I_d.
$$

`transform_davidson_basis` 每次暂存一整行乘积后才覆盖原数组的前 $d$ 列。用于返回结果时，乘积列数改为 $m$。残差通过或子空间达到全空间阶数时，主迭代进入结果回写。超过迭代上限时返回上轮已求得的近似，状态码为 `2048`。原谱中的本征值及用变换后的向量和乘积重新计算的残差范数满足

$$
\lambda_i=\sigma\theta_i,
\qquad
\|A x_i-\lambda_i x_i\|_2
=\|\widehat A x_i-\theta_i x_i\|_2 .
$$

[重启源码](davidson_subspace_restart.f90) · [基变换源码](davidson_basis_transform.f90)

## 反向通信与结果布局

| `operation_code` | 请求 |
| --- | --- |
| `0` | 开始或结束求解 |
| `1` | 对扩展方向做预条件 |
| `2` | 为初始化计算矩阵–向量乘积 |
| `3` | 为迭代更新计算矩阵–向量乘积 |

直接调用 `control_davidson_solver` 时，首个实参是本次求解专用的 `type(davidson_state)`。以操作码 0 开始时重置它，在后续回调之间保留同一个对象和工作区。公共入口 `solve_davidson_eigenpairs` 自动管理该对象，在校验输入前将迭代数和乘积数清零。每次返回的请求槽中，未使用的项均为零。

公共入口拒绝非有限初猜、对角元和容差，返回 `8192`。初猜长度由工作区检查确认后才读取。
正式乘积按成功完成的列数计数。串行回调或 MPI 归约产出非有限值时，整批返回 `-1002`，
此前完成的列仍计入总数。初始乘积失败时迭代数为零。扩展乘积失败时保留最后完成的迭代数。
独立复核与诊断不增加正式乘积数。参见[重入与故障回归](../../../docs/reviews/evidence-0051-davidson-reentry-and-scf-cleanup.md)。

`initialize_davidson_subspace` 和 `iterate_davidson_solver` 用列号 $j$ 指定输入及输出。`control_davidson_solver` 根据各自在工作区的起点 $p_0$，将列号转换为一基地址 $p_0+(j-1)N$。`request_slots` 的第 1 至 3 项依次给出批次列数、输入地址和输出地址。预条件时第 4 至 7 项另给出 Ritz 值、整数工作区中的待处理本征对索引、残差范数和对角预条件位移的起点。

无约束时实数工作区至少需要 $2NL+2L^2+10L+m$ 个元素，整数工作区至少需要 $6L+m$ 个元素。旧 Ritz 值和收敛标志各占 $m$ 个元素。额外的保留 Ritz 对参与重启，无需保存其上轮值。

返回时，`real_workspace` 在约束列之后连续存放这 $m$ 个谱端近似本征对的数据。数组先放 $Nm$ 个全空间向量元素，再依次放 $m$ 个本征值、$m$ 个本征值绝对变化量和 $m$ 个残差范数。低端结果按本征值升序，高端结果按降序。收敛判定针对请求态，跨度内其余位置也保留当前近似。[控制与打包源码](davidson_solver_control.f90)

接口及符号迁移见 [Davidson 本征求解库命名迁移](../../../docs/implemented/design-0014-davidson-eigensolver-migration.md)。

## 来源

原 `DVDSON` 由 Andreas Stathopoulos 和 Charlotte Froese Fischer 编写。旧源码记录了 Fischer 的后续修订，并注明 `gdvd` 包装例程由 M. Saparov 编写。[原程序论文，1994](https://doi.org/10.1016/0010-4655(94)90073-6)

对角预条件和残差修正的算法背景见 Stathopoulos、Saad 与 Fischer 的论文。[Robust preconditioning，1995](https://doi.org/10.1016/0377-0427(95)00141-7)

# 同 κ 轨道的非对角拉格朗日乘子

2026-12-16。按 RelAtom `bc30edb` 加 [Plan 0021](../plans/plan-0021-runtime-correctness-and-scaling.md)
D5–D9、E1–E2 工作树核对。本文解释固定基组、实值、普通 EOL-MCDHF 的轨道正交约束。
第 3 节的分支和反例以统一策略前的版本为准。后续两端采用了[共用平滑策略](../reviews/evidence-0049-scf-policy-and-origin-quadrature.md)，
仍可显式选择原分支。

**结论。** 对两个均参与变分的正交轨道，驻点要求两个交叉投影给出同一个乘子。
在占据不同且公共一电子算符自伴的条件下，两式在驻点相同。远离驻点时，差式消去公共项，
和式给出两侧估计的加权平均。二者相差多少与轨道旋转方向上的能量导数直接相关。
同一个乘子不能消除非零的旋转导数。只看乘子大小、总能量变化或正交误差都无法判定驻定性。

**2026-12-20 实施补充。** 新启动的串行与 MPI 轨迹由
[共享例程](../../src/apps/mcdhf/common/scf_multiplier_pairs.f90)在首次构造乘子时遍历完整更新序列。
CSF 非活跃核中的满占据轨道仍可参与径向变分。对同 κ 的冻结与变分列保留单边约束，
包括二者都满占据的情况。两列均冻结或均变分且均满占据时跳过。首次选择后不因后续占据波动重排。
[约束源](../../src/apps/mcdhf/common/apply_lagrange_constraints.f90)用 $|\lambda/(q_i c)|$ 对比
$0.01\,\mathrm{ACCY}$，等于阈值时保留。筛选依据不含进程数，通过后才按原乘法次序累加各进程份额。
此举去掉显式的进程数依赖，无法消除浮点归约差。历史快照沿用原配对标签；
要复现旧版本的分摊后筛选，需使用对应旧程序。参见
[作业 117](../reviews/evidence-0083-ni-rotation-stationarity.md) 和
[作业 118](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md#147-作业-118-的跨体系乘子回归)。

## 1. 从 EOL 变分到代码中的符号

固定本轮归一化的 ASF 系数和权重，记泛函为
$\mathcal F=\sum_k w_k c_k^T H[\Phi]c_k$。以下只讨论同一 $\kappa$ 的两个轨道
$\phi_a=(P_a,Q_a)^T$ 和 $\phi_b$，内积为对两分量点积做 $dr$ 积分。
$q_a,q_b$ 为[广义占据数](../../src/apps/mcdhf/serial/update_scf_mixing.f90#L60)，
来自密度矩阵对角与 CSF 占据的收缩。它们通常不同于输入的能级权重。
EOL、势和占据的定义见 [Li 等，2023，式 (6)–(14)](https://www.mdpi.com/2218-2004/11/1/12)。

取 $G_a=\tfrac12\delta\mathcal F/\delta\phi_a$，在泛函中加入
$\mu_a(\langle a|a\rangle-1)+\mu_b(\langle b|b\rangle-1)+2\lambda\langle a|b\rangle$。
省略其他与此对正交的约束列，则

$$
G_a+\mu_a\phi_a+\lambda\phi_b=0,\qquad
G_b+\mu_b\phi_b+\lambda\phi_a=0.
$$

因此 $\lambda=-\langle b|G_a\rangle=-\langle a|G_b\rangle$。这里的 $\lambda$ 对应
`lagrange_multiplier_values`。在各自除以占据的径向方程中，两个系数为
$\lambda/q_a$ 和 $\lambda/q_b$。交换轨道标签时要同时交换占据、投影与所有有向积分。

[约束源](../../src/apps/mcdhf/common/apply_lagrange_constraints.f90#L36)对轨道 $a$ 加入
$\Delta X^P_a=r\lambda Q_b/(cq_a)$、$\Delta X^Q_a=-r\lambda P_b/(cq_a)$。
MPI 每个进程再除以进程数，随后求和。用不含本次约束的
[直接势](../../src/apps/mcdhf/serial/build_direct_radial_potential.f90#L46)和交换源定义

$$
A=\int\frac{Y_a(P_bP_a+Q_bQ_a)+c(P_bX_a^Q-Q_bX_a^P)}{r}\,dr,\qquad
B=A\big|_{a\leftrightarrow b}.
$$

这里的 $X$ 已含[非对角一电子项](../../src/apps/mcdhf/common/apply_off_diagonal_integrals.f90)。
把约束源代入，$A$ 的变化恰为 $-\lambda/q_a$，因为 $\langle b|b\rangle=1$。
实际代码还会跳过低于小量阈值的源。上述两式按未截断的连续方程书写。

令 $K_{ba}$ 为 [`integrate_one_electron_radial(b,a,1)`](../../src/lib/core/one_electron_radial_integral.f90#L39)。
模式 1 只含导数、$\kappa$ 和小分量质量项。核势已在 $Y$ 中，不能重复加入。对应算符为

$$
K=\begin{pmatrix}0&c(-\partial_r+\kappa/r)\\
c(\partial_r+\kappa/r)&-2c^2\end{pmatrix}.
$$

于是两侧给出的估计分别为

$$
u=q_a(A-K_{ba}),\qquad v=q_b(B-K_{ab}).
$$

在正交归一且径向边界项消失时，$K_{ba}=K_{ab}=K_0$。
实际离散导数和求积未必恰好满足此等式。若轨道不正交，还要保留对角乘子与重叠的乘积，
不能直接采用以下简化式。

## 2. 两种公式各自满足什么条件

先假定 $q_a,q_b>0$，且 $K_{ba}=K_{ab}=K_0$。置 $d_a=1/q_a,d_b=1/q_b$，
定义两侧交叉残差 $r_a=A-K_0-\lambda d_a$，$r_b=B-K_0-\lambda d_b$。

| 估计 | 施加的条件 | 表达式 |
|---|---|---|
| 差式 | $r_a-r_b=0$ | $\lambda_-=(A-B)/(d_a-d_b)$ |
| 和式 | $r_a+r_b=0$ | $\lambda_+=(A+B-2K_0)/(d_a+d_b)$ |

差式由两个投影方程相减得到。公共一电子项和相同的局域势贡献可以抵消。
[Desclaux 等，第 10 节，式 (10.17)–(10.18)](https://www.ceremade.dauphine.fr/~dolbeaul/Preprints/Fichiers/livreclaude8.pdf#page=26)
给出了占据加权的对称关系与差式，并指出近等占据时需要避免小分母。
该文没有给出 RelAtom 的 0.1 切换阈值。

和式还可写为

$$
\lambda_+=\frac{q_bu+q_av}{q_a+q_b}
=\underset{\lambda}{\arg\min}\, [q_a r_a^2+q_b r_b^2].
$$

求导得 $-2(r_a+r_b)$，二阶导数为 $2(d_a+d_b)>0$。
因此和式位于 $u,v$ 之间。该最小化只涉及两个交叉分量，不能推断下一轮能量一定降低。
相对地，$\lambda_-=(q_bu-q_av)/(q_b-q_a)$ 是外推，可落在两侧估计之外。
两侧误差若以公共加性偏差为主，差式可能有利。若两侧投影有独立误差，差式受小分母放大。

令 $\phi_a(\theta)=\phi_a\cos\theta+\phi_b\sin\theta$，
$\phi_b(\theta)=-\phi_a\sin\theta+\phi_b\cos\theta$，则

$$
\mathcal F'(0)=2(\langle b|G_a\rangle-\langle a|G_b\rangle)=2(v-u),
\qquad
\lambda_--\lambda_+=\frac{q_aq_b}{q_a^2-q_b^2}\mathcal F'(0).
$$

第一式按固定混合系数求导。若各目标根孤立且本征方程已解，固定权重并连续跟踪同一根时，
重新求根后的能量一阶导数相同。根交换、近简并或阻尼后尚未满足本征方程时需要另查。
第二式要求不同占据及公共 $K_0$。当 $q_a=q_b$ 时，差式不能确定乘子，
即使旋转导数为零也会出现 $0/0$。等占据本身不保证截断 CSF 空间具有轨道旋转不变性。

## 3. 统一前的程序分支和适用边界

- [轨道对筛选](../../src/apps/mcdhf/common/scf_multiplier_pairs.f90)在首次调用建立列表。
  不同 $\kappa$、两条都冻结、两条都可变且均满占据等情形跳过。判满容差为工作容差的 0.01 倍。
- [一条冻结](../../src/apps/mcdhf/serial/calculate_lagrange_multipliers.f90#L95)时只对可变轨道求变分。
  冻结 $b$ 用 $u$，冻结 $a$ 用 $v$。此时两轨道旋转不属于允许方向。
- [旧串行策略 hybrid](../../src/apps/mcdhf/common/scf_policy.f90)计算
  $\eta=|q_a-q_b|/\max(q_a,q_b)$。只有 $\eta>0.1$ 时用差式，等于阈值时仍用和式。
  相对于和式，差式对同量级分子误差的放大比为 $(2-\eta)/\eta$，在切换点为 19。
- [旧 MPI 策略 sum](../../src/apps/mcdhf/common/orbital_multiplier.f90)始终用和式。
  每个进程计算自己的势贡献，公共 $2K_{ba}$ 除以进程数，再归约乘子。单进程 MPI 仍走这一分支。
  上游 GRASP 的 `rmcdhf90/setlag.f90` 与 `rmcdhf90_mpi/setlagmpi.f90` 已存在相同区别。
- 离散实现的和式用 $2K_{ba}$ 代替 $K_{ba}+K_{ab}$，差式直接消去公共项。
  相对保留两个有向积分的结果，代码分子分别多了 $K_{ab}-K_{ba}$ 与 $K_{ba}-K_{ab}$。
  应同时记录 $|K_{ba}-K_{ab}|$ 和两侧残差。近零占据还会影响源项的占据归一化，
  两式都不能直接用于零占据的变分轨道。

## 4. 双根反例与旋转导数

本机 GNU Fortran 16.2.1、Release、OpenBLAS 单线程。复用[双根测试](../../test/f2018/check_scf_stopping.py)
的有限核 $Z=10$、$1s^2$ 和 $2s^2$ 两个 $0^+$ CSF、默认 590 点网格与同一氢样初猜。
两轨道均可变，按 $1s,2s$ 更新，选根 1、2，输入权重 2∶1。投影探针仅在临时串行副本中
读取构造好的两套势，分别做径向积分。原分支在 2∶1、4∶1 的 3 轮和 24 轮下，输出
`.wfn` 与 `.mix` 均与未插桩二进制逐字节相同。

首轮 $q_a=1.33332704595$，$q_b=0.66667295405$。
$A=19.91731786408$，$B=20.72314411042$，
$K_{ba}=20.73057750737$，$K_{ab}=20.73057750738$，能量单位为 Eh。

| 计算 | 结果，Eh |
|---|---:|
| $u$，另以冻结 2s 的程序调用核对 | −1.084341078 |
| $v$，另以冻结 1s 的程序调用核对 | −0.004955645 |
| $\lambda_-$，串行 | +1.074460328 |
| $\lambda_+$，MPI | −0.364754182 |

在原始轨道的共同网格上同时旋转 P、Q 和原点振幅，补零到共同末点，再读回并冻结两个轨道。
每个角度从两根能量和正交混合矩阵重建完整的二阶 Hamiltonian。固定系数时用零角的向量
计算两条期望值，重新求根时用转动后的两条本征值。对两种加权能量各做正负角中心差分。

| 步长，rad | 固定系数导数，Eh/rad | 重新求根导数，Eh/rad |
|---:|---:|---:|
| $10^{-3}$ | 2.1587662075 | 2.1587662545 |
| $10^{-4}$ | 2.1587708196 | 2.1587708200 |
| $10^{-5}$ | 2.1587708647 | 2.1587708638 |

投影预言 $2(v-u)=2.1587708661$ Eh/rad。再只沿此旋转方向，固定差分步长 $10^{-5}$，
在 $[-0.1,0]$ rad 二分搜索重新求根后的导数零点。在 $\theta\approx-0.05127815$ rad，
差分导数约 $7.1\times10^{-9}$ Eh/rad，两式给出 1.2383524454 和 1.2383524405 Eh。
这验证了单个方向近似驻定时两式趋同，其他径向变分方向仍未验证。

## 5. 分支不连续与尚未解决的问题

同一初猜下，权重 1∶1 时两个占据恰为 1。权重 1.000001∶1 时，
$\eta\approx10^{-6}$，在纸面上代入差式约为 $8.03\times10^5$ Eh，
实际程序选取和式约 −0.411773 Eh。另对首轮 $\eta=0.1$ 附近的输入做二分。

| 第一根相对权重，第二根为 1 | $\eta$ | 串行实际乘子，Eh |
|---:|---:|---:|
| 1.1111133193969729 | 0.099999996773 | −0.4104685445 |
| 1.1111133241653444 | 0.100000000635 | +7.6121789000 |

用 GNU、oneAPI 和 AOCC 的正式串行程序分别执行这两组输入，均只允许一轮。
两个输入之间的最大根能量差均为 $3.48183\times10^{-3}$ Eh。GNU 临时副本只把分支固定为和式，
相同差值降至 $1.06\times10^{-10}$ Eh。这里比较相邻权重下的首轮输出，不代表最终能级的误差。

GNU 下另试权重比 2、0.5、1、1.000001、1.1、1.12、1.5、4，比较原始分支和固定和式。
3 和 24 轮预算的 32 组均限步。2∶1 时，第 24 轮原始分支和固定和式的旋转导数约为
3.32 和 3.74 Eh/rad，都未趋近零。4∶1 原始分支在第 24 轮出现异常轨道，
两有向 $K$ 差约 5.57 Eh，投影与差分导数分别约 128.42 和 134.66 Eh/rad。
减小差分步长未消除差异。已在正式串行程序复现相同文件。
[后续积分分解与 Ni I 对照](../reviews/evidence-0048-mcdhf-multiplier-controls.md)显示，
异常末态的有向积分差主要来自不可积的原点幂律外推。轨道起初失稳的机制仍待定位。

**建议。** 以和式作为跨入口的一致性对照，保留差式。Ni I 的 3s–4s 约束对在相同阻尼下，
差式更快达到本例选定的两项残差水平。现有证据不足以将和式设为共同默认值。
本文没有改变生产公式或停止判据。更广的评价边界见
[Plan 0019](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md)。

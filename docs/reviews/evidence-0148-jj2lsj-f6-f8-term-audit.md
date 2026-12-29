# Evidence 0148 · jj2lsj 的 f⁶ 重复项与 f⁸ 粒子–空穴对应

2026-12-29 · [Plan 0023-6 §5.0](../plans/plan-0023-6-jj2lsj-transformation-storage.md#f6-audit) · RelAtom `f383025`。本节完成源码、独立项分类及合成数值核查。正式表项仍为原值，没有实施优化或回放真实原子作业。

**结论。** [第 265、266 行](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/ls_jj_subshell_terms.f90#L263-L268)重复使用 $w=3$，使 f⁶ 与 f⁸ 的 $^3I$ 第四项丢失。单壳 $J=5,6,7$ 各有两行逐位相同，每块缺一秩。保留第 265 行，仅将第 266 行的第二个字段从 3 改为 4，隔离副本恢复满秩和双向正交。无需更改系数表和粒子–空穴相位。此改动会改变部分数值结果，建议作为独立的正确性修正审定。

## 1. 编号依据

### 独立分类和态数

[NIST 对重复 LS 项的编号说明](https://physics.nist.gov/Pubs/AtSpec/node08.html)指向 Nielson–Koster 的顺序编号。直接核对 Martin、Zalubas 和 Hagan 的 [NSRDS-NBS 60，第 5 页 §2.2](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds60.pdf#page=17)和[第 15 页表 1 的 f⁶、f⁸ 共用部分](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds60.pdf#page=27)。[第 16 页表注](https://nvlpubs.nist.gov/nistpubs/Legacy/NSRDS/nbsnsrds60.pdf#page=28)说明来源为 Nielson 与 Koster（1963）。这里的 $w$ 是项号，不是总 $J$、seniority 或群标签 $W$。$^3I$ 对应 $L=6,S=1$。

| $w$ | seniority $\nu$ | $2Q=7-\nu$ | $W$ | $U$ |
| ---: | ---: | ---: | --- | --- |
| 1 | 4 | 3 | (211) | (20) |
| 2 | 4 | 3 | (211) | (30) |
| 3 | 6 | 1 | (221) | (20) |
| 4 | 6 | 1 | (221) | (30) |
| 5 | 6 | 1 | (221) | (31)A |
| 6 | 6 | 1 | (221) | (31)B |

所以 $w=3,4$ 即使 $\nu,L,S$ 相同，仍是不同的母项。独立计数也支持这一维数。用 14 个 $(m_l,2m_s)$ 自旋轨道枚举反对称占据。设 $D_N(m,s)$ 是投影 $(M_L,2M_S)=(m,s)$ 的微观态数，则

$$
d_N(L,S)=D_N(L,2S)-D_N(L+1,2S)-D_N(L,2S+2)+D_N(L+1,2S+2).
$$

对允许的 $\nu$，用 $d_\nu-d_{\nu-2}$ 取该 seniority 的重数，负占据记零。逐占据检查 $N=0,\ldots,14$ 的 $(L,S,\nu)$ 重数。f⁶ 和 f⁸ 均需六个 $^3I$，其中两个 $\nu=4$、四个 $\nu=6$。只计数时原表也能通过，必须继续核对项号和矩阵行。

### 两套源码的对应

工作区 GRASP 参考快照 `src/lib/libmod/jj2lsj_C.f90` 第 269–270 行也重复编号 3。其 238 条 f 项与 RelAtom 逐字段同序。`src/appl/jj2lsj90/jj2lsj_data_{1,2,3}_C.f90` 中 f³–f⁷ 的每条系数记录也与 RelAtom 相同。两个实现具有相同来源，不能互作独立编号依据。下列核对区分项键 $(w,2Q,2L,2S)$ 和包含 $2J$ 及伙伴量子数的完整十字段键。

| 占据 | 枚举条数 | 不同项键 | 系数表不同项键 | 系数记录数 | 十字段重复数 |
| --- | ---: | ---: | ---: | ---: | ---: |
| f³ | 17 | 17 | 17 | 216 | 0 |
| f⁴ | 47 | 47 | 47 | 1,210 | 0 |
| f⁵ | 73 | 73 | 73 | 3,799 | 0 |
| f⁶ | 119 | 118 | 119 | 7,313 | 0 |
| f⁷ | 119 | 119 | 119 | 8,003 | 0 |

只有 f⁶ 的系数表多出 $(4,1,12,2)$。它包含 [34 条 $J=5$](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/ls_jj_coefficients_f6.f90#L5032)、[37 条 $J=6$](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/ls_jj_coefficients_f6.f90#L5934)和 [23 条 $J=7$](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/ls_jj_coefficients_f6.f90#L6609)记录。f⁸ 使用同一套项键及映射后的 f⁶ 系数表。

[允许项筛选](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L1192-L1205)对 $2M_Q=N-7=\pm1$ 产生相同顺序。[递归枚举](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L2610-L2621)把项号写进[每行的 `w`](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L2554-L2563)，并传至[首壳](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L2741-L2751)和[后续壳](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L2836-L2874)。[查表](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L843-L861)时就已重复，早于标签格式化和唯一标签分配。编号顺序与独立分类同时支持修正第二个 3，不能删除这一行或把两行合并。

## 2. 单壳及旁观壳矩阵

用同一提交的两份独立源码副本和同一预构建描述符读者。候选表仅有以下一行差异，未修改正式源码。

`subshell_term_ls(3, 3, 1,12, 2)` → `subshell_term_ls(3, 4, 1,12, 2)`（仅第 266 行）。

GNU Fortran 16.2.1，Release `-O2`，OpenBLAS 单线程。`rcsfs` 4.3.4，无闭核、零激发、固定非相对论占据，枚举全部伙伴拆分和允许耦合。单壳覆盖 f⁵、f⁶、f⁷、f⁸ 全部非空 $J$ 块。多壳取 $4f^N5s$ 与 $3s4f^N$，$N=6,8$，总 $2J=7,9,11,13,15,17$。先用微观态重数和角动量耦合独立核对各块维数。每块输入单位混合矩阵，省略量为零，仍有 $(10^{-8})^2$ 阈值，检查每块掩码全为 1。矩阵按 LS 行、jj 列组织。

使用隔离诊断驱动导出每列的伙伴占据、seniority、角动量和每行的壳项、耦合链。另在临时模块中分别追踪计数和填充，两个版本各 2,627 行的两遍枚举一致，插桩前后原始系数相同。[现有驱动](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/test/jj2lsj/coefficients.f90)的四线程及单线程 `--all-columns` 结果与同版诊断驱动逐位相同。正交残差用单位阵差的最大元素绝对值，秩用双精度 SVD 默认数值秩，并用重复行的原始位及候选正交性复核。

| 单壳 f⁶、f⁸ 各自的 $J$ | 维数 | 旧版相同行（一基） | 改动行 | 旧秩 → 候选秩 | 旧 $\max\lvert T^\mathsf{T}T-I\rvert$ |
| ---: | ---: | --- | ---: | --- | ---: |
| 5 | 37 | 30、31 | 31 | 36 → 37 | 0.354420 |
| 6 | 38 | 22、23 | 23 | 37 → 38 | 0.157461 |
| 7 | 24 | 9、10 | 10 | 23 → 24 | 0.360870 |

旧版这些行的单行平方范数接近 1，但两行内积也接近 1，所以 $\max|TT^\mathsf{T}-I|\simeq1$，极端奇异值约为 $0,\sqrt{2}$。候选版两侧最大残差均不超过 $4.45\times10^{-16}$。每个占据恰好 94 个元素改变，其他行、其余 10 个单壳块以及 f⁵、f⁷ 对照均逐位不变。

**旁观壳。** 子壳 $J_f=5,6,7$ 与 $j_s=1/2$ 耦合后，总 $J$ 可为 $9/2,11/2,13/2,15/2$。这四个总 $J$ 块的维数依次为 83、75、62、44，旧版分别缺 1、2、2、1 秩，候选版均满秩。$7/2,17/2$ 两个对照块逐位相同。每个占据在 f 壳居首时改变 319 个元素，居后时改变 369 个元素。四套多壳输入的候选版最大双向残差为 $8.89\times10^{-16}$ 以内。

全部 75 个块每版共 139,651 个矩阵元素，差异集中于 22 块的 30 行，共 1,564 个元素。变化行正好是项号修正的行，未发现其他行的位差异。对单壳 f⁵–f⁸ 另用独立解析的表键和带符号根式逐项重建，核对原表与候选表各自的映射。

## 3. f⁸ 的对应与相位

[Gaigalas 与 Fritzsche §2.1、式 (7) 后的说明](https://www.atomic-theory.uni-jena.de/pub/p095.b02.Racah-cpc-06.pdf#page=5)给出超过半满时按 $N'=4l+2-N$ 使用电子–空穴对称的做法。[Dyall 与 Grant，J. Phys. B 15, L371 (1982)](https://doi.org/10.1088/0022-3700/15/11/001)强调前后半壳都应采用一致的粒子态准自旋约定。下面的符号关系由[当前实现](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L406-L466)化简，再以独立的准自旋升算符核对。

对 $j_-=5/2,\ j_+=7/2$，容量分别为 6、8。以 f⁶ 的 $(n_-,n_+)$ 对应 f⁸ 的 $(6-n_-,8-n_+)$，保留两侧的 $\nu_\pm,J_\pm$ 和中间角动量，不能按列序号直接比较。LS 侧保留 $w,\nu,L,S,J$。由

$$
2Q=7-\nu,\qquad 2Q_-=3-\nu_-,\qquad 2Q_+=4-\nu_+
$$

可知代码模 4 判定中的整数为 $\nu-\nu_--\nu_+$，对允许态为偶数。记 $\bar c$ 是列 $c$ 的互补列，则

$$
T_8(r,\bar c)=(-1)^{(\nu_r-\nu_--\nu_+)/2}T_6(r,c).
$$

候选版在 13 个单壳块中逐列一一配对。9,393 个位置中，7,313 个非零系数按符号逐位一致，4,313 项同号、3,000 项反号。2,080 个零在候选版 f⁶、f⁸ 的对应矩阵中均为正零，单独按零处理。恢复的 94 个 $w=4$ 元素中，$J=5,6,7$ 依次有 16/18、21/16、11/12 个同号/反号项，共 48/46。不能统一翻转整行或整个壳的符号。

**独立复核。** 用标量对产生算符 $P_+=Q_{-,+}+Q_{+,+}$ 从 f⁶ 的 jj 基升到 f⁸。分别只向一个伙伴加入两电子，保持另一伙伴和耦合链不变。对容量 $g$、占据 $n$、seniority $v$，由准自旋升算符的 $\sqrt{(Q-M_Q)(Q+M_Q+1)}$ 得到该支的非零矩阵元

$$
\tfrac12\sqrt{(g-v-n)(n-v+2)}.
$$

LS 侧 $M_Q=-1/2$ 升到 $+1/2$，系数为 $Q+1/2=(8-\nu)/2$。直接利用原始列顺序构造 $P_+$，不使用互补列的符号公式。检查

$$
T_8 P_+=\operatorname{diag}((8-\nu_r)/2)\,T_6 .
$$

单壳和两种旁观壳的最大绝对残差均为 $4.44\times10^{-16}$ 量级，旁观壳互补列符号关系也成立。**旧版也通过相位关系**，因为两侧同时重复了同一个项。相位检查不能替代秩、正交与外部项分类。核查支持现有相位约定下的相对符号，没有从独立 CFP 重新推导所有系数的绝对相位。

## 4. 对实际转换路径的影响

在 $N=6,8$、$J=5,6,7$ 的六个单块输入上，分别取候选矩阵两行的转置 $a=T_3^\mathsf{T}$ 和 $b=T_4^\mathsf{T}$ 作为归一化的 jj 向量。它们是用于隔离两个方向的合成输入，不是原子能量本征态。下标 3、4 表示 $w$。在完整基下，旧版对任意单位向量 $c$ 的平方范数偏差应为

$$
\|T_{\rm old}c\|^2-1=|a^\mathsf{T}c|^2-|b^\mathsf{T}c|^2
$$

（忽略舍入）。因此总权重接近 1 也可能掩盖错项和符号错误。

| 输入 | 旧版 | 仅改项号的候选版 |
| --- | --- | --- |
| $a$，零省略 | 两次投到 3I3，平方范数约 2 | 仅 3I3，平方范数约 1 |
| $b$，零省略 | 平方范数约 $10^{-32}$，无可打印组分 | 3I4，平方范数约 1 |
| $b$，默认筛选 | 平方范数约 $3.49\times10^{-6}$ 至 $7.29\times10^{-6}$，未达标 | $J=5,6,7$ 各在第 31、23、10 行停止，生成 3I4 |
| $(a-b)/\sqrt{2}$，零省略 | 两个同号的 3I3，平方范数仍约 1 | 3I3 和 3I4 异号，平方范数约 1 |
| $\cos\theta\,a-\sin\theta\,b$，$\theta=\pi/4+10^{-7}$ | 六例主标签均为 3I3 | 六例主标签均为 3I4 |

例如，f⁶、$J=6$ 的近等权输入在零省略时，旧版第 22、23 行均为 $+0.7071067104758658$，候选第 23 行为 $-0.7071068518972219$，主组分从第 22 行改为第 23 行。完全等权时不以主项次序代替带符号向量比较。默认筛选下单独输入 $a$ 可能在重复行之前已停止，这类案例对错误不敏感。

- **单根。** 四种探针各测默认、零省略，另测一个无关方向的零省略对照。两版共 108 次生产入口检查。旧版 $b$ 的 12 例全部在[无可报告组分](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L1940-L1953)处执行 `STOP ... program stop C.`，退出码为 0，却无完成标记和有效标签。其余 96 例均通过 `energy-levels` 回读。旧版把[权重告警](https://github.com/YenochQin/relatom/blob/f38302522a54568ed756e492d41094d602dcd702/src/apps/jj2lsj/jj2lsj_conversion.f90#L1930-L1939)限于 `level_index > 1`，不能以首根未告警判定正确。各例单线程诊断导出与四线程系数驱动逐位一致。
- **两根。** 用上述近等权向量及正交搭档 $\sin\theta\,a+\cos\theta\,b$。每块分别用 1、4 线程启用唯一标签。旧版 12 次全部报 `no unused component label` 并以状态 1 退出。候选 12 次全部完成，普通标签和唯一标签在两种线程下逐字节一致，`energy-levels` 读回第一根 3I4、第二根 3I3。所有能量均为夹具输入。

## 5. 复核和后续边界

- 生成器 `rcsfs` 4.3.4，描述符 V3，输入 `CSF--MIX`。原版与候选分别通过 7 项 jj2lsj 回归和 3 项源码检查，均保留[第 3.3 节](../plans/plan-0023-6-jj2lsj-transformation-storage.md#direct-baseline)标量摘要。另逐版回放第 4.4 节的 34 组夹具，停止行、34 份带符号原始展开和 94 份科学输出均与冻结版相同。该常规回归未覆盖本次缺陷，须另保留 f⁶/f⁸ 对照。没有运行 SCF、CI 或真实生产回放。
- 文件 SHA-256 如下。原项表 `d86a18fa4bee8507c9e3cc6302bb2348e6b10fbe81a2b4c66470bb5d17b252ac`，候选项表 `4becead323045e1aad42b2987dc3f4e79b30be7095bec9994cc51ed0e984f949`，原 f⁶ 系数表 `1da07fd3d7f34b19b57db34e2f9577ca3271341fb2e73e288258d445e462dcc7`。上游 `jj2lsj_C.f90` 为 `64faf363ef5613c1f84d3bdd6f527d6c2f4cca304912e5722344ef68b631f211`，上游 `jj2lsj_data_2_C.f90` 为 `a9d903a30714f96813b9cd7215e976ad5c5960b87b839879edbced954b1d3942`。NIST 扫描本为 `91152e2ed01c5ca8fa95db991395f368a1af2c3e791719bd6ef7ae8b25d64916`。
- 隔离记录中 `table-audit.json` 和 `table3.csv` 至 `table7.csv` 保存键与两套源码行号，`matrix.csv` 记录逐块差异与 SVD，`phase.csv`、`spectators.csv` 和 `w4.csv` 记录相位及互补列，`mixed.csv` 和 `tworoot.csv` 记录根级输出与退出状态。机器路径和计算产物不纳入源码库。
- 若后续批准正式修正，范围限于该项号与独立回归，另行处理无有效标签时的退出状态。对真实计算先按非相对论壳占据、可达的子壳 $J_f$、实际掩码和停止行确定暴露范围。多壳体系不能只按原子总 $J$ 排除。没有证据据此判定某个归档能级、能量、超精细常数或同位素位移发生了数值变化。

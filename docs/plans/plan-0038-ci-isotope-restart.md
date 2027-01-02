# Plan 0038 · CI 跨同位素复用、MCDHF 角系数导入与单 J 共同前缀

**当前决定　Final 已通过 N3 迁移回归。** 共享角代数中的有限非零中间乘数和求和项全部参与计算，保留精确零提前退出。最终 T、V 和 Breit 权重仅保留 `abs(w) > 1e-12`。比较前检查有限性，矩阵元另按能量量纲判断。选择依据见[实测与误差分析](#n2-final-results)，接入过程见 [N2.5](#n2-final-pending)，当前文件边界见 [N3](#n3-identity)。

**实施状态**　N0 比较器与 N1 职责分离已实施。N2 已在隔离副本完成[五块对照](../reviews/evidence-0161-ci-angular-screening.md)、[非对角 T 补充对照](../reviews/evidence-0162-ni-transfer-screening.md)和本页的 Final 对照。[N2.5 正式接入与回归](../reviews/evidence-0163-final-angular-integration.md)已完成指定的两套 Ni I 对照。[N3 迁移回归](../reviews/evidence-0164-final-numerical-identity.md)已冻结这两套 Ni I 的同布局独立冷算基线。[A1 计量与离线审计](../reviews/evidence-0165-ci-capacity-audit.md)已用两套输入复核计数。[A2 公共装配](#a2-assembly)与 [A3–A7 首版实现](#reuse-implementation)的基础、扩展两轮主回归各 8/8 通过。附加 CTest 首次通过 19 项，LBL 单项补跑通过，合计 **20/20**，见[证据 0166](../reviews/evidence-0166-plan-0038-ni-reuse.md#lbl-retry)。

**第二版 Ni I 回归与计时已补齐。** [首次运行](#follow-up-results)、[首次补跑](#resume-165737)与[53 CSF 专项](#finish-53)合计 442 份同布局对照均为 0 ULP，CTest 20/20、Davidson 4/4，8/8 个单元完成三轮交错计时。保留两次脚本中断的历史记录。详见[证据 0167](../reviews/evidence-0167-plan-0038-followup.md#finish-53)。

**当前工作**　[A11 第四版验收](#a11-results)已完成。主回归 8/8、专项两布局各 10/10、CTest 21/21、Davidson 4/4，586 份同布局对照均为 0 ULP。[证据 0169](../reviews/evidence-0169-plan-0038-a11.md)区分稀疏遍历本身的收益与缓存回放收益。[A12 主包](#a12-results)完成 56 份同输入逐位对照。AS3 pairs 从第 2 次任务回本，角源导入出现读放大，AS6 等独立压力项待验。详见[证据 0170](../reviews/evidence-0170-plan-0038-a12.md)。

**基线与范围**　角阈值审计基线为 RelAtom `f5327ee`，N0–N2.5 复核及实验的源修订为 `137aa1c78b6d301ca6cb17e4dcda6befdcbdf66b`，实验还包含 N1 工作区改动及各组临时差异。R1–R14 记录复核项及扩展风险。实施顺序为 N0–N3、A1–A7，详见 [E 节](#e-实施顺序与验收)。[原草案](../archive/plan-0038-ci-isotope-restart-original.md)仅作历史参考。

**后续工作流目标**　保留 `spin-angular` 和 `ci-solver` 两个程序。用户照常完成 MCDHF 并保留固定 `mpi_tmp` 中的角分片。后续 CI 自动发现可用数据，无需重新运行 `spin-angular` 或手工搬运分片。没有 MCDHF 产物的独立 CI 仍可建立自己的复用数据。

**径向缓存依赖。** [B3 数值身份与 M1–M6 交接](#radial-handoff)已列入计划。标志 7 的身份检查已实施，A9 与私有径向缓存的联合授权尚未实施。

## 前置阶段 N · 统一角贡献阈值并独立验证

**N 阶段单独交付数值变更和验证记录。N2 数值验收与 N3 迁移验收均通过、冻结 Final 独立冷算基线后，才开始 A–D 的复用开发。** 阈值对照均从原始输入独立生成角数据和 CI 矩阵，避免旧缓存掩盖变化。

### N0. 冻结旧实现，先建立独立判据（R6、R11、R14）

先封存原版可执行文件、编译与浮点选项、BLAS/MPI、输入和未格式化输出。每个目标在干净目录独立冷算两次，验证可重复性。N0 既是这个准备阶段的编号，也是 N2 表中未经改动的对照。若需额外诊断，先将带统计的副本与原版逐位对照，不以诊断副本替换原始证据。

- **比较工具已实施。** [原读取器](../../scripts/verify_rci_restart_matrix.py#L158)提供逐行解码，保留[原单块 MPI 1 对 4 回归](../../scripts/verify_rci_restart_matrix.py#L349)和[小块稠密夹具](../../test/test_rci_matrix_reuse.py#L30)。[通用流式对照](../../scripts/compare_rci_runs.py#L231)与[独立小夹具](../../test/test_compare_rci_runs.py)已用于 N2。N3 已接入新格式。仅离线迁移审计可用 `--legacy-left` 比较旧版左侧与严格核验的 N3 右侧，旧版数值身份为空。
- **比较契约。** 串行对串行、任意相同布局的 MPI 对 MPI，各自支持多块、任意目标根、全部修正组合及非零闭壳位移。按块、rank、本地行顺序校验归属、长度、列序、末列对角、有限性和 EOF。以整数位型逐项比较 binary64（含正负零），报告结构差异、首差、差异总数和最大 ULP。每次只保留当前行或分段，矩阵比较工作内存随最长行线性增长。残差按根分批流式计算。以 [rank 0 的闭壳位移和各 rank 对角和](../../src/apps/ci-solver/mpi/assemble_ci_matrix_from_restart.f90#L52)为准，不能把每行重复记录的位移相加。全局能移逐位对照取同布局求解器记录，独立顺序求和只作诊断。
- **先验证工具本身。** 小夹具交叉核对稠密结果。注入末位翻转、正负零、只改一列、非零位移、漏行、错 rank、混代和尾部截断，确认能定位差异。跨版本可读仅用于分析，不能授权程序续算。N0 留存历史统计异常，N2 的新增计数从一开始即采用 E1 的 64 位规则。
- **MPI 范围。** [现有 CI](../../src/apps/ci-solver/mpi/solve_hamiltonian_blocks.f90#L93)要求每块 CSF 数至少为 rank 数。正例覆盖恰好每 rank 一行、分配不均、某 rank 无命中、无新增项或已全部恢复。rank 数超过任一块行数应集体拒绝。空的复用记录流合法，不扩展求解器接受无 CSF 行的 rank。

### N1. 按数学用途统一筛选

**N1 历史对照。** N1 已把角筛选与[独立数值保护](../../src/lib/relatom_base/numeric_constants.f90#L13)分开。[公共筛选模块](../../src/lib/relatom_base/angular_screening.f90)在该阶段沿用旧行为，中间和发射阈值为 `1e-8`，角文件及闭壳 MCP 为 `1e-10`，CI 入口及矩阵截断各为 `1e-12`。中间与闭壳的等值分支仍有旧语义，详见 [N1 实施证据](../reviews/evidence-0161-ci-angular-screening.md)。

**N2.5 当前实现。** 串行和 MPI 统一采用以下 Final 规则。先检查有限性，再按数学用途判断。对中间因子只保留精确零短路，对完成的角权重使用一个无量纲出口值。保持原返回或跳过的作用范围、发射与求和次序、相位及舍入点。不向原本没有筛选的乘法插入新截断。

| 用途 | 实施要求 |
| --- | --- |
| 内部角贡献 | `intermediate_cutoff = 0.0_real64`。对有限的 CG 乘数、CFP、子壳矩阵元、重耦合因子、中间和及 Coulomb、Breit 角因子，`small_angular_term` 仅在 `abs(x) == 0` 时跳过，`keep_angular_term` 在 `abs(x) > 0` 时继续。保留所有可表示的非零值，不用正数容差代替零。见[一电子转移](../../src/lib/spin_angular/one_electron_scalar_between_subshells.f90#L56)和[二电子求和](../../src/lib/spin_angular/spectator_transfer.f90#L229) |
| 最终 T、V 和 Breit 权重 | 完成该权重的全部乘积、带符号求和及归一化后，以 `abs(w) > 1e-12` 保留，正负等值均舍弃。`emission_cutoff`、`angular_file_cutoff`、`closed_shell_cutoff` 和 `ci_angular_cutoff` 采用相同的值和严格边界。覆盖[生成端发射](../../src/lib/spin_angular/fixed_occupations.f90#L129)、[双电子转移](../../src/lib/spin_angular/two_electron_pair_transfer.f90#L164)、[CI Breit 收集器](../../src/apps/ci-solver/common/collect_breit_angular_coefficient.f90#L17)、[角文件筛选](../../src/apps/spin-angular/common/angular_pairs.f90#L24)和[CI 装配](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L109)。移除沿途独立的 `1e-8`、`1e-10` 预筛，包括闭壳层 MCP 的[同亚壳层高阶项](../../src/lib/core/closed_shell_mcp.f90#L79)与[交换项](../../src/lib/core/closed_shell_mcp.f90#L104)。MCDHF 消费新 T/V 时不再按旧角阈值二次筛选 |
| 数学分支和数值保护 | [准自旋投影](../../src/lib/spin_angular/quasispin_cg_rank_half.f90#L29)、[占据数整数转换](../../src/lib/spin_angular/jj_w_matrix_element.f90#L36)、[CG 分母保护](../../src/lib/spin_angular/jj_reduced_cfp_two_electron_terms.f90#L36)和 [6j 递推特殊分支](../../src/lib/spin_angular/wigner_6j_with_j_four.f90#L57)按用途独立管理，保持原保护值和比较语义。禁止全局替换原常量 |
| 矩阵和其他程序 | 独立定义 `hamiltonian_element_cutoff = 1e-12` Hartree，[对角恒留，非对角收缩后严格大于阈值才保存](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L279)。[jj2lsj 零省略分支](../../src/apps/jj2lsj/jj2lsj_conversion.f90#L1593)独立保留原平方值（约 `1e-16`），避免降至 `1e-24`。性质收缩、径向积分、SCF 和求解器容差各自保持原约定 |

**数据兼容性。** N2.5 同步了已有数值字段。N3 已用[角约定和规则字](../implemented/design-0034-cache-restart-mcp-names.md#final-identity)绑定中间及最终筛选、边界和内核版本，矩阵另记独立截断。核对[分片写入](../../src/apps/spin-angular/common/angular_file_output.f90#L122)、[读取](../../src/lib/core/angular_dataset_files.f90#L33)、[LBL 准备](../../scripts/prepare_lbl_angular.py#L26)、[transition 缓存身份](../../src/apps/transition/common/transition_angular_cache.f90#L42)和 CI restart。旧矩阵即使标有 `1e-12` 也不能据此证明内部规则一致。禁止混用新旧规则补行。仅改变矩阵截断时，原始角缓存仍可有效。

### N1.1　angular_tolerance 逐行审计

下表保留变更前的源码行号，复查旧判断时取页首审计基线。按本页基线在 RelAtom 仓库以完整标识符、不区分大小写核对 Fortran 源码及测试。40 个文件共 187 行，含 1 行定义、39 行导入、143 行生产使用、4 行测试使用。**143 处生产使用中，108 处为中间判断，10 处为最终权重判断，24 处独立管理，1 处记录缓存身份。** 计数按源码行，不按编译目标或运行次数。这里不含另名常量，闭壳层 MCP、角文件出口和 CI 装配按上表同步核对。

- **中间 108 处**包含原来 95 处小于阈值才跳过和 13 处严格大于才进入的判断。N1 保留旧行为，Final 分别改为仅跳过精确零、仅让非零继续。**最终 10 处**含 9 处发射和 CI Breit 收集器，Final 只在这些出口和另名最终筛选点应用严格的 `1e-12`。非有限值单独报告。历史分组及对照见 N2。
- **量子数 18 处、转整数 2 处、分母 1 处、递推 2 处、展开 1 处**按 N1.2 处理。**缓存 1 处**跟随实际内部角规则，不参与数值判断。
- 导入列是 `use` 所在行，按本文件实际职责拆分。前 35 个文件在 `src/lib/spin_angular/`。表内行号对应 `f5327ee`，链接指向工作树的同名文件，当前行可能已移动。最后一行是测试。历史迁移表、设计记录及快照不作为执行点。

| 文件（省略 .f90） | 导入 | 用途与源码行 | 判断对象或后续动作 |
| --- | --- | --- | --- |
| `coulomb_angular_factor` | [13](../../src/lib/spin_angular/coulomb_angular_factor.f90#L13) | 中间 [31](../../src/lib/spin_angular/coulomb_angular_factor.f90#L31)、[33](../../src/lib/spin_angular/coulomb_angular_factor.f90#L33) | 单个约化角元及两因子乘积 |
| `fixed_occupations` | [16](../../src/lib/spin_angular/fixed_occupations.f90#L16) | 中间 [103](../../src/lib/spin_angular/fixed_occupations.f90#L103)、[117](../../src/lib/spin_angular/fixed_occupations.f90#L117)、[136](../../src/lib/spin_angular/fixed_occupations.f90#L136)、[183](../../src/lib/spin_angular/fixed_occupations.f90#L183)、[225](../../src/lib/spin_angular/fixed_occupations.f90#L225)、[227](../../src/lib/spin_angular/fixed_occupations.f90#L227)、[229](../../src/lib/spin_angular/fixed_occupations.f90#L229)、[239](../../src/lib/spin_angular/fixed_occupations.f90#L239)、[264](../../src/lib/spin_angular/fixed_occupations.f90#L264)、[272](../../src/lib/spin_angular/fixed_occupations.f90#L272)、[274](../../src/lib/spin_angular/fixed_occupations.f90#L274) / 最终 [128](../../src/lib/spin_angular/fixed_occupations.f90#L128)、[138](../../src/lib/spin_angular/fixed_occupations.f90#L138)、[231](../../src/lib/spin_angular/fixed_occupations.f90#L231)、[242](../../src/lib/spin_angular/fixed_occupations.f90#L242)、[285](../../src/lib/spin_angular/fixed_occupations.f90#L285) | Coulomb 因子、耦合项、Breit 因子与子壳层量。128/231/285 发射 V，138/242 发射 Breit |
| `four_shell_transfer_12_34` | [17](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L17) | 中间 [144](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L144)、[207](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L207)、[220](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L220)、[225](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L225)、[234](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L234)、[364](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L364)、[375](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L375)、[377](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L377)、[390](../../src/lib/spin_angular/four_shell_transfer_12_34.f90#L390) | 四壳矩阵元、两种排列的角因子、耦合项及带符号和 |
| `four_shell_transfer_13_24` | [17](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L17) | 中间 [142](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L142)、[200](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L200)、[205](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L205)、[207](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L207)、[342](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L342)、[355](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L355)、[357](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L357)、[370](../../src/lib/spin_angular/four_shell_transfer_13_24.f90#L370) | 四壳矩阵元、两种排列的角因子与部分积，370 为和 |
| `four_shell_transfer_14_23` | [17](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L17) | 中间 [142](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L142)、[200](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L200)、[205](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L205)、[207](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L207)、[341](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L341)、[354](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L354)、[356](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L356)、[368](../../src/lib/spin_angular/four_shell_transfer_14_23.f90#L368) | 四壳矩阵元、两种排列的角因子与部分积，368 为和 |
| `single_transfer_triple_on_first_shell` | [17](../../src/lib/spin_angular/single_transfer_triple_on_first_shell.f90#L17) | 中间 [111](../../src/lib/spin_angular/single_transfer_triple_on_first_shell.f90#L111)、[128](../../src/lib/spin_angular/single_transfer_triple_on_first_shell.f90#L128)、[137](../../src/lib/spin_angular/single_transfer_triple_on_first_shell.f90#L137)、[160](../../src/lib/spin_angular/single_transfer_triple_on_first_shell.f90#L160) / 最终 [162](../../src/lib/spin_angular/single_transfer_triple_on_first_shell.f90#L162) | Coulomb 因子、中间项、角和、Breit 因子及最终 Breit |
| `single_transfer_triple_on_second_shell` | [17](../../src/lib/spin_angular/single_transfer_triple_on_second_shell.f90#L17) | 中间 [110](../../src/lib/spin_angular/single_transfer_triple_on_second_shell.f90#L110)、[128](../../src/lib/spin_angular/single_transfer_triple_on_second_shell.f90#L128)、[137](../../src/lib/spin_angular/single_transfer_triple_on_second_shell.f90#L137)、[160](../../src/lib/spin_angular/single_transfer_triple_on_second_shell.f90#L160) / 最终 [162](../../src/lib/spin_angular/single_transfer_triple_on_second_shell.f90#L162) | 同上，三算符作用在第二壳 |
| `spectator_transfer` | [18](../../src/lib/spin_angular/spectator_transfer.f90#L18) | 中间 [140](../../src/lib/spin_angular/spectator_transfer.f90#L140)、[183](../../src/lib/spin_angular/spectator_transfer.f90#L183)、[186](../../src/lib/spin_angular/spectator_transfer.f90#L186)、[188](../../src/lib/spin_angular/spectator_transfer.f90#L188)、[199](../../src/lib/spin_angular/spectator_transfer.f90#L199)、[224](../../src/lib/spin_angular/spectator_transfer.f90#L224)、[234](../../src/lib/spin_angular/spectator_transfer.f90#L234)、[236](../../src/lib/spin_angular/spectator_transfer.f90#L236)、[245](../../src/lib/spin_angular/spectator_transfer.f90#L245) / 最终 [201](../../src/lib/spin_angular/spectator_transfer.f90#L201) | 子壳层量、两路角因子、耦合乘积与和，201 发射 Breit |
| `three_shell_pair_split_or_join` | [18](../../src/lib/spin_angular/three_shell_pair_split_or_join.f90#L18) | 中间 [171](../../src/lib/spin_angular/three_shell_pair_split_or_join.f90#L171)、[193](../../src/lib/spin_angular/three_shell_pair_split_or_join.f90#L193)、[206](../../src/lib/spin_angular/three_shell_pair_split_or_join.f90#L206) | Coulomb 因子、中间项与和 |
| `two_electron_pair_transfer` | [16](../../src/lib/spin_angular/two_electron_pair_transfer.f90#L16) | 中间 [123](../../src/lib/spin_angular/two_electron_pair_transfer.f90#L123)、[140](../../src/lib/spin_angular/two_electron_pair_transfer.f90#L140) / 最终 [163](../../src/lib/spin_angular/two_electron_pair_transfer.f90#L163) | Coulomb 因子、WW 项与最终 V |
| `one_electron_scalar_between_subshells` | [13](../../src/lib/spin_angular/one_electron_scalar_between_subshells.f90#L13) | 中间 [55](../../src/lib/spin_angular/one_electron_scalar_between_subshells.f90#L55) | 跨壳标量的子壳层矩阵元 |
| `one_electron_scalar_same_subshell` | [14](../../src/lib/spin_angular/one_electron_scalar_same_subshell.f90#L14) | 中间 [42](../../src/lib/spin_angular/one_electron_scalar_same_subshell.f90#L42) | 同壳标量 W |
| `one_electron_tensor_between_subshells` | [13](../../src/lib/spin_angular/one_electron_tensor_between_subshells.f90#L13) | 中间 [57](../../src/lib/spin_angular/one_electron_tensor_between_subshells.f90#L57)、[60](../../src/lib/spin_angular/one_electron_tensor_between_subshells.f90#L60)、[63](../../src/lib/spin_angular/one_electron_tensor_between_subshells.f90#L63)、[66](../../src/lib/spin_angular/one_electron_tensor_between_subshells.f90#L66) | 跨壳张量的两个 CG 和两个 CFP |
| `one_electron_tensor_same_subshell` | [14](../../src/lib/spin_angular/one_electron_tensor_same_subshell.f90#L14) | 中间 [46](../../src/lib/spin_angular/one_electron_tensor_same_subshell.f90#L46) | 同壳张量 W |
| `jj_aw_matrix_element` | [13](../../src/lib/spin_angular/jj_aw_matrix_element.f90#L13) | 中间 [82](../../src/lib/spin_angular/jj_aw_matrix_element.f90#L82)、[85](../../src/lib/spin_angular/jj_aw_matrix_element.f90#L85)、[89](../../src/lib/spin_angular/jj_aw_matrix_element.f90#L89) | CG、CFP、与 W 的乘积 |
| `jj_aw_matrix_element_high_j` | [13](../../src/lib/spin_angular/jj_aw_matrix_element_high_j.f90#L13) | 中间 [63](../../src/lib/spin_angular/jj_aw_matrix_element_high_j.f90#L63)、[66](../../src/lib/spin_angular/jj_aw_matrix_element_high_j.f90#L66) | 高 j 的 A 和 W |
| `jj_wa_matrix_element` | [13](../../src/lib/spin_angular/jj_wa_matrix_element.f90#L13) | 中间 [77](../../src/lib/spin_angular/jj_wa_matrix_element.f90#L77)、[80](../../src/lib/spin_angular/jj_wa_matrix_element.f90#L80)、[84](../../src/lib/spin_angular/jj_wa_matrix_element.f90#L84) | CG、CFP 和 W |
| `jj_wa_matrix_element_high_j` | [13](../../src/lib/spin_angular/jj_wa_matrix_element_high_j.f90#L13) | 中间 [60](../../src/lib/spin_angular/jj_wa_matrix_element_high_j.f90#L60)、[63](../../src/lib/spin_angular/jj_wa_matrix_element_high_j.f90#L63) | 高 j 的 A 和 W |
| `jj_ww_scalar_matrix_element` | [13](../../src/lib/spin_angular/jj_ww_scalar_matrix_element.f90#L13) | 中间 [61](../../src/lib/spin_angular/jj_ww_scalar_matrix_element.f90#L61)、[64](../../src/lib/spin_angular/jj_ww_scalar_matrix_element.f90#L64) | bra 与 ket 两侧的 W |
| `jj_w_matrix_element` | [13](../../src/lib/spin_angular/jj_w_matrix_element.f90#L13) | 中间 [63](../../src/lib/spin_angular/jj_w_matrix_element.f90#L63)、[84](../../src/lib/spin_angular/jj_w_matrix_element.f90#L84) / 量子数 [56](../../src/lib/spin_angular/jj_w_matrix_element.f90#L56)、[70](../../src/lib/spin_angular/jj_w_matrix_element.f90#L70)、[89](../../src/lib/spin_angular/jj_w_matrix_element.f90#L89) / 转整数 [36](../../src/lib/spin_angular/jj_w_matrix_element.f90#L36)、[47](../../src/lib/spin_angular/jj_w_matrix_element.f90#L47) | CG 乘因子参与筛选。56 选净投影，70/89 选占据或相位，36/47 为高 j 占据变化 |
| `jj_w_matrix_element_high_j` | [13](../../src/lib/spin_angular/jj_w_matrix_element_high_j.f90#L13) | 中间 [87](../../src/lib/spin_angular/jj_w_matrix_element_high_j.f90#L87)、[90](../../src/lib/spin_angular/jj_w_matrix_element_high_j.f90#L90) | 两侧 A 矩阵元 |
| `subshell_product_a_a` | [15](../../src/lib/spin_angular/subshell_product_a_a.f90#L15) | 中间 [47](../../src/lib/spin_angular/subshell_product_a_a.f90#L47)、[50](../../src/lib/spin_angular/subshell_product_a_a.f90#L50)、[54](../../src/lib/spin_angular/subshell_product_a_a.f90#L54)、[57](../../src/lib/spin_angular/subshell_product_a_a.f90#L57) | 两个 CG、两个 CFP |
| `subshell_product_a_a_a_a` | [16](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L16) | 中间 [62](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L62)、[65](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L65)、[69](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L69)、[73](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L73)、[77](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L77)、[80](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L80)、[83](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L83)、[86](../../src/lib/spin_angular/subshell_product_a_a_a_a.f90#L86) | 四个 CG、四个 CFP |
| `subshell_product_a_a_w` | [16](../../src/lib/spin_angular/subshell_product_a_a_w.f90#L16) | 中间 [59](../../src/lib/spin_angular/subshell_product_a_a_w.f90#L59)、[62](../../src/lib/spin_angular/subshell_product_a_a_w.f90#L62)、[66](../../src/lib/spin_angular/subshell_product_a_a_w.f90#L66)、[69](../../src/lib/spin_angular/subshell_product_a_a_w.f90#L69)、[72](../../src/lib/spin_angular/subshell_product_a_a_w.f90#L72) | 两个 CG、两个 CFP 和 W |
| `subshell_product_a_aw` | [14](../../src/lib/spin_angular/subshell_product_a_aw.f90#L14) | 中间 [53](../../src/lib/spin_angular/subshell_product_a_aw.f90#L53)、[56](../../src/lib/spin_angular/subshell_product_a_aw.f90#L56)、[60](../../src/lib/spin_angular/subshell_product_a_aw.f90#L60) | CG、CFP 和 AW |
| `subshell_product_wa_a` | [14](../../src/lib/spin_angular/subshell_product_wa_a.f90#L14) | 中间 [53](../../src/lib/spin_angular/subshell_product_wa_a.f90#L53)、[56](../../src/lib/spin_angular/subshell_product_wa_a.f90#L56)、[60](../../src/lib/spin_angular/subshell_product_wa_a.f90#L60) | CG、CFP 和 WA |
| `subshell_product_w_w` | [14](../../src/lib/spin_angular/subshell_product_w_w.f90#L14) | 中间 [49](../../src/lib/spin_angular/subshell_product_w_w.f90#L49)、[52](../../src/lib/spin_angular/subshell_product_w_w.f90#L52) | 两个 W |
| `jj_a_matrix_element_few_electrons` | [12](../../src/lib/spin_angular/jj_a_matrix_element_few_electrons.f90#L12) | 量子数 [24](../../src/lib/spin_angular/jj_a_matrix_element_few_electrons.f90#L24) | 投影正负选择产生或湮灭分支 |
| `quasispin_cg_rank_half` | [12](../../src/lib/spin_angular/quasispin_cg_rank_half.f90#L12) | 量子数 [29](../../src/lib/spin_angular/quasispin_cg_rank_half.f90#L29)、[34](../../src/lib/spin_angular/quasispin_cg_rank_half.f90#L34)、[37](../../src/lib/spin_angular/quasispin_cg_rank_half.f90#L37) | 投影守恒及 Q 差为正负半整数的分支 |
| `quasispin_cg_rank_one_unit_projection` | [13](../../src/lib/spin_angular/quasispin_cg_rank_one_unit_projection.f90#L13) | 量子数 [30](../../src/lib/spin_angular/quasispin_cg_rank_one_unit_projection.f90#L30)、[34](../../src/lib/spin_angular/quasispin_cg_rank_one_unit_projection.f90#L34)、[35](../../src/lib/spin_angular/quasispin_cg_rank_one_unit_projection.f90#L35)、[37](../../src/lib/spin_angular/quasispin_cg_rank_one_unit_projection.f90#L37)、[41](../../src/lib/spin_angular/quasispin_cg_rank_one_unit_projection.f90#L41)、[46](../../src/lib/spin_angular/quasispin_cg_rank_one_unit_projection.f90#L46) | 投影守恒、算符投影 ±1、Q 差为 +1、0、−1 |
| `quasispin_cg_rank_one_zero_projection` | [12](../../src/lib/spin_angular/quasispin_cg_rank_one_zero_projection.f90#L12) | 量子数 [26](../../src/lib/spin_angular/quasispin_cg_rank_one_zero_projection.f90#L26)、[29](../../src/lib/spin_angular/quasispin_cg_rank_one_zero_projection.f90#L29) | 投影相等及零投影的奇偶检查 |
| `quasispin_cg_zero_projection` | [12](../../src/lib/spin_angular/quasispin_cg_zero_projection.f90#L12) | 量子数 [28](../../src/lib/spin_angular/quasispin_cg_zero_projection.f90#L28)、[31](../../src/lib/spin_angular/quasispin_cg_zero_projection.f90#L31)、[32](../../src/lib/spin_angular/quasispin_cg_zero_projection.f90#L32) | 秩零、Q 相等和投影相等 |
| `jj_reduced_cfp_two_electron_terms` | [12](../../src/lib/spin_angular/jj_reduced_cfp_two_electron_terms.f90#L12) | 分母 [36](../../src/lib/spin_angular/jj_reduced_cfp_two_electron_terms.f90#L36) | CG 即将作除数 |
| `wigner_6j_with_j_four` | [12](../../src/lib/spin_angular/wigner_6j_with_j_four.f90#L12) | 递推 [57](../../src/lib/spin_angular/wigner_6j_with_j_four.f90#L57)、[62](../../src/lib/spin_angular/wigner_6j_with_j_four.f90#L62) | 秩 2、3 权重是否允许跳过相应递推分支 |
| `angular_recoupling_backup` | [3](../../src/lib/spin_angular/angular_recoupling_backup.f90#L3) | — | 仅导入，模块内无计算引用。现有调用方仅取备份数组 |
| `collect_breit_angular_coefficient` | [6](../../src/apps/ci-solver/common/collect_breit_angular_coefficient.f90#L6) | 最终 [17](../../src/apps/ci-solver/common/collect_breit_angular_coefficient.f90#L17) | CI 专用 Breit 入缓冲区前的最终判断 |
| `jj2lsj_conversion` | [1337](../../src/apps/jj2lsj/jj2lsj_conversion.f90#L1337) | 展开 [1410](../../src/apps/jj2lsj/jj2lsj_conversion.f90#L1410) | 零省略模式的展开阈值 |
| `transition_angular_cache` | [27](../../src/apps/transition/common/transition_angular_cache.f90#L27) | 缓存 [42](../../src/apps/transition/common/transition_angular_cache.f90#L42) | 缓存头第二个实数，记录张量内部筛选规则 |
| `numeric_constants` | — | 定义 [24](../../src/lib/relatom_base/numeric_constants.f90#L24) | 旧共享变量定义，拆分后核查是否仍有使用方 |
| `rci_breit_cutoff` | [6](../../test/f2018/rci_breit_cutoff.f90#L6) | 测试 [13](../../test/f2018/rci_breit_cutoff.f90#L13)、[14](../../test/f2018/rci_breit_cutoff.f90#L14)、[17](../../test/f2018/rci_breit_cutoff.f90#L17)、[18](../../test/f2018/rci_breit_cutoff.f90#L18) | 构造阈值两侧的相邻浮点数与正负等值用例 |

**调用链核对。** [Coulomb 因子](../../src/lib/spin_angular/coulomb_angular_factor.f90#L30)在第一次乘积完成前也可能提前返回，输出变量此时已被赋值。核对每个调用方的跳过条件，避免把未完成的部分积送入后续收缩。[Breit 收集器测试](../../test/f2018/rci_breit_cutoff.f90#L13)已按最终角阈值构造边界，并独立断言生产值为 `1e-12`，避免实现和测试一起误用旧常量仍通过。见 [CI 筛选和冷启动说明](../../src/apps/ci-solver/README.md#final-角筛选与旧数据)。

### N1.2　独立判断的取值依据和验证

N 阶段先隔离用途，所有对照组固定相同的非角判断。下列 `1e-8` 均为各自独立的兼容初值，继承现有分支行为。没有数值证据时不靠机器精度平方根另定阈值。精确离散判断或保护值的进一步变更要单独对照，不能混入 NF、N10、N12、N14、Final 和 NoSkip 的角筛选对照。

| 用途 | 初值与原比较 | 如何确定及验收 |
| --- | --- | --- |
| 量子数 | 独立保留 `1e-8`。投影守恒、相等、零和正负分支沿用各自的 `<`、`<=`、`>`、`>=`，特别保留零投影触发的奇偶检查 | Q 和投影来自整数或半整数，合法离散值间隔至少为 1/2。对支持范围核对有限性、双倍值为整数及来源，优先以双倍整数的精确等式、符号和秩为参照。若证明全域等价，后续可取消浮点容差。不得把不合法输入直接舍入为合法量子数 |
| 转整数 | 两处独立保留有符号偏置 `2*q + q*1e-8` 后向零截断，不能换成绝对值筛选 | 对合法投影 `q = ±1/2`，结果应为 ±1。核对两条高 j 路径的占据上限检查和错误分支。确认所有调用均在该域后可改用精确的双倍投影，无需经验偏置 |
| CG 分母 | 独立保留 `abs(CG) < 1e-8` 返回，等值进入除法。只用于构造两电子 reduced CFP 的除数，其他作为乘因子的 CG 归“中间” | 按[半秩 CG 两个解析分支](../../src/lib/spin_angular/quasispin_cg_rank_half.f90#L34)，此调用固定算符投影 +1/2。合法非零时平方的分子为正整数，分母为 `2Q_b` 或 `2Q_b+2`，故绝对值至少为 `1/sqrt(2Q_max+2)`，其中 Q_max 取支持域最大的 bra 准自旋。先核对合法分支与理论零，再用独立高精度值界定零残差上界和非零下界。保护值须严格落在两者之间，并检查除法误差及有限性。若无间隔，改用解析零判据，禁止降低保护值强行通过 |
| 6j 递推 | 秩 2、3 的权重分别以 `abs(weight) < 1e-8` 跳过对应 6j 调用。它们是递推系数，不能把这两处当作秩 4 分母保护 | 从[权重公式](../../src/lib/spin_angular/wigner_6j_with_j_four.f90#L43)以双倍 j 构造精确参考。秩 2 检查根号内因子是否为零，秩 3 对多项式清除二的幂次分母后判零，防止整数溢出。分别核对零残差、最小非零权重、秩 4 分母和相消后的 6j 值，与独立 Racah 求和比较。只有零与非零可分时才保留对应浮点界，否则使用精确分支 |
| jj2lsj 展开 | 仅在 `max_omitted_percent = 0` 保留原 binary64 的 `(1.0e-8_real64)**2` 位模式。正省略量继续读取自己的配置 | 由既有输出契约确定。不要假设直接写 `1e-16` 与原平方逐位一致。核对 [CSF 保留的 ≥](../../src/apps/jj2lsj/jj2lsj_conversion.f90#L1666)及 [LS 展开的严格 >](../../src/apps/jj2lsj/jj2lsj_conversion.f90#L2711)，比较两侧相邻浮点数、保留列表、带符号展开与标签 |
| transition 缓存 | 无独立判断阈值。[头部 49–56 字节](../../src/apps/transition/common/transition_angular_cache.f90#L42)保留 transition 自身的出口 cutoff，57–64 字节记录实际张量内部筛选值。原 N1 为 `1e-8`，当前 Final 为 binary64 正零。N3 以版本绑定精确零短路语义 | N3 已将 `tensor_version` 更新为 2，相同数值但边界语义不同也须拒用旧缓存。验证拒用后新生成与同规则读取一致。这里不改变 transition 专用输出与性质收缩阈值 |

### N1.3　间接缓存依赖与非有限值

N1.1 的 187 行只统计直接引用。下列消费者调用共享角内核，旧缓存即使基组和性质阈值相同也可能含旧角结果。**N3 完成身份迁移并拒用旧版**，N2 对照期间禁用旧缓存。保留各程序已有基组、尺寸、布局、算符、数值和完整性校验。

| 文件 | 核对结果与要求 |
| --- | --- |
| ISO-1AN2、ISO-2AN2 | [一体](../../src/apps/isotope/common/calculate_field_shift_factors.f90#L66)与[二体](../../src/apps/isotope/common/calculate_specific_mass_shift.f90#L53)使用共享角核。[现有头](../../src/apps/isotope/common/open_isotope_shift_angular_cache.f90#L68)的 `property_cutoff` 只代表性质出口。两种文件已更新签名并写入 32 B 角身份，不改性质出口 |
| BIO-COL2 | [非对角转移](../../src/apps/biorthtransform/common/biorthogonal_transfers.f90#L23)依赖一体标量角核。[新头](../../src/apps/biorthtransform/common/biorthogonal_angular_cache.f90)已写入角身份。先对两侧基组与全部分片做预检，再开始变换。MPI 按侧核对代次 |
| 读写联动 | 同步更新[文件契约](../implemented/design-0034-cache-restart-mcp-names.md#isotope-stream)、[ISO 独立读者](../../test/ris4/isotope_stream.c)、[BIO 独立读者](../../test/biorthogonal_stream.c)及损坏夹具。每种缓存测旧版拒用、仅内部阈值不同、同为零值但短路语义不同、仅等值判断不同、同版重读与独立生成一致。按原策略重建或明确失败，禁止旧头原地改标 |

**CI 筛选入口。** A2 将串行和 MPI 的装配算术合入[公共行内核](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90)。[T](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L109)、[V](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L140) 和 [Breit](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L173) 使用角阈值，[非对角矩阵元](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L279) 独立使用能量阈值。[块报告](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L323)保留矩阵截止。

**先验证有限性，再筛选。** 对 N1.1 的数值筛选、闭壳层、[角文件出口](../../src/apps/spin-angular/common/angular_pairs.f90#L24)、Breit 收集器、上述串行与 MPI 入口及缓存解码，用独立的 `ieee_is_finite` 检查拦截 NaN 和正负无穷。不能靠 `abs(x) > cutoff`、逻辑短路或最后一次写盘校验发现已经丢弃的 NaN。矩阵截断前、加入对角自能后及闭壳位移累计后均检查。失败报告块、rank、CSF 对、可用的轨道标签和阶段，协调 MPI 退出，不发布该代。注入非有限值覆盖提前返回、非对角被筛、对角恒留和读缓存路径，核对优化构建仍执行检查。

### N2. 独立对照和通过条件

固定每条链的输入、编译和浮点选项、MPI 布局、物理修正和非角判断。下表是实验分组，正式方案只采用 Final，不增加生产配置开关。N0 是原版，N1 是保持其有限输入行为的重构。NF 起最终角权重均严格大于阈值才保留。

| 组 | 中间贡献 | 最终角权重 | 用途 |
| --- | --- | --- | --- |
| N0 / N1 | 旧边界，含 `1e-8` | 各路径旧值 | 冻结原版并核对职责分离前后逐位一致 |
| NF | 沿用 N0 | `1e-12` | 隔离出口变化，含发射前筛选与 Breit 收集器 |
| N10 | `1e-10` | `1e-12` | 中间截断敏感性对照 |
| N12 | `1e-12` | `1e-12` | 原候选，保留为提前截断反例 |
| N14 | `1e-14` | `1e-12` | 更小的中间截断，仍需独立参考 |
| **Final** | **仅跳过精确 ±0** | **`1e-12`** | **N2.5 已接入正式代码** |
| NoSkip | 有限的零也继续计算 | `1e-12` | 单独衡量零值短路的成本和数值影响 |

<a id="n2-final-results"></a>
#### N2.1　选择 Final 的依据与实验范围

对完整角权重 `w = C × Σᵣ(aᵣ bᵣ …)`，单个因子小于出口阈值，不能推出最终权重也小。其余因子可能将它放大。提前删除相消所需的项，还会让本应消失的权重残留。将同一个正阈值用于所有乘数无法保证出口判定。**Final 把幅值判断留到该权重按原序计算完之后**，不改变浮点精度、不跨记录合并，也不恢复已经下溢为零的值。精确零短路的保留依据见 [N2.4](#n2-final-cost)。

原 1042 CSF 算例没有非对角 T，也没有触发真实增删。复用该例验证多块可重复性，另用[非对角 T 算例](../reviews/evidence-0162-ni-transfer-screening.md)验证阈值敏感性。前两轮的旧判断、失败尝试和数据继续作为历史证据。本轮在同一 53 CSF 输入上比较 N12、N14、Final，另设 NoSkip 控制组。

- **输入**　Ni I 偶宇称 J=4，28 电子、15 个相对论子壳，最低五根。[53 条耦合链](../../test/plan0038/ni_transfer_chains.txt)中，28 条含 4f₇/₂、25 条含 6f₇/₂。其余开壳为各单占据的 5d₃/₂、5d₅/₂、5f₇/₂、5g₇/₂、5g₉/₂。V3 描述符 SHA-256 为 `6c522760f7fae6b2fbe7f844b6a119426a3be06b8ed261959d1fe191ff9fee07`。采用[测试核输入](../../data/nucleus.nml)，核自旋及两核矩均取 1。该高激发链用于放大数值敏感性，不据此评价实际 ⁵⁸Ni 的 HFS。
- **两条链**　固定轨道取上轮从 Ni I 偶宇称 VV AS6 抽取的 15 个轨道。另一条从共同的 Thomas–Fermi 初猜开始，等权取五根，仅变分光谱 4f，最多 120 轮。各组独立生成角数据，SCF 后的 CI 和性质均使用本组波函数。两条链均为全相互作用，关闭预跑、续算和一切复用。CI 开启 Breit、VP、NMS、SMS 和自能，频率比例 `1e-6`，自能最高主量子数 3。
- **环境与复核**　GNU Fortran 16.2.1，Release `-O2`，OpenBLAS LP64，Open MPI 5.0.11。串行和本机双 rank MPI 每进程单线程。三个主方案各做两次固定轨道串行、串行 TF 链及固定轨道 MPI 冷算，各自同布局逐位复现。N12、N14 复现上轮的规范矩阵、原始本征对和下游输出。带计时、跟踪或更宽打印的副本另验，性能测试不写逐项记录。
- **证据定位**　本地实验标识 `plan0038-final-only.DsU8zRXB`。`files.sha256` 的 SHA-256 为 `d73e66c90369908c9dac5d88064c28ebe13674ed7b848747d34ce21e38c0955c`，本次核对清单通过。组别以各自的 `N12.f90`、`N14.f90`、`Final.f90`、`NoSkip.f90` 和分组二进制为准，临时源码树最后构建的是 NoSkip。`Final.f90` 的 SHA-256 为 `6cbdb5410f9747691b353056213bed035157cdc2fb372e6cc42c5d0c410e364b`。下文文件名指该实验内的记录，原始轨道、计算输出和临时源码不随文档发布。

#### N2.2　独立参考、缺项与相消

| 指标 | N12 | N14 | Final |
| --- | ---: | ---: | ---: |
| 非对角 T | 406 | 406 | 406 |
| 角文件 V | 30,487 | 30,506 | 30,506 |
| CI 装配 V | 41,034 | 41,053 | 41,053 |
| CI 装配 Breit | 187,936 | 187,959 | 187,959 |
| 5,278 个直接单极项中的缺项 | 13 | 0 | 0 |
| 117 条变化的 V 中保留判断错误 | 51 | 0 | 0 |
| 这 117 条相对阈值化参考的最大绝对误差 | 8.9232e−11 | 2.8720e−14 | 1.6649e−17 |
| 同一集合的均方根误差 | 1.9621e−11 | 2.6552e−15 | 1.5773e−18 |

**直接单极项。** [逐个旁观子壳的 6j 变换](../../test/plan0038/ni_transfer.py)独立给出 406 个非零 T，各组最大绝对误差约 `1.945e-15`。每个 T 有 13 个旁观子壳，直接单极项应满足 `V⁰ = q_c T`，其中 `q_c` 为该壳占据数，须排除同 κ 的 5f 交换项。最小预期幅值约 `1.689e-11`。N12 在 CSF 对 (2,1) 缺 8 个闭壳和 5 个开壳项。以闭壳为例，[直接通道](../../src/lib/spin_angular/spectator_transfer.f90#L186)先遇到 `7.4633e-13` 的重耦合因子，后面还要乘子壳矩阵元和 Coulomb 角因子。四电子闭壳最终应有 `−6.7550e-11`。N14 和 Final 都补齐了这 13 项。三组的角文件均有 1,093 个稀疏位置，角文件与 CI 的算符覆盖不同，不能用两边记录数相减来判定漏算。

**变化的 Coulomb 权重。** 按有向行列、通道、四轨道、秩、类型和重复项次序对齐[串行发射记录](../../test/plan0038/trace_transfer.py)。对三组增删或改值的全部 117 个 CI Coulomb 权重，另取 M=J，展开轨道和自旋投影，用 Clebsch–Gordan 系数逐个收缩共同子壳，绕开被测的 6j 中间筛选。55 位与 80 位十进制参考的最大差约 `2.12e-57`，保留判定完全一致。表中先按 `abs(w_ref) > 1e-12` 处理独立参考，再以零表示未保留位置计算误差。原始参考和各组结果见 `all_v.py`、`all-v-55.csv` 和 `all-v-80.csv`，直接单极计数见各组 `audit.json`。

- Final 相对 N12 新增的 35 项都应保留，最小约 `1.102e-12`。移除的 16 项都应舍弃，最大约 `6.365e-13`。其余 66 项的计算值都更接近独立参考。比如 (21,3) 的秩零交换项在 N12 残留 `−8.9232e-11`，80 位参考约 `−4.3e-84`，符合相消至零的情形。51 次错误判定即 35 次漏留加 16 次误留。
- Final 相对 N12 的 Breit 记录新增 131、移除 108、共同项改值 4,525。相对 N14，Final 的 CI 记录键和顺序完全相同，但 3 个 V 和 3,850 个 Breit 权重有位差。3 个 V 都更接近独立参考。Breit 改值项绝对差中位数约 `3.795e-19`，最大约 `7.659e-14`。见 `N12-angular.json`、`N14-angular.json` 和 `angular-changes.csv`。
- **范围限制**　尚无全部 Breit 项的独立真值，也未穷举所有未发射的零或建立任意精度 Hamiltonian。变化集合不能揭示各组共同漏掉的非单极项。误差统计只适用于表中所列集合。

**为什么不选 N14。** CSF 对 (2,1) 的秩 1 交换项带有向轨道标签 `(11,15,9,11)`。在[交换通道的中间秩求和](../../src/lib/spin_angular/spectator_transfer.f90#L229)中，六个重耦合因子的绝对值均小于 `1e-12`，N12 整项消失。N14 仍提前跳过中间秩 5 的 `−1.8107381032e-15`。该因子乘约 26.533，再乘 6j 与简并度权重，给中间和带来的增量为 `−8.3767650053e-15`。乘约 3.4285714286 并计入相位后，漏掉约 `2.8720e-14`。见各组 `explain/case/ci-solver.log` 和 `mscheme-80.json`。

| 方案 | 秩 1 交换权重 | 与独立参考的绝对差 |
| --- | ---: | ---: |
| 独立参考 | 7.237524964553181e−12 | — |
| N12 | 未保留 | 7.2375e−12 |
| N14 | 7.208804627392244e−12 | 2.8720e−14 |
| Final | 7.237524964553172e−12 | 9.2754e−27 |

N14 的该项相对误差约 0.397%。即使两个角文件的条数、长度和最终阈值相同，也不能认定系数逐位等价。这个例子同时约束 N3 的规则身份和 A3 的导入验收。

#### N2.3　矩阵、求解和下游响应

下表按固定轨道串行直接解统计最大绝对差。五根在各自 J 块按最大绝对重叠匹配，向量差另作相位对齐。各组下三角均存 1,093 项，列序、闭壳位移、对角和与求解器全局能移一致。两组对照的最大矩阵差均位于 (2,1)。

| 指标 | N12 与 Final | N14 与 Final |
| --- | ---: | ---: |
| 改值的矩阵元数 | 28 | 2 |
| ΔH（Eh） | 4.53007e−11 | 2.14163e−15 |
| 绝对能量及激发能的最大差（Eh） | 2.27374e−13 | 0 |
| Δ混合向量分量 | 7.35961e−12 | 1.61593e−13 |
| ΔHFS A / B（MHz） | 1.6272e−9 / 3.1262e−10 | 4.2832e−11 / 1.9952e−11 |
| ΔNMS / SMS（GHz u） | 6.5193e−9 / 1.6997e−8 | 5.5879e−9 / 1.3970e−9 |
| ΔF₀（GHz/fm²） | 6.3665e−12 | 6.3665e−12 |
| 10 个能级对的合成同位素差分变化（Hz） | 0.00852 | 0.00231 |

N12 与 Final 仅第 3 根能量相差 1 ULP。N14 与 Final 五根能量逐位一致，但全部 265 个混合分量有位差。双 rank MPI 直接解和初始子矩阵阶数 40 的串行内存 Davidson 复现同一矩阵差。串行直接解、MPI 直接解、内存 Davidson 的最大复算残差二范数分别约 `4.93e-13`、`4.90e-13`、`8.91e-10` Eh。矩阵差在求解前已经出现。比较求解器之间的差异时须单列迭代误差。

**TF 链。** 三组均在第 17 轮达到 `both`，4f 节点 0，最大同 κ 非对角重叠约 `7.70e-17`。除 4f 外的 P/Q 和径向网格逐位一致。SCF 与后续 CI 各自的五根能量均逐位一致。下表后续矩阵差包含 4f 末位变化的传播，不能全部归于 CI 角筛选。

| 指标 | N12 与 Final | N14 与 Final |
| --- | ---: | ---: |
| 4f 最大 ΔP / ΔQ | 5.5511e−16 / 4.3368e−18 | 2.2204e−16 / 2.1684e−18 |
| 后续 CI 改值项数 / 最大 ΔH（Eh） | 568 / 4.0344e−12 | 469 / 9.0206e−17 |
| 后续 CI 最大 Δ混合分量 | 2.7066e−12 | 4.5976e−13 |
| ΔHFS A / B（MHz） | 4.4356e−12 / 4.3894e−12 | 5.2758e−13 / 1.1060e−12 |
| ΔNMS / SMS（GHz u） | 2.7940e−9 / 1.1642e−9 | 1.8626e−9 / 2.3283e−10 |
| ΔF₀（GHz/fm²） | 3.6380e−12 | 5.0022e−12 |
| 合成同位素差分变化（Hz） | 0.00152 | 0.00233 |

性质诊断副本仅将打印格式加宽为 `es27.17e3`，与常规报告交叉核对。由加宽的 NMS、SMS 和校正场移系数计算 60 u、58 u、Δ⟨r²⟩=0.2 fm² 的合成差分，不向 CI 能量重复加质量项。见 `summary.csv`、`states.csv`、`pairs.csv`，`fixed1` 和 `scf1` 分别对应以上两条链。角权重误差降低不保证每个末位差都单调降低，合成频差不能作为实验准确度。

<a id="n2-final-cost"></a>
#### N2.4　为什么保留精确零短路

同一逻辑核、单线程、新目录，每次核对数值输出。三组全部六种顺序各三遍，另排除一组预热。计时不写逐项记录或计数，CI 装配仅在块入口和出口取时，含稀疏写入和块统计。装配是 CI 全程的一部分。CI 取固定轨道，MCDHF 取 TF 初猜，不能把这几行相加当作一项作业的总时间。

| 墙钟中位数（ms） | N12 | N14 | Final | 每组轮数 |
| --- | ---: | ---: | ---: | ---: |
| spin-angular | 31.275 | 31.398 | 31.247 | 60 |
| CI 装配 | 69.859 | 69.726 | 69.771 | 18 |
| CI 全程 | 1168.285 | 1168.070 | 1167.702 | 18 |
| MCDHF | 48.323 | 48.604 | 48.454 | 18 |
| hyperfine | 6.711 | 6.775 | 6.751 | 60 |
| isotope | 46.493 | 46.612 | 46.698 | 60 |

- **波动与复测。** 装配占 CI 全程约 6%。Final 对 N12 的逐轮配对时间变化中位数，装配为 −0.18%（四分位区间 −0.43% 至 +0.39%），CI 全程为 +0.05%（−0.16% 至 +0.73%）。初轮 18 次中 hyperfine 和 isotope 的中位数分别高 4.17% 和 3.17%。短阶段另按六种顺序各十遍复测，表中 60 轮的 spin-angular、hyperfine、isotope 配对变化中位数分别为 +0.11%、+0.19%、+0.79%，三个四分位区间均跨零。未观察到稳定的额外耗时。未清设备缓存，不能跨批比较绝对时间。表中直接按原始样本中位数舍入，N14 的 hyperfine 为 6.775484 ms。
- **内存和文件。** 独立 C 父进程测得 12 轮峰值 RSS 中位数，按 N12、N14、Final 顺序，CI 为 15.77、15.82、15.77 MiB，角生成为 16.27、16.27、16.25 MiB。未用可能受父进程影响的初轮 RSS 下结论。角文件分别为 346,744、346,952、346,952 B。Final 比 N12 增加 208 B。各组串行 restart 大小一致，固定轨道和 TF 链分别为 127,284 B 和 127,892 B。
- **工作量。** 独立 CI 诊断中，N12、N14、Final 的中间判断通过次数分别为 1,167,700、1,169,006、1,173,255。Final 相对 N12 多 5,555 次，约 0.48%，仍跳过 470,973 次精确零。分支计数不等同于浮点操作数。

**NoSkip 对照。** 放行全部有限中间值，包括零，判断通过次数升至 2,500,443。该例的串行固定轨道及 SCF 后矩阵、原始本征对、波函数、性质报告、角文件有效载荷和 CI 原始贡献流均与 Final 相同。四组交错 12 轮的同批 CPU 时间中位数如下。增幅相对 Final 计算，与上表的墙钟时间分开解释。

| 阶段 | Final（ms） | NoSkip（ms） | 增幅 |
| --- | ---: | ---: | ---: |
| spin-angular | 31.0520 | 39.3175 | 26.6% |
| CI 装配 | 71.0025 | 85.9450 | 21.0% |
| CI 全程 | 1124.4450 | 1139.6975 | 1.36% |
| isotope | 47.7935 | 66.4605 | 39.1% |

精确零短路省去了后续重耦合和乘加，本例没有观察到取消该短路的数值收益。原始测量分别为 `measurements.csv`、`short.csv`、`meter.csv`，汇总见 `timing-summary.csv` 和 `stats.log`。小算例不支持对大规模 I/O、内存或服务器吞吐作保证。

<a id="n2-final-pending"></a>
#### N2.5　后续实施与进入 N3 的条件

**N2.5 接入结果。** [实施证据与差异分析](../reviews/evidence-0163-final-angular-integration.md)覆盖原 1042 CSF 与 53 CSF、串行和双 rank MPI。正式程序对独立 Final 参考的规范矩阵、根、向量、P/Q 和性质输出均逐位复现。相对旧 N0，1042 CSF 固定轨道下 288 个矩阵元有末位变化，最大差 6.939e−18 Eh，九根能量不变。53 CSF 恢复 13 个直接单极项，117 条 V 的保留判定全部匹配独立参考。

**阶段边界。** N2.5 当时的头部不能完整区分各组数值规则。N3 已解决新文件的识别问题，旧实验缓存继续隔离，不能续算或充当 LBL 父层。以下保留阶段验收要求。

1. **接入并核对边界。** 依 N1 的职责划分，已在公共筛选函数实现 Final，保持调用方的退出范围、相位、求和顺序和舍入点。已同步调整[变体生成](../../test/plan0038/screening_variant.py)、[探针](../../test/plan0038/screening_probe.f90)、[Breit 回归](../../test/f2018/rci_breit_cutoff.f90)、[精度断言](../../test/f2018/check_input_precision.py)和 CI 文档。保留旧规则对照，沿用 N1 将 IEEE 检查隔离在子模块的做法，避免在高频调用方反复保存与恢复浮点环境。中间测试 ±0、两侧最小可表示非零值、会被后续放大的小量及相消，记录下溢和非正规数处理环境。最终出口测 ±1e−12 及相邻浮点数，独立扰动矩阵阈值。非有限值必须先报错。逐项回归 N1.2 的保护及 N1.3 的缓存依赖。
2. **复核两类 Ni I 夹具。** 1042 CSF 例已核对多块、闭壳位移、旧行为与独立 Final。53 CSF 例核对 406 个 T、5,278 个直接单极项、117 条 V 的参考判定及 (2,1) 的秩 1 交换项。保留 N0→NF、NF→N12、N12/N14→Final 和 Final→NoSkip 的分项证据，避免仅按条数或能量放行。对新出现的差异追踪原序操作数。跨规则允许可解释差异，正式 Final 与相同环境下不带诊断的 Final 独立冷算需逐位核对。
3. **复核求解与性质。** 按串行和 MPI 各自同布局，固定 WFN 对照规范矩阵、位移、残差、正交性、能量及原始向量，再做相位对齐和近简并子空间分析。相同初猜的 SCF 链另核对收敛、节点、P/Q 和下游能量、HFS、NMS、SMS、场移与同位素差分。回归共享角内核的其他调用方。实验与生产数据隔离，数值身份迁移前严禁把试验文件用于生产续算或 LBL 父层。
4. **评估适用范围。** 重点复查高 J、多开壳层、强相消、理论零残差被放大及敏感 Breit 通道。按 E1 的计数要求记录提前退出、增删和改值、稀疏位置、字节、峰值内存和耗时。按事前确定的目标精度与资源约束审定，不能将本页观测值直接当作通用容差。有未解释的数值异常或关键对照缺失时留在 N2，保存输入、修订、日志、输出和未通过项。正式切换和后续计算分别遵守授权边界。

<a id="n3-identity"></a>
### N3. 数值身份迁移与发布条件（R5、R12）

**已实施。** [文件契约](../implemented/design-0034-cache-restart-mcp-names.md#final-identity)定义数值身份，[证据 0164](../reviews/evidence-0164-final-numerical-identity.md)记录负例、冷算、续算和适用范围。N1、N2 与 N2.5 的存量文件继续隔离，包括采用 Final 的实验文件。签名识别格式，规则身份识别同一格式下的算法。

角身份须绑定中间 `+0.0_real64` 的位型与精确零短路语义、最终 `1e-12` 的位型与严格大于边界、非有限处理、发射和累加约定及内核修订。矩阵另绑定独立的 Hartree 截断。只改矩阵截断时不使纯角数据失效。N12、N14 与 Final 共享出口值，NoSkip 与 Final 的中间常量都为零。这些数值都不能单独标识规则。未知身份、仅有旧签名、仅凭文件大小或混代均不能授权续算。

| 产物 | 已实施的迁移 |
| --- | --- |
| ANG-CSFS 与 LBL | [约定号](../../src/lib/core/angular_sparse_storage.f90#L219)为 2，角出口 `1e-12`，头仍为 184 B。生产读者、[LBL 准备器](../../scripts/prepare_lbl_angular.py#L106)与比较器拒用旧版。Workflows 核对生成脚本、辅助程序、生成器、实际求解器和每片头尾。程序不兼容时在清理前停止，旧层不能直接作为新层父前缀 |
| 普通 restart | [串行 RCI-SER3 与 MPI RCI-MPI3](../../src/apps/ci-solver/common/rci_restart_records.f90#L120)在固定身份段后新增 48 B，保持块头、行载荷和恢复边界。无需 `.source`。旧版、未知规则或混代在恢复物理状态和补行前拒绝。MPI 还要先核对运行标识和自能截止 |
| 来源与跨基组包 | [来源回执](../../src/apps/ci-solver/common/rci_matrix_reuse.f90#L138)升到第 3 版，修正表为 `GRCIOPS2`，[N3 当时的块包为 GRCISUB3/4，A5 已升级为 5/6](../../scripts/prepare_rci_matrix.py#L375)，绑定同一数值身份、修正设置、源与目标摘要。N3 只迁移原有功能，不声称旧算法支持严格翻转复用。A5 在独立的新包版本中增加 D1 的有向映射和例外字段，不得由旧 mask 猜测方向。保留完整物理头检查。[Rust 摘要](../../rust/src/state_file_ffi.rs#L43)与 Python、Fortran 同步调整长度、偏移和签名，跨运行规范化不得抹去数值身份。旧包缺字段时不进入严格复用，目标冷算并报告原因 |
| 其他缓存和测试 | 已按 N1.2–N1.3 迁移 ISO、BIO、TRN，保留专用出口。更新[当前精度断言](../../test/f2018/check_input_precision.py#L44)，保留[历史参照](../../test/f2018/check_input_precision.py#L77)及旧文件拒用夹具。Workflows 只有在本层角检查点完整匹配后才传 `--keep-angular`，失败时提示重建起始层 |

**验收判据。** 同版续算须拒绝 N12、N14 等带正中间阈值的文件，也须拒绝零值相同但短路语义不同的 NoSkip 文件。加入 53 CSF 的同长度、同条数、不同权重反例。覆盖仅边界不同、旧版完整和截断矩阵、同版有效行边界补写、跨语言头摘要与跨轮准备。用升级后的 N0 工具逐位比较相同输入下迁移前后的 Final 冷算规范矩阵及求解结果。验证无缓存冷算和同版续算一致，旧代文件不被试读覆盖。N2 数值与 N3 迁移均通过后冻结 Final，才允许实施 A1。新 `.ci-order` 和 CI-INV01 在后续阶段直接采用该身份。

**实测。** 1042 与 53 CSF 分别取固定 WFN 和 MCDHF 后 WFN，串行与双 rank MPI 各自对照。8 组 N3 独立冷算均复现 N2.5 Final 的矩阵、闭壳和求解位移、能量、原始混合向量，最大差 0 ULP。4 条 SCF 链分别在第 7、17 轮达到 `both`，P/Q 与下游性质报告逐字节一致。8 次完整续算和 8 次从有效行边界补写均逐字节复现同次冷算的 restart 与 CI MIX。53 CSF 的 N14 与 Final 角文件同为 346,952 B，T、V 条数相同但有权重位差，旧文件被拒绝。上述结果限定于给定输入和构建环境，未设新的通用误差预算。

**部署。** 同步更新 Fortran、Rust 静态库、Python 工具和 Workflows，重新生成脚本。保留旧文件，从最早受影响层在新目录冷算，切断旧 LBL 继承。仅 N3 同版的有效行边界可续写。旧来源需重新封存，旧包不能直接复用。

## A. 复用边界与启动顺序

[联合阶段与 B0–B4](plan-0042-physical-constants.md#joint-sequence)沿用本计划的跨作业授权。阶段 0 复用已有 CI 分段计时与命中记录。阶段 4 由 0042 统一光速来源。阶段 6–7 由 [0043](plan-0043-radial-kernels-and-reciprocals.md#lifetime)管理进程内网格幂与临时核，不改变本轮积分表和跨运行对象的所有权。冷算在写 Restart 头前锁定算式与身份，恢复按已验证的身份执行。命中确认后仅调整缺表路径的缓存容量，不得据此切换算法。分别记录冷算、部分命中、全命中与普通恢复。

**[0043 的生产接入](plan-0043-radial-kernels-and-reciprocals.md#production)。** [联合阶段 8 验收](plan-0043-radial-kernels-and-reciprocals.md#stage-8-acceptance)已冻结 B3。六字身份的第五字由 3 改为 7，新增 Breit Z 逆幂乘法标志，纯角身份、文件签名和偏移不变。B3 同版完整与部分恢复已验证，标志 3 的旧检查点和矩阵包不能继续使用或改标。Rust 构建摘要不能替代普通恢复、回执和共同子矩阵的身份校验。仅调整缓存容量且同一算法逐位一致时不新增身份，跨构建仍按原有键验证。后续 B4 的异位算法仍按隔离冷算处理。变更角规则还须复核 LBL、ISO、BIO、TRN。阶段 11 更新常数时按实际依赖重新评审。

N3 已冻结两例 Final。A1 只计量，A2 整理直接路径，A3 起才接入新复用功能。N2 实验文件一律排除在生产来源之外。C3 的兼容读取只适用于另有等价证据的历史角单元，不放宽普通续算、LBL 父前缀或整矩阵校验。下文的 Final 冷算均指使用已核验规则的目标独立冷算。保留现有两个程序和普通 restart。首版新共享路径针对全相互作用、无 prerun 的 CI。对 zero-first、依赖预跑权重的筛选以及跨 MPI 布局重分片，不作全覆盖承诺。未支持的区域按目标原计算路径处理，不能把未计算的部分解释为零。

| 能力 | 串行 | MPI |
| --- | --- | --- |
| N 数值规则、普通续算和直接冷算 | 必测 | 必测，核对全体 rank |
| B 固定轨道共享，D 单 J 映射 | 同一判定与收缩内核，单文件集 | 按目标行分配，同布局分片 |
| C 自动导入 | 从启动目录读取 [`<conf>.spin-angular`](../../src/apps/spin-angular/README.md#L8) | 按 C1 解析 [`mpi_RRR.spin-angular`](../../src/lib/mpi/mpi_angular_shards.f90#L13) |

两种模式的文件身份分别校验，单 rank MPI 仍属 MPI。上表列出验收范围，当前代码边界和未验证项见[实施记录](#reuse-implementation)。

1. **普通续算**沿用 [restart 分支](../../src/apps/ci-solver/mpi/connect_ci_restart_file.f90#L35)，恢复旧核、旧轨道及完整矩阵行。按 N3 校验新签名和数值身份，保留基组、运行标识、布局、完整记录边界和自能检查。只补同一规则下的缺行。不可用 `restart = true` 换核。
2. **换核或改变 CSF**走[目标冷启动](../../manual/config.md#ci-solver)，独立读目标描述符、核、WFN、网格和修正选项。在 [Slater/Breit 制表](../../src/apps/ci-solver/mpi/rci_mpi_main.f90#L142)前只判定全局来源资格和完整预制表覆盖。逐块加载 CSF 后再决定局部复用。先按目标核质量确定[实际 NMS/SMS 开关](../../src/apps/ci-solver/common/ci_config.f90#L26)，不能等到制表后才发现依赖改变。未证实全覆盖的积分仍须正常准备。
3. **按覆盖范围选择来源**。先用 Final 数值身份与物理头均匹配且符合 D 节方向规则的共同子矩阵，再用 B 节独立验证的不变整对。已取到整对的区域不再访问角项。其余区域优先直接读可用 MCDHF 数据，再用自包含的 CI 缓存，最后只生成缺失单元。按目标行、列、算符与发射序号确保不重不漏。不得删除[既有物理头校验](../../src/apps/ci-solver/common/rci_matrix_reuse.f90#L212)中的核信息来允许换核。
4. **目标求解**。沿用 Final 的原始加法顺序、矩阵截断与 N3 的 restart 行布局，重新统计能移并对角化。共享数据仅在装配时消费，磁盘 Davidson 不扫描共享记录。首轮及每个目标独立保存结果。

<a id="a2-assembly"></a>
### 公共装配内核与积分生命周期（R1、R3）

**A2 交付时记录。** 当时按先改代码、后用已有数据验证的安排，在 `edd24e5` 后的 A1 工作区上实施。仅做源码和编译链接检查。未重算 Ni I，未运行本轮测试，也未取得相对 N3 的位型、性能或物理验收结论。保留 A1 的未验收项。

[串行入口](../../src/apps/ci-solver/serial/rci_main.f90#L115)与 [MPI 入口](../../src/apps/ci-solver/mpi/rci_mpi_main.f90#L129)现在都先确定有效质量修正，再写头和报告，清空积分状态后绑定已有矩阵来源，按原序制表并构造目标 VP。各块共用同一轮按需表。A2 当时未接入共享表。以下第 3、4 项的首版接入见 A4 实施记录。

1. **冻结物理状态。** 冷启动读取核、WFN 和[请求开关](../../src/apps/ci-solver/common/ci_config.f90#L15)，在[质量判定](../../src/apps/ci-solver/common/ci_config.f90#L26)中确定实际 NMS/SMS。原配置键保留请求，`effective_normal_mass_shift` 和 `effective_specific_mass_shift` 报告实际开关。零质量关闭两项，不取倒数。核输入仍拒绝负质量。非有限质量、无法表示的倒数，以及续算头中非正质量却开启质量修正的矛盾组合均报错。普通续算只使用经 N3 核验的文件状态，其他设置不能用来换核。
2. **空表只初始化一次。** [本轮开始](../../src/apps/ci-solver/common/prepare_correction_integral_tables.f90#L7)统一清空旧表、计数、容量和首查状态。预制表后仅重置临时 Bessel 核键及光子波数，保留径向积分表和统计，再从目标核[构造 VP](../../src/apps/ci-solver/common/prepare_correction_integral_tables.f90#L34)。分块求解不再重新初始化。
3. **预制表集体决策。** Slater、Breit 1 和 2 分表恢复有序键、值、各阶偏移、维数及必要计数。首版只允许完整表命中。任何 rank 不具备完整表时所有 rank 放弃该表恢复，清掉部分状态后共同执行原制表和[归约](../../src/apps/ci-solver/mpi/tabulate_slater_integrals_mpi.f90#L29)。不得将已复制的完整表再次求和。此时尚未加载所有 CSF 块，不得靠预估的整对命中率跳过积分表。
4. **按需表与目标核。** 恢复 Breit 3–6、[NMS 动能](../../src/apps/ci-solver/common/kinetic_energy_integral.f90#L39)和[有方向的 Vinti](../../src/apps/ci-solver/common/calculate_vinti_integral.f90#L36)时一起恢复有序键值、有效长度、容量及首查状态。空表须能首次分配，非空表须能继续插入，命中数与本轮新增数分开。单电子核势、VP 及其查表状态只从目标构造。逐块加载描述符后再验满壳分类、自能及具体行覆盖，任何晚发现的缺口都要有正常收缩路径。
5. **同一套算术。** [公共行装配](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L254)按有向 CSF 对处理。T 逐项累加单电子积分、NMS 和 VP。V 先用原标签算有方向的 SMS，再把局部标签副本送入 Slater 查表。保留 Breit 发射顺序、Final 阈值和 A1 计数。串行与 MPI 外层负责本地行分配、I/O、进度与归约。A3 导入时须沿用相同收缩过程。

**对角和位移归属。** 只有当前对角元实际被已验证的共同子矩阵接管时，才跳过该行自能。[行封口](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L291)依据严格升序的遍历和缓存列校验，检查末列对角存在且唯一。闭壳 Breit 不进入对角和。启用 Breit 时[第一行仍由目标生成](../../src/apps/ci-solver/common/rci_matrix_reuse.f90#L261)，普通续算已恢复首行时保留旧位移。

| 来源 | 目标动作 |
| --- | --- |
| 普通续算完整行或同物理条件的完整对角 | 核实自能开关、截止和有效值后直接用，已含的自能不重复加 |
| 目标冷算、跨核重装配或旧对角验证失败 | 用目标对角，在原位置按有效开关加自能一次，不受任何非对角命中影响 |
| 闭壳 Breit 公共位移 | 独立于各行来源。已验证的续算位移直接恢复，否则由目标首对角按原序产生，在原归约位置广播。对角和不得预先计入公共位移。单 CSF 块单独对照 |

### 配置职责与冷算隔离（R13）

**本轮接口。** [配置解析器](../../rust/src/application_config.rs)严格检查策略、路径和非负预算。MPI 复用原配置分发。独立对照显式关闭两条路径，禁用矩阵来源和上游 LBL。[用户手册](../../manual/ci-solver.md#ci-reuse)列出选择方法。

| 层次 | 计划契约 |
| --- | --- |
| 程序 `relatom.toml` | `[ci-solver]` 中 `shared_cache` 为 `off/read/read_write`，默认 `read`，控制 B 的读写。`angular_source` 为 `off/auto/explicit`，默认 `auto`，仅 `explicit` 接受 `angular_source_path`，串行指向文件，MPI 指向分片根。`[spin-angular]` 中 `write_ci_order` 默认关闭。两程序按需接收同一持久根 `shared_cache_root` 和非负写入字节上限 `shared_cache_max_bytes`，实际路径和命中原因进入报告 |
| Workflows `cal.toml` | 按计算链指定策略、上游状态、来源及是否需要索引，向各阶段传递已解析参数。显式请求与默认自动发现可区分，不能假定每轮都要重建 MCDHF |
| Workflows `server.toml` | 提供 scratch 基础路径、持久根和磁盘硬上限。作业只能收紧上限。无明确写入预算或上限为零时禁止新增共享写入，不影响自动只读导入。写入前核算新旧代、暂存和并发占用，不得侵占目标求解所需空间 |

独立冷算须同时禁用 restart、跨基组输入和来源输出、B 读写、C 导入、索引生成及上游 LBL 复用，使用新目录并核对读取和命中计数均为零。仅关闭 B 不代表已关闭 C。普通续算旁路新增共享路径，不改变当前 `reuse_matrix` 仅允许全相互作用冷启动的限制。自动模式缺失或不兼容按 C1 回退，显式指定的错误来源或矛盾配置应在写目标结果前报错。兼容文件的部分覆盖按单元补算。所有新路径在启动目录解析，沿用路径长度、控制字符及清理边界检查。

## B. 同位素之间只保存 100% 不变的数据

### B1. 以可证明不变的最小单元为界

同一元素、同一有序基组，允许质量与核电荷分布改变。固定轨道要求逐项核对插值后有效 P/Q、相位和尾端、轨道能量与原点参数、网格及导数、光速、精度、阈值、算符、内核版本和浮点环境。不同层次使用各自依赖的键。目标输入不符时拒用对应层，不能从两个同位素的数值恰巧相等推断不变性。

| 可保存单元 | 依赖与处理 |
| --- | --- |
| 纯角项与局部覆盖索引 | 核对 CSF 身份、轨道量子数和耦合顺序、相位、闭壳分类、算符覆盖、Final 筛选和发射规则。仅改变 WFN 时可保留经验证的纯角项。已有 MCDHF 载荷直接读，CI 只按需保存缺项，不默认写完整候选表或全量 T/V/Breit |
| 固定轨道径向表 | Slater、NMS 动能、有方向的 Vinti 原始积分不含质量倒数。Breit 另核对[能量差和频率设置](../../src/apps/ci-solver/common/build_breit_bessel_kernels.f90#L26)、积分类型和径向算法。按表评估是否值得持久化 |
| 固定轨道整对收缩值 | 只对 B2 证明无目标核依赖的非对角对保存按原序算完的单个 binary64 值或已验证零。以独立覆盖记录为凭，不复用源核的全矩阵或稀疏掩码。轨道、方向或依赖改变时失效 |
| 轨道自能 | [当前实现](../../src/apps/ci-solver/common/self_energy_integral_tabulation.f90#L29)在固定 Z、光速、n、κ、截止、有效 P/Q、[网格与参考轨道](../../src/apps/ci-solver/common/radial_density_ratio.f90#L36)及[工作精度](../../src/lib/core/dirac_coulomb_radial_orbital.f90#L15)时未直接使用核质量或有限核分布。默认每个目标重算并核对，不单设持久化文件。保留现有跨基组自能校验 |

不共享含核势的完整单电子积分、VP、已乘质量倒数的 NMS/SMS、受核影响的总矩阵元、能量和混合向量。不开启旧稿的 restart 扩展、差分修补或合并质量项方案。径向表规模和构造成本单独计量，不把轨道自能数组小等同于计算时间可忽略。

### B2. 先分类，再决定保存与回放

1. **在 Final 最终角筛选后、矩阵截断前分类。** 沿首次正常装配记录是否有实际参与的一电子 T，以及是否存在启用 SMS 的合格秩 1 V。含 T、含活动 SMS、所有对角、覆盖不全或有未识别算符的对均进入目标重装配。不得因源值为零、抵消、Vinti 乘积为零或低于矩阵阈值而升级为不变对。以实际开关绑定分类，关闭 SMS 时生成的分类不能用于开启 SMS 的目标。必须从完整的 Final 贡献流重建分类和例外，不能沿用旧规则下的筛零区间。
2. **不变整对。** 对其余已证明仅含固定 Slater 和正类型 Breit 等不变量的对，沿原序从零累计。可按行窗保存非零列和值，配套记录已完整遍历的范围及需重装配的例外。只有完整覆盖且截断规则相同的区域，缺列才可解释为原规则下的零。未覆盖、损坏与筛除必须可区分。负类型闭壳 Breit 公共位移仍由目标独立按原序累计一次，不混入整对值。无第一轮角来源的已复用行不得伪造分类。
3. **目标重装配。** [单电子项](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L97)按轨道依次累加目标核势相关积分、NMS、VP。每个合格的秩 1 项先用目标质量和两个有方向的 Vinti 积分做 SMS，再加对应 Slater，随后逐项加入 Breit。保留自能与闭壳位移的原舍入位置。源核筛掉的对在目标上仍可进入矩阵，反向亦然。
4. **严禁把部分和当作原序操作数。** 对含目标核依赖项的对，整体双电子部分在实数算术中不变也不能保证重分组后逐位一致。不得将 T、SMS 加到预合并的 Slater/Breit 和上。读取可用项，按 C2 还原原序后收缩。只有证明原表达式、乘加收缩和舍入点相同才可保存逐项不变操作数。超预算时减少持久化并直接重算不可用单元，不能牺牲精度。

### B3. 独立文件、并发和留存

以下是设计目标，实际发布单元见[实施记录](#reuse-implementation)。令 R 为 CI 解析后的绝对临时根，串行使用启动目录。持久根 K 默认取 `R/ci-shared-v1`，独立 scratch 的作业由工作流传递同一绝对 K。使用 `K/<依赖摘要>/<代次>/` 保存清单和分片，签名 `CI-INV01`。部署前检查该目录不在任何整树清理范围内。若与 MCDHF 可清理根重合或嵌套，改用经验证的独立持久目录并记录解析结果，否则禁写共享数据。共享数据不得存入 rank 续算目录或附加到普通 `.restart`，N3 的强制身份字段独立于共享载荷。

- 清单区分纯角、径向表、整对三种依赖键。角记录绑定 Final 规则身份，整对记录另绑定矩阵截断，纯径向表按 B1 核对实际依赖。记录格式版本、源和目标映射依据、有效修正、覆盖、rank 布局、字节数、分片摘要和共同代次。每个可独立消费的区域有自己的索引与完备性证明。外部角文件引用另记其代次、摘要和区间。MCDHF 文件被覆盖时只撤销依赖它的覆盖，仍可读取自包含的 Breit、径向表或不变整对。缺少主载荷的补充索引本身不能提供数值。
- 同一 MPI scratch 沿用 Workflows 的 `ci-solver_standard_mpi.sh` 的 `.ci-solver.lock` 排他规则，争用即返回明确错误，禁止两个作业同时写该目录。缓存按键单写，写者持锁在同一文件系统写新代 `.part`，所有 rank 封存、校验后最后原子发布清单指针。读者固定已发布代次，不跟随写入切换。独立作业目录可并发只读同一已发布代次。清理需取得独占使用权，不能删除在读代次或他人暂存。中断留旧代有效，禁止部分发布。
- Workflows 在 `mkdisks` 清理和输出替换前检查保留范围。现有 CI 冷启动可删除 rank 下旧 restart 和日志，MCDHF 默认准备可清空其临时根。共享目录、CI 辅助索引和需要留存的源必须排除在清理范围外。源文件只读，普通清理不回收共享代次。
- 每个同位素采用独立结果目录，标识含目标核输入摘要和运行代次，保留有效核输入、WFN/CSF 身份、配置、`.cimix`、`.cisum`、根与日志。同目录顺序换核时，覆盖前先核验上一代归档成功，再修改同名输出。原脚本的失败回滚备份不能代替长期归档。并发任务另需独立 scratch 和输出目录。

### B4. 完整性校验和 I/O 成本（R10）

1. 启动时只读可信发布清单、签名、基组、布局、代次、目录及长度，核对清单与分片的绑定。Workflows 的检查点元数据只能快速淘汰不匹配文件，不能证明载荷无损。A3 生成主分片时同步建立按窗校验记录，与可选顺序索引解耦。定位用清单内有序分片摘要的集合摘要，不能每次启动为寻找索引重扫所有主分片。
2. 实际消费时对同一已打开文件的窗口或行段边读边校验摘要、边界、排序和有限性，包括用于认定已筛零的覆盖表及例外。校验完成再提交该单元。缺少可信分段摘要时可对已绑定整文件摘要的来源做完整校验并单列成本。连可信整文件摘要也没有时，不得以当前文件自算摘要自证旧载荷完整。按 C3 降级，不能静默认定命中。
3. 冷启动独立审计和迁移验收读取全量数据，报告额外扫描次数、逻辑与物理流量。注入长度不变的有限值位翻转、错配索引和读取中换代。消费后发现错误时所有 rank 停止发布，暂存矩阵、共享清单和目标结果均不得标成成功，既有完整代不受影响。

## C. 固定 mpi_tmp 中的 MCDHF 角系数

### C1. 自动发现和一致性

核对基线为 RelAtom `137aa1c` 与 Workflows `ce52fa3`。标准生成器 `generate_scripts.py` 的 `resolve_scratch` 在同一服务器基础路径 P 下对 MCDHF 使用 `P/mpi_tmp`，对 CI 使用 P。显式 `calculation.mpi_tmp` 则直接使用指定根。CI 仅凭最终 TOML 中的目录名无法区分这两种来源。

1. 优先由生成器将同一计算链解析出的角源根显式传给 CI，CI 自身的 `mpi_tmp` 和已有重启路径保持不变。无此元数据的现有作业仅在 R 和 `R/mpi_tmp` 这两个根只读探测 `mpi_RRR.spin-angular`。按[启动目录](../../src/lib/mpi/mpi_work_paths.f90#L10)解析相对路径，规范化并去重。不递归查找，不按时间、核名或 CI 状态名猜测来源。显式来源只能在所选根内匹配。
2. 每个候选根独立核对[整套分片](../../src/lib/mpi/mpi_angular_shards.f90#L19)的格式、完整性、共同代次、布局、摘要或 D 的映射、轨道表、筛选、通道、分区和覆盖。先以无副作用的探测取得集体结论，避免现有强制打开接口在尝试下一候选前终止。缺片、混代、损坏或身份不符排除该整套，不能跨根拼接。两套均合格且内容不同则报告歧义，要求明确来源，不能任选其一。
3. 没有合格来源时报告原因，使用独立 CI 缓存或常规生成。命中时固定只读文件和代次，禁止改写、移动或清理，消费中发现代次变化或校验失败须中止发布。记录每个候选的解析路径、集体结论与命中范围。原生串行文件和 MPI 分片不混读。

### C2. 不改变 CI 加法顺序的直接导入

选择独立、可选的 CI 顺序索引，保留 Final 冷算为唯一算术基准。**先合并原始记录，再做一次数值收缩**。按标签分组先累加后补项不能保证逐位一致，即使没有开启 SMS 也必须恢复跨通道顺序。

| 来源及风险 | 处理规则 |
| --- | --- |
| [MCDHF 省略项](../../src/apps/spin-angular/common/angular_pairs.f90#L24) | 直接读可用非对角 T 和 V。对角占据、直接单极、缺少的闭壳项按 CI 原规则独立生成或从兼容缓存读取。Breit 按 B2 处理 |
| [旧阈值](../../src/lib/relatom_base/angular_screening.f90#L11)与内部规则变化 | 旧文件可能漏留、误留或含有发生位差的权重。N14 与 Final 的 53 CSF 角文件等长且条数相同，仍有 3 个 V 不同。仅用能证明与 Final 等价的单元。不得只改文件头、只补某个数量级或原样继承旧 LBL 前缀 |
| [标签规范化](../../src/apps/spin-angular/common/angular_emission.f90#L22)与分窗分组 | 保留重复项及原始次序。SMS 保留有序的四轨道标签或可逆方向编码。[Vinti 对第二轨道求导](../../src/lib/core/vinti_radial_integral.f90#L33)，[查表键有方向](../../src/apps/ci-solver/common/calculate_vinti_integral.f90#L34)。在 [Slater 索引重排](../../src/apps/ci-solver/common/lookup_slater_integral.f90#L19)前取出原始标签，不靠交换轨道和改符号恢复 |
| 受限相互作用 | 只承认已证明覆盖的区域。不得把 zero-first 或 prerun 跳过的部分当成零，目标由独立冷算规则决定 |

**索引生成。** 普通 MCDHF 作业默认不写 CI 附加字段。需要后续严格导入时，可由同链工作流在生成角文件时启用同代独立索引，文件名为主分片名加 `.ci-order`，写入 `K/order/<主分片集摘要>/<代次>/`，按 B3 的锁和发布协议管理。生成和导入须共用同一 K，缺索引不影响普通 MCDHF。主载荷中 T/V 只存一次。索引以窗和稀疏位置为单位，将排序后记录映回生成序号和方向。以同标签出现序号区分重复项。采用独立、有限缓冲或分窗外存合并，不扩大默认输入及排序记录。计入额外暂存、回读、CPU 和内存预算。MCDHF 不打开或扫描索引。仅在主分片完整封存后发布对应索引，索引失败不能损坏主分片。

**读入与补齐。** 在独立验收时将原始发射序号与 Final 冷算逐对核对，生产消费依靠已验证的映射与覆盖证明，不为核对而再次冷算。不能假设 spin-angular 的序号天然等于 CI 序号。以目标有向 CSF 对和 CI 发射位置（含被省略项的插入位置）恢复贡献流。在进入加法循环前核对计数、顺序、方向、类型、相位及覆盖，无缺口和重复才交给同一收缩内核。完整命中跳过对应角内核。没有索引的旧作业仍自动探测，满足 C3 全部等价条件的单转移 T 必须直读。只对无法证明的最小独立单元重生成，必要时以整对某一算符为单元，计明原因和真实重算次数。禁止先完整重算再丢弃重合项并记为命中。

### C3. 能力分级与可恢复率（R4、R8）

| 主分片与索引 | 可直接使用的范围 |
| --- | --- |
| 历史 `1e-10`、仅声明出口 `1e-12` 或内部规则未经核验 | 不作 Final 整窗来源。兼容读取器只可导入有独立证据证明筛选、值、方向及次序都等价的单元。仅凭轨道方向可推断或文件可打开不能证明数值等价 |
| Final，无索引或索引不完整 | 对覆盖充分、方向和次序唯一的单元直接读取，例如可恢复的单转移 T。无法唯一恢复的区域按算符标记缺口。没有辅助索引不得导致整套分片直接弃用 |
| Final，索引完整且同代 | 对覆盖的条目恢复 CI 原序。完整只指对应的主载荷，仍须补齐未输出的对角、直接单极、闭壳和 Breit 等项 |

**Slater 查表也要保留方向。** [角文件](../../src/apps/spin-angular/common/angular_emission.f90#L27)对两个密度对按完整标签排序，[CI 查表](../../src/apps/ci-solver/common/lookup_slater_integral.f90#L30)在对内规范化后仅当首指标严格较大时交换两对。例如四元组 `(1,1,4,3)` 与 `(1,1,3,4)` 可共用角标签，却可落入[不同的 Slater 表项](../../src/apps/ci-solver/common/tabulate_slater_integrals.f90#L48)。[Hartree Y](../../src/lib/core/slater_radial_integral.f90#L28)先取第二密度对，数学对称不足以证明离散结果逐位相同。即使 SMS 关闭，也须恢复 Final 的查表键或证明等价。用满足选择规则的同首指标、两对交换、同壳和跨壳样本比较查表键、径向值及逐项累加位型。

A1 以独立 Final 原始发射流作参照，按文件能力、块和通道统计可证明直接恢复的目标贡献数与所需贡献数之比。分列 T、V、SMS 所用秩 1 V 和 Breit。SMS 是 V 的子集，不重复计入总量。无需求记为不适用。A3 关闭整对复用，单测无索引和有索引两条路径的实际读取、额外生成、跳过调用和耗时。覆盖已证实的项必须直读。若普通文件只能恢复少量项，应报告实际限制，不能用带索引成绩代替。

### C4. LBL 索引继承（R7）

[父层前缀](../../src/apps/spin-angular/mpi/angular_mpi_block.f90#L37)不会重新经过发射器。每个子代按块、窗和算符记录已验证覆盖、缺口、轨道映射与父代身份，禁止从索引文件存在推断全覆盖。

1. [完整复制窗](../../src/apps/spin-angular/common/angular_prefix_reader.f90#L176)同步继承已验证的次序和方向，映回子层轨道编号并绑定新代。若父文件将被替换，发布前将必需索引复制到子代，不能留下悬空引用。
2. [合并尾窗](../../src/apps/spin-angular/common/angular_prefix_reader.f90#L238)须将父记录的身份和新记录一起稳定重排，重新定位贡献和重复项。仅复制旧偏移无效。串行[块内命中](../../src/apps/spin-angular/serial/angular_pair_cache.f90#L224)也须以恢复后的轨道和次序建立索引。
3. 父层无索引、仅部分覆盖或索引校验失败时，缺口传递到子代，仍为新增列建立索引。测试首层开启、中途首次开启、完整窗、尾窗拼接和连续多代替换。以同规则子层全算为参照，分别核对主载荷、可恢复区域及实际重算数。

## D. 单 J 变基组的共同前缀与行映射

用户给定的主路径为单 J、目标前 m 行恰为交集。源中交集可离散，目标前缀可以重排。按宇称分别验证块，不跨宇称。相同基组换核仍可多块。在 Workflows `ce52fa3` 中，`sampling_csfs.py` 和 `cross_j_union.py` 的单块选择会按全池行号排序（见 `csf_datasets.py` 的 `ordered_indices` 与 `write_selection`）。`final_sampling.py` 对局部并集排序后映射至全池。这些操作不保证共同前缀，也不排除前缀恰好成立。跨 J 合并后的多 J 整体不纳入新单 J 路径。

1. **共用一份映射。** 沿用[已验证身份匹配](../../scripts/prepare_rci_matrix.py#L223)，对齐有序轨道、占据、seniority、子壳层和累计耦合、相位、J 和宇称。以 1 起算的 `target_to_source(i)` 记录源行，0 表示新增。核对摘要、单射、完整交集和上下界。显式区分全池 0 起索引，不得把全池首行当作缺失。重复身份或映射存疑的区域回到目标生成。映射本身用 int32 时占 `4n` B，需检查行号上界，另计反向表、排序与跨 rank 缓冲。
2. **前缀优先。** 前 m 行均命中且尾部均未命中时直接分前缀与新增区。只有同序、同布局、窗口兼容才整窗复制。若工作流提供离散交集，复用同一张行表判定两端均命中，无需重排目标描述符或建立全对表。例如全池编号 `[0,5,10,15]` 到 `[0,3,10,15,20]` 对应行表 `[1,0,3,4,0]`。不因非前缀放弃已验证的保序对。
3. **逐对检查方向。** 对目标下三角 `i > j`，两端命中且源行号也满足 `map(i) > map(j)` 才能继续检查原序复用资格。逆序对在新严格路径中按目标 bra/ket 重算，包括通过现有共同子矩阵导入的候选。不得仅凭厄米性转置矩阵值，或直接沿用源稀疏缺列。按 D1 在准备端排除翻转，读取端校验方向并同步推进游标。对角按本行身份及闭壳规则另验。已有[容差测试](../../test/test_rci_matrix_reuse.py#L120)不证明逐位等价。
4. **计数与失效。** 完整下三角有 `m(m+1)/2` 个共同候选对，涉及新增行的有 `m(n-m)+(n-m)(n-m+1)/2` 对。源 `[A,B,C,D,E]` 到目标 `[D,B,E,F]` 映射 `[4,2,5,0]`，6 个共同候选中 1 对翻转，另有 4 个新增对。扣除翻转、缺项及物理限制后才统计实际复用。只在相同物理头下用旧共同子矩阵。换核按 B，换 WFN 仅用兼容角项。重新核对[满壳层分类](../../src/apps/ci-solver/mpi/ci_assembly.f90#L79)，变化时拒用旧块总矩阵及相关 Breit 分解。保留[首对角例外](../../src/apps/ci-solver/common/rci_matrix_reuse.f90#L261)。按目标分配传送记录，所有目标根仍在完整目标空间求解。

### D1. 源身份、映射与稀疏游标（R2、R9）

**来源证据。** 先独立校验 Final 数值身份和来源覆盖。行身份、方向和数值规则须分别成立，旧规则的缺列不得继承为目标零。[ANG-CSFS 头](../../src/lib/core/angular_sparse_storage.f90#L35)只有基组摘要、维数等元数据，不能反推出源 CSF 身份。相同摘要可用恒等映射。跨基组须保留并绑定源描述符、头与摘要，或具有等价验证能力的全池绑定和逐行身份清单。记录源代次、块号、目标摘要、映射方法和映射摘要。若仅剩分片且无可靠映射，拒用该跨基组来源。

- [固定轨道准备器](../../scripts/prepare_rci_matrix.py#L226)要求两侧有序 core、peel 和电子数相同，适用于固定全池内选择。新增轨道时不得放宽其物理头检查。纯角项另按 [LBL 轨道映射](../../src/apps/spin-angular/mpi/angular_parent_input.f90#L61)证明补空壳、耦合、相位、轨道顺序和块身份兼容，重编码标签。证据不足的范围重算。
- N3 准备器曾把行列转回目标下三角。A5 [剔除翻转](../../scripts/prepare_rci_matrix.py#L349)，[写出有向映射](../../scripts/prepare_rci_matrix.py#L396)。新版包必须在转置前保留源块及源行，写入有向行表和覆盖例外，并把它们纳入完整性校验。首版在准备端剔除翻转条目。即使源中没有存储相应列，仍由映射判为翻转待算。不能把删除后的空位当成已筛零。
- **四种状态。** 对每个目标位置区分有值可读、完整覆盖且已筛除、方向翻转或不兼容、未覆盖或新增。后两者交给下一合格来源或目标重算。状态从行表、已证区间和例外流推得，不分配全对状态表。每个来源独立核验方向。
- [现行读取器](../../src/apps/ci-solver/common/rci_matrix_reuse.f90)预检整行并消耗已证前缀，随后按方向检查剩余列。按目标列单调合并，已被其他来源接管或明确拒用的存储项也必须消费一次，检查行末恰好耗尽。遇到未解释的滞后列、重复列或残余记录，丢弃该行临时结果并回退，不能提交部分行或重复计入能移。若包不能表达这些例外，整行退出该来源。

回归采用目标到源映射 `[1,4,2,3]`，目标第 4 行含列 1、2、3、4，只有第 2 列翻转，分别构造源中有值和缺列两例。第 3 列和末列对角均须正常消费。另测对角重算、首对角 Breit、开启自能与多来源重叠，逐项验证列、值、游标及位移。

### D2. 完整覆盖区跳过候选枚举（A6）

[串行和 MPI 共用的内层循环](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90#L306)已为有证明的前缀和不变整对增加稀疏遍历。A5 先验证逐对基准。A6 将可证完整的保序前缀按行合并已存条目、重装配例外与未覆盖区间，只对新增区和缺口走常规枚举。例外必须在源矩阵截断前取得。没有完整证明的离散或重排区域仍走 A5，不能为证明覆盖而先扫描整个共同三角再宣称已跳过。

分别记录逐对访问数、直接跳过的区间长度、合并条目数、例外数和耗时。完整前缀的工作量目标随行数、存储项数和例外数增长，新增区域另计。验收空例外、全例外、超长行和多来源重叠，要求 A5、A6 与独立 Final 冷算的规范矩阵逐位相同。

## E. 实施顺序与验收

<a id="follow-up"></a>
### 首版验收后的实施顺序

以 RelAtom `0985662` 和 Workflows `772bff8` 为起点。保留下方 N0–A7 和[两轮验收](../reviews/evidence-0166-plan-0038-ni-reuse.md)的历史记录。已按下列优先级连续改造，统一交付手动验收包。下表列出验收要求，[本轮记录](#follow-up-results)区分实测结果与待补项。

| 顺序 | 工作内容 | 统一验收要求 |
| --- | --- | --- |
| 1 径向表 | 拆分 Slater、Breit、动能和 Vinti 的依赖，区分首轮写入、命中、重算与真实新增。保留主动关闭共享的基线 | 同核、换核、换基组、改频率及改单个 P/Q 位。交错比较 radial、pairs、all 和独立冷算，报告预制、校验、回放、首次增量和严格回本次数 |
| 2 发布与预算 | MPI 全体先封存再更新可见代次，保护在读代和旧代，限制暂存及内存。记录实际分配和设备 I/O | 验证部分缺失、同键并发、预算不足、写入中断、跨目录清理隔离和同目录结果留存。资源不足时保留独立计算能力 |
| 3 稀疏读取 | 在解码角项前决定整行和整对覆盖，跳过已覆盖区，按需验证数据，限制超长行和窗口的工作空间 | 报告跳过与实读字节、读取范围、解码量和生成调用。对照重复标签、直接单极、SMS 方向和首对角例外。无证据的 V 仍走直接生成 |
| 4 映射与继承 | 扩展单 J 映射及轨道重编码，减少重排行回扫。完善多代 .ci-order 继承、缺口和异常游标回退 | 原序、逆序、部分重叠、父层无索引、中途启用、跨代替换、完整和合并尾窗。没有有效绑定的单元不得命中 |
| 5 手动验收 | 保留两套 Ni I、N3 和首版对照，增加可接入服务器已有数据的验收入口 | 统一检查逐位结果、性质、运行成本与故障恢复。真实服务器运行和提交作业由用户操作。没有收益证据前不默认写全量角流 |


#### 本轮改动和判定方法

1. **径向身份与计量。** 首版小样本中 radial 回放常有优势，仍缺首次构建成本和大样本证据。[CI 存储](../../rust/src/ci_store.rs)按积分类型分别绑定有序 `(n, κ)`、Z、网格、实际 P/Q、尾点、能量及原点参数、光速、精度、布局和构建。频率只进入 Breit 1–6。Slater 和 Breit 1–2 由 rank 0 写一份完整表，目标在集体确认后安装。Breit 3–6、动能和 Vinti 保持本地有序键，记录恢复和新增数量，读写模式下有增长才更新。核势、VP 和质量因子仍在目标侧处理。不同进程数的径向表保持隔离。
2. **整批发布。** [共享目录](../../rust/src/ci_store/catalog.rs)在 `K/{pairs,angular,tables,order}` 下分代封存。每 rank 生成凭据，应用层同步后由 rank 0 核对全部凭据，在提交锁下合并最新目录，原子替换带摘要的 `CURRENT`。读者持有共享租约并固定快照。出现未提交、缺片、代次不一致或预算不足时放弃相应可选来源，消费后检测到变化则中止结果发布。相邻的 `.ci-proof` 仍绑定原生主分片。没有新目录的首版共享对象不会自动升级，原始输入和 N3 重启格式不变。
3. **资源边界。** [文件层](../../rust/src/ci_store/files.rs)锁内计入活跃、旧代、暂存载荷的分配量，查询可用空间并预分配。预算分摊到 rank、类别及表，可能提前放弃写入。小目录、锁、凭据、原生结果和 `.ci-proof` 在可选载荷预算之外，生产使用要给它们留空间。只在用户选择 `--prune` 且能独占租约时，[维护工具](../../scripts/ci_cache_maintenance.py)才可清理未引用的代次与暂存文件。Plan 0024 的 `growth_room` 按 rank 计入共享压力，取可增长量的 1/8 且最多 256 MiB 作为局部缓冲估算依据，限制窗口、页表、列目录、原始行和按需表。该值不等于程序 RSS 上限。Linux [阶段计量](../../rust/src/ci_store/metrics.rs)按 rank 输出墙钟、进程 CPU、峰值 RSS、逻辑和设备 I/O、校验和跳过字节、读取区间、解码量及最近的空间观测。跳过字节按逻辑贡献计，缓存页可覆盖多个范围。
4. **稀疏读取。** [行装配](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90)先判定前缀和整对例外。[角源](../../rust/src/ci_store/angular.rs)按窗口偏移定位，按位置读取权重，超长窗按目标列分段，单列超限则重算。原始角缓存按 `(ket, 通道)` 分组。`CI-INV02` 采用 256 KiB 页校验，主分片仍为 1 MiB。方向索引新增有序列目录，支持父代映射及缺口；已验证覆盖才可继承。无索引时，除单转移 T 外，只接受单一 V、两条相同转移、占据差为 ±2 的非对角整对，按[原发射规则](../../src/lib/spin_angular/two_electron_pair_transfer.f90#L164)恢复 `(a,a,c,c)`，独立计入 `CI singleton V`。重复标签、多项及不明方向交给目标角内核。整对与径向对象仍先做全摘要校验。
5. **单 J 交集。** 原 `CI-MAP01` 保留。有序扩充用[独立准备器](../../scripts/prepare_ci_angular_map.py)生成 `CI-MAP02`，校验描述符、完整行交集、相同 core 和保序嵌入，绑定源 rank 数与两侧摘要。`angular_map` 指向输出目录，与 `reuse_matrix` 互斥。按源 rank 定位，T、V 和直接单极标签统一重编码。双侧轨道表一致、布局相同且物理键及满壳掩码吻合时，才允许[有向不变对](../../rust/src/ci_store/pairs.rs)跨基组复用。新增轨道、翻转、首对角 Breit 和物理例外不继承源总矩阵。行游标越界或残留时撤销部分结果，恢复项数和复用统计，重新装配该行。固定轨道矩阵包的头检查没有放宽。
6. **验收交付。** [统一入口和结果说明](../../test/plan0038/PACKAGE.md)提供 `--full`，由用户在单节点启动。[手动驱动](../../test/plan0038/run_package.py)与[主回归](../../test/plan0038/accept_reuse.py)保留首版两套 Ni I、SCF 和下游性质链。`--extended` 增加频率、P/Q 位扰动、锁冲突、残留暂存、缺片、预算、目录损坏和回放。`--contracts` 含[跨基组对照](../../test/test_rci_matrix_reuse.py)和[多代方向索引](../../test/windowed_lbl.py)。`--davidson memory` 和 `--davidson disk` 仅在临时测试副本把直接解界限和初始阶数改为 40，磁盘副本再把存储界限降到 1。各自对照同分支两次独立冷算、写入和回放，正式求解器默认参数不变。Workflows 对照由 `--workflows-root` 指向用户自己的检出。外部大例通过 `--input` 接入。没有提供外部数据时仅报告包内算例。

首写、回放和冷算按轮换序，各策略各轮独立建库。`stages.json` 留存逐 rank 明细，`trials.json` 记录每次资源、工作量和计时，`timing.json` 列出中位数、范围、首次增量 Δ、每个目标节省 S 及严格回本总核数。S > 0 时最小总数为 `max(2, floor(Δ/S)+2)`，其余不宣称持续收益。耗时含启动，未强制清空 OS 页缓存。只计 CI 自建共享对象的回本，不把上游索引成本并入该结果。验收必须同时检查逐位结果、实际命中及计量完整性。未覆盖的真实中断、生产并发压力、文件系统配额和大规模内存峰值继续列为待测。

<a id="follow-up-results"></a>
#### 2027-01-02 第二版首次回传验收

**部分通过，保留失败记录。** [证据 0167](../reviews/evidence-0167-plan-0038-followup.md)列出包摘要、运行目录、逐项计数和资源开销。主回归 `20270102-162937-1415985` 的 8 个单元都在 [faults](../../test/plan0038/accept_reuse.py#L572) 中断。损坏目录和 CI 输出使用相同的 `bad-catalog` 名称，创建输出目录时触发 `FileExistsError`。求解器没有读取这个损坏副本。`main=1`，内存、磁盘 Davidson 的退出码均为 0。首版成绩独立保留。

| 本轮核对 | 验收结论 |
| --- | --- |
| 主回归和 N3 | 离线复核主回归已完成的 204 份报告，含 8 组对 N3 和 32 组换核。8 条 SCF 链复现初猜、最终 WFN、MIX 和 `both` 停止。46 组可比性质文件逐字节一致 |
| 附加夹具和 Davidson | CTest 20/20，含轨道扩充、重排、跨布局导入、多代 LBL 顺序索引及缺口。53 CSF 内存和磁盘各自串行、双 rank 共 4/4，增加 12 份同分支报告 |
| 数值身份 | 合计 216 份，4,722,456 个下三角项、624 个求解位移、1,488 个根能量和 225,744 个混合分量，增删项与改值均为零，最大差 0 ULP。残差按分支另列，未据此推断物理精度 |
| 共享与回退 | 192 个活跃对象摘要核对通过。锁冲突、写入重试、租约、清理隔离、缺片和小预算已覆盖。1042 CSF 无索引恢复 99 个单项 V，组合回放跳过 101,364 对，较仅用角流少解码 36.9% |
| 首次中断时待补 | 损坏目录拒用、频率变化、P/Q 扰动及各策略交错计时的后续结果见[补跑](#resume-165737) |

同核 CI 进程墙钟，单位 ms。各单元冷算取两次中位数，首写与各回放只有单次样本，随后对固定与优化 WFN 求均值。`save` 是首次写入全部 CI 对象，`all` 为已有组合库的回放。

| CSF / 布局 | 冷算 | save | radial | all |
| --- | ---: | ---: | ---: | ---: |
| 53 串行 | 1,125.37 | 1,190.52 | 90.52 | 36.59 |
| 53 双 rank | 2,359.53 | 2,427.05 | 1,830.33 | 1,792.38 |
| 1042 串行 | 1,572.50 | 1,742.11 | 373.20 | 133.86 |
| 1042 双 rank | 2,617.85 | 2,713.04 | 1,993.33 | 1,874.46 |

径向命中消除了绝大部分预制成本，组合回放进一步降低装配时间。1042 串行 `all` 比 `radial` 少用约 239 ms，同时多读约 60.8 MiB 逻辑数据。双 rank 的 `all` 有约 95%–98% 墙钟在分阶段计量区间外。8 个单元单次 `save + all` 均快于两次冷算，缺少独立分策略首写和三轮交错样本，暂不冻结回本次数。

<a id="resume-165737"></a>
#### 2027-01-02 首次补跑验收

`resume-20270102-165737-1452541` 的脚本结果为 **6 PASS、2 FAIL**。保留原始记录。[证据 0167 补跑明细](../reviews/evidence-0167-plan-0038-followup.md#resume-165737)给出输入与有效轨道的逐字节核对、分策略首写增量、回放耗时和严格回本计算。

- **数值一致性。** 新增 176 份报告，含 32 份失效控制和 144 份计时对照。与第二版首次运行合计 392 份，9,841,032 个下三角项、1,248 个求解位移、2,816 个根能量和 457,408 个原始混合分量的最大差均为 0 ULP。未重复计入首版、SCF 和性质结果。
- **缓存身份。** 8/8 损坏目录均被拒用。8/8 改频率后 Slater 命中、Breit 1–6 不恢复、动能与 Vinti 仍恢复。16 次单比特控制中，8 个 P 和 6 个 Q 确实改变有效轨道，均未命中旧表。另两次 `53/fixed`、`53/mpi` 的输入 1s Q 第 191 点改变 1 ULP，原核与扰动冷算的实际 P/Q、网格和规范 restart 相同。命中符合缓存依赖，脚本只检查原始 WFN 改动而误报。这两次不能充当有效 Q 改变的失效正例。
- **交错回本。** 6 组各 3 轮独立建库，目标 D 同时改变质量和半密度半径。按每轮计入 A 建库和 D 回放，all 相对两次冷算 18/18 净省，相对 radial 17/18 净省。按各阶段三次中位数估算，radial 与 all 均在第 2 个核回本。pairs 在 53 优化轨道两组均未获得持续收益，1042 的估计为 2–3 个核。
- **资源限制。** 1042 串行 all 相对目标冷算节时 91.6%–91.9%，双 rank 节时 28.4%–28.8%。串行每个独立缓存目录约 61.21 MiB，radial 约 0.98 MiB。144 次计量区间设备读取计数均为零。保持默认不写，评估时按存储预算选择两条路径。

**此次中断后。** 53 固定轨道串行与双 rank 的有效 Q 变化和三轮交错计时已由[专项补跑](#finish-53)完成。

<a id="finish-53"></a>
#### 2027-01-02 固定轨道 53 CSF 专项与八组验收结论

`finish-53-20270102-171004-1458470` 串行、双 rank 的 Q 探针和 benchmark **4/4 通过**。新增 50 份报告均逐位一致，含 48 次独立计时和两次 Q 对照。第二版累计 442 份报告，9,895,682 个下三角项、1,298 个实际求解位移、3,066 个根能量、470,658 个混合分量的最大差均为 0 ULP。SCF、性质、Davidson 与 CTest 的次数沿用首次记录。

- **有效 Q 失效。** 1s 第 192 点的 1 ULP 改动在串行和 MPI 两片中均保留到[重启头](../../src/apps/ci-solver/common/rci_restart_records.f90#L136)。旧径向表全部拒用，重算与同输入独立冷算一致。合计 8 个 P 和 8 个 Q 有效改动均触发失效。第 191 点的两次有效轨道未变对照单列保留。
- **性能。** [八组完整数据](../reviews/evidence-0167-plan-0038-followup.md#finish-53)共 192 次计时。all 在 24/24 轮目标 D 回放中快于 radial。计入 A 的首次写入后，all 在 24/24 轮快于两次冷算，19/24 轮快于 radial。1042 的 12 轮均由 all 领先。53 固定轨道只换一次核时，按首写和回放中位数之和，radial 比 all 串行少用 13.87 ms、双 rank 少用 14.40 ms。
- **边界。** 两套 Ni I 的预定对照由三次运行共同完成。第二版原驱动的目录重名和原始 WFN 判据见 [A8](#a8-a10-implementation)，单次完整执行待验。保留 Workflows 归档、按需表实际增长、冷盘、大例及真实并发压力的待验状态。默认不写共享缓存。

<a id="radial-handoff"></a>
### A9 后续依赖 · 私有径向缓存的预算与复用边界

**待实施，保留 A9 既有策略。** 按 [0024 §9.1](plan-0024-adaptive-memory-management.md#radial-memory)的 M1–M6 顺序推进。0038 负责跨作业数据的有效性与自身工作区承诺，0024 负责同域余量和授权，0043 负责[进程内幂列及 Bessel 容量](plan-0043-radial-kernels-and-reciprocals.md#radial-ci)。本节不改变 A8–A12 的历史验收或现行内存、磁盘上限。

| 边界 | 0038 提供或保留的状态 | 0024 / 0043 的动作与验收 |
| --- | --- | --- |
| M1 启动观测 | 记录 [shared_limits](../../src/apps/ci-solver/common/ci_shared.f90#L28-L60) 的输入、最大块预留、A9 上限、当前存活、峰值、拒绝和释放。包含共享关闭、未启动及无命中情形 | 区分已计入快照的驻留、仍需兑现的承诺及未分配的可撤销上限。不能把 `growth_room` 的返回值重复发放，不能把整个 A9 上限机械认作已占用。不开新缓存 |
| M2 查找与安装后 | 在 `find_tables`、`install_tables` 完成并全员确认后，交付 Slater、Breit 1、Breit 2 各自的最终命中、拒绝原因、已装入表的所有者和实际字节、已释放校验缓冲，以及目录、映射、页、位置窗、行与写入缓冲仍存活或待兑现的部分 | 已装入的表由求解器持续持有，不能再计作待建表。缺失的结果表列为必需新增。预表阶段可能继续增长的 A9 工作区必须先预留或限制增长，已经归还的额度才能重授。未知或无法对账时不新增可选授权 |
| M3–M4 缺表计算 | 仅交付已验证数据，角源、整对流、共同子矩阵命中均不能充当 Breit 径向表命中 | 两组全命中时不建临时幂表和扩展核，单组命中只为缺失组申请。两组缺失按实际工作集申请，任何 rank 失败共同回退。进入收缩后核对临时区归还，再由 A9 依原规则复查压力，不释放仍被消费的结果表 |
| M5–M6 联合复核 | MCDHF 使用自己的组表和索引预算，不能从 A9 取得额度。保留原缓存身份、发布校验及挂载点空间检查 | M5 独立对账，M6 用最终配置复核本节全部路径。内存紧张时可放弃可选发布，不能让磁盘可用字节、旧代空间或 `.reserve` 记录成为 RAM 授权 |

**交接验收。** 同一构建与布局对照独立冷算，覆盖关闭、冷缺失、分别只命中一组、两组全命中、失效后回退及普通完整与部分恢复。分别核对各 rank 掩码、计费一次、放弃原因、发布状态及退出归还。未启动共享会话时不假设有命中，也不把未观测余量当无限。恢复时沿用当前允许的读取路径，不为测命中而强行打开共享会话。复核 `RCI-SER3`、`RCI-MPI3`、`.source`、修正回执和 `GRCISUB5/6` 的标志 7 同版恢复及标志 3 双向拒用或整包回退。比较矩阵结构、位型、闭壳位移、目标根、混合和性质。出现混代、位差、越权、死锁或错误发布时停止对应策略并回退，按 [N3](#n3-identity) 重新审查。若键含可执行文件摘要，先用待验构建自身发布再测同版热命中。

<a id="a8-a12"></a>
### A8–A12 · 第二版之后的实施与验收

基线 RelAtom `4820fec`、Workflows `ebd9b51`。第二版的 [442 份对照和 192 次计时](../reviews/evidence-0167-plan-0038-followup.md#finish-53)保留为历史证据。先连续实施 A8–A10，完成后交付第三版手动测试包。第三版验收后继续 A11，A12 另行实施。本轮不改变 Final 阈值、N3 身份、角发射顺序、求解器默认选路和共享默认只读策略。

| 阶段 | 代码与交付范围 | 必须留存的验收证据 |
| --- | --- | --- |
| A8 统一回归 | 分开损坏缓存与计算输出。按每片 restart 的有效轨道判定 P/Q 变化，保留输入变化但有效轨道不变的对照。在独立目录运行探针和计时，异常不遮蔽其他检查 | 新包一次 `--full`，两例 8 个单元、三轮交错、原有 20 项契约加 1 项写入器契约和两种 Davidson。逐组记录探针节点、实际轨道摘要、命中和逐位差，不能把未触发失效的探针算成失效通过 |
| A9 资源管理 | 接入 Plan 0024 的可增长空间，按生命周期共同约束映射、校验、页、窗口、行、按需表和写入缓冲。预留同设备原生输出、目录、凭据及临时文件，核算并发与旧代。可选写入让位于目标计算 | 正常、收紧与拒绝路径均对照独立冷算，报告各 rank 授权、在用、峰值、释放、磁盘余量与放弃原因。检查预算不足不更新可见代、主输出仍完成 |
| A10 校验和读取 | 主角文件随写入建立页凭据，覆盖随机回填与 LBL。整对、径向表使用分段校验，保留可信旧格式读入。大窗限制临时空间，按需读取目录和载荷 | 独立重算主分片摘要、检查回填页和末页，统计生成回读、消费页、跳过字节及解码量。注入目录、页内容和尾部损坏，验证回退或停止发布。对照数值、冷热 I/O、时间与内存 |
| A11 跨基组与多来源 | 完善单 J 离散交集、有向映射和稀疏遍历，减少重排与多来源重叠时的重复读取。逐项证明满壳、核、轨道、SMS 方向和首对角例外 | 对照逐对遍历和独立 Final，记录访问次数、命中、反序与重算数。覆盖同时换核、换基组及部分角来源 |
| A12 生产验收 | 联合验收大例、Workflows 留存、表增长、并发提交与读取中换代、磁盘耗尽和真实中断恢复 | 单节点按实际布局留存冷盘与热缓存、各挂载点峰值、跨 rank 传输、SCF 与下游性质、严格回本和原始失败记录。没有实测数据时保留未验收状态 |

<a id="a8-a10-implementation"></a>
#### A8–A10 第三版交付记录

**交付时已接入，用户回传结果见[第三版验收](#a8-a10-results)。** 采用 `4820fec` 的隔离源码与本轮文件，服务器直接链接本版静态库。统一构建已核对正式程序、诊断与契约目标以及两种 Davidson 测试副本。没有按阶段启动计算、故障注入或 CTest。上文 442 份对照、192 次计时及 20/20 契约成绩仅属于第二版。

**A8。** [手动驱动](../../test/plan0038/accept_reuse.py)把损坏副本放在 `truncated-catalog-cache`，`bad-catalog` 专供求解输出。核对各 rank 重启头中完整径向数据和 1s 两个有效分量的摘要。输入位变化但有效数据未变时要求恢复原表，继续试相邻点和其他尾数位。有效径向状态改变时旧表必须全部失效，且必须在指定分量观察到变化才完成探针。对每个候选都比较同输入的冷算与回放。独立检查组保存 `sections.jsonl` 和异常栈，后续计时及其他组继续执行。主回归最终汇总保留失败。

**A9。** [CI 启动](../../src/apps/ci-solver/common/ci_shared.f90)从 Plan 0024 每 rank 可增长量扣除最大块的装配工作量和共享描述符需求，溢出或未知时收紧授权。沿用剩余量的 1/8、上限 256 MiB，不改变原有 50% 留量和求解器授权。[进程内台账](../../rust/src/ci_store/resources.rs)在目录、映射、页、位置窗、原序记录、行、按需表恢复和输出缓冲增长前检查共同额度。每块装配前复核内存压力，装配后释放临时窗口及行，径向表读完释放校验缓冲，发布结束释放会话。`workspace.json` 记录 rank、授权、峰值、释放及拒绝。数值为预留的工作空间估计，不能代替 RSS 或节点总峰值。求解器自身必须持有的积分表仍由原程序管理。

[磁盘预算](../../rust/src/ci_store/disk.rs)在根目录分配锁下统计已分配空间、暂存、管理文件与可用空间。写入方在 `stage` 下维护有锁的 `.reserve`，同代各 rank 的全作业需求取最大，不同代相加。无锁残留不再占用未来预留，清理仅在独占租约下进行。每次预分配和发布凭据前复核。CI 以全下三角、行头、分片、MIX 及摘要余量估计同设备需求。角生成按总 CSF 数估计主文件和凭据余量。过于保守时可放弃可选写入。不同持久根、其他程序、配额及实际稀疏分布可能使估算偏离实测，预留不构成跨作业系统级保证。

**A10。** [二进制流](../../src/lib/core/binary_stream_output.f90)提供可选成功写入回调，仅角输出注册。[角凭据](../../rust/src/ci_store/proof.rs)按 1 MiB 页累计最终内容，保留最多八个未完成页。回填使旧摘要失效，无法证明覆盖的页在封存后补读。保留主文件和 `.ci-proof` 版式。CI 的 [Snapshot](../../rust/src/ci_store/files.rs) 统一为新增整对、径向、角项和方向索引写 `CI-INV02`，启动校验目录和首个有效页，消费时核对其余 256 KiB 页，兼容同身份 `CI-INV01` 的整文件摘要。首次页损坏按缺失处理，消费中检出损坏则中止发布。[窗口读取](../../rust/src/ci_store/angular.rs)按需扩展偏移目录，根据额度和贡献密度一次覆盖相邻列，密集段先缩到请求列，仍超限则直接生成。按位置及原文件偏移保序。过大窗口的不同切片仍可能重复读取位置数组。

[第三版操作说明](../../test/plan0038/PACKAGE.md)列出运行、输出与判据。新增独立主分片和缓存摘要核验、预算收紧与拒绝、强制分片读取、消费页损坏、旧版载荷结构兼容以及通用 `binary_stream_writer` 契约。第三版 `--full` 预期选择 21 项契约。按文件系统实测再决定是否改变默认策略。第三版交付时 A11 和 A12 尚未实施。

<a id="a8-a10-results"></a>
#### 2027-01-02 第三版统一验收

**两套 Ni I 的 A8–A10 回归一次通过。** `full-1798882987008085813.json` 的 main、memory、disk 均返回 0。主回归 8/8，每组 9 个扩展检查均通过。CTest 21/21，含二进制流写入器。内存及磁盘 Davidson 共 4/4。运行身份、输入控制和逐组数据见[证据 0168](../reviews/evidence-0168-plan-0038-a8-a10.md)。

| 阶段 | 本轮实测与判定 |
| --- | --- |
| A8 | 主回归 486 份、Davidson 12 份对照。11,188,442 个矩阵项、1,466 个求解位移、3,458 个根能量及 531,754 个混合分量均为 0 ULP。8 条 SCF 链与 N3 一致，46 组可比性质文件逐字节一致。损坏目录不再与输出重名。8 个 P 和 8 个 Q 有效变化均拒用旧表，53 固定轨道两组自动区分第 191 点未变化与第 192 点有效变化 |
| A9 | 866 条 rank 记录结束时缓存记账在用量归零，最大记账峰值 6.35 MiB。各组零额度、模拟磁盘预留不足时均未发布新代，16 MiB 上限下的径向写入与恢复成功，三种控制均复现冷算。未实际耗尽文件系统 |
| A10 | 24 份主分片独立摘要全部相符，生成凭据的载荷补读量为 0。8 组分页损坏均停止发布，原库重试和同身份旧格式夹具通过。4,096 项受限窗口未增加 V 重算。1042 串行记账峰值均值由 5.83 降至 4.30 MiB，装配由 272.31 增至 275.27 ms |

**计时取舍。** 8 组共 192 次计时。目标 D 单次回放 all 有 23/24 轮快于 radial。计入 A 首写后，all 与 radial 都在 24/24 轮快于两次冷算，all 在 22/24 轮领先 radial。1042 的 12 轮全部由 all 领先，但 53 双 rank 的两核耗时按阶段中位数相加只差 4–7 ms。第三版相对第二版的 all 回放墙钟变化率中位数为 −1.58%，逻辑读为 −2.38%，双 rank 内部计量总长反而增加约 7.7%–8.7%。保留原默认策略。

**未覆盖项。** 交错计时区间的设备读取计数均为零，未测冷盘收益。后续优先 A11，A12 另验大例与回填页淘汰补读、真实并发、配额耗尽、按需表增长、Workflows 归档和跨 rank 开销。本次没有运行这些生产验收项目。

<a id="a11-implementation"></a>
#### A11 第四版 · 单 J 离散交集与多来源

**版本与交付。** 基于 RelAtom `2b7cb13` 与 Workflows `ebd9b51`。交付时只做统一构建、静态与归档检查。用户回传见[第四版验收](#a11-results)。第三版的 498 份对照和 192 次计时单独留证。

1. **区间证明。** [共同矩阵读取器](../../src/apps/ci-solver/common/rci_matrix_reuse.f90)在已校验的目标到源行表上按块构造最大值树。子树包含缺行时标记为 0，其余存最大源行。仅当区间无缺行且最大源行不超过当前源 bra，才允许一次合并存储项与已筛零列。单射保证非对角严格保序。源端可离散，目标前缀也可重排。索引线性空间，单次查找对数时间，无全对状态表。授权不足保留已证前缀，其余逐列处理。
2. **有序合并。** [公共装配](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90)按目标列先消费有效共同矩阵，再使用不变整对，随后才请求角项。次级筛零跳跃止于本源方向边界、下条记录及主矩阵下一有效区。对角必须存在。首对角 Breit 不直接使用旧总矩阵。未解释的游标残余撤销该行并从直接路径重装配。`RELATOM_CI_TRAVERSAL=pairwise` 禁止区间跳过，`sparse` 运行优化路径，两者都保留方向检查和 Final 收缩次序。
3. **减少读取。** [行目录](../../rust/src/ci_store/pairs.rs)为单 J 整对和原始角项分别追加每个本地行及末哨兵的 64 位偏移，单片新增 `8 × (本地行数 + 1)` B，原始角项另记 32 B 满壳摘要。各自使用新依赖键，保留分页摘要与旧 N3 物理头边界。按源 rank 和行偏移读取，反向映射仅为公共行保存有序索引。[角源](../../rust/src/ci_store/angular.rs)与方向索引使用同一筛选条件。整行已覆盖或两份映射覆盖完全相同时跳过冗余读取，原始组只在需要时按目标列提取。保留每组原有方向和加法顺序。
4. **分源核验。** [共享层](../../rust/src/ci_store.rs)和 Workflows 允许 `reuse_matrix` 与 `angular_map` 分别指定不同源。总矩阵仍须通过同核物理头和修正核验。固定轨道下的整对独立核对物理键与满壳掩码。原始 T/V、Breit 按操作数键和通道覆盖使用，满壳不同或首对角角色改变即弃用该行的源 Breit。未覆盖或反序的列可由下一来源独立证明，最终缺口按目标重算。允许无原生分片时通过单 J 映射读取 CI 快照，显式指定文件时仍须核验。跨基组快照保持同布局和相同有序轨道表限制，扩轨仅适用于已验证的原生角导入。见[用户手册](../../manual/ci-solver.md#ci-directed-reuse)。
5. **手动验收。** [专项驱动](../../test/plan0038/accept_a11.py)从 53 CSF 输入构造不同单 J 子集。按独立行号与源稀疏列核对反序有值和缺列，覆盖 `[1,4,2,3]`、重排前缀、移动首行、同核重叠、同时换核和换基组、两套独立映射、无分片、无索引、目标缓存和异常映射。对照独立冷算、逐对遍历和稀疏遍历的矩阵、能移、根、向量和 MIX，换核另比下游性质。[跨基组契约](../../test/test_rci_matrix_reuse.py)补充满壳变化的快照保护。分别报告来源分区、反序、访问数、区间、解码量、资源与耗时，不以跳过次数替代真实节时。完整命令见[测试包说明](../../test/plan0038/PACKAGE.md)。

<a id="a11-results"></a>
#### 2027-01-02 A11 第四版统一验收

**单 J 数值与功能验收通过，性能按场景判定。** `full-1798887933719190512.json` 的 main、a11、memory、disk 退出码均为 0。主回归 8/8，A11 串行和双 rank 各 10/10 项，CTest 21/21，Davidson 4/4。详见[证据 0169](../reviews/evidence-0169-plan-0038-a11.md)。

- **数值。** 主回归和 Davidson 498 份，专项对独立冷算 62 份，逐对与稀疏互比 26 份，合计 586 份。11,272,130 个下三角项、1,554 个实际求解位移、3,898 个根能量及 553,314 个混合分量均为 0 ULP，列增删为零。主回归 46 组和专项 2 组可比性质文件逐字节相同。8 条 SCF 链复现 N3。
- **覆盖。** 48 行主源与 49 行目标有 44 个共同行。990 个共同候选扣除 80 个反序与首对角例外，实际复用矩阵 909 对，其中存储值 714 项。独立双来源分别提供矩阵 263 对、整对 152 对，目标装配 810 对。首行迁移触发两行 Breit 保护。反序有值和缺列均覆盖，无游标重试。
- **同核重叠。** 逐列访问 1,225 → 316，解码 21,823 → 1,023。三轮中位数下串行装配 21.97 → 14.97 ms，双 rank 13.04 → 9.07 ms，分别节时 31.85% 和 30.47%。缓存记账峰值下降 29.41% 和 42.62%，RSS 降幅均不足 1%。进程墙钟串行节省 11.11%，双 rank 增加 0.73%。
- **同时换核和换基组。** 旧总矩阵被拒用。目标核冷算相对原核改变 939 个矩阵值。203 个不变整对命中，1,022 对目标重装配。访问降至 1,162 次，解码仍为 150,831 项，两种布局装配中位数增加约 0.2%–0.3%。全部 26 个专项配对中，访问数均减少，装配 14 组更快，进程墙钟 12 组更快。只有同核重叠和同时换核换基组各重复三轮。
- **回归与后续。** 另有 192 次主回归计时，计入首写后 all 与 radial 均在 24/24 轮快于两次冷算，all 在 18/24 轮领先 radial。相对第三版，常规 all 回放墙钟的八组变化率中位数为 +3.41%，应在 A12 控制负载复测。保留默认只读和既有物理授权。生产规模、冷盘、真实并发、配额、按需表增长及 Workflows 归档均未由本次覆盖。

<a id="a12-package"></a>
#### A12 · 生产规模手动验收包（交付范围）

**基线与运行边界。** 冻结 A11 已验收的 RelAtom `d9d06bb`，复用其预编译 reader 与 V3 CLI。第五版新增[手动运行说明](../../test/plan0038/a12/README.md)、[输入制备](../../test/plan0038/a12/prepare_data.py)、[分项入口](../../test/plan0038/a12/run.py)、[启动与留存](../../test/plan0038/a12/driver.py)、[对照设计](../../test/plan0038/a12/campaigns.py)和[流式核验](../../test/plan0038/a12/audit.py)。不纳入其他计划正在进行的常数、径向或应用改造，不改生产求解器、Final、N3、缓存预算或默认策略。包内无预分片状态。单节点由用户在启动时决定 rank 和线程数，每个布局使用独立目录。默认只预检，显式选择 `production` 才启动主包。

| 任务 | 输入、控制与待验项目 |
| --- | --- |
| 多块换核 | Cd I 偶宇称 SrDT-SS3pf 的 Cd114 收敛轨道，Cd111 / Cd113 核分别独立冷算。AS2 四块 40,193 CSF 计量 all，AS3 四块 189,662 CSF 计量 radial 与 pairs。根数 2、2、2、1。Breit、VP、自能至 n=6、NMS、SMS，频率缩放 1e-6。AS3 all 另选 raw，避免隐式产生大份原始角文件。 |
| 有向稀疏遍历 | 取 AS3 的 J=3⁺ 块前 72,000 行，按从零起算的偶数行、奇数行排列。源与目标各 36,000 行，目标起点 3,600、32,400、3,600（末组倒序）。连续截取的低覆盖组改变了 Breit 满壳分类，故改为分散取行，并核实四组满壳一致。共同 32,400 / 3,600 / 32,400 行，逆序组 524,863,800 个共有非对角位置全部翻向。Cd111 同核叠加共同矩阵与整对，Cd113 仅传有向整对映射。对照独立冷算，交替 pairwise / sparse，区分整段跳过、缺口、首对角、翻向、映射读量和真实节时。 |
| SCF 与下游 | AS3 从相同的 Cd114 初猜分别生成普通及带 CI 顺序索引的角分片，核验补写后的证明、both、迭代次数及完整 WFN/MIX，再以本轮轨道做 Cd113 CI 角源导入对照。另以冻结轨道比较 Cd113 冷算与 radial 换核的超精细对角、非对角、同位素因子和线位移报告。线位移使用固定差值与同一能级表作回归探针，不据此判断物理精度。 |
| 大单块压力 | 独立入口 as6 只跑一次 Cd111，as6-reuse 才扩展至两核和 radial。全基组 2,117,069 行的第 4 块自偏移 1,292,726 起，824,343 行、75 轨道、339,771,102,996 个下三角位置，取 1 根。使用完整 AS6 收敛 WFN。[历史单块工作](../reviews/evidence-0138-cd-as6-j3-reuse.md)的约 362 GiB 角分片只作规模参考。48 rank 示例同盘保护的单次 Restart 上界约 3.71 TiB，实际占用、带宽与回放收益待测。 |
| 故障与留存 | [隔离的串行小例](../../test/plan0038/a12/transactions.py)用同轨道的 Ni I 6 行子集引入部分按需表，再扩至 53 行。检查恢复加新增、跨代读取、两个写者分别提交扩大表和整对、重新读取零新增。在切换 CURRENT 前[注入 ENOSPC 或暂停](../../test/plan0038/a12/faults.c)并仅终止指定测试子进程，核验旧代及重算。Workflows `4a4edb5` 的归档入口由服务器显式提供，检查 Cd111 → Cd113 → Cd111 三代清单和输出替换拒用。 |

**数值和成本口径。** 冷基线逐行检查下三角、布局、N3、有限值及运行标识。重放按 rank 比较仅排除本次 nonce 的完整分片摘要、每块 CI_SHIFT_BITS 及完整 CIMIX，另核查命中和全三角覆盖。计时排除事后摘要和比较，分开报告墙钟、装配 CPU、最慢 rank 装配、阶段外墙钟、读写字节、工作区、RSS 和按设备抽样的活动目录已分配空间。[通信探针](../../test/plan0038/a12/probe.c)只计五类集合调用的逻辑端点字节和耗时。节点共享窗口、物理链路和调度器整节点峰值另核。每轮按策略使用空根，先写 Cd111，再请求逐出本轮文件并重放 Cd113，随后重复读。逐出请求、实际设备读与热缓存分开判断。若首写增量为 Δ、每个目标节约 s 且 s > 0，则严格回本总次数为 `max(2, floor(Δ/s)+2)`，另列两任务净收益 `s−Δ`。跨节点或跨启动配对单列。

**交付前核验。** 对九套输入完成 V3 文件及头部互绑检查。AS3、AS6 轨道来源日志为第 22、34 轮 both；AS6 单块与完整基组对应的 298 列逐列相同。三组方向映射和 Ni 子集经 rcsfs 检查。GNU Fortran 16.2 Release 构建 7 个程序，预编译 reader 直接链接。旧 Ni 53、1042 和 A11 单 J 文件用于比对逐行及流式摘要、损坏拒用和角分片证明。旧 Ni 文件上执行了 Workflows 三代归档和篡改拒用。另以合成文件验证暂停点和 ENOSPC 注入，以双进程合成广播和归约检查 PMPI 捕获。

**交付时的验收边界。** 制包、构建、历史文件和合成探针检查均不替代生产计算。回传后按任务与布局分开验收，保留原始失败与缺项。以下记录覆盖本轮实际运行范围。

<a id="a12-results"></a>
#### A12 · 主包验收记录（2027-01-02）

**同输入数值与已运行功能通过，生产性能按路径判定。** [证据 0170](../reviews/evidence-0170-plan-0038-a12.md)记录运行身份、逐轮回本、稀疏对照、资源和异常。单节点 32 rank × 1 线程，RelAtom `d9d06bb`。服务器完成 transactions、pilot、ci、properties、sparse、scf 六组，76 个步骤无意外失败或中断。Workflows 服务器步骤缺少仓库参数，原状态保留 pending，另用本次 Cd 回传文件完成三代归档、清单核验和篡改拒用的离线补验。

- **数值。** 68 次 Cd CI 包括 12 份独立基线或来源和 56 份同输入对照。152 个块、248 个根次的设置、去运行标识的分片摘要、完整 CIMIX 和 CI_SHIFT_BITS 全部一致。32 份 CISUM 只在角系数或积分工作计数上有差异。两次 AS3 SCF 均 22 轮达到 both，WFN、MIX 和汇总逐字节一致。Cd113 冻结轨道下，冷算与 radial 热读的四份下游报告逐字节相同。另与历史冻结轨道比较，本轮优化的 11 条轨道有微差，J=2⁺ 块净多存 1 项，七根最大差 1 ULP。两套轨道各用自己的冷算基准。
- **稀疏遍历。** 12 组同来源配对合计少访问 26.32%，装配墙钟节约 0.107%，整次墙钟 209.354 → 209.466 s。90% 同核交集装配节约 3.64%，10% 换核反而多用 2.52%。逆序的 524,863,800 个共有非对角位置均正确拒绝继承。高覆盖同核的已有来源求解 21.207 → 9.538 → 9.463 s，分别为冷算、逐对、稀疏，另有 59.362 s 的映射和共同矩阵制备。应把来源复用和遍历优化分别计费。
- **换核回本。** AS3 `pairs` 每根 3.531 GiB，覆盖 98.36%，四组首次写入加一次换核均直接回本，净省 89.20–93.63 s。AS3 `radial` 每根 56.38 MiB，逐出后的两组净省 −6.52 / +1.49 s，热读 +1.61 / +4.51 s。AS2 `all` 每根 25.874 GiB，首写平均多用 58.05 s。按各轮节省额推算，连续热读需总计 11 次，次次逐出需 21 / 23 次。实际一写两读仍多用 49.09–49.48 s。两种基组不可横向推定同规模排名。
- **角源性能未达加速预期。** 同一新 WFN 的 AS3 直接 CI、普通角源、带索引角源分别为 128.15、160.44、360.89 s。带索引累计逻辑读 12,794 GiB，设备读约 78 MiB，装配校验量与逻辑读同步放大。优先定位重复取页和校验开销。单 rank CI RSS 最高 467.13 MiB，复用工作区最高 126.02 MiB，全部结账归零。活动目录抽样峰值 42.22 GiB。76 次 MPI 启动均观测到 32 个进程，同时保留 OSC UCX 组件报错，物理通信量和整节点内存峰值未核定。
- **事务与边界。** Ni 6 → 53 CSF 按需表增长、双写者提交、旧读者跨代、受控 ENOSPC、发布前 SIGKILL 及重算通过。保留未引用文件记录。尚待 AS3 all、AS6 单块冷算与重放、目标服务器 Workflows 归档、真实硬配额、回填页淘汰补读和同节点第三版与第四版对照。本次不改变默认只读策略、阈值、资源授权和数值身份。

#### 首版验收记录（历史）

**两例 Ni I 的两轮主回归通过。附加 CTest 经 LBL 补跑后合计 20/20 通过，详见[证据 0166](../reviews/evidence-0166-plan-0038-ni-reuse.md#lbl-retry)。** N0–N3、A1–A7 是交付顺序，A–D 是设计章节。每阶段单独保留变更、对照输入、测量、差异和未通过项。前置条件未满足时不以后一阶段的端到端结果替代。

| 阶段 | 交付与通过条件 |
| --- | --- |
| N0　独立验证工具与旧基线 | 已建立通用流式比较器并保留未经改动的 N0 输入输出。原版与诊断副本分开留证 |
| N1　职责分离 | 已分离角贡献、矩阵阈值与独立保护，保留有限输入的旧判断行为 |
| N2　Final 数值验收 | [N2.5](#n2-final-pending) 已接入并完成两例回归，见[验证结果](../reviews/evidence-0163-final-angular-integration.md)。继续隔离旧数据，保留高 J、强相消和敏感 Breit 通道的适用范围限制 |
| N3　数值身份迁移 | [已完成](#n3-identity)。新旧隔离、跨语言摘要、现有跨轮准备、缓存、工作流与普通续算回归见[证据 0164](../reviews/evidence-0164-final-numerical-identity.md)。冻结两套指定输入的独立冷算基线，其他模型需自行冷算 |
| A1　容量与成本 | [代码与离线证据](../reviews/evidence-0165-ci-capacity-audit.md)已就绪，两例计数与文件大小已核对。仍缺大规模峰值和分阶段 I/O 数据。暂不默认持久化 |
| A2　公共收缩内核 | [已接入直接路径](#a2-assembly)。两轮 16 组对 N3 同布局的直接冷算均逐位一致，质量开关、表重置、混合来源对角和普通续算夹具通过，见[证据 0166](../reviews/evidence-0166-plan-0038-ni-reuse.md)。 |
| A3　MCDHF 直接导入 | 先交付 B3/B4 中索引所需的发布、锁和校验。用 53 CSF 验证等长旧分片不能冒充 Final，直接导入时重建省略的直接单极项。测显式根、标准父子根、同一路径别名、冲突双根、无分片、旧规则、混代、缺片、被替换、有无独立索引、重复标签、SMS 方向及闭壳缺项。用调用计数证明命中项未重算。测默认及启用索引时的生成峰值、MCDHF 每轮读量和 LBL 同规则全算对照 |
| A4　同位素不变量 | 复用 A3 的文件协议，由 Final 原序流判定 T 和活动 SMS 的依赖，分别测试整对、仅径向表、仅角项和组合路径。验证无 MCDHF 产物、主载荷覆盖、零预算、缺空间、超长行、跨代冲突、并发读写、同目录换核留存和清理隔离。A→B、A→C、B→A、A→B→C 及重复目标分别对照独立 Final 冷算 |
| A5　单 J 映射 | 先核验 Final 规则身份、D1 的映射格式和游标，保留逐对遍历作 A6 参照。覆盖空交集、全交集、仅删除、仅新增、离散源、离散目标、前缀重排、反向对含 SMS、跨 rank、非法映射和满壳层变化。分别统计共同、方向翻转、重算及真实命中。覆盖同时换核和部分 MCDHF 命中 |
| A6　稀疏遍历 | 按 D2 只跳过已证完整区域，逐行核对 A5 与独立 Final 冷算，测真实访问次数、内存和端到端收益 |
| A7　端到端 | 按 E2 与同布局 Final 独立冷算分层对照，在小夹具上另报原始角权重和求解结果的位差。回归[普通 restart](../../test/test_rci_restart.py)、[跨基组](../../test/test_rci_matrix_reuse.py)和[失败重试](../../test/test_cross_basis_retry.py)。求解与下游验收不能用文件校验替代 |

<a id="reuse-implementation"></a>
### A3–A7 首版实施记录与当时的未验收边界

**2027-01-02 补跑通过。** 原包漏编 `mcdhf_mpi_diag`。用户在原构建目录补编后单独重跑 `spin-angular_lbl_reuse`，耗时 112.81 s。1、2 rank 下 AS2 和 AS3 分别复用 12、21 对，均与全算一致。混代和缺片均被拒用，重建后可继续复用。双 rank 的两种窗宽全算与 LBL 复用三路均固定执行两轮，逐 rank 的 SCF 轨迹以及 MIX、WFN 文件逐字节一致。该结果补齐普通 LBL 回归，多代 CI 顺序索引继承仍需单独验证。

**用户回传结果。** [证据 0166](../reviews/evidence-0166-plan-0038-ni-reuse.md)记录 284 份逐位比较、32 组核参数控制、实际缓存占用、分路径计时、LBL 首次失败及补跑结果。表中保留交付时的实现和核验计划。

**版本和交付。** 基于 `13c0bb2` 及 A1、A2 工作区。本轮按用户要求连续改造，最后交付测试包。只进行编译链接、静态检查和归档核验，未执行新代码的算例、故障注入或 CTest。N3 仍是唯一已冻结的同环境数值基线，不能把以下实现当作实测命中率、速度或正确性结论。

| 阶段 | 本轮接入 | 仍需核对 |
| --- | --- | --- |
| A3 | [主分片校验与窗口读取](../../rust/src/ci_store/angular.rs)和[顺序记录](../../src/lib/core/ci_cache_io.f90)。发布主分片后额外顺序读一遍，每 1 MiB 生成一项 SHA-256，写同名 `.ci-proof`。原生成序记录方向，另存主载荷省略的直接单极权重。按列覆盖，LBL 用已验证父块及轨道映射重编码并复制，缺父索引的旧列回退。CI 在实际读取时验证数据页，同一主分片内按位置、标签和同键出现次序取值，单转移 T 用占据差恢复方向，非索引 V 正常生成，闭壳对角尾项由目标补齐 | 旧分片没有发布时的校验信息，须重建才能直接导入。普通 LBL 分片及固定两轮 SCF 对照已通过，仍需单测多代 `.ci-order` 继承、缺口及中断。主分片发布额外读取、索引全读和窗口排序的成本仍待测 |
| A4 | [共享对象](../../rust/src/ci_store.rs)按同一有序基组、布局、内核和构建绑定。纯角键不依赖 WFN，整对及径向键保留实际径向数据、网格、Z、算符和精度，去掉目标质量、核模型及势。整对例外保留列号，目标从零重新收缩。整对、角项及[径向表](../../src/apps/ci-solver/common/ci_radial_cache.f90)独立启用。预制表在所有 rank 同意前不安装，原始 Vinti、动能和 Breit 3–6 按需表保留方向。目标核势与 VP 不共享 | 独立键、逐文件锁和原子替换，尚无整批跨文件事务。完整对象读入先验摘要，依赖本地或共享 POSIX 文件系统语义。尚需验证异常写入、并发、换核与不同文件系统 |
| A5 | [准备器](../../scripts/prepare_rci_matrix.py)生成 GRCISUB5/6，写 1 起算源行、0 缺口及源块尺寸，剔除翻转，包括由缺列暗示的零。单 J 另写 `CI-MAP01`，可供同一有序轨道表的跨基组角导入，按目标方向读取对应源 rank。旧物理头检查保留 | 重排下可能反复扫描源窗口。不同轨道表、不同角分片进程数和未认证映射不直接导入。跨基组不直接继承另一基组的整对和径向快照 |
| A6 | [保序前缀合并](../../src/apps/ci-solver/common/rci_matrix_reuse.f90)与[不变行例外游标](../../src/apps/ci-solver/common/ci_hamiltonian_rows.f90)跳过已认证的筛零区。其余离散区域逐对判断。整行结构验证失败回退，合并末尾出现无法解释的残余记录时中止 | 必须核对计数与长行内存。装配跳过不等于所有底层读取也被消除 |
| A7 | [手动验收驱动](../../test/plan0038/accept_reuse.py)和[构建入口](../../test/plan0038/run_package.py)。包含 1042、53 CSF 的既有输入和 N3 指纹对应结果，按同布局比较两次直接冷算、导入、缓存和下游性质，检查实际读取计数。扩展组包含换核、缺片、错代、零预算和交错计时。另有续算、共同行映射与失败恢复回归 | 两轮主回归各 8/8 通过，附加 CTest 合计 20/20 通过。未穷举 E2 的所有故障、长行和跨布局组合。CPU、编译器及数学库改变时应单列历史基线差异 |

**首版存储约束。** 首版协议按独立可验证对象发布，`CI-INV01` 包含 32 B 依赖键、8 B 长度和 32 B 内容摘要。写入前在持久根下锁定增长，核算已有文件和暂存，按上限预留。无预算只读。整对流每行 12 B 头、每个值或重装配例外 12 B。原序角流每行 16 B 头、每项 36 B。可选方向索引每项或列标记 28 B。A1 的 8 B 索引与紧凑记录属于早期估算，不能直接用于本版容量承诺。主分片校验文件独立于可选缓存预算。大窗超过 4,194,304 条时保留单转移 T，停止该片的索引 V 读取。其他维度及单行暂存受读取器上限约束，尚未完成 Plan 0024 全量内存归账。默认不写共享对象和顺序索引。

### E1. A1 的容量与盈亏计算

**A1 工作区进度。** [证据 0165](../reviews/evidence-0165-ci-capacity-audit.md)核对 N3 的 8 组矩阵与 N2.5 的 4 组串行发射记录。1042 和 53 CSF 的已存不变整对候选占 E 的 53.30% 和 1.37%。以理想索引估算的主分片贡献覆盖上限为 9.12% 和 13.43%。不据此推断实际加速。正式版使用 64 位计数，诊断版可选择按行观测，分析入口见[工具说明](../../scripts/README.md#ci-capacity)。

**第二版计时决策。** [首版](../reviews/evidence-0166-plan-0038-ni-reuse.md)中 radial 在 16 组里有 15 组快于 all。[第二版汇总](#finish-53)的 24 轮换核回放均由 all 领先。按分阶段中位数相对独立冷算估计，radial 和 all 均在第 2 个核回本。all 相对 radial 则在 53 固定轨道两组估计需第 3 个核才回本，其他六组为第 2 个核。实测每轮只包含 A 和 D，未测连续第 3 个核。所有计时区间内设备读计数均为零，生产规模另测。

**计数先于容量判断（R6）。** 只用冻结的 Final 在目标模型上重新计量。53 CSF 例的 208 B 增量不能外推到大作业，旧分片的项数或字节量不能替代新测量。[局部计数](../../src/apps/ci-solver/common/ci_assembly_counts.f90#L24)、[块统计](../../src/apps/ci-solver/common/ci_assembly_counts.f90)和 [MPI 汇总](../../src/apps/ci-solver/mpi/assemble_ci_matrix_from_restart.f90)已替换原默认整数统计路径，[历史 Ni I 报告](../archive/plan-0008-cross-basis-csf-pair-reuse.md#L130)已出现负数。N0 记录其限制，N2 诊断与 A1 正式计量从局部累加、乘法操作数、块和跨块总数到 MPI 匹配类型、输出与解析全程使用有溢出检查的 int64。不得先用默认整数计算再转换。区分全局总和与求解器选路用的最大 rank 值，不改变原选路。用合成分片计数跨越 32 位上限，验证求和、最大值、格式化及超界报错，无需构造巨型矩阵。

[Cd AS6 作业 177 清单](../reviews/evidence-0131-angular-windowed-csc.md#132-cd-as6-同层回放)给出 48 片共 803,050,126,440 B、64,751,478,273 条贡献，含目录等平均约 12.40 B/条。若每条额外写 4 或 8 B，净增约 241.22 或 482.44 GiB，尚未计新目录、对齐和暂存。这是旧 T/V 规模的敏感性分析，不是 Final 或 CI 实测。[开壳](../../src/lib/spin_angular/fixed_occupations.f90#L352)与[闭壳](../../src/apps/ci-solver/common/accumulate_closed_shell_breit.f90#L141)的部分交换路径每阶可发射 3+4 条 Breit 候选，不能当作全局保留倍率。[Ni I AS2 的 T/V 条数比](plan-0023-fortran-performance-portability-and-angular-io.md#11-固定输入和工作量)约 0.071%，不等于受核影响的 CSF 对比例。[Ni I 第 3 轮](../archive/plan-0008-cross-basis-csf-pair-reuse.md#2026-12-02--ni-i-真实-ml-第-23-轮8-rank-xfs-对照)是另一基组，未开质量项。现有记录不能证明 Breit 达到 2–5 TiB 或缓存可缩小一至两个数量级。

A1 按 C3 估算三档可恢复率，A3 复测实际命中率。按块、rank、挂载点分别计算下列字节量。每项按实际编码核算，头、索引、字典、覆盖、对齐、摘要只计一次。所有长度与乘积检查 64 位溢出。

- 普通矩阵 `B0 = H + 16L + 12R + 12E`，H 为头字节，L 为块数，R 为本地行数，E 为最终存储项数。保留[原计量方法](../archive/plan-0038-ci-isotope-restart-original.md#51-当前字节数及增量公式)，不把 E 当作角项数。
- 候选增量 `ΔB = F + 12U + Σ(n_i × b_i) + B_rad + B_order`。F 为共享头、行目录、覆盖与例外等开销。U 为独立保存的非零不变整对数，按 int32 列与 binary64 值计。各 i 为实际保存的 T、V、各型带符号 Breit 或逐项操作数，n 为记录数，b 为每条编码字节。径向表与可选顺序索引各含自身目录。仅引用已有载荷时不重复计入新增写量，但计入保留量和实际读取量。比较无共享、整对加按需重装配、仅角项与全原始项估算四种口径。
- 逐行统计 T、活动 SMS 及交并集、无依赖对、正负 Breit 条数、源截断外候选和最长记录。按[Plan 0024](plan-0024-adaptive-memory-management.md#先对齐授权和实际数组)计最重 rank 的窗口、映射、收缩、超长行和索引构造缓冲。默认窗口的 `20A + 20S` 不附加顺序字段。各挂载点峰值计旧代、在读代、目标矩阵、共享暂存与索引外排同时存活时的实际分配量。空间不足时不启用该可选写入，报告原因并保留原始计算能力。
- 以实测有效带宽估计 `B_write/W_write`、`B_read/W_read`，分别列逻辑和设备流量，不能按 SCF 轮数直接推断物理读量。记录构建、验证、跨 rank 传输、解码、重算和求解各阶段。对 q 个同位素，净节省为 `Σ(t_cold,i − t_reuse,i) − Δt_first`（i 从 2 至 q）。首次增量含上游生成索引、首次写入和封存，目标耗时含全部准备与回放。各目标成本相同时，仅当单次节省为正且 `(q−1) × 单次节省 > Δt_first` 才回本。按相同输入交错多次测量，报告中位数、范围和缓存冷热，未获收益证据前不默认写全量原始项。

<a id="e2-a5-的逐层核验"></a>
### E2. A7 的逐层核验

同一可执行文件、数值环境、根、初猜、求解分支、线程与 rank 布局下先做两次独立 Final 目标冷算。从原始目标输入启动，禁用共享与旧初猜，再比较首轮写入开关和目标复用。冷算自身不重复时先定位原因，不能把容差通过记成逐位通过。串行与 MPI 各自对照，覆盖 N0 所列空复用流、无新增任务、非法布局拒绝、多块、直接解、内存与磁盘 Davidson。

| 层次 | 必留证据 |
| --- | --- |
| 身份和操作数 | 验证 Final 的中间精确零短路和最终严格边界。用 53 CSF 的 (2,1) 覆盖微小 T、直接单极与秩 1 交换，用 (21,3) 覆盖相消。目标核模型、质量、有效势、网格、P/Q、轨道能量、修正与筛选版本。小夹具逐项追踪原序、方向、每次累加和实际内核调用次数。单独改变质量、半径、二者、仅核矩、单个 P/Q 位和频率设置，交叉覆盖 NMS、SMS、VP、Breit、自能 |
| 截断与矩阵 | 覆盖精确抵消、正负阈值及相邻浮点数、源有目标无和源无目标有。对角恒留、自能及闭壳位移只计一次。用 N0 建立并经 N3 升级的流式比较器逐行比全部列号与值的位型、块位移、对角和及能移，报告首差、差异总数和最大 ULP。代次可不同，规范矩阵必须逐位相同 |
| 文件和失败 | 核对分片长度、目录和摘要，交叉检查 [Rust 头读取](../../rust/src/state_file_ffi.rs)。注入短写、截断、非有限值、混代和发布中断。旧完整代可读，半成品不可命中 |
| 求解与态 | 记录收敛与迭代轨迹，使用独立目标矩阵复算残差和正交性。比较能量与原始混合向量位型，另报匹配根、相位对齐差与近简并子空间。符号或根次序变化不能记作原始逐位通过 |
| 物理量 | 同一目标核下逐态比绝对能量、激发能、精细结构、HFS A/B、NMS、SMS、场移和跃迁同位素差分，不重复加入 CI 已含修正。区分数值一致性和物理准确性 |

实施记录见[原五块对照](../reviews/evidence-0161-ci-angular-screening.md)、[非对角 T 对照](../reviews/evidence-0162-ni-transfer-screening.md)与[本轮 Final 决策依据](#n2-final-results)。数值计算与服务器作业须分别授权，按工作区规范保留输入、日志、输出和未通过项。历史格式、容量假设与旧 P0–P4 见[原草案归档](../archive/plan-0038-ci-isotope-restart-original.md)。

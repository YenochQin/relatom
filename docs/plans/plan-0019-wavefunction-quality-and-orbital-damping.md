# Plan 0019 · MCDHF 轨道变分优化、自洽收敛与电子关联模型改进

**2026-12-23 · 当前阶段已结项。** 串行 `mcdhf` 和并行 `mcdhf_mpi` 已接入八阶 DEFCOR、统一 T6、原点分块求解和独立相对容差 1e−12。全局 ACCY 默认取实际 H⁶。普通变分 EOL 默认 `joint`，从第 2 轮起能量与全部变分轨道在同一完整轮达标一次即可停止。

- [正式实施与验证范围](../implemented/design-0044-mcdhf-radial-scf.md) · 径向实现 `102fe25`，终端报告 `a4289cb`。使用方法见[程序手册](../../manual/mcdhf.md)。
- [结项前完整正文](../archive/design-0045-plan-0019-research-record.md) · 保留原 P0–P8、历史验收清单、公式、文献和作业编号。原 [Plan 0022](plan-0022-scf-radial-quality-and-orbital-scheduling.md) 与 [Plan 0028](plan-0028-mcdhf-orbital-relaxation-and-targeted-optimization.md) 的章节对照继续有效。
- [实验索引](../implemented/design-0044-mcdhf-radial-scf.md#实验证据) · [Cd 偶 AS0、AS1 配对](../reviews/evidence-0120-cd-even-outward-pair.md)中的 AS1 G2 第 15 轮双通过、T6 第 18 轮起 5d 再次超限。保留原停止结果和失守记录。

## 结项清单

| 原阶段 | 本次确认的交付 | 留给后续研究的范围 |
| --- | --- | --- |
| P0、P1 | 核对默认策略、采集、独立进程回放及同轮评价的[入口与边界](../implemented/design-0039-mcdhf-scf-contract.md) | 非默认输入完整恢复、资源失败和更多独立对照 |
| P2、P3b | [原点、传播和接纳路径](../implemented/design-0044-mcdhf-radial-scf.md#径向路径)及 Cd 上定位尺度平台的数值对照 | 离散驻定、其余约束问题和更高 κ 的适用性 |
| P3a | 采用现有 `joint` 判据，以工作容差下同轮一次双通过为准 | 连续确认、候选阈值、长期漂移和预测的独立评分 |
| P3c | 串行和 MPI 正式入口、停止原因、文件检查及[终端报告](../../src/apps/mcdhf/README.md#terminal-report) | 复杂重启、跨布局及真实父层传递的扩展验收 |

P4–P8 未整体结项。D0–D2 已有实现，沿用[现行阻尼策略](../implemented/design-0039-mcdhf-scf-contract.md#61-现行阻尼策略)。原候选判据、暂缓方法和按性质验收不作为本次交付的附加门槛。

<a id="当前待办"></a>

## 后续研究

本页不再维护待办。后续问题独立立项，各自记录基线、验收范围和退出条件。计划本身不授权计算或提交作业。

| 独立计划 | 原分项及范围 |
| --- | --- |
| [Plan 0029 · 离散能量变分、动能求积与 Slater 互易性](plan-0029-scf-discrete-variation.md) | P2、P3b。分解固定 CI 的方向导数，检验同一离散泛函的方程一致性。 |
| [Plan 0030 · 径向边界、高 κ 稳定性与正交约束](plan-0030-scf-radial-boundaries.md) | P2、P3b。复核 5d 试解尺度、同 κ 旋转和高 κ 的起始与匹配。 |
| [Plan 0031 · 停止后漂移、候选判据与在线复验](plan-0031-scf-stopping-validation.md) | P1、P3a–P3c。区分首次双通过与后续失守，验证独立探针、重启和留出样本。 |
| [Plan 0032 · LBL 父层传递与谱学轨道选择性弛豫](plan-0032-mcdhf-lbl-relaxation.md) | P5。先验证父层文件实际传递，再固定 CSF 比较弛豫范围。 |
| [Plan 0033 · 自然轨道与针对性关联轨道](plan-0033-mcdhf-targeted-orbitals.md) | P6。分开检验自然轨道、极化、分组态和分区轨道集。 |
| [Plan 0034 · SCF 阻尼、加速与轨道调度](plan-0034-scf-acceleration-scheduling.md) | P4、P7。按同等质量核算总成本，在线试验仍受 Plan 0027 重启条件约束。 |
| [Plan 0035 · 跨体系数值与物理性质验收](plan-0035-mcdhf-observable-validation.md) | P8。分开评估能级、HFS、同位素位移和跃迁，报告适用范围。 |
| [Plan 0027 · 暂缓的 SCF 方法](plan-0027-deferred-scf-methods.md) | 单独维护 D3、D4、迭代范数修正、全面拆分容差、Method 5 和跳过更新的重启条件。 |

## 原章节导航

旧链接仍落到原编号。每个条目指向归档正文的同名章节，原[当前待办](../archive/design-0045-plan-0019-research-record.md#当前待办)仅供追溯。

<a id="1-要回答的问题"></a>

## 1. 研究背景与总体目标

[查看历史第 1 章](../archive/design-0045-plan-0019-research-record.md#1-研究背景与总体目标)


<a id="11-物理依据"></a>

## 2. MCDHF 轨道优化的理论基础

[查看历史第 2 章](../archive/design-0045-plan-0019-research-record.md#2-mcdhf-轨道优化的理论基础)

- <a id="21-分层变分空间与误差来源"></a>[2.1 分层变分空间与误差来源](../archive/design-0045-plan-0019-research-record.md#21-分层变分空间与误差来源)

<a id="2-现有评价入口及独立性"></a>

## 3. 当前程序实现与已有问题

[查看历史第 3 章](../archive/design-0045-plan-0019-research-record.md#3-当前程序实现与已有问题)

- <a id="12-首个判别算例"></a><a id="31-首个判别算例"></a>[3.1 首个判别算例](../archive/design-0045-plan-0019-research-record.md#31-首个判别算例)
- <a id="13-cd-i-机制与回归算例"></a><a id="32-cd-i-机制与回归算例"></a>[3.2 Cd I 机制与回归算例](../archive/design-0045-plan-0019-research-record.md#32-cd-i-机制与回归算例)
- <a id="14-as0-非默认输入的只读评价"></a><a id="33-as0-非默认输入的只读评价"></a>[3.3 AS0 非默认输入的只读评价](../archive/design-0045-plan-0019-research-record.md#33-as0-非默认输入的只读评价)
- <a id="3-从文件复原一个可验证的-scf-状态"></a><a id="34-同轮快照与恢复"></a>[3.4 同轮快照与恢复](../archive/design-0045-plan-0019-research-record.md#34-同轮快照与恢复)
- <a id="31-为什么还需要控制清单"></a><a id="341-为什么还需要控制清单"></a>[3.4.1 为什么还需要控制清单](../archive/design-0045-plan-0019-research-record.md#341-为什么还需要控制清单)
- <a id="32-保存与恢复顺序"></a><a id="342-保存与恢复顺序"></a>[3.4.2 保存与恢复顺序](../archive/design-0045-plan-0019-research-record.md#342-保存与恢复顺序)

<a id="4-指标的计算定义"></a>

## 4. 波函数质量与变分驻定性评价

[查看历史第 4 章](../archive/design-0045-plan-0019-research-record.md#4-波函数质量与变分驻定性评价)

- <a id="41-文件和轨道一致性"></a>[4.1 文件和轨道一致性](../archive/design-0045-plan-0019-research-record.md#41-文件和轨道一致性)
- <a id="42-从保存态重建权重密度和约束"></a>[4.2 从保存态重建权重、密度和约束](../archive/design-0045-plan-0019-research-record.md#42-从保存态重建权重密度和约束)
- <a id="43-无阻尼单轨道试解与接纳步长"></a>[4.3 无阻尼单轨道试解与接纳步长](../archive/design-0045-plan-0019-research-record.md#43-无阻尼单轨道试解与接纳步长)
- <a id="44-径向方程残差独立于试解步长"></a>[4.4 径向方程残差，独立于试解步长](../archive/design-0045-plan-0019-research-record.md#44-径向方程残差独立于试解步长)
- <a id="45-mcdhf-本征对和根追踪"></a>[4.5 MCDHF 本征对和根追踪](../archive/design-0045-plan-0019-research-record.md#45-mcdhf-本征对和根追踪)

<a id="62-停止判据与独立评价分离"></a>

## 5. SCF 收敛判据与剩余误差估计

[查看历史第 5 章](../archive/design-0045-plan-0019-research-record.md#5-scf-收敛判据与剩余误差估计)

- <a id="51-约束平台与强阻尼对照"></a>[5.1 约束平台与强阻尼对照](../archive/design-0045-plan-0019-research-record.md#51-约束平台与强阻尼对照)
- <a id="621-p20-通用离线评价"></a><a id="52-p20-通用离线评价"></a>[5.2 P2.0 通用离线评价](../archive/design-0045-plan-0019-research-record.md#52-p20-通用离线评价)
- <a id="622-p21-历史窗口与剩余漂移"></a><a id="53-p21-历史窗口与剩余漂移"></a>[5.3 P2.1 历史窗口与剩余漂移](../archive/design-0045-plan-0019-research-record.md#53-p21-历史窗口与剩余漂移)
- <a id="531-逐轮判定与相邻两轮确认"></a>[5.3.1 逐轮判定与相邻两轮确认](../archive/design-0045-plan-0019-research-record.md#531-逐轮判定与相邻两轮确认)
- <a id="54-accy-的网格尺度与适用边界"></a>[5.4 ACCY 的网格尺度与适用边界](../archive/design-0045-plan-0019-research-record.md#54-accy-的网格尺度与适用边界)
- <a id="541-文献给出的依据"></a>[5.4.1 文献给出的依据](../archive/design-0045-plan-0019-research-record.md#541-文献给出的依据)
- <a id="542-源码路径与实际使用的容差"></a>[5.4.2 源码路径与实际使用的容差](../archive/design-0045-plan-0019-research-record.md#542-源码路径与实际使用的容差)
- <a id="543-从-defcor-系数推导内部格式阶数"></a>[5.4.3 从 DEFCOR 系数推导内部格式阶数](../archive/design-0045-plan-0019-research-record.md#543-从-defcor-系数推导内部格式阶数)
- <a id="544-cd-i-偶-as0-的三档网格证据"></a>[5.4.4 Cd I 偶 AS0 的三档网格证据](../archive/design-0045-plan-0019-research-record.md#544-cd-i-偶-as0-的三档网格证据)
- <a id="55-轨道收敛判据的验证顺序"></a>[5.5 轨道收敛判据的验证顺序](../archive/design-0045-plan-0019-research-record.md#55-轨道收敛判据的验证顺序)
- <a id="551-用受约束的轨道检查替换原始峰值条件"></a>[5.5.1 用受约束的轨道检查替换原始峰值条件](../archive/design-0045-plan-0019-research-record.md#551-用受约束的轨道检查替换原始峰值条件)
- <a id="p3a-orbital-test"></a><a id="552-p3a-原点振幅与全域形状的联合候选"></a>[5.5.2 P3a 原点振幅与全域形状的联合候选](../archive/design-0045-plan-0019-research-record.md#552-p3a-原点振幅与全域形状的联合候选)

## 6. 径向方程与正交约束改进

[查看历史第 6 章](../archive/design-0045-plan-0019-research-record.md#6-径向方程与正交约束改进)

- <a id="61-同一-κ-只有一条变分轨道"></a>[6.1 同一 κ 只有一条变分轨道](../archive/design-0045-plan-0019-research-record.md#61-同一-κ-只有一条变分轨道)
- <a id="62-同一-κ-有多条变分轨道"></a>[6.2 同一 κ 有多条变分轨道](../archive/design-0045-plan-0019-research-record.md#62-同一-κ-有多条变分轨道)
- <a id="621-共同内积的验证与方向覆盖"></a>[6.2.1 共同内积的验证与方向覆盖](../archive/design-0045-plan-0019-research-record.md#621-共同内积的验证与方向覆盖)
- <a id="624-p23-ni-同-κ-联合驻定性"></a><a id="63-p23-ni-同-κ-联合驻定性"></a>[6.3 P2.3 Ni 同 κ 联合驻定性](../archive/design-0045-plan-0019-research-record.md#63-p23-ni-同-κ-联合驻定性)
- <a id="623-p22-同保存态裁尾对照"></a><a id="64-p22-同保存态裁尾对照"></a>[6.4 P2.2 同保存态裁尾对照](../archive/design-0045-plan-0019-research-record.md#64-p22-同保存态裁尾对照)
- <a id="65-径向匹配与范数修正"></a>[6.5 径向匹配与范数修正](../archive/design-0045-plan-0019-research-record.md#65-径向匹配与范数修正)
- <a id="651-从-grant-匹配修正到受约束的原点系数"></a>[6.5.1 从 Grant 匹配修正到受约束的原点系数](../archive/design-0045-plan-0019-research-record.md#651-从-grant-匹配修正到受约束的原点系数)
- <a id="66-分离容差与网格误差"></a>[6.6 分离容差与网格误差](../archive/design-0045-plan-0019-research-record.md#66-分离容差与网格误差)

<a id="6-在同一个后端中切换阻尼"></a>

## 7. 轨道阻尼与收敛加速

[查看历史第 7 章](../archive/design-0045-plan-0019-research-record.md#7-轨道阻尼与收敛加速)

- <a id="61-现行策略与剩余工作"></a><a id="71-现行策略与剩余工作"></a>[7.1 现行策略与剩余工作](../archive/design-0045-plan-0019-research-record.md#71-现行策略与剩余工作)
- <a id="611-为什么分轨道类型检查阻尼"></a><a id="72-为什么分轨道类型检查阻尼"></a>[7.2 为什么分轨道类型检查阻尼](../archive/design-0045-plan-0019-research-record.md#72-为什么分轨道类型检查阻尼)
- <a id="63-基于轨道残差的加速实验"></a><a id="73-基于轨道残差的加速实验"></a>[7.3 基于轨道残差的加速实验](../archive/design-0045-plan-0019-research-record.md#73-基于轨道残差的加速实验)

## 8. LBL 分层优化与谱学轨道弛豫

[查看历史第 8 章](../archive/design-0045-plan-0019-research-record.md#8-lbl-分层优化与谱学轨道弛豫)

- <a id="81-as0-全谱学轨道重启与父层验收"></a>[8.1 AS0 全谱学轨道重启与父层验收](../archive/design-0045-plan-0019-research-record.md#81-as0-全谱学轨道重启与父层验收)
- <a id="82-对照前的共同条件"></a>[8.2 对照前的共同条件](../archive/design-0045-plan-0019-research-record.md#82-对照前的共同条件)
- <a id="83-选择性弛豫"></a>[8.3 选择性弛豫](../archive/design-0045-plan-0019-research-record.md#83-选择性弛豫)
- <a id="831-先复原实际基线"></a>[8.3.1 先复原实际基线](../archive/design-0045-plan-0019-research-record.md#831-先复原实际基线)
- <a id="832-先诊断冻结轨道的敏感性"></a>[8.3.2 先诊断冻结轨道的敏感性](../archive/design-0045-plan-0019-research-record.md#832-先诊断冻结轨道的敏感性)
- <a id="833-同一-csf-下的四组配对"></a>[8.3.3 同一 CSF 下的四组配对](../archive/design-0045-plan-0019-research-record.md#833-同一-csf-下的四组配对)

## 9. 自然轨道与针对性关联轨道优化

[查看历史第 9 章](../archive/design-0045-plan-0019-research-record.md#9-自然轨道与针对性关联轨道优化)

- <a id="91-自然轨道与层间弛豫"></a>[9.1 自然轨道与层间弛豫](../archive/design-0045-plan-0019-research-record.md#91-自然轨道与层间弛豫)
- <a id="92-针对特定关联效应的轨道集"></a>[9.2 针对特定关联效应的轨道集](../archive/design-0045-plan-0019-research-record.md#92-针对特定关联效应的轨道集)
- <a id="921-超精细结构与独立极化轨道"></a>[9.2.1 超精细结构与独立极化轨道](../archive/design-0045-plan-0019-research-record.md#921-超精细结构与独立极化轨道)
- <a id="922-按组态定向优化"></a>[9.2.2 按组态定向优化](../archive/design-0045-plan-0019-research-record.md#922-按组态定向优化)
- <a id="923-vvcvcc-分区与非正交轨道"></a>[9.2.3 VV、CV、CC 分区与非正交轨道](../archive/design-0045-plan-0019-research-record.md#923-vvcvcc-分区与非正交轨道)

## 10. 轨道更新顺序与计算效率

[查看历史第 10 章](../archive/design-0045-plan-0019-research-record.md#10-轨道更新顺序与计算效率)

- <a id="101-允许方向如何影响更新决策"></a>[10.1 允许方向如何影响更新决策](../archive/design-0045-plan-0019-research-record.md#101-允许方向如何影响更新决策)
- <a id="102-暂缓单轮跳过实验"></a>[10.2 暂缓单轮跳过实验](../archive/design-0045-plan-0019-research-record.md#102-暂缓单轮跳过实验)

<a id="7-受控实验设计"></a>

## 11. 数值验证与物理验收

[查看历史第 11 章](../archive/design-0045-plan-0019-research-record.md#11-数值验证与物理验收)

- <a id="111-用途预算与判据验证"></a>[11.1 用途预算与判据验证](../archive/design-0045-plan-0019-research-record.md#111-用途预算与判据验证)
- <a id="1111-逐项对照与配对评分"></a>[11.1.1 逐项对照与配对评分](../archive/design-0045-plan-0019-research-record.md#1111-逐项对照与配对评分)
- <a id="p3a-validation"></a><a id="1112-p3a-后续验证与退出条件"></a>[11.1.2 P3a 后续验证与退出条件](../archive/design-0045-plan-0019-research-record.md#1112-p3a-后续验证与退出条件)
- <a id="112-cd-i-异常平台和正常终点复验"></a>[11.2 Cd I 异常平台和正常终点复验](../archive/design-0045-plan-0019-research-record.md#112-cd-i-异常平台和正常终点复验)
- <a id="71-首轮采用同一-mpi-后端"></a><a id="113-首轮采用同一-mpi-后端"></a>[11.3 首轮采用同一 MPI 后端](../archive/design-0045-plan-0019-research-record.md#113-首轮采用同一-mpi-后端)
- <a id="72-配对清单草案"></a><a id="114-配对清单草案"></a>[11.4 配对清单草案](../archive/design-0045-plan-0019-research-record.md#114-配对清单草案)
- <a id="73-归因回归与固定预算对照"></a><a id="115-归因回归与固定预算对照"></a>[11.5 归因回归与固定预算对照](../archive/design-0045-plan-0019-research-record.md#115-归因回归与固定预算对照)
- <a id="74-目标物理量与默认策略选择"></a><a id="116-目标物理量与默认策略选择"></a>[11.6 目标物理量与默认策略选择](../archive/design-0045-plan-0019-research-record.md#116-目标物理量与默认策略选择)
- <a id="117-轨道模型的独立验收"></a>[11.7 轨道模型的独立验收](../archive/design-0045-plan-0019-research-record.md#117-轨道模型的独立验收)
- <a id="5-报告资源与失败语义"></a><a id="118-报告资源与失败语义"></a>[11.8 报告、资源与失败语义](../archive/design-0045-plan-0019-research-record.md#118-报告资源与失败语义)
- <a id="119-交付与追踪"></a>[11.9 交付与追踪](../archive/design-0045-plan-0019-research-record.md#119-交付与追踪)

## 12. 分阶段实施计划

[查看历史第 12 章](../archive/design-0045-plan-0019-research-record.md#12-分阶段实施计划)

- <a id="121-先验证双收敛"></a>[12.1 先验证双收敛](../archive/design-0045-plan-0019-research-record.md#121-先验证双收敛)
- <a id="122-再验收程序可用性"></a>[12.2 再验收程序可用性](../archive/design-0045-plan-0019-research-record.md#122-再验收程序可用性)
- <a id="123-最后实施提速"></a>[12.3 最后实施提速](../archive/design-0045-plan-0019-research-record.md#123-最后实施提速)
- <a id="124-阶段状态"></a>[12.4 阶段状态](../archive/design-0045-plan-0019-research-record.md#124-阶段状态)

## 13. 风险、限制与暂缓条件

[查看历史第 13 章](../archive/design-0045-plan-0019-research-record.md#13-风险限制与暂缓条件)

- <a id="131-暂缓的约束径向-newton-法"></a>[13.1 暂缓的约束径向 Newton 法](../archive/design-0045-plan-0019-research-record.md#131-暂缓的约束径向-newton-法)

## 14. 文献依据与实验证据索引

[查看历史第 14 章](../archive/design-0045-plan-0019-research-record.md#14-文献依据与实验证据索引)

- <a id="8-分阶段交付和验收"></a><a id="141-实施沿革与原验收清单"></a>[14.1 实施沿革与原验收清单](../archive/design-0045-plan-0019-research-record.md#141-实施沿革与原验收清单)
- <a id="81-按改动范围启用的回归"></a><a id="1411-按改动范围启用的回归"></a>[14.1.1 按改动范围启用的回归](../archive/design-0045-plan-0019-research-record.md#1411-按改动范围启用的回归)
- <a id="82-首个可交付版本和结项要求"></a><a id="1412-首个可交付版本和结项要求"></a>[14.1.2 首个可交付版本和结项要求](../archive/design-0045-plan-0019-research-record.md#1412-首个可交付版本和结项要求)
- <a id="83-实施记录"></a><a id="1413-实施记录"></a>[14.1.3 实施记录](../archive/design-0045-plan-0019-research-record.md#1413-实施记录)
- <a id="142-p0-作业-112-逐轮回放"></a>[14.2 P0 作业 112 逐轮回放](../archive/design-0045-plan-0019-research-record.md#142-p0-作业-112-逐轮回放)
- <a id="143-p1-结果与后续验证"></a>[14.3 P1 结果与后续验证](../archive/design-0045-plan-0019-research-record.md#143-p1-结果与后续验证)
- <a id="144-p20-框架与作业-113"></a>[14.4 P2.0 框架与作业 113](../archive/design-0045-plan-0019-research-record.md#144-p20-框架与作业-113)
- <a id="145-p22-作业-116-的独立裁尾回放"></a>[14.5 P2.2 作业 116 的独立裁尾回放](../archive/design-0045-plan-0019-research-record.md#145-p22-作业-116-的独立裁尾回放)
- <a id="146-p23-作业-117-的-ni-联合驻定性"></a>[14.6 P2.3 作业 117 的 Ni 联合驻定性](../archive/design-0045-plan-0019-research-record.md#146-p23-作业-117-的-ni-联合驻定性)
- <a id="147-作业-118-的跨体系乘子回归"></a>[14.7 作业 118 的跨体系乘子回归](../archive/design-0045-plan-0019-research-record.md#147-作业-118-的跨体系乘子回归)
- <a id="148-实验-119-的旋转导数与网格对照"></a>[14.8 实验 119 的旋转导数与网格对照](../archive/design-0045-plan-0019-research-record.md#148-实验-119-的旋转导数与网格对照)
- <a id="149-实验-120-的径向求积互易性"></a>[14.9 实验 120 的径向求积互易性](../archive/design-0045-plan-0019-research-record.md#149-实验-120-的径向求积互易性)
- <a id="1410-实验-121-的交换积分与单电子动能"></a>[14.10 实验 121 的交换积分与单电子动能](../archive/design-0045-plan-0019-research-record.md#1410-实验-121-的交换积分与单电子动能)
- <a id="1411-实验-122-的共同内积与离散伴随"></a>[14.11 实验 122 的共同内积与离散伴随](../archive/design-0045-plan-0019-research-record.md#1411-实验-122-的共同内积与离散伴随)
- <a id="1412-实验-123-的-h-装配精度与分项核对"></a>[14.12 实验 123 的 H 装配精度与分项核对](../archive/design-0045-plan-0019-research-record.md#1412-实验-123-的-h-装配精度与分项核对)
- <a id="1413-实验-124-的对角补偿与轨道更新"></a>[14.13 实验 124 的对角补偿与轨道更新](../archive/design-0045-plan-0019-research-record.md#1413-实验-124-的对角补偿与轨道更新)
- <a id="1414-实验-125-的大块-davidson-与-mpi-对照"></a>[14.14 实验 125 的大块 Davidson 与 MPI 对照](../archive/design-0045-plan-0019-research-record.md#1414-实验-125-的大块-davidson-与-mpi-对照)
- <a id="1415-实验-126-与余程预测"></a>[14.15 实验 126 与余程预测](../archive/design-0045-plan-0019-research-record.md#1415-实验-126-与余程预测)
- <a id="1416-p3a-历史数据复核"></a>[14.16 P3a 历史数据复核](../archive/design-0045-plan-0019-research-record.md#1416-p3a-历史数据复核)

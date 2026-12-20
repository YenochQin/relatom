# Plan 0019 · 独立评价 MCDHF 波函数质量并比较轨道阻尼算法

2026-12-20 · 对照 RelAtom `7d8ef54` 和现有工作树。[现行实现](../implemented/design-0039-mcdhf-scf-contract.md) · [公式与核验方法](../reference/design-0040-scf-quality-metrics.md) · [实验记录](../reviews/evidence-0093-scf-experiment-register.md) · [暂缓方案](../plans/plan-0027-deferred-scf-methods.md) · [复现规范](../reference/design-0043-experiment-reproducibility.md)

只按本页「当前待办」安排工作。保留原章节编号供证据页回链。**已实现**指已有可用路径，**已验证**限于所引样本；
**待验证**须补证，**暂缓**须满足重启条件，**已被替代**的旧设想只保留出处。

## 当前待办

本计划负责判断保存态质量与停止规则的适用范围。径向机制、[实验 125 的验收](plan-0022-scf-radial-quality-and-orbital-scheduling.md#114-实验-125-的大块-davidson-与-mpi-对照)和用途清单由
[Plan 0022](plan-0022-scf-radial-quality-and-orbital-scheduling.md#11-轨道收敛联合实施顺序)维护。
继续使用 `joint2`，保留 `limit` 及失败样本。以下任务均不授权生产变更、原子计算或提交作业。

| 优先顺序 | 待验证的问题 | 完成条件 |
| --- | --- | --- |
| 1 | 配合实验 125 核查部分选根与非等权 EOL 的反馈 | 分开核对同输入差异、后续轨道反馈和 MPI 布局效应。逐根配对，身份不明时暂停认证 |
| 2 | 冻结用途预算与独立留出名单 | 按 [Plan 0022 §5](plan-0022-scf-radial-quality-and-orbital-scheduling.md#5-d--用途预算与判据验证) 预先登记目标根、间隔、性质、漂移窗口、误差来源及近简并处理 |
| 3 | 复核强阻尼下提前确认与迟发漂移 | 补齐两级确认首次缺测，保留 R5 首级和整对清零。用等长后验窗口比较误放、误拒、无法评价、额外轮数与探针成本，开发轨迹不充当盲留出 |
| 按需 | 非默认 AS0 回放、D0–D2 首差、根精度及边界反例 | 仅在目标判断依赖该项时启用下列细则。需要延长 Cd 0.95 轨迹时另定预算和授权 |

沿用原限定的 Ge、Cd、Zn 工作范围。Ni 只作为既有证据。只有冻结规则在新留出上通过才讨论在线 `assessed2`。单一误差过线、固定预算结束或能量稳定均不足以认定物理收敛。

## 1. 要回答的问题

1. **给定同一组 CSF 和变分约束，保存的轨道与混合向量有多自洽？** 由独立进程读回最终状态，
   重新组装方程，量化每条变分轨道、每个目标根以及整个优化空间的偏差。
2. **两种阻尼到达同等质量的代价有多大？** 在同一可执行文件、同一进程布局内仅改变轨道阻尼，
   同时比较固定预算下的质量、达到共同质量要求的成本、失败率及初猜敏感性。
3. **差异对目标观测量是否重要？** 区分同模型的迭代误差、改变关联空间的模型误差和实验偏差。
   先回答数值问题，再讨论哪个方案适合作为默认值。允许得出“本组等价”“各有适用范围”或“证据不足”的结论。

首版支持固定基组、普通 EOL-MCDHF、实数径向分量、串行和 MPI 两个现役入口。允许冻结旧层、优化新层。
仅对指定的变分自由度判断驻定性。独立 EAL 求解入口、[Plan 0017 的动态选态](../plans/plan-0017-rsmbpt-csf-selection.md)、
跨基组多电子重叠和 Breit/QED 自洽优化不进入首版判断。受限相互作用只有在评价器能复现原分区和矩阵定义时
才允许完整评价，否则只发布可核验的分项。保留[现行程序边界](../implemented/adr-0002-retire-strict-and-diagnostic-rmcdhf.md)。

### 1.1 物理依据

在指定变分空间内解释驻定性。[物理依据](../reference/design-0040-scf-quality-metrics.md#11-物理依据)。

### 1.2 首个判别算例

Zn 为开发和回归样本。[原始比较设置](../archive/design-0041-scf-implementation-history.md#12-首个判别算例)。

### 1.3 Cd I 机制与回归算例

Cd 的 AS0 与 AS1 分开评价。[机制与历史对照](../archive/design-0041-scf-implementation-history.md#13-cd-i-机制与回归算例)。

### 1.4 AS0 非默认输入的只读评价

按需核对非默认 ACCY、节点、方法及正交设置。全根等权迹校验不能外推到部分选根。[快照与七根验收清单](../archive/design-0041-scf-implementation-history.md#14-as0-非默认输入的只读评价)。

## 2. 现有评价入口及独立性

区分文件检查、独立进程回放与同轮评价。[现有入口与复用边界](../implemented/design-0039-mcdhf-scf-contract.md#2-现有评价入口及独立性)。

## 3. 从文件复原一个可验证的 SCF 状态

同轮身份核验先于跨运行比较。[文件与控制清单](../reference/design-0040-scf-quality-metrics.md#3-从文件复原一个可验证的-scf-状态)。

### 3.1 为什么还需要控制清单

[长期字段设计](../reference/design-0040-scf-quality-metrics.md#31-为什么还需要控制清单)。

### 3.2 保存与恢复顺序

[恢复顺序与失败条件](../reference/design-0040-scf-quality-metrics.md#32-保存与恢复顺序)。

## 4. 指标的计算定义

[指标定义](../reference/design-0040-scf-quality-metrics.md#4-指标的计算定义)。

### 4.1 文件和轨道一致性

[轨道键、相位与内积](../reference/design-0040-scf-quality-metrics.md#41-文件和轨道一致性)。

### 4.2 从保存态重建权重、密度和约束

[权重和约束](../reference/design-0040-scf-quality-metrics.md#42-从保存态重建权重密度和约束)。

### 4.3 无阻尼单轨道试解与接纳步长

分列更新前试解和接纳后变化，缺少独立探针时不代填。[残差、支撑与裁尾定义](../reference/design-0040-scf-quality-metrics.md#43-无阻尼单轨道试解与接纳步长)。

### 4.4 径向方程残差，独立于试解步长

另查动能反对称化对点值精度的影响。[内部、边界和方向检查](../reference/design-0040-scf-quality-metrics.md#44-径向方程残差独立于试解步长)。

### 4.5 MCDHF 本征对和根追踪

近简并簇需核对簇外间隔和子空间。[根身份验收](../reference/design-0040-scf-quality-metrics.md#45-mcdhf-本征对和根追踪)。

## 5. 报告、资源与失败语义

统一报告器、配置格式及新退出码暂不列入交付。[拟议字段与失败语义](../archive/design-0042-scf-report-proposals.md#5-报告资源与失败语义)。

## 6. 在同一个后端中切换阻尼

[现行策略](../implemented/design-0039-mcdhf-scf-contract.md#6-在同一个后端中切换阻尼)。

### 6.1 现行策略与剩余工作

已实现 D0–D2。旧 `--orbital-damping` 提案已被交互策略选择替代。[实际选择与混合阈值](../implemented/design-0039-mcdhf-scf-contract.md)。需要归因时检查[历史分支和 D2 事件缺口](../archive/design-0041-scf-implementation-history.md#61-旧阻尼分支的缺口与对照约定)。

### 6.2 停止判据与独立评价分离

现行判据与离线候选分开。原始 S 仍参与阻尼、排序和追加改善。[候选与反例](../archive/design-0041-scf-implementation-history.md#62-停止判据与独立评价分离)。

### 6.2.1 P2.0 通用离线评价

已实现离线读取与因果筛查。[证据 0079](../reviews/evidence-0079-scf-strong-damping-transfer.md) 记录强阻尼提前确认。[工具与边界](../implemented/design-0039-mcdhf-scf-contract.md#621-p20-通用离线评价)。

### 6.2.2 P2.1 历史窗口与剩余漂移

历史窗口只作探索。[窗口与留出限制](../archive/design-0041-scf-implementation-history.md#622-p21-历史窗口与剩余漂移)。

### 6.2.3 P2.2 同保存态裁尾对照

保存态回放不能代替改变裁尾后的生产重算。[两次裁尾对照](../archive/design-0041-scf-implementation-history.md#623-p22-同保存态裁尾对照)。

### 6.2.4 P2.3 Ni 同 κ 联合驻定性

从 Ni 的同 κ 旋转追踪到对角补偿。[证据 0092](../reviews/evidence-0092-scf-neumaier-downstream.md) 仅覆盖指定小块，后续原子测试限定 Ge、Cd、Zn。[按作业追溯](../archive/design-0041-scf-implementation-history.md#624-p23-ni-同-κ-联合驻定性)。

### 6.3 基于轨道残差的加速实验

D3 只保留离线诊断，D4 暂缓开发。[各自重启条件](../plans/plan-0027-deferred-scf-methods.md#63-基于轨道残差的加速实验)。

## 7. 受控实验设计

[原始受控试验设计](../archive/design-0042-scf-report-proposals.md#7-受控实验设计)。

### 7.1 首轮采用同一 MPI 后端

历史布局不约束新包的进程数。[原布局与算例](../archive/design-0042-scf-report-proposals.md#71-首轮采用同一-mpi-后端)。

### 7.2 配对清单草案

草案不要求新增驱动。[配对清单示意](../archive/design-0042-scf-report-proposals.md#72-配对清单草案)。

### 7.3 归因回归与固定预算对照

按需核对首差及等成本收益。[配对与退出条件](../reference/design-0040-scf-quality-metrics.md#73-归因回归与固定预算对照)。

### 7.4 目标物理量与默认策略选择

[目标性质、误差预算及默认值变更条件](../reference/design-0040-scf-quality-metrics.md#74-目标物理量与默认策略选择)。

## 8. 分阶段交付和验收

原 P0–P6 编号用于追溯。[历史阶段表](../archive/design-0041-scf-implementation-history.md#8-分阶段交付和验收)。

### 8.1 按改动范围启用的回归

[按变更选取回归](../archive/design-0041-scf-implementation-history.md#81-按改动范围启用的回归)。

### 8.2 首个可交付版本和结项要求

[原交付边界](../archive/design-0041-scf-implementation-history.md#82-首个可交付版本和结项要求)。

### 8.3 实施记录

记录中的缺口以当时版本为准。[历史实施记录](../archive/design-0041-scf-implementation-history.md#83-实施记录)。

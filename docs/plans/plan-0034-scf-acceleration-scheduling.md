# Plan 0034 · SCF 阻尼、加速与轨道调度

**待评估，在线提速暂缓** · 2026-12-23 · 承接 [Plan 0019](plan-0019-wavefunction-quality-and-orbital-damping.md#后续研究) 的 P4、P7。基线为 RelAtom `a4289cb` 的[正式径向路径](../implemented/design-0044-mcdhf-radial-scf.md)。旧设计与推导见 [§7.1](../archive/design-0045-plan-0019-research-record.md#71-现行策略与剩余工作) · [§7.2](../archive/design-0045-plan-0019-research-record.md#72-为什么分轨道类型检查阻尼) · [§7.3](../archive/design-0045-plan-0019-research-record.md#73-基于轨道残差的加速实验) · [§10.1](../archive/design-0045-plan-0019-research-record.md#101-允许方向如何影响更新决策) · [§10.2](../archive/design-0045-plan-0019-research-record.md#102-暂缓单轮跳过实验) · [§12.3](../archive/design-0045-plan-0019-research-record.md#123-最后实施提速)。

## 已有基线与启动条件

[D0–D2 和默认阻尼](../implemented/design-0039-mcdhf-scf-contract.md#61-现行阻尼策略)已经实施。保留全量更新及原有追加改善。先用已有日志确认成本和失败分布，在指定计算规模上完成[停止质量对照](plan-0031-scf-stopping-validation.md)和[用途验收](plan-0035-mcdhf-observable-validation.md)，再判断是否进入在线加速。不得以更松门槛或遗漏困难根换取提速。

## 分项工作

1. **阻尼。** 在相同后端、初猜、布局和轨道顺序下比较 D0、D1、D2。分轨道记录是否实际进入阻尼、旧列权重、方向反转与剩余漂移。保留[未实际混合的平台](../reviews/evidence-0075-cd-i-as1-exchange-plateau.md)及[强阻尼反例](../reviews/evidence-0099-scf-constraint-supplement.md)。未复现有害振荡时保留 D1。
2. **排序与追加。** 先比较原始峰值和允许方向的排序。只改变追加对象，固定总追加次数。组内更新次序另作单因素对照，记录乘子、正交、D2 历史和首次数值分叉。零追加轨迹不用于宣称排序收益。
3. **加速与跳过。** 在线 D3 和 D4 分别遵循 [Plan 0027 阻尼条件](plan-0027-deferred-scf-methods.md#63-基于轨道残差的加速实验)。D4 还要求 D3 同质量收益不足且联合残差可信。跳过更新先在 Cd AS3 估算净收益，再做仅记录候选，满足[独立重启条件](plan-0027-deferred-scf-methods.md#6-e--暂缓单轮跳过实验)后才可试单轮跳过。不能与阻尼改造同时试验。

## 验收与退出

同等用途质量下比较墙钟、实际径向求解、失败和重试、工作区与 MPI 等待。计入诊断、筛选、重新激活、完整复核轮以及失败重算。若乐观净收益不超过重复计时波动，保留原方案并记录负结果。此计划不解除 Plan 0027 的暂缓状态。

按[复现规范](../reference/design-0043-experiment-reproducibility.md)登记输入、版本、布局、首差、失败与适用范围。本计划不授权启动计算或提交作业。

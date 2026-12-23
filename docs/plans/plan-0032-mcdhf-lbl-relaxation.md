# Plan 0032 · LBL 父层传递与谱学轨道选择性弛豫

**待研究** · 2026-12-23 · 承接 [Plan 0019](plan-0019-wavefunction-quality-and-orbital-damping.md#后续研究) 的 P5。基线为 RelAtom `a4289cb` 的[正式径向路径](../implemented/design-0044-mcdhf-radial-scf.md)。旧设计与推导见 [§2.1](../archive/design-0045-plan-0019-research-record.md#21-分层变分空间与误差来源) · [§8.1](../archive/design-0045-plan-0019-research-record.md#81-as0-全谱学轨道重启与父层验收) · [§8.2](../archive/design-0045-plan-0019-research-record.md#82-对照前的共同条件) · [§8.3](../archive/design-0045-plan-0019-research-record.md#83-选择性弛豫) · [§11.7](../archive/design-0045-plan-0019-research-record.md#117-轨道模型的独立验收)。

## 父层放行

[早期 Cd 回传](../reviews/evidence-0062-scf-cd-zn-return-and-parent-orbitals.md)中 4p− 的径向末点在 AS1 读入时从 425 变为 414。[T4/T6 配对](../reviews/evidence-0120-cd-even-outward-pair.md)使用共同的 AS1 初猜，只隔离本层影响，未把两套 AS0 新终点分别传入 AS1。首个问题是同一求解路径的早停父层和继续迭代父层是否给出可区分的子层结果。

1. 以 Cd 偶 AS0 为起点，分别保存首次 `joint`、`joint2` 对照和继续全量迭代的参照点。登记模型、停止原因、各根身份、节点、原点系数、P/Q、末点及性质预算。核对[非默认回放限制](../reviews/evidence-0094-scf-radial-controls.md)。
2. 保持子层有序 CSF、初猜生成、冻结清单、EOL、布局和停止策略一致，只替换父文件。将每份父 WFN 与子层第 0 轮逐列对照，分开记录插值、归一化、正交和裁尾。不能用新一层收敛反推父层合格。
3. 核对同层终点及继续迭代的根能、间隔、CI、核区与全域 P/Q 及指定目标量。按[用途预算](plan-0035-mcdhf-observable-validation.md)逐层判为可传递、失败或证据不足。若某父层失效，明确哪些冻结后代、RCI 与性质需要重验。

## 解除冻结的独立对照

先用同一父层复现 AS1 实际变分列，再检查冻结列的允许方向、径向矩和性质敏感性。在固定有序 CSF 下比较[四组清单](../archive/design-0045-plan-0019-research-record.md#833-同一-csf-下的四组配对)。

| 组别 | 新增变分列 | 变分 / 冻结 |
|---|---|---|
| 历史 LBL | 无，保留 4f−、4f、5p−、5p、5d−、5d、6s | 7 / 15 |
| 价层 | 5s | 8 / 14 |
| 外芯 | 4d−、4d | 9 / 13 |
| 联合 | 5s、4d−、4d | 10 / 12 |

这些计数只适用于该 Cd 输入。先比较价层，再检验外芯与联合效应。同 κ 多列转入[联合驻定性复核](plan-0030-scf-radial-boundaries.md)。节点变化、根混叠和求解失败均保留。只有收益超过数值不确定度并能跨层复核，才报告适用模型。

按[复现规范](../reference/design-0043-experiment-reproducibility.md)登记输入、版本、布局、首差、失败与适用范围。本计划不授权启动计算或提交作业。

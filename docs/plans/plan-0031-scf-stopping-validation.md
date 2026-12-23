# Plan 0031 · 停止后漂移、候选判据与在线复验

**待研究** · 2026-12-23 · 承接 [Plan 0019](plan-0019-wavefunction-quality-and-orbital-damping.md#后续研究) 的 P1、P3a–P3c。基线为 RelAtom `a4289cb` 的[正式径向路径](../implemented/design-0044-mcdhf-radial-scf.md)。旧设计与推导见 [§3.4](../archive/design-0045-plan-0019-research-record.md#34-同轮快照与恢复) · [§5.3.1](../archive/design-0045-plan-0019-research-record.md#531-逐轮判定与相邻两轮确认) · [§5.5.1](../archive/design-0045-plan-0019-research-record.md#551-用受约束的轨道检查替换原始峰值条件) · [§5.5.2](../archive/design-0045-plan-0019-research-record.md#552-p3a-原点振幅与全域形状的联合候选) · [§11.1.2](../archive/design-0045-plan-0019-research-record.md#1112-p3a-后续验证与退出条件) · [§12.2](../archive/design-0045-plan-0019-research-record.md#122-再验收程序可用性)。

## 要回答的问题

在给定用途下，首次 `joint` 后还有多少漂移？哪些额外检查能识别真实慢漂移，又不会把只剩尺度或冻结投影的状态长期拒绝？正式模式仍按同轮一次双通过。旧 `joint2`、连续确认和 C0–C7 用作对照，任何新规则需单独决策。

## 固定证据和样本身份

- [Cd AS1 G2 的 5d](../reviews/evidence-0120-cd-even-outward-pair.md)保留首次通过、连续通过和之后失守三种标签。由 [Plan 0030](plan-0030-scf-radial-boundaries.md)研究求解机制，本项判断停止点的质量。
- [作业 138](../reviews/evidence-0107-cd-as1-long-drift.md)、[139](../reviews/evidence-0108-p3a-adapt10.md)和[140](../reviews/evidence-0109-zn-as2-long-drift.md)是开发或反例轨迹。保留强阻尼、预测低估和 Zn 奇 AS2 的 6s 迟发反弹。不能把 adapt10 在开发集通过解释成误差上界。
- [141](../reviews/evidence-0110-zn-as2-ci-startup.md)未生成第 0 轮状态，保留失败原因。[142](../reviews/evidence-0111-zn-as2-ci-response.md)的 B3 与 6s 响应仍需补独立探针及真实停止成本。全程 1e−10 和 1e−11 是 Davidson 内层对照，与原点局部容差分开。
- 首次查结果前，按 [Plan 0035](plan-0035-mcdhf-observable-validation.md)登记用途、观察窗口和留出。Ge AS5 需先排除调参使用，再补未参与开发的同 κ 多变分列。

## 工作顺序与退出

1. 按[同轮契约](../implemented/design-0039-mcdhf-scf-contract.md)核对输入、权重、场、状态哈希及布局。补非默认控制清单和重启回放。生产每次更新的归因与轮末无写回试解分别绑定。未保存单侧历史时列缺测。
2. 固定全量更新轨迹，逐轮记录能量首过、轨道首过、首次同时通过、相邻两轮确认、首次再失守及最坏余程。连续确认使用滑动相邻轮。分别复核原点振幅和 η 双 1e−8 候选、边界、旋转和预测的增量。原 C0–C7 表及适用范围见[逐项评分](../archive/design-0045-plan-0019-research-record.md#1111-逐项对照与配对评分)。
3. 在独立留出样本上统计误放、误拒和额外求解次数，单列不可估与缺测。若进入在线试验，只允许使用当时可见信息。复核串行、MPI 同布局在线与固定预算前缀、预算结束、失败、重启计数及停止点文件一致性。无可分辨收益则保留 `joint`。
4. 交付按体系和用途分列的报告。历史 `energy_orbital`、`energy_orbital2` 仅为[命名提案](../archive/design-0045-plan-0019-research-record.md#5-scf-收敛判据与剩余误差估计)，若另行采用，须兼顾旧答案、日志解析和模式语义。

按[复现规范](../reference/design-0043-experiment-reproducibility.md)登记输入、版本、布局、首差、失败与适用范围。本计划不授权启动计算或提交作业。

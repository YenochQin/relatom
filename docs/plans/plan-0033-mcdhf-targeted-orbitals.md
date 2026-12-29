# Plan 0033 · 自然轨道与针对性关联轨道

**待研究** · 2026-12-23 · 承接 [Plan 0019](plan-0019-wavefunction-quality-and-orbital-damping.md#后续研究) 的 P6。基线为 RelAtom `a4289cb` 的[正式径向路径](../implemented/design-0044-mcdhf-radial-scf.md)。旧设计与推导见 [§9.1](../archive/design-0045-plan-0019-research-record.md#91-自然轨道与层间弛豫) · [§9.2.1](../archive/design-0045-plan-0019-research-record.md#921-超精细结构与独立极化轨道) · [§9.2.2](../archive/design-0045-plan-0019-research-record.md#922-按组态定向优化) · [§9.2.3](../archive/design-0045-plan-0019-research-record.md#923-vvcvcc-分区与非正交轨道) · [§11.7](../archive/design-0045-plan-0019-research-record.md#117-轨道模型的独立验收)。

## 研究边界

在[父层来源](plan-0032-mcdhf-lbl-relaxation.md)可核对、根身份稳定且目标量具备[可分辨预算](plan-0035-mcdhf-observable-validation.md)的前提下，检验改变轨道表示或优化目标能否改善特定性质。选定一条路线后先完成独立对照，再考虑联用。改变 CSF、权重、轨道空间或矩阵元处理都要登记，不能并入停止策略的收益。

## 可独立验证的路线

| 路线 | 最小对照 | 必须保留的检查 |
|---|---|---|
| 自然轨道 | 单位变换、已知旋转封闭空间、截断空间的原轨道和自然轨道 | 同 κ 一体密度矩阵的非对角元、Hermiticity、总迹、占据范围、近简并子空间、深芯保护、P/Q 和 CI 系数同步变换。对角占据不足以构造完整密度矩阵 |
| 独立极化轨道 | 同核模型和替换限制下比较能量驱动轨道与独立极化轨道。工具设计与 Cd I 对照见 [Plan 0039](plan-0039-wfn-merge.md) | 核对正交合并前后的秩和重复列，比较 HFS 的 A、适用时的 B/Q 和非对角矩阵元。核区密度只作解释 |
| 按组态定向优化 | 分开比较只改 EOL 权重、加入修正组态、定向优化修正轨道及共同 RCI | 标明各组态族的母轨道、修正轨道和竞争根，核对转移到非目标态的代价 |
| VV、CV、CC 分区 | 在可直接展开的小空间分别检查正交合并、非正交跨分区与收缩 PCFI | 共用 MR、重复和遗漏、重叠矩阵秩、双正交反变换、Hamiltonian 及性质矩阵元、收缩损失 |

## 验收与退出

沿用[原文献和适用边界](../archive/design-0045-plan-0019-research-record.md#92-针对特定关联效应的轨道集)。先核查当前格式、角数据和性质程序能否表达候选，尤其不能从已有[双正交工具验收](../reviews/evidence-0085-zn-biorthogonal-acceptance.md)推断完整 PCFI 可用。交付每条路线的输入差异、转换不变量、匹配根和目标性质对照。若重叠、根归属或数值预算无法验证，列为未决，不对物理精度排名。

按[复现规范](../reference/design-0043-experiment-reproducibility.md)登记输入、版本、布局、首差、失败与适用范围。本计划不授权启动计算或提交作业。

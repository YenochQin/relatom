# Plan 0030 · 径向边界、高 κ 稳定性与正交约束

**待研究** · 2026-12-23 · 承接 [Plan 0019](plan-0019-wavefunction-quality-and-orbital-damping.md#后续研究) 的 P2、P3b。基线为 RelAtom `a4289cb` 的[正式径向路径](../implemented/design-0044-mcdhf-radial-scf.md)。旧设计与推导见 [§6.1](../archive/design-0045-plan-0019-research-record.md#61-同一-κ-只有一条变分轨道) · [§6.2](../archive/design-0045-plan-0019-research-record.md#62-同一-κ-有多条变分轨道) · [§6.5.1](../archive/design-0045-plan-0019-research-record.md#651-从-grant-匹配修正到受约束的原点系数) · [§6.6](../archive/design-0045-plan-0019-research-record.md#66-分离容差与网格误差) · [§13.1](../archive/design-0045-plan-0019-research-record.md#131-暂缓的约束径向-newton-法)。

## 优先问题

[Cd 偶 AS1 G2](../reviews/evidence-0120-cd-even-outward-pair.md) 的方法 3 关联轨道 5d 在第 16 轮连续确认，T6 从第 18 轮起重新超限。第 100 轮原始 S 为 7.44742e−10，容差 7.29e−10。原峰点与去除尺度后的变化表明有必要查核范数和匹配。此处 κ=−3，不能归因于 4f 的传播不稳。保留[早期 5p− 平台](../reviews/evidence-0075-cd-i-as1-exchange-plateau.md)作不同约束机制的反例。

[Plan 0034 的方法 3 复核](plan-0034-scf-acceleration-scheduling.md#方法-3-径向稳定性复核)记录 Zn 扫描内反号与下界重置的对应关系、反例和试验顺序。
比较匹配表示时先固定尾端边界，再单独验证动态截尾。同 κ 对照应区分径向形状更新与纯相位变换。

## 三条可分别结束的路线

1. **匹配和接纳。** 绑定生产更新前状态及其同轮场，记录齐次和有源解的单侧跳量、组合系数、原点参数、试解范数、节点和末点。把尺度、冻结伙伴、可变伙伴、允许方向和裁尾分开。另做轮末同场重解。按方法 1–4 区分首次组合与后续变分修正，逐项切换，不能以首次组合系数还原方法 2、4 的最终解。
2. **同 κ 约束。** 复核乘子清单、占据筛选、求积支撑、正交次序与节点。单列检查冻结子空间以外的方向，多列同时检查成对旋转和联合方向。以 [Ni 同 κ 反例](../reviews/evidence-0083-ni-rotation-stationarity.md)与[乘子对回归](../reviews/evidence-0084-scf-multiplier-pairs.md)检查遗漏方向。能量方向导数与[离散变分计划](plan-0029-scf-discrete-variation.md)共用符号。
3. **高 κ 边界。** 从[原点分块解](../reviews/evidence-0117-cd-as0-local-origin.md)、[首区间](../reviews/evidence-0118-cd-as0-origin-join.md)、[冻结场与高 κ](../reviews/evidence-0119-high-kappa-outward-start.md)出发，对照起点、首步矩阵最小奇异值、相对增益、延迟反馈与实际带匹配的扰动恢复。补 k=5、6 的完整轨迹和 k≥7 的真实变分列。超出六点支持时先推导扩展起始区或边值方法，不能直接向外读取未定义点。

## 判读与交付

按相同网格、同一输入先复现再定位第一处分叉。跨网格将原点系数差分解为共同半径振幅差和近核传递差。分别报告原始 S、原点、P/Q、CI、间隔及失败，不以单列改善决定全局替换。若仅见尺度差且允许方向未超出独立预算，保留原路径。迭代范数修正、其余容差拆分及约束 Newton 法继续服从 [Plan 0027](plan-0027-deferred-scf-methods.md)，本项不自动启动这些方法。

按[复现规范](../reference/design-0043-experiment-reproducibility.md)登记输入、版本、布局、首差、失败与适用范围。本计划不授权启动计算或提交作业。

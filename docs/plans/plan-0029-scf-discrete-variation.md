# Plan 0029 · 离散能量变分、动能求积与 Slater 互易性

**待研究** · 2026-12-23 · 承接 [Plan 0019](plan-0019-wavefunction-quality-and-orbital-damping.md#后续研究) 的 P2、P3b。基线为 RelAtom `a4289cb` 的[正式径向路径](../implemented/design-0044-mcdhf-radial-scf.md)。旧设计与推导见 [§6.2.1](../archive/design-0045-plan-0019-research-record.md#621-共同内积的验证与方向覆盖) · [§6.5](../archive/design-0045-plan-0019-research-record.md#65-径向匹配与范数修正) · [§6.6](../archive/design-0045-plan-0019-research-record.md#66-分离容差与网格误差) · [§14.9](../archive/design-0045-plan-0019-research-record.md#149-实验-120-的径向求积互易性) · [§14.10](../archive/design-0045-plan-0019-research-record.md#1410-实验-121-的交换积分与单电子动能) · [§14.11](../archive/design-0045-plan-0019-research-record.md#1411-实验-122-的共同内积与离散伴随)。

## 问题与基线

同一保存态的离散 EOL 能量一阶变分能否由径向方程和求积项完整重构？先固定传播路径，分别估计连续网格极限和给定网格上的驻定性。不能用很小的接纳步替代导数。

[冻结重解与恢复](../reviews/evidence-0112-cd-as0-stationarity.md)和[六阶分解](../reviews/evidence-0113-cd-as0-discrete-variation.md)给出方向、步长和误差项。[八阶对照](../reviews/evidence-0114-cd-as0-defcor.md)中 G0 的 3p− Q 传播项已降至约 −1.74e−7 Eh/rad，动能伴随差仍约 −9.17e−6。该记录使用旧起始解，先在正式 T6 上重建基线。不要把旧数值当作新实现的预期真值。

## 独立对照

1. 固定同轮 CI、权重、根身份和其他轨道。重建原场、约束乘子、Gram、原点与外端。沿归一化和同 κ 正交的 P、Q 方向及成对旋转作正负扰动。重装能量时更新 Hamiltonian 和场，不把冻结场的单边响应当作总导数。
2. 对照[动能积分](../../src/lib/core/one_electron_radial_integral.f90)与[径向束缚能](../../src/apps/mcdhf/common/solve_radial_eigenvalue.f90)中导数项的符号、双边变分和实际求积起点。分列加权微分的伴随差、原点拟合、端点项、周期权重与动态起点平移。分别看单电子积分、根能和加权和的消减误差。
3. 用[单极链](../reviews/evidence-0087-scf-monopole-reciprocity.md)、[交换与动能](../reviews/evidence-0089-scf-exchange-kinetic.md)和[共同内积](../reviews/evidence-0090-scf-discrete-adjoint.md)复核 Slater 内外层互换。按张量阶、直接和交换、支撑及尾部修正列出互易差。交换两对密度后复核方向导数，不能只检查对角能量。
4. 对照完整能量差分、逐积分差分及解析重构。步长减半，单列分支跳变与分辨率。等权或固定起点仅作诊断。若实际改变能量或轨道更新，重新取得完整轨迹。

## 交付与退出

交付每网格、轨道、方向的分项表和闭合差，注明重复误差、差分不确定度及未覆盖方向。若误差不能分辨，保留现行实现。若差异来自首区间或约束，转交 [Plan 0030](plan-0030-scf-radial-boundaries.md)。任何物理精度主张另交 [Plan 0035](plan-0035-mcdhf-observable-validation.md)。

按[复现规范](../reference/design-0043-experiment-reproducibility.md)登记输入、版本、布局、首差、失败与适用范围。本计划不授权启动计算或提交作业。

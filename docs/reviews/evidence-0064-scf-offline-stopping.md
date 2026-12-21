# 证据 0064 · SCF 接纳步长、阻尼守卫与无阻尼试解的离线对照

2026-12-19 · RelAtom `6017756` 加当前工作树。[Plan 0019 §5](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md#5-scf-收敛判据与剩余误差估计)、
[Plan 0019 §5.1](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md#51-约束平台与强阻尼对照)。
仅复读[作业 105、106](evidence-0062-scf-cd-zn-return-and-parent-orbitals.md)，未运行求解器。

**严格要求所有轨道都停止混合，只改变了 Cd AS1 的确认点。** 它比单用接纳步长晚 24 轮，
后续最大间隔漂移由 1.58e−5 降至 5.99e−7 cm⁻¹。确认越晚，剩余观察窗口越短。
延后迭代是否值得取决于用途预算。四条开发轨迹上，η 的首次观测确认均不晚于接纳步长；
持续阻尼情形和新体系仍需单独验证。

## 1. 首次观测到的连续确认轮

复用 `auto/fixed` 的第 0–100 轮。第 2 轮起要求相邻两轮都通过生产能量条件及指定检查。
`joint2` 按原判据复核，三种候选另要求根号及主成分辅助匹配通过。沿用证据 0062 中 Zn 第 18、19 轮
的事后参考线，接纳步长 A 为 5.691399765198155e−7，η 为 2.7364751028832344e−7。
未设本征残差通过线，未按目标性质标定。表中轮次在各自可用记录和共同采样轮上相同。

| 算例 | `joint2` | A | A 加严格守卫 | η | 实际混合次数 / 更新次数 | 正序评价轮数 | 共同可比相邻轮对 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Zn 奇 AS2 | 19 | 19 | 19 | 19 | 0 / 500 | 100 | 98 |
| Cd 偶 AS1 | `limit` | 12 | 36 | 11 | 86 / 700 | 100 | 98 |
| Cd 偶 AS2 | 28 | 28 | 28 | 28 | 93 / 900 | 14 | 6 |
| Cd 偶 AS3 | 22 | 23 | 23 | 23 | 63 / 1100 | 15 | 6 |

- 400 个更新轮、3,200 次轨道更新都有实际混合标志，均无追加改善。按 `SCF mix applied` 检查每次更新。
  Cd AS1、AS2、AS3 最后一次混合分别在第 34、26、16 轮。`SCF level` 的 ASF 阻尼均为零。
- 229 次正序评价中包含各自第 1 轮，11 次逆序复核不重复计样。Cd AS2 的连续评价段为 25–31，
  AS3 为 19–25。η 确认后仍分别缺 65、70 轮。各规则在已观测的后续轮均未再次失守。
  末轮可以确认，但无后续样本，漂移字段留空。
- 用逐轮 `SCF decision` 核对 `joint2` 连续计数，与原作业停止点及原因一致。A、η 的确认轮、
  后续漂移和终点差均复现 `transfer.csv`。原 `limit` 保留。

## 2. 确认后的实际变化

每行从确认轮到第 100 轮。逐根和间隔列取**全部后续轮**相对确认轮的最大变化；
混合与径向列为相位对齐后至终点的最大 L2。混合系数距离只辅助跟踪根。

| 算例与规则 | 确认轮 | 后续轮数 | 单根 Eh | 间隔 cm⁻¹ | 混合 L2 | 径向 L2 | 确认两轮最大本征残差 Eh |
|---|---:|---:|---:|---:|---:|---:|---:|
| Zn AS2 全部 | 19 | 81 | 4.73e−10 | 1.29947e−4 | 1.77e−8 | 2.45e−7 | 9.68e−10 |
| Cd AS1 η | 11 | 89 | 4.09e−10 | 1.00804e−4 | 4.04e−9 | 1.94e−8 | 3.49e−14 |
| Cd AS1 A | 12 | 88 | 5.73e−11 | 1.57693e−5 | 5.94e−10 | 2.83e−9 | 3.49e−14 |
| Cd AS1 A 加守卫 | 36 | 64 | 1.82e−12 | 5.98833e−7 | 2.22e−10 | 6.00e−13 | 2.88e−14 |
| Cd AS2 全部 | 28 | 72 | 4.37e−10 | 1.14976e−4 | 3.67e−8 | 1.50e−7 | 9.87e−10 |
| Cd AS3 `joint2` | 22 | 78 | 3.50e−10 | 8.16409e−5 | 1.15e−8 | 3.84e−7 | 9.99e−10 |
| Cd AS3 三种候选 | 23 | 77 | 1.66e−10 | 3.89241e−5 | 5.43e−9 | 1.83e−7 | 9.92e−10 |

本征残差取 $\|Hc-Ec\|_2/\|c\|_2$。共读入 2,900 个更新轮根次，其中 1,703 个与正序评价的能量、
残差及范数逐项一致。另用 Rayleigh 残差 $d$ 与同块最近**已选**根的间隔 $g$ 报告 $d/g,d^2/g$。
未补求未选根，$g$ 可能高估隔离程度，不能据此给出误差界。Cd AS2 第 6 轮无同轮评价，
该轮只报告生产残差和已选间隔。四组最大记录到的正交化后生产 Gram 偏差为 6.70e−13。

本次比较不认证谱学节点、完整变分驻定性、冻结父层或目标性质。特别是
[Cd AS0 两条方法轨迹](evidence-0065-cd-i-as0-radial-methods.md)每轮都有轨道混合，严格守卫无法覆盖。
目前保留 `joint2` 默认值，继续按方法与网格配对检查平台来源。

## 3. 复现

从 `relatom/` 运行[离线工具](../../scripts/compare_scf_stopping.py)。输入为证据 0062 已核验的回传目录及
`analysis/<case>/{trajectory,roots,quality}.csv`，输出目录须不存在。

```fish
set base ../temp/tests/scf-D-105-106.SbNo5n6X
set out (mktemp -d ../temp/tests/scf-stop.XXXXXXXX)
set cases --case $base/analysis/zn67_mrs_o_as2 $base/zn-106-6gs18uto/zn67_mrs_o_as2/auto/fixed/stdout.log
for name in cdas1 cdas2 cdas3
    set -a cases --case $base/analysis/$name $base/cd-105-caynafpb/$name/auto/fixed/stdout.log
end
set py (realpath ../relatom-workflows/.venv)/bin/python
$py -B scripts/compare_scf_stopping.py $cases --accepted-l2 5.691399765198155e-7 \
    --eta 2.7364751028832344e-7 --output-dir $out/comparison
```

本次工作区 `temp/tests/scf-stop.DgTF2JmM/` 保存 `comparison.log`、`comparison/` 下的
`summary.csv`、`sweeps.csv`、`roots.csv` 和 `build/Testing/Temporary/LastTest.log`。
两次输出逐字节一致。[回归](../../test/test_compare_scf_stopping.py)使用合成数据验证缺测、
追加混合、根身份、残差筛查、异常输入、末轮确认和中途漂移。

# isotope-line-shift

用上、下态的 [`isotope` 电子因子报告](isotope.md)计算谱线同位素位移。
将 `nucleus.nml`、两态的 `*.mcdhf.isotope-shift` 或 `*.ci.isotope-shift`
以及可选的 LSJ 标签文件放在计算目录。

两态报告中，能量、NMS 和 SMS（原子单位行及换算行）、接触密度和各阶场因子的
20 列数值字段都必须使用大写 `E` 指数，例如 `1.234567890E-003`。
遇到旧式 `D` 或 `d` 指数时，程序会指出报告路径和出错的数据段，在打开输出文件前停止。
请用当前版本的 `isotope` 或 `isotope_mpi` 重新生成旧报告。

在 `[configurations]` 核对两态来源。非默认分支另列单位和报告模式。两侧均有匹配的 LSJ 文件时才使用标签。
数值表只写入结果文件，`[Output]` 列出实际路径。非法选项导致非零退出。

```fish
"$RELATOM_BIN_DIR/isotope-line-shift"
```

在[单层配置](config.md)中用 `conf` 指定上态，`[isotope-line-shift]` 的 `lower_state` 指定下态。`source` 选择报告来源。
高阶 Seltzer 报告使用 `fitted_factors = true`，接触密度报告使用 `false`。
默认以 GHz 输出参数和能量位移，采用相对论质量位移因子。`report_mode` 可选 `para`、`ener` 或 `both`。
计算能量位移时指定两同位素质量和 `delta_r2_fm2`（⟨r²⟩₁ − ⟨r²⟩₂），或使用 `radial_moments` 和两组核参数。交换同位素顺序时，半径差也要反号。

结果写入 `上态.下态.fi`（MCDHF）或 `上态.下态.cifi`（CI）。
程序按能量确定跃迁的上下能级，谱线位移取较重同位素减较轻同位素。
[单位换算、符号和数值算例](../docs/reviews/evidence-0031-isotope-shifts.md)

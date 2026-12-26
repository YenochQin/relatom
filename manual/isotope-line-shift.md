# isotope-line-shift

用上、下态的 [`isotope` 电子因子报告](isotope.md)计算谱线同位素位移。
将 `nucleus.nml`、两态的 `*.mcdhf.isotope-shift` 或 `*.ci.isotope-shift`
以及可选的 LSJ 标签文件放在计算目录。

两态报告中，能量、NMS 和 SMS（原子单位行及换算行）、接触密度和各阶场因子的
20 列数值字段都必须使用大写 `E` 指数，例如 `1.234567890E-003`。
遇到旧式 `D` 或 `d` 指数时，程序会指出报告路径和出错的数据段，在打开输出文件前停止。
请用当前版本的 `isotope` 或 `isotope_mpi` 重新生成旧报告。

在 `[Input]` 核对两态来源、单位、报告模式和所选参数。两侧均有匹配的 LSJ 文件时才使用标签。
数值表只写入结果文件，`[Output]` 列出实际路径。非法选项会报告 `Error [Input]` 并以非零状态结束，
需要修正回答后重新运行。

```fish
"$RELATOM_BIN_DIR/isotope-line-shift"
```

1. 选择默认或自定义设置。依次输入上态和下态文件前缀，再选择是否读取 CI 报告。
2. `Have electronic factors been calculated (y/n)?` 对应场位移输入类型。
   对高阶 Seltzer 电子因子报告回答 `y`，对接触密度报告回答 `n`。
3. 默认设置同时输出参数和能量位移，用 GHz 报告并采用相对论质量位移因子。
   自定义设置可选 `para`（参数）、`ener`（能量位移）或 `both`，并选 GHz、MHz 或 meV。
4. 若计算能量位移，按提示输入核参数。半径差模式依次输入两同位素的质量（u）和
   `⟨r²⟩₁ − ⟨r²⟩₂`（fm²）。可用的径向矩模式按提示输入两同位素的质量、均方根电荷半径
   和 Fermi 模型参数。交换两同位素的输入顺序时，半径差也要反号。

结果写入 `上态.下态.fi`（MCDHF）或 `上态.下态.cifi`（CI）。
程序按能量确定跃迁的上下能级，谱线位移取较重同位素减较轻同位素。
[单位换算、符号和数值算例](../docs/reviews/evidence-0031-isotope-shifts.md)

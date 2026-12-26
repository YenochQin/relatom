# biorthtransform / biorthtransform_mpi

为不同状态之间的辐射跃迁准备双正交轨道及相应的混合系数。
准备 `nucleus.nml` 和两态各自的描述符文件对、`.wfn` 与 `.mix` 或 `.cimix`。
MPI 版先[设置工作目录](workflow.md#mpi-工作目录)，并将上述输入放在启动目录。

```fish
"$RELATOM_BIN_DIR/biorthtransform"
```

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/biorthtransform_mpi"
```

1. 选择是否使用默认设置。自定义模式可选择保存角系数缓存。
2. 选择两侧共同使用的混合系数来源，MCDHF 回答 `n`，CI 回答 `y`。
3. 按提示依次输入初态与末态的文件前缀。若在 `Transformation of all J symmetries?`
   处回答 `n`，分别输入两侧要变换的 J 值数量及列表，列表用整数 `2J` 表示。

例如对 MCDHF 的 `even` 和 `odd` 两态使用默认设置、全部对称性：

```fish
printf '%s\n' y n even odd y | "$RELATOM_BIN_DIR/biorthtransform"
```

异态运行在选择 J 对称性后显示 `[Input]`。限制变换范围时，`Initial 2J` 和 `Final 2J`
按输入使用的两倍 J 显示。`[Biorthogonal transformation]` 包含轨道旋转和两侧混合系数变换。
完成后 `[Output]` 列出结果目录、两侧轨道与混合文件、`manifest` 及本次新写的角缓存。
同态运行在 `[Input]` 说明复用原轨道和混合文件，不询问 J 选择，也不生成新的结果清单。

两侧的变换轨道、变换混合系数和 `manifest` 写入
`biorth/<初态>/<末态>/mcdhf/` 或 `biorth/<初态>/<末态>/ci/`。
原始输入更新后应重新执行变换。运行 [`transition`](transition.md) 时沿用相同的初末态顺序和来源。
同态跃迁可直接进入跃迁计算。[有序态对交接及完成清单](../docs/reviews/evidence-0033-output-file-formats.md#有序态对交接与跃迁报告)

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

在[单层配置](config.md)中指定初态、末态和两侧共同的混合来源。若只变换部分对称性，同时给出 `initial_two_j` 和 `final_two_j`，数组元素为整数 2J。

```toml
conf = "even"
mpi_tmp = "mpi_tmp"
[biorthtransform]
final_state = "odd"
source = "mcdhf"
```

异态运行在选择 J 对称性后显示 `[configurations]`。限制变换范围时，`initial_two_j` 和 `final_two_j`
按输入使用的两倍 J 显示。`[Biorthogonal transformation]` 包含轨道旋转和两侧混合系数变换。
完成后 `[Output]` 列出结果目录、两侧轨道与混合文件、`manifest` 及本次新写的角缓存。
同态运行在配置段后说明复用原轨道和混合文件，不生成新的结果清单。

两侧的变换轨道、变换混合系数和 `manifest` 写入
`biorth/<初态>/<末态>/mcdhf/` 或 `biorth/<初态>/<末态>/ci/`。
原始输入更新后应重新执行变换。运行 [`transition`](transition.md) 时沿用相同的初末态顺序和来源。
同态跃迁可直接进入跃迁计算。[有序态对交接及完成清单](../docs/reviews/evidence-0033-output-file-formats.md#有序态对交接与跃迁报告)

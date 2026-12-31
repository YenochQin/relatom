# transition / transition_mpi / transition_phase

计算电、磁多极跃迁。准备 `nucleus.nml` 和两态描述符文件对。
不同态的跃迁还需要 [`biorthtransform`](biorthtransform.md) 为同一有序态对和混合系数来源生成的结果。
同态跃迁使用该态原始的 `.wfn` 与 `.mix` 或 `.cimix`。MPI 版先[设置工作目录](workflow.md#mpi-工作目录)，
并从放置输入及双正交结果的目录启动。

```fish
"$RELATOM_BIN_DIR/transition"
```

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/transition_mpi"
```

```fish
"$RELATOM_BIN_DIR/transition_phase"
```

在[单层配置](config.md)中用 `conf` 指定初态，`[transition]` 中的 `final_state` 指定末态，`source` 选择两侧共同的混合来源。相同的前缀表示同态。
用 `multipoles = ["E1","M1"]` 等数组指定多极类型。`m1_different_j` 和 `e2_different_j` 分别控制 M1、E2 是否仅保留不同 J 的跃迁，`dump_angular_data` 控制是否保存角系数。

光速、网格和多极选项确认后，`[configurations]` 列出有序态对、多极列表和适用的 J 筛选条件。
`[Transition]` 按多极和初末态块对报告角系数进度。`Blocks i -> j` 的计数之和等于该多极本次排序的系数总数。
MPI 只累计重建分片的系数。全部复用时没有新的排序计数。

`[Output]` 只列本次写出的 CSV 和持久角缓存。输入区的 LSJ 标签提示不表示生成了标签文件。
串行与 MPI 版写出 `初态.末态.mcdhf.transition.csv` 或 `初态.末态.ci.transition.csv`。
表按发射方向列上下能级，并给出能差（cm⁻¹）、真空波长（Å）、Einstein A 系数（s⁻¹）、
加权振子强度 gf 和线强 S。电多极的两套结果分别使用 Coulomb（C）和 Babushkin（B）规范。
磁多极量写在 B 列。[CSV 列和单位](../src/apps/transition/README.md#跃迁-csv)

`transition_phase` 写 `初态.末态.mcdhf.transition.phase.csv` 或
`初态.末态.ci.transition.phase.csv`，增加带符号的 `matrix_element_C` 和
`matrix_element_B`。比较带符号结果时，应核对两套计算的能级相位约定。
[相位列与矩阵元说明](../src/apps/transition/serial/phase.md)

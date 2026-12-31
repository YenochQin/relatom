# nucleus

在[单层配置](config.md)的 `[nucleus]` 表中提供下列字段，顶层仍需指定 `conf`。程序写出
`nucleus.nml` 并保留已存在的同名文件。若 MPI 计算分开设置了启动目录和永久 I/O 目录，
将此文件放在相应程序读取核数据的目录。[MPI 工作目录](workflow.md#mpi-工作目录)

核参数通过检查后，`[configurations]` 列出核电荷、质量数、质量、自旋和核矩。仅有限核显示 Fermi 参数。
成功写出并关闭文件后，`[Output]` 列出 `Nuclear data` 路径。输入错误与文件写入错误分别标记为
`Error [Input]` 和 `Error [Output]`，已存在的文件不会被覆盖。

```fish
"$RELATOM_BIN_DIR/nucleus"
```

| 序号 | 字段 | 含义 |
| --- | --- | --- |
| 1 | `nuclear_charge` | 核电荷数 Z，以元电荷为单位。 |
| 2 | `nuclear_mass_number` | 质量数 A，输入 `0` 选择点核。 |
| 3 | `fermi_diffuseness_fm` | Fermi 分布的弥散度 a，单位 fm。 |
| 4 | `fermi_half_density_radius_fm` | Fermi 分布的半密度半径 c，单位 fm。 |
| 5 | `nuclear_mass_u` | 原子核质量，单位 u，输入 `0` 选择静止核。 |
| 6 | `nuclear_spin` | 核自旋 I，以 ℏ 为单位，半整数用小数输入。 |
| 7 | `nuclear_magnetic_dipole_moment` | 核磁偶极矩，单位为核磁子。 |
| 8 | `nuclear_electric_quadrupole_moment` | 核电四极矩，单位 b。 |

A > 0 时，a 和 c 都必须为正。点核省略第 3、4 项，仍需指定核质量。
已有核参数文件可采用 `&isodata` Fortran NAMELIST，字段可换序，名称大小写等价。
点核可省略两个 Fermi 参数，其余字段须显式给出。
[仓库样例](../data/nucleus.nml) · [RelAtom 核参数术语](../CONTEXT.md)

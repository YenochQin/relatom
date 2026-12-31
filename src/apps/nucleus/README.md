# `nucleus`

运行 `nucleus` 时从[单层配置](../../../manual/config.md)读取 `[nucleus]`。程序写出当前目录下的
`nucleus.nml`，并保留已存在的同名文件。MPI 计算将文件放在相应程序读取核参数的目录，
例如 `mcdhf_mpi` 和 `ci-solver_mpi` 使用的永久 I/O 目录。

`[configurations]` 列已确认的核参数，点核不列 Fermi 参数。只有 `nucleus.nml` 成功关闭后才显示 `[Output]`。[终端阶段与清单](../../../docs/implemented/design-0046-unified-runtime-output.md#3-各应用模板映射)

```fish
nucleus
```

| 参数 | 含义和单位 |
| --- | --- |
| `nuclear_charge` | 核电荷数 `Z`，以元电荷为单位 |
| `nuclear_mass_number` | 质量数 `A`，使用 `0` 选择点核 |
| `fermi_diffuseness_fm` | Fermi 分布的弥散度 `a`，单位 `fm` |
| `fermi_half_density_radius_fm` | Fermi 分布的半密度半径 `c`，单位 `fm` |
| `nuclear_mass_u` | 原子核质量，单位 `u`。使用 `0` 选择静止核 |
| `nuclear_spin` | 核自旋 `I`，以 `ℏ` 为单位。输入半整数时使用小数，例如 `2.5` |
| `nuclear_magnetic_dipole_moment` | 核磁偶极矩，单位为核磁子 |
| `nuclear_electric_quadrupole_moment` | 核电四极矩，单位 `b` |

质量数 `A > 0` 时，程序要求输入正的 `a` 和 `c`。选择点核时，省略这两个字段，程序写入 `0`。
两种核模型都单独读取核质量。核质量填 `0` 选择静止核。
文件由名为 `&isodata` 的 Fortran NAMELIST 组成，字段可换序，名称大小写等价，点核可省略
两个 Fermi 参数。其余字段须显式给出。完整示例见 [Suite 样例](../../../data/nucleus.nml)。

Suite 直接读取 `nucleus.nml`。文件缺失时，应用会报告所需的文件路径并终止。

项目对原子核数据和同位素性质的定义见 [Suite 核参数术语](../../../CONTEXT.md)。

# 单层 relatom.toml

同一层的各程序可共用一份配置。顶层 `conf` 是当前层完整状态名，长度为 1–127 字节，不能含点号、路径分隔符、空白或控制字符。程序按它构造文件名，不追加层号。脚本仍负责生成每层的配置、准备数据、安排执行顺序和检查作业结果。程序不读取跨层计划 `cal.toml`。

## 如何读取

除 `energy-levels` 外，所有正式计算入口采用以下规则。无参数与 `-c relatom.toml` 等价。只允许一次 `-c`，不叠加文件，不从标准输入、旧的 `config.toml`、命令行逐项选项或旧算法环境变量补充参数。仍可显式指定 `-c config.toml` 来读取内容合规的旧文件。

```fish
spin-angular
mcdhf -c "inputs/one layer.toml"
mpiexec -n 2 ci-solver_mpi --check-config
```

- 无参数启动时读取启动目录的 `relatom.toml`。`-c FILE` 可指定其他路径。缺少文件、缺少当前程序表或配置无效时，程序以非零状态退出。
- `--check-config [FILE]` 只校验配置，省略文件时检查 `relatom.toml`。它检查 TOML 语法、当前表的键、类型、范围和组合。实际文件、CSF 块数、轨道匹配、混合文件中的 ASF 数量和重启分片仍在使用数据时核验。
- MPI 由 rank 0 在进入各进程工作目录前读取配置，先同步状态，再广播当前程序的参数。数据路径沿用各程序的工作目录规则，不随配置文件所在目录改变。
- 串行和 MPI 变体共用同名表。整个文件必须符合 TOML 语法，其他程序表不参与当前程序的参数校验。`energy-levels` 保留原入口，不读取配置。
- 使用预编译 Rust 库时，需使用包含 `relatom_read_config` 和 `relatom_config_real` 的新版 `libcsf_descriptor.a`。常规 CMake 构建会重新编译有变更的读取库。

## 查看本次配置

所有读取 TOML 的程序都在标准输出的 `[configurations]` 段列出 `toml_file`、`conf` 和当前分支可选的计算参数。MPI 仅由 rank 0 打印。等号按本段最长键名对齐，长值在值列续行。浮点数最多显示 12 位有效数字，计算和科学数据文件保留原精度。

- 只列出当前分支适用的计算选项。内部常量、推导路径、基组统计、命令行诊断开关和性能设置不进入本段。`energy-levels` 保持原样。
- `spin-angular` 列出 `zero_first`。MPI 全相互作用计算还列出 `reuse`。若父层分片全部缺失，程序说明回退原因，并显示 `reuse = false`。
- 默认单根 MCDHF 只列下例七项。多根时增加 `level_weighting`，自定义加权时才打印归一化的 `level_weights`。指定一项 SCF 策略后显示同组四项；指定停止模式、启用详细诊断或指定定相时按需显示 `stopping_mode`、`correlation_phase`。非默认分支另列网格、工作容差、阻尼及相关设置。
- CI 冷启动显示适用的相互作用修正。开启 Breit 或自能修正时才列相应的频率比例或主量子数上限。重启时不重复展示从检查点恢复的固定设置。
- `--check-config` 只显示校验阶段能确定的参数；实际复用状态、轨道选择和网格等以正式运行时的记录为准。

```text
[configurations]
  toml_file              = "relatom.toml"
  conf                   = "N"

  default_settings       = true
  levels_by_block        = ["1"]

  varied_orbitals        = ""
  spectroscopic_orbitals = []
  max_iterations         = 100
```

程序不会自动生成 `.log`。如需同时在终端查看和保存标准输出，可在已准备好计算输入的目录执行下例。`tee` 创建的日志含运行信息，不能作为输入文件重放。

```fish
mcdhf -c relatom.toml | tee mcdhf.log
```

## 只校验配置

在源码根目录可用[完整测试配置](../test/application_config.toml)检查接口。该文件只用于校验参数，未提供计算数据。

```fish
mcdhf --check-config test/application_config.toml
mpiexec -n 2 ci-solver_mpi --check-config test/application_config.toml
```

## 单层示例

```toml
conf = "example_as1"

[spin-angular]
zero_first = false
reuse = false

[wfn-estimator]
previous_wfn = "example_as0.wfn"
new_add_method = "thomas-fermi"

[mcdhf]
levels_by_block = ["1-3,5", "2"]
level_weighting = "standard"
varied_orbitals = "4s,4p,4p-"
spectroscopic_orbitals = []
max_iterations = 100

[jj2lsj]
source = "mcdhf"

[hyperfine]
source = "mcdhf"
```

只需写本层使用的表。多数程序允许省略 `default_settings`，程序根据覆盖项选择分支。显式设为 `true` 时不允许需要非默认分支的选项。`false` 只覆盖指定项。布尔值用 `true` 或 `false`，实数须有限。CSF 输入默认为 `<conf>_desc.parquet` 和绑定的 `<conf>_header.toml`。核参数继续从 `nucleus.nml` 读取。

## 自旋角系数与初猜

- `[spin-angular]` 可用 `csf_descriptors`、`header` 指定文件。`zero_first` 和 `reuse` 默认均为假。前者读取 header 分区。后者仅支持 MPI 全相互作用，父层分片全部缺失时重新生成，部分缺失或校验不通过时停止。
- `[wfn-estimator]` 可用 `header` 指定轨道基。先读取 `previous_wfn` 中由 `previous_orb` 选中的轨道，再用 `new_add_method` 补齐 `new_add_orb` 中缺少的轨道。两种选择串的默认值均为 `"*"`。只给父文件表示仅投影，缺轨道时报错。无父文件时必须指定方法。输出为 `<conf>.initial.wfn`。
- 方法可选 `"file"`、`"thomas-fermi"`、`"hydrogenic"` 或 `"shifted-hydrogenic"`。`file` 需要 `new_add_wfn`，缺失项再用 TF 补齐。前两种方法可开启 `allow_hydrogenic_fallback`。最后一种方法必须给 `z_shift`。
- `[[wfn-estimator.revisions]]` 依次重估 `orbitals` 选中的轨道。每轮独立指定上述来源。修订时实际使用屏蔽氢的轨道须在 `screening_constants` 中按选择顺序各给一个数。

## MCDHF 和 CI

两者都要求 `levels_by_block` 按 CSF 对称块顺序各给一串编号，每块至少一个根，编号从 1 开始，范围含两端。上例依次选第一块的 1、2、3、5 和第二块的 2。

### [mcdhf]

| 键 | 取值与缺省 |
| --- | --- |
| `varied_orbitals`、`spectroscopic_orbitals` | 必填变分串按更新顺序给出，显式空串 `""` 表示冻结全部轨道，光谱轨道字符串数组默认为空。 |
| `level_weighting`、`level_weights` | 默认 `standard`，也可用 `equal` 或 `user`。多根 `user` 按展开顺序给出正权重数组。单根自动使用单位权重。 |
| `max_iterations` | 正整数，默认 100。 |
| `multiplier_policy`、`orbital_damping` | 默认 `smooth`、`adaptive`。前者也可用 `hybrid`、`sum`，后者也可用 `relative`、`consecutive` 或 `fixed=0.25`，固定值在 [0,1) 内。 |
| `extra_updates`、`radial_protection` | 默认 `scaled`、`standard`。前者也可用 `extended` 或非负整数，后者可用 `guarded`。 |
| `detailed_scf`、`stopping_mode` | 停止模式独立选择 `legacy`、`joint`、`joint2` 或 `fixed`，默认 `joint`。逐轮诊断由 `_diag` 读取 `detailed_scf = true`。 |
| `correlation_phase` | 可用 `overlap` 或 `origin`。省略时在确定 EOL 和正交化设置后决定。 |
| `working_tolerance`、`relative_extremum_cutoff` | 默认分别为最终步长六次方和 0.05。 |
| `radial_methods`、`suppress_radial_inversion` | 四个选择串分别对应方法 1–4，空串跳过。后者是增加抑制反转的选择串。仅作用于变分轨道。 |
| `orbital_damping_factor`、`damping_orbitals` | 绝对值大于 0 且小于 1，默认作用于全部变分轨道。负值保持阻尼幅度。 |
| `mixing_damping_factors` | 实数或每根一个实数的数组，默认全零。 |
| `orbital_updates_per_scf_iteration`、`minimum_radial_solver_iterations` | 前者可覆盖额外更新策略，后者默认 3。 |
| `enforce_orbital_orthogonality`、`orthogonalization_order` | 默认逐次正交化。顺序 1 按更新顺序，2 按自洽程度。 |
| `spin_angular_read_batch`、`spin_angular_trace`、`spin_angular_verify` | MPI 读取选项，批量为 1–262144，默认 65536。两个诊断开关默认关闭，仅 `mcdhf_mpi_diag` 可以开启，只读回放时须关闭。 |

### [ci-solver]

冷启动必须给出 `breit`、`vacuum_polarization` 和 `self_energy`。启用自能时须给出 `self_energy_max_n`（0–8）。`transverse_photon_frequency_scale` 默认 1.0，原脚本的缩放需显式指定。`normal_mass_shift`、`specific_mass_shift` 和 `zero_first` 默认关闭。可覆盖 `speed_of_light_au`。全相互作用冷启动可设置 `save_matrix_source` 和相对于启动目录的 `reuse_matrix`。

```toml
conf = "example_as1"
[ci-solver]
levels_by_block = ["1-3,5", "2"]
breit = true
transverse_photon_frequency_scale = 1e-6
vacuum_polarization = true
self_energy = true
self_energy_max_n = 3
```

重启时用 `restart = true`、`levels_by_block` 和 `self_energy` 替换冷启动设置。自能开关须与保存的矩阵相同。MPI 重启需要匹配的进程布局和完整分片。

## 展开与性质程序

`source` 必填。`"ci"` 读取 `<conf>.cimix`，`"mcdhf"` 读取 `<conf>.mix`。

- `[jj2lsj]` 供 `jj2lsj_omp` 使用。`unique_labeling` 和 `all_levels` 默认开启。关闭后者时，`levels_by_block` 按每块中已存 ASF 的位置选择，空串跳过整块，至少保留一项。若保存根 1 和 5，位置 2 对应根 5。
- `max_omitted_percent`、`coefficient_threshold`、`reporting_weight_threshold` 默认分别为 1.0、0.005、0.001。`write_csf_list` 和 `write_ls_expansion` 默认关闭。允许遗漏百分数为零时省略系数截断和这两个开关，程序使用角容差的平方并强制输出两份文件。`d_shell_label_convention` 可取 0 或 1，默认 1。
- `[hyperfine]` 和 `[gj]` 只需来源。`[isotope]` 可设置 `higher_order_field_shift`、`save_angular_cache`，默认均关闭。已有有效角系数缓存仍会复用。`[radial-density]` 用 `order = 1` 按主成分排序，默认 2 按占据数排序。
- 以上四个性质程序的 MPI 版仅允许默认设置。串行版还可指定光速、网格、调试和 `first_order_csf_cutoff`。

## 计算选项迁移

将原来逐项传给可执行文件的设置放入相应程序表。以程序名为表名，省略 `_mpi` 或 `_omp`。`transition_phase` 使用 `[transition]`。下列整数和字符串取值由同一 TOML 读取器校验。

| 程序表 | 字段及取值 | 缺省值与适用范围 |
| --- | --- | --- |
| `spin-angular` | `window_power` 为 1–23，`reuse_cache_mib` 为 0–4096 | 窗口幂 20。缓存仅串行，0 MiB 关闭。 |
| `mcdhf` | `density_mode` 取 `block` 或 `direct`。`potential_index` 取 `scan`、`lookup`、`bitmap` 或 `both` | `block`、`both` |
| `mcdhf`、`ci-solver` | `davidson_profile` 取 `default` 或 `compact` | `default`，直接对角化边界不变 |
| `jj2lsj` | `serial`、`post_serial` | 默认均为 `false`。前者限制整个转换使用一个线程，后者只限制后处理。 |
| `isotope` | `index_method` 取 `d1` 或 `d2`。`index_budget` 取 `legacy` 或 `shared` | 仅 MPI，默认 `d1`、`legacy` |
| `biorthtransform` | `batch_size` 为正整数，`budget` 取 `legacy` 或 `coordinated` | 4096、`legacy` |
| `transition` | `batch_size` 为 0–357913941 的整数 | 8192，0 直接使用暂存文件 |

调度器分配、进程数、OpenMP 线程数、工作目录和内存授权仍由运行环境管理。`RELATOM_MEMORY_POLICY` 和各项内存上限仍生效。额外内存报表、计时和轨迹由[独立诊断程序](build.md#诊断程序)生成。

## 光速、网格和调试

诊断程序读取同一表，使用同样的默认文件和 `-c` 规则。正式程序收到已启用的逐轮诊断、跟踪、核验、非空 `debug` 或 `debug_file` 时会报错并提示诊断程序。串行 `transition_diag` 和 `transition_phase_diag` 支持 `debug = ["bessel", "angular_coefficients"]`，只有启用调试项时才能指定 `debug_file`。

各程序独立应用核模型默认值，再覆盖本表中的 `speed_of_light_au`、`grid.radial_grid_scale`、`grid.transformed_grid_step`、`grid.asymptotic_grid_step` 和 `grid.radial_point_count`。请保持初猜与求解使用的网格一致。

估算器、MCDHF 和上述串行性质程序的 `_diag` 版本接受 `debug_file` 和字符串数组 `debug`。共用标志为 `machine_constants`、`physical_constants`、`radgrd`、`nucpot`、`lodcsl`。估算器另有 `tfpot`。串行性质程序另有 `lodrwf`，超精细和 gj 可选 `t_coefficients`，同位素和密度可选 `v_coefficients`。MCDHF 还支持 `fndblk`、`hamiltonian`、`eigenvectors`、`lodrwf`、`i_integrals`、`slater_integrals`、`solve_progress`、`orbitals_each_solve`、`orbitals_each_scf`、`orbitals_converged`、`exchange_composition`、`exchange_table`、`direct_composition`、`direct_table`、`t_coefficients` 和 `v_coefficients`。

## 双状态程序及工具

- `[biorthtransform]` 和 `[transition]` 使用 `conf` 作初态，必填 `final_state` 和 `source`。两者都可覆盖光速、网格和 `dump_angular_data`（默认开启）。双正交变换可同时指定整数数组 `initial_two_j` 和 `final_two_j`，单位为 2J。跃迁必填 `multipoles` 字符串数组，取 E1–E9、M1–M9。选中 M1 或 E2 时可设置 `m1_different_j`、`e2_different_j`。`transition_phase` 共用跃迁表。
- `[isotope-line-shift]` 用 `conf` 作上态，必填 `lower_state`、`source` 和布尔值 `fitted_factors`。`report_mode` 为 `para`、`ener` 或默认的 `both`。`units` 为 GHz（默认）、MHz 或 meV。`relativistic_mass` 默认开启。计算位移时给出 `mass_1_u`、`mass_2_u` 和 `delta_r2_fm2`（同位素 1 减 2）。若设 `radial_moments = true`，改用 `isotope_1` 和 `isotope_2` 两个数组，依次填质量、均方根半径、皮厚、ω、β20 和 β40。
- `[nucleus]` 使用 `nuclear_charge`、`nuclear_mass_number`、`nuclear_mass_u`、`nuclear_spin`、`nuclear_magnetic_dipole_moment` 和 `nuclear_electric_quadrupole_moment`。质量数大于零时另填 `fermi_diffuseness_fm`、`fermi_half_density_radius_fm`。输出仍为 `nucleus.nml`。
- `[wavefunction-quality]` 使用 `conf` 选状态，必填 `input_dir`、`output_dir`，唯一模式为 `inspect`。
- `[wfn-merge]` 必填 `mode`、`report_dir`。`select` 需要 `input`、`map`、`output`。`verify` 需要 `input`、`header`、`descriptor`。`inspect` 和 `merge` 使用 `base` 及按顺序排列的 `[[wfn-merge.sources]]`，每项含 `path`、`map`。`merge` 另需 `header`、`output`，`inspect` 可选 `header`。

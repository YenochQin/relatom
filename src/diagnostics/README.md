# 独立诊断程序

[构建说明](../../manual/build.md#诊断程序) · [计算参数](../../manual/config.md) · [构建目标](CMakeLists.txt)

正式程序从 `bin/` 启动。开启 `RELATOM_BUILD_DIAGNOSTICS` 或开发测试时，CMake 将独立的诊断入口放在 `bin/diagnostics/`，对应程序名后加 `_diag`。`cmake --install` 只安装正式产物。按需启用串行或 MPI 后，对应诊断目标才会出现。

## 参数与输出

旧 GRASP 的 `debug`、`debug_file` 和 `fort.99` 输出已移除。两种入口默认从启动目录读取 `relatom.toml`。指定文件使用 `-c FILE`，诊断工具的附加输出选项放在它之后。MPI 由 rank 0 读取配置并广播。`--check-config [FILE]` 只校验配置，`--help` 只显示用法。控制算法、输入数据和输出状态的字段属于相应的程序表。额外的诊断输出不会改变停止条件、截断值或内存授权。

| 程序 | 诊断入口和用途 |
| --- | --- |
| `spin-angular`、`spin-angular_mpi` | [诊断工具](../apps/spin-angular/README.md#诊断与基准选项)用 `--timings FILE`、`--timing-detail`、`--presort-records FILE` 记录计时与排序前系数。串行的 `--reuse-stats FILE` 需要 `reuse_cache_mib` 为正。 |
| `wfn-estimator` | 估算器与正式入口共用初猜和正交化路径，保留[节点跟踪](lib/core/radial_node_count.f90)。 |
| `mcdhf`、`mcdhf_mpi` | [逐轮数据、快照、回放和保存态评价](../apps/mcdhf/README.md#停止模式和逐轮诊断)由独立入口安排。`detailed_scf = true` 开启详细输出，`stopping_mode` 独立生效。串行可用 `--timings FILE`，两版可用 `--spin-angular-verify`，MPI 还支持 `--spin-angular-trace`。 |
| `ci-solver`、`ci-solver_mpi` | [CI 记录](apps/ci-solver/common/ci_profile.f90)跟踪存储和磁盘乘法。`RELATOM_CI_ROW_COUNTS=1` 在全相互作用独立冷算时启用[按行容量统计](../../scripts/README.md#ci-capacity)。MPI 的 `RELATOM_DAVIDSON_CHECKS=1` 开启[矩阵乘积与子空间验证](lib/mpi/mpi_davidson_checks.f90)。正式求解仍检查真实残差与失败状态。 |
| `biorthtransform`、`biorthtransform_mpi` | `RELATOM_BIORTH_PROFILE` 选择[缓存、变换和向量记录](apps/biorthtransform/common/biorthogonal_profile.f90)。 |
| `transition`、`transition_phase`、`transition_mpi` | 保留独立运行统计。串行入口另有[双正交重叠输出](apps/transition/serial/calculate_biorthogonal_overlap.f90)。 |
| `hyperfine`、`gj`、`isotope`、`radial-density` 及各自的 MPI 版 | 保留内存记录及各程序独立的计时功能。各程序能接受的设置仍受[单层表](../../manual/config.md#光速网格和独立诊断)约束，MPI 性质程序仅接受默认径向设置。 |
| `jj2lsj_omp` | `JJ2LSJ_PROFILE=1` 启用[各阶段计时](apps/jj2lsj/jj2lsj_profile.f90)。`serial` 和 `post_serial` 属于 `[jj2lsj]`。 |

`nucleus`、`isotope-line-shift`、`wavefunction-quality` 和 `wfn-merge` 各自执行输入生成、谱线计算、质量评价或文件交接校验。它们的结果和错误报告属于正式功能。`energy-levels` 单独保留原有调用方式。这五个程序没有额外的诊断可执行文件。

## 代码边界

- [正式应用](../apps/)经由各自的普通模块调用数值实现。应用层的输入检查、物理可行性判断、重启身份核验、SCF 停止和错误处理在所有构建中生效。
- 本目录的 CMake 清单按文件名选择相同接口的诊断实现。数值核使用同一源码。Fortran 模块按目标分目录生成，目标之间不共享同名模块的搜索路径。[自旋角诊断程序](apps/spin-angular/CMakeLists.txt)单独列出共用模块和串行、MPI 入口。
- [配置选择](lib/core/config_options.f90)只处理诊断工具参数。没有通过预处理宏、拼接源文件或在正式过程上附加调试形参选择程序用途。MPI 传输与 OpenMP 本身的编译设置独立于这些入口。
- [构建图检查](../../test/test_application_layout.py)、[启动契约](../../test/test_toml_entry.py)和[安装检查](../../test/test_base_install.py)分别覆盖源码归属、默认与显式路径、无效输入以及旧模块清理。[迭代上限对照](../../test/f2018/check_davidson_limit.py)比较两套 Davidson 实现返回的数据。

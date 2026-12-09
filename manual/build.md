# 构建与安装

从 RelAtom 仓库根目录执行本页命令。工作区中的构建目录放在 `../temp/tests/` 下。
独立检出时可将 `build_dir` 设为另一个源码树之外的路径。

## 准备工具链

| 依赖 | 要求 |
| --- | --- |
| GNU Fortran | 15 或更新版本。服务器构建用 16，严格验收使用 16.2 系列告警基线。 |
| CMake | 3.31 或更新版本。 |
| BLAS/LAPACK | LP64 接口，Fortran 整数为 32 位。 |
| Rust、Cargo 和 C 编译器 | Rust/Cargo 最低 1.99.0。Cargo 构建仓库自带的 CSF reader，Zstd 依赖使用 C 编译器。 |
| Fortran MPI | 构建 MPI 程序时需要兼容的 MPI 库及 `mpi_f08`。Open MPI 的 `mpifort` 应使用所选 GNU Fortran。 |

Cargo 按锁文件解析依赖，默认允许下载缺失的包。先准备好本地缓存后，可在配置时加入
`-DGRASP_CSF_READER_OFFLINE=ON`。`rcsfs` 用于生成 V3 描述符或测试夹具，
构建生产 reader 所需的 Rust 源码随仓库提供。

## 配置、编译与设置路径

加载目标主机的编译器、Open MPI 和 BLAS/LAPACK 环境。若编译器命令是 `gfortran-16`，
将下例第一行的 `gfortran` 替换为 `gfortran-16`。核对两条版本命令均报告 GNU Fortran 16。

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC "$FC"
$FC -dumpfullversion
mpifort -dumpfullversion

set build_dir ../temp/tests/relatom-gf16
./configure.sh --build-dir "$build_dir" -DBUILD_TESTING=OFF
cmake --build "$build_dir" --parallel 4
set -gx RELATOM_BIN_DIR (realpath "$build_dir/bin")
```

在同一个 fish 会话中进入计算目录，手册中的 `"$RELATOM_BIN_DIR/程序名"` 就会使用这次构建。
在新的会话中重新设置 `RELATOM_BIN_DIR` 为该 `bin/` 的绝对路径。RelAtom Workflows
也可通过 `server_settings.relatom_bin_dir` 指定此目录。

`configure.sh` 默认启用串行、MPI 和 jj2lsj 的 OpenMP 支持。
只构建无 MPI 的程序时，为另一个构建目录传入 `--no-mpi`。
`--no-openmp` 关闭 jj2lsj 的线程支持，`--no-serial` 省略由
`GRASP_BUILD_SERIAL_APPS` 控制的应用，其中包括 `wfn-estimator`。
重新配置时请重传这些选项。切换编译器时使用新的目录。

`-DBUILD_TESTING=OFF` 只构建生产程序。按 README 稀疏检出时，配置会自动关闭开发测试。

直接调用 CMake 时，传入 `-DCMAKE_Fortran_COMPILER="$FC"`，并用
`-DGRASP_BUILD_SERIAL_APPS=ON` 启用普通串行应用。`configure.sh` 的 MPI 构建
默认选择 Open MPI 的 `osc/sm` 组件，运行时显式设置的 `OMPI_MCA_osc` 优先。
若需沿用 MPI 自身的组件选择或使用其他 MPI 实现，配置时传入
`-DGRASP_OPENMPI_OSC_SM=OFF`。
[旧程序名与现行可执行文件名对照](../docs/implemented/design-0005-program-naming.md)

## 可选安装

```fish
cmake --install "$build_dir"
set -gx RELATOM_BIN_DIR (realpath "$build_dir/install/bin")
```

安装默认写入构建目录下的 `install/`，可在配置时用 `--prefix` 自定义。
构建产物也可从构建目录的 `bin/` 直接运行。默认构建配置为 `f2018-release`。

## 开发测试与严格验收

使用完整源码树运行开发测试。完整检出在新建构建目录时默认启用 `BUILD_TESTING`。
已有生产构建目录若要启用测试，请用 `-DBUILD_TESTING=ON` 重新配置并编译，再运行 `ctest`。
生成描述符的测试用例需要支持 V3 的 `rcsfs`，可将其放在 `PATH` 或传入
`-DRCSFS_TEST_CLI=/path/to/rcsfs`。工作区内可用 `-DPython3_EXECUTABLE`
指定 `relatom-workflows/.venv/bin/python` 的绝对路径。

`f2018-check` 和 `f2018-audit` 要求启用开发测试，见 [Fortran 2018 测试说明](../test/f2018/README.md)。
完整源码树也提供[网格补丁工具说明](../scripts/README.md)
和[共同参数说明](../docs/implemented/design-0003-shared-grid-parameters.md)。

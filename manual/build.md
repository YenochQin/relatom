# 构建与安装

## 获取源码

首次安装时，在准备存放仓库的目录中浅克隆 `main` 分支。初次克隆只下载最新一次提交，
完整检出该版本的所有文件，包括 `rust/` 和 `test/`。

```fish
git clone --depth 1 --branch main https://github.com/YenochQin/relatom.git
and cd relatom
```

已有独立克隆的 `main` 分支可在仓库根目录运行 `git pull --ff-only` 更新源码。

以下命令均从 RelAtom 仓库根目录执行。工作区中的构建目录放在 `../temp/tests/` 下。
独立检出时可将 `build_dir` 设为另一个源码树之外的路径。

## 准备工具链

| 依赖 | 要求 |
| --- | --- |
| Fortran | Intel oneAPI `ifx`、AMD AOCC `aof` 或 GNU Fortran 15 及以上版本。服务器与严格验收用 GNU 16。 |
| CMake | 3.31 或更新版本。 |
| BLAS/LAPACK | LP64 接口，Fortran 整数为 32 位。 |
| Rust、Cargo 和 C 编译器 | Rust/Cargo 最低 1.99.0。Cargo 构建仓库自带的 CSF reader。Zstd 和 `energy-levels` 的 POSIX 文件检查使用 C 编译器。 |
| Fortran MPI | 构建 MPI 程序需要匹配所选编译器的 `mpi_f08`、MPI 库和启动器。 |

Cargo 按锁文件解析依赖，默认允许下载缺失的包。先准备好本地缓存后，可在配置时加入
`-DGRASP_CSF_READER_OFFLINE=ON`。`rcsfs` 用于生成 V3 描述符或测试夹具，
构建生产 reader 所需的 Rust 源码随仓库提供。

## 多个 Fortran 构建共用 Rust 库

[rust/](../rust/README.md) 是独立的 Cargo 包。CMake 仍负责构建和链接 Fortran 程序。
同一父目录下的构建默认共用 `.relatom-rust/`。例如，`../temp/tests/relatom-gnu`
和 `../temp/tests/relatom-debug` 都使用 `../temp/tests/.relatom-rust/`。
如果构建目录分散在不同位置，给它们指定同一个私有缓存目录。

```fish
set rust_cache "$PWD/../temp/tests/relatom-rust-cache"
set release_dir ../temp/tests/relatom-release
set debug_dir ../temp/tests/relatom-debug
./configure.sh --gnu --build-dir "$release_dir" --rust-cache-dir "$rust_cache"
and cmake --build "$release_dir" --target csf_descriptor_build
and ./configure.sh --gnu --debug --build-dir "$debug_dir" --rust-cache-dir "$rust_cache"
and cmake --build "$debug_dir" --parallel 4
```

上例先单独构建 Rust 静态库，再编译 Debug 程序。Debug 配置需要完整源码树。
常规构建可以直接编译全部程序。直接使用 CMake 时传入
`-DGRASP_RUST_CACHE_DIR="$rust_cache"`。配置摘要中的 `Rust cache` 显示实际路径。

- 配置阶段检查 Rust 工具链、输入指纹和静态库的 SHA-256，报告 `reuse` 或 `build on demand`。
  构建阶段再次检查，缺失或校验失败时才调用 Cargo 编译。命中缓存仍需安装 Rust 和 Cargo。
- 只改 Fortran 编译选项、Debug/Release 或 MPI 开关时，共用同一份 Rust Release 库。
  Rust 源码、Cargo 清单、锁文件、工具链版本或 `RUSTFLAGS` 改变会重新匹配缓存。
- 每个构建保留自己的 `lib/libcsf_descriptor.a`。清理单个构建会保留共享缓存。
  旧版构建目录内的 Cargo 产物不会自动导入，新缓存首次使用时需编译一次。
  缓存仅供可信的本机环境使用，切换系统 SDK 或本机 CPU 优化环境时可另选目录。

## 配置、编译与设置路径

### 自动选择

在新目录配置 Release 时，`configure.sh` 按 Linux 主机的 CPU 厂商选择工具链。
先加载目标环境，自动选择时请保持 `FC` 未设置。配置摘要列出编译器、数学库、MPI 包装器和启动器。

| CPU | 优先组合 | MPI |
| --- | --- | --- |
| Intel | `ifx` + MKL 顺序版 LP64 | 优先 `mpiifx` 和同目录的 Intel MPI 启动器 |
| AMD | `aof` + AOCL 的 BLIS、libFLAME LP64 | 使用为 `aof` 编译的 MPI |
| 其他或无法识别 | `gfortran` + CMake 找到的 LP64 BLAS/LAPACK | 使用匹配的系统或环境 MPI |

```fish
set build_dir ../temp/tests/relatom-auto
./configure.sh --build-dir "$build_dir" -DBUILD_TESTING=OFF
and cmake --build "$build_dir" --parallel 4
and set -gx RELATOM_BIN_DIR (realpath "$build_dir/bin")
```

厂商编译器、数学库、LP64 接口、所需的 MPI 或 OpenMP 检查失败时，自动配置回退到 GNU，
保留所请求的程序范围。首次尝试的日志保存在构建目录的 `configure-oneapi.log` 或
`configure-aocc.log`。编译阶段的错误和已有构建目录均不会触发自动切换。

### 指定工具链

仅支持下列三种组合，其他组合请自行测试。根据需要选择一条命令，显式指定后不再按 CPU 选择或回退。

```fish
./configure.sh --oneapi --build-dir ../temp/tests/relatom-ifx
./configure.sh --aocc --build-dir ../temp/tests/relatom-aof
./configure.sh --gnu --build-dir ../temp/tests/relatom-gnu
```

- `--oneapi` 选择 `ifx`、Intel MPI 的 `mpiifx` 和 oneMKL 顺序版。
- `--aocc` 选择 `aof`、用 `aocc` 套件编译的 Open MPI 和 AOCL。默认使用 ST，指定 MT 目录时选择 `AOCL_mt`。
- `--gnu` 选择 `gfortran` 和用 GNU 套件编译的 Open MPI，由 CMake 自动查找 LP64 BLAS/LAPACK。
  配置摘要中的 `All` 表示自动查找，`Linked libraries` 列出实际选中的库。
  如需限定实现，可追加 `-DBLA_VENDOR=FlexiBLAS` 等参数。使用 FlexiBLAS 时需提供
  可供链接的前端库，运行时再由 FlexiBLAS 选择后端。

自定义安装时，将编译器和 MPI 的 `bin` 目录加入 `PATH`，按需设置 `MKLROOT` 或 `AOCL_ROOT`。
可用 `-DMPI_HOME="$mpi_prefix"` 指定 MPI 安装前缀。脚本检查 Open MPI 包装器的原始编译器，
再由 CMake 验证 `mpi_f08`。仅设置 `OMPI_FC=aof` 无法转换由 `gfortran` 编译的 `mpi_f08.mod`。
若环境中有多套 MPI，按配置摘要中的 fish 命令将所选 MPI 的 `bin` 和库目录分别放在
`PATH` 与 `LD_LIBRARY_PATH` 首位，避免启动时载入系统的另一套同名库。
没有兼容 MPI 时可用 `--no-mpi` 构建串行和 OpenMP 程序。

如需自行测试其他组合，可继续用 `--toolchain oneapi`、`--toolchain aocc`、`--toolchain gnu`
或 `-DCMAKE_Fortran_COMPILER` 选择编译器，并用 `-DBLA_VENDOR` 指定
[CMake 库名](https://cmake.org/cmake/help/v3.31/module/FindBLAS.html)。
编译器选择选项与上述三种预设分开使用。显式选择编译器优先于 `FC`。切换工具链、数学库或 MPI 实现时请使用新目录。

### GNU 16 服务器

加载 GNU、匹配的 Open MPI 和可用的 LP64 BLAS/LAPACK 环境。若编译器命令是 `gfortran-16`，
将下例第一行的 `gfortran` 替换为 `gfortran-16`。核对两条版本命令均报告 GNU Fortran 16。

```fish
set -gx FC (command -v gfortran)
set -gx OMPI_FC "$FC"
$FC -dumpfullversion
mpifort -dumpfullversion

set build_dir ../temp/tests/relatom-gf16
./configure.sh --gnu --build-dir "$build_dir" -DBUILD_TESTING=OFF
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

只构建生产程序时，显式传入 `-DBUILD_TESTING=OFF` 关闭开发测试。

直接调用 CMake 时，传入 `-DCMAKE_Fortran_COMPILER="$FC"`，并用
`-DGRASP_BUILD_SERIAL_APPS=ON` 启用普通串行应用。CMake 根据编译器选择数学库，
CPU 自动选择和 GNU 回退由 `configure.sh` 实现。脚本仅在检测到 Open MPI 时默认启用
`osc/sm`，运行时显式设置的 `OMPI_MCA_osc` 优先。配置时传入
`-DGRASP_OPENMPI_OSC_SM=OFF` 可沿用 Open MPI 自身的组件选择。
[旧程序名与现行可执行文件名对照](../docs/implemented/design-0005-program-naming.md)

## 诊断程序

`BUILD_TESTING=ON` 会构建开发测试及独立诊断程序。只需要诊断程序时，可在源码根目录运行以下命令。

```fish
set build_dir ../temp/tests/relatom-diagnostics
./configure.sh --build-dir "$build_dir" -DBUILD_TESTING=OFF -DRELATOM_BUILD_DIAGNOSTICS=ON
and cmake --build "$build_dir" --parallel 4
and set -gx RELATOM_BIN_DIR (realpath "$build_dir/bin")
```

诊断程序位于 `$RELATOM_BIN_DIR/diagnostics/`，文件名是对应正式程序名加 `_diag`。仅构建自旋角诊断时可改用 `RELATOM_BUILD_ANGULAR_DIAGNOSTICS=ON`。诊断程序、诊断库、测试程序及它们的模块都不随 `cmake --install` 安装。部署诊断任务时需显式提供所需的可执行文件。[诊断程序及验证入口](../src/diagnostics/README.md) 列出各项能力和检查方法。

## 可选安装

```fish
cmake --install "$build_dir"
set -gx RELATOM_BIN_DIR (realpath "$build_dir/install/bin")
```

安装默认写入构建目录下的 `install/`，可在配置时用 `--prefix` 自定义。
构建产物也可从构建目录的 `bin/` 直接运行。默认构建配置为 `f2018-release`。

## 开发测试与严格验收

按本页命令浅克隆后，新建构建目录时默认启用 `BUILD_TESTING`。
已有生产构建目录若要启用测试，请用 `-DBUILD_TESTING=ON` 重新配置并编译，再运行 `ctest`。
生成描述符的测试用例需要支持 V3 的 `rcsfs`，可将其放在 `PATH` 或传入
`-DRCSFS_TEST_CLI=/path/to/rcsfs`。工作区内可用 `-DPython3_EXECUTABLE`
指定 `relatom-workflows/.venv/bin/python` 的绝对路径。

`ifx` 和 `aof` 支持 `f2018-release` 及通用开发测试。使用 GNU 特有编译选项的独立探针仅在 GNU 下注册。
`--debug`、`f2018-check` 和 `f2018-audit` 使用 GNU Fortran 并要求启用开发测试。
严格验收使用 GNU 16.2 系列告警基线，见 [Fortran 2018 测试说明](../test/f2018/README.md)。
完整源码树也提供[网格补丁工具说明](../scripts/README.md)
和[共同参数说明](../docs/implemented/design-0003-shared-grid-parameters.md)。

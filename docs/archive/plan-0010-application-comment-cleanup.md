# Suite 应用与共享库源码注释清理计划

2026-12-03 整理应用范围，2026-12-04 扩展至共享库。首轮批次以 Suite `6727ace0` 的本地工作树为基准。后续批次各自记录实际源码和验证结果。

## 归档状态

**2026-12-04 归档。** 注释清理已覆盖 19 个应用目录和全部 13 个共享库目录。最后一批 `mpi` 已完成有效源码对照，Check 和 Audit 各通过 30 项定向 CTest。

完整警告基线的配置矩阵复核仍待进行，各批尚待复核的条目见下文。

## 范围

范围包括 `src/apps/` 的生产入口和 `src/lib/` 中由 Suite 维护的库源码。应用按程序族执行，覆盖同一目录内的串行、MPI 和 OpenMP 变体。共享库按实际 CMake 目标和调用关系执行，覆盖 Fortran 实现、原生描述符读取器的 Rust 源码及 C 接口头文件。以 CMake、Cargo 和测试注册为准，兼顾仍使用的 Makefile、构建脚本和直接关联的 README 段落。`archive/` 中的归档源码另有维护范围。

[应用命名与目标归属](../implemented/design-0005-program-naming.md) · [共享库命名与归属](../implemented/design-0006-shared-library-naming.md)

| 处理 | 准则 |
| --- | --- |
| 删除 | 失效的例程名、变量名和文件格式说明，已注释掉的旧实现与调试语句，历史修订记录、普通作者署名及相关文献条目。 |
| 更新 | 仍有用途但描述过时的注释。按定义及调用路径核实公共接口、矩阵与数组布局、数值公式、输入格式、缓存或续算行为，以及各 rank 的数据所有权和归约顺序。 |
| 保留 | 版权、许可和免责声明原文，仍有效的算法依据、单位、边界条件及分组说明。保留 FFI 的所有权、生命周期和错误返回约定。字符串、编译或预处理指令、构建参数、日志输出和交互提示均属于有效内容。 |

清理批次的交付范围为注释、直接关联的文档及确受影响的校验记录。扫描时发现的实现缺陷、接口变动或数值修正单独登记。共享过程已经迁移时，按现行定义核实应用中的说明。[共用过程迁库记录](plan-0007-shared-application-procedures.md)

## 每批执行流程

1. **建立基准。** 从 Suite 根目录记录 HEAD、目标目录的 Git 状态、CMake 目标和适用的 CTest。
   把实际工作树里的目标文件副本放进工作区的 `temp/tests/`，作为注释清理前的对照。
   核对现有差异，保留进行中的功能修改。
2. **扫描并按调用路径核实。** 查找历史署名、文献、废弃代码、旧符号和重复说明。
   对照当前调用方、输入输出及相关串行、MPI 和 OpenMP 分支，再逐段删除或改写。
   共享库以过程定义和实际消费者为准，确认同一源码是否同时编入库、应用或测试夹具。
   通过 README 查找现行说明，必要时移除过时的独立署名或文献条目。
3. **验证有效源码相同。** 逐文件比较清理前后的 Fortran 有效语句，保留字符串字面量、续行和 `!$OMP` 等编译指令。
   识别字符串中的感叹号及成对引号后才能剥离普通注释。
   Rust 和 C 头文件按相应语言的词法规则比较有效记号。保留 Rust 文档注释中的可执行示例和编译所用属性，以及 C 预处理指令、宏续行和记号边界。
   核对文件清单、格式字面量、条件编译和生成的目标列表。
   对构建脚本中的旧注释，比较清理前后的实际生成结果。
   复核期间出现的并行修改时，逐项确认归属并在批次记录中列出。
   运行限定路径的 `git diff --check`。
4. **同步受影响的校验记录。** 受 SHA-256 溯源保护的应用和库文件即使只修改注释，也要在现有哈希链后追加已核对的前后摘要，并运行溯源与防篡改测试。
   诊断基线涉及当前批次时，用实际 GNU Fortran Check/Audit 编译结果核对行号、列、消息和次数。
   注释导致的行号移动按已确认位置更新，保留原有警告预算和其他程序的记录。
   依据实测并审查后的差异更新基线。
   涉及完整配置矩阵时使用现有的候选基线流程。
   [当时的 MCDHF 溯源检查](../../test/archive/check_upstream.py) · [注释清理快照](../reference/rmcdhf_app_comment_cleanup_snapshot.json) · [警告基线说明](../../test/f2018/README.md)
5. **构建并运行定向回归。** 用 GNU Fortran 16 构建本批修改的库或应用目标及所选测试的依赖。
   共享库按实际涉及的接口和数据路径选取直接单测与代表性消费者，在 `temp/tests/` 下运行相应的串行、MPI 和 OpenMP 现有用例。
   MPI 测试按现有用例采用对应 rank 数。
   描述符读取器另跑现有 Rust 测试及 Fortran 调用方的定向回归。注释批次的验收采用有效源码对照、定向构建和定向回归。
   [CTest 注册](../../test/CMakeLists.txt) · [F2018 测试注册](../../test/f2018/CMakeLists.txt)
6. **记录结果。** 列出范围、保留或改写的关键说明、有效源码对照结果、诊断差异、测试和未核定事项。
   标明源码基准及本地测试路径。
   构建与小型回归验证程序行为，物理精度、收敛及生产性能仍采用各自的验收记录。

## 运行示例

在 Suite 根目录用 `rdensity` 批次验证工作流。其他批次替换目标、夹具和 CTest 名称，沿用同一工作区目录约定。

```fish
set -l app_dirs src/apps/rdensity
mkdir -p ../temp/tests
set -l batch_dir (mktemp -d (realpath ../temp/tests)/rdensity-comments.XXXXXX)
or exit 1
set -l build_dir "$batch_dir/build"
git rev-parse --short=8 HEAD
git status --short -- $app_dirs
cp -a $app_dirs "$batch_dir"

# 完成注释清理与有效源码对照后，检查差异并构建
git diff --check -- $app_dirs

set -gx FC (command -v gfortran)
set -gx OMPI_FC $FC
$FC -dumpfullversion
mpifort -dumpfullversion
set -l tools_dir (realpath ../relatom-workflows)
./configure.sh --build-dir "$build_dir" -DGRASP_BUILD_SERIAL_APPS=ON \
    "-DPython3_EXECUTABLE=$tools_dir/.venv/bin/python" "-DRCSFS_TEST_CLI=$tools_dir/.venv/bin/rcsfs"
cmake --build "$build_dir" --target rdensity rdensity_mpi test.rdensity_natural_orbitals --parallel 4

set -l fixture_dir (mktemp -d (realpath ../temp/tests)/rd.XXXXXX)
or exit 1
env TMPDIR="$fixture_dir" PYTHONDONTWRITEBYTECODE=1 ctest --test-dir "$build_dir" \
    -R '^rdensity_' --output-on-failure --no-tests=error
```

## 共享库分批顺序

下表覆盖现行构建注册的 13 个 `src/lib/` 库目录。每批先核对库的 CMake 源文件和实际消费者，再根据涉及的接口选取表中的现有用例。范围较大的 `core` 和 `mpi` 可按表中的职责拆成小批。

| 库目录 | 核对重点 | 代表性定向回归 |
| --- | --- | --- |
| `grasp_shared`（已完成） | 共享容量、物理常量和单位、公共模块状态、外部数值库接口。 | 库模块、数值字面量、线性代数接口及容量用例。 |
| `csf_descriptor`（已完成） | V3 Parquet/TOML 绑定、块索引、Rust/C 边界的 ABI、缓冲区所有权和错误返回。 | `csf_descriptor_rust`、`csf_descriptor_input`，以及描述符启动路径和 `wfn-estimator_header_input` 中适用的用例。 |
| `core`（已完成） | 描述符适配、基组合并、核数据与径向网格、波函数和混合文件、数值工具及共享状态。 | 描述符合并、核输入、混合文件读写、径向初猜与插值、MCDHF 状态工作流及性质入口。 |
| `breit_angular_support`、`spin_angular`、`spin-angular_support`（已完成） | 角动量与轨道编码、相位、Breit 角核、T/V 系数及 MCP 通道约定。 | 角动量和 Breit 单测、串行与 MPI 系数对照、缓存及 LBL 复用。 |
| `davidson_eigensolver`（已完成） | 稀疏存储、试探向量、选根、收敛判据和数值接口约定。 | Davidson 接口、提前退出及近简并根用例，CI 存储分支和 MCDHF/CI 状态工作流。 |
| `biorthogonal_common`（已完成） | 两态的轨道与 CSF 映射、径向轨道读写、三角分解、角系数和缓存。 | 矩阵求逆、原点指数、串行和 MPI 双正交、双基组交接。 |
| `transition_common`（已完成） | 轨道映射、混合流和角缓存、多极与规范、振幅收缩和 CSV。 | 跃迁率阈值、描述符合并、串行／相位／MPI 跃迁、双基组交接及库安装升级。 |
| `transition_serial`（已完成） | 串行与相位入口的共享驱动、多极输入、基组与径向轨道加载。 | 描述符合并、串行／相位跃迁、双基组交接、库安装升级及旧式 Makefile。 |
| `ci-solver_common`（已完成） | 矩阵和续算记录、Slater 与 Breit 径向积分、真空极化及自能。 | CI 存储、续算、子矩阵复用、Breit 截止、Slater 分派、自能边界和旧式 Makefile。 |
| `mcdhf_common`（已完成） | SCF 共用过程、占据权重及势系数。 | MCDHF 权重、CI 阻尼和零范数、状态工作流、MCP 路径及源码溯源。 |
| `mpi`（已完成） | `mpi_f08` 接口、所有权、集合通信与归约、文件路径、MCP 分片和错误传播。 | MPI 接口和错误路径、描述符广播、空 rank、MCP 分片、RCI 复用、MCDHF 状态工作流及 MPI 跃迁。 |

共享构建脚本 `src/lib/legacy-application.mk` 和 `src/lib/generate_legacy_makefile.sh` 有相关旧注释时随对应库核对。若修改脚本注释，比较生成结果并运行适用的旧式构建回归。

### 2026-12-04 core 批次

- **范围与源码对照。** Suite `00661c0b`，起始时 `src/lib/core/` 干净。核对 CMake 登记的 77 份 Fortran 文件，其中 14 份只修改普通注释。有效语句、续行、字符串和编译指令一致，CMake 文件字节一致。澄清 V3 描述符句柄与块布局、核参数单位与网格、`RAD--WFN` 和 `CSF--MIX` 流、串行 MCP 身份及性质程序的调试和径向计算说明。 [Core 说明](../../src/lib/core/readme.md)
- **诊断。** GNU Fortran 16.2.0 的 Check 和 Audit 对照了清理前后的编译记录。改动文件分别有 3 和 4 条既有警告，类型、消息、列和次数一致。同步了 12 份已登记源码的摘要。在 Audit 中，`mixing_file_format.f90` 的既有警告由 `297:42` 移到 `298:42`，预算一致。两个核参数源码的覆盖仍待完整基线复核，其中 `nucleus_data_input.f90` 的两条实数比较警告在清理前已存在。警告基线工具的 10 项测试通过。 [警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 18 项 CTest，覆盖描述符读取和基组合并、串行及 MPI 核输入和混合流、径向初猜与插值、串行 MCP 身份、串行及 MPI MCDHF/CI 状态工作流，以及密度、超精细和同位素位移。限定路径的 `git diff --check` 通过。
- **本地记录。** 工作区 `temp/tests/p0010-core.vYxjJG/` 保存源码副本、有效源码对照、编译诊断、CTest 日志和 JUnit 结果。两种配置复用了工作区内现有的 GNU Fortran 16 构建树，重建了本批所选目标。

### 2026-12-04 grasp_shared 批次

- **范围与源码对照。** Suite `00661c0b`，起始时 `src/lib/grasp_shared/` 干净。逐文件比对 CMake 登记的 85 份 Fortran 源码，16 份只修改普通注释。有效语句、续行、字符串和编译指令一致，CMake 文件和未注册的 `.f90_PROFILING` 文件逐字节一致。核对 Core 初始化提供的机器与物理常量、能量和核参数的转换方向、计算光速的默认值，以及径向网格、权重与本征态的共享状态约定。README 同步修正显式边界数组重分配的复制区间。 [共享模块说明](../../src/lib/grasp_shared/readme.md)
- **诊断。** GNU Fortran 16.2.0 的 Check 和 Audit 各核对了 85 条前后配对的编译记录，`grasp_shared` 无 Fortran 诊断。同步 16 份已登记源码的摘要，警告预算一致。`calculation_file_units.f90` 的旧基线摘要与批次起始源码有历史差异，本批用实际源码副本和两种配置的编译记录复核。警告基线工具的 10 项测试通过。 [警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 26 项 CTest，其中 5 项通过 Open MPI 5.0.11 启动多进程，另有一项直接运行 MPI 变体的 SCF 权重探针。覆盖库模块接口、BLAS/LAPACK、数值字面量、数组与稀疏存储、共享网格容量和 patcher、核输入、混合流、SCF 权重与状态工作流，以及超精细、同位素移位和跃迁。限定路径的 `git diff --check` 通过。
- **本地记录。** 工作区 `temp/tests/p0010-grasp-shared.z7Pjqj/` 保存前后源码副本、有效源码对照、编译诊断和 CTest 日志及 JUnit 结果。两种配置复用现有构建树，只重建本批相关目标及测试依赖。

### 2026-12-04 csf_descriptor 批次

- **范围。** Suite `00661c0b`，起始时 `src/lib/csf_descriptor/` 干净。核对 V3 Parquet/TOML 的双向字节摘要、Int8 列及编码、零基块索引与径向初猜的纯 TOML 路径。澄清 ABI 3 的句柄生命周期、调用方缓冲区的容量单位、UTF-8 错误返回及失败后部分输出。对照 Fortran 适配层的错误清理和私有状态文件接口的摘要与锁所有权。 [读取与 ABI 说明](../../rust/README.md) · [C 头文件](../../rust/include/rcsfs_descriptor.h)
- **有效源码。** 对照 6 份 Rust 文件及 C 头文件，4 份 Rust 文件和头文件只改注释。Rust 编译器记号树、标点结合方式、字符串及属性一致。改写的 Rust 文档注释均为说明文字。Clang 的原始记号和 C11、C++17 预处理结果一致，两种模式的头文件语法检查均通过。Cargo 配置和锁文件、CMake 文件及许可证逐字节一致。限定路径的 `git diff --check` 通过。
- **Rust 测试。** 用 Rust 1.100.0 按 `csf_descriptor_rust` 注册的 Release 特性及锁文件离线运行 Cargo，10 项单元测试全部通过。覆盖文件绑定、块读取、C ABI 缓冲区和独立句柄，以及私有状态文件的摘要和锁。Rust 文档测试发现 0 个示例。
- **Fortran 定向回归。** GNU Fortran 16.2.0 的 Check 和 Audit 各通过 18 项 CTest，其中各有 10 项 MPI 用例。覆盖描述符读取和句柄生命周期、径向初猜的 header-only 输入、高角占据失败路径、基组合并、MPI 集合通信与错误传播、MCDHF/CI 工作流和 CI 续算。首轮双进程 CI 续算的损坏文件夹具路径为 129–140 字符，超过现有 128 字符的 `MPI_TMP` 容量。缩短夹具目录后，两种配置整组复跑通过。
- **本地记录。** 工作区 `temp/tests/p0010-csf-descriptor.NSyeDh/` 保存前后源码副本、记号对照、Rust 日志、定向构建和两轮 CTest 记录。复跑夹具位于 `temp/tests/cd.UzK78p/`，复用现有 Check 和 Audit 构建树。构建日志中的 make jobserver 和 Zstd macOS 版本提示在此前构建中也有记录。

### 2026-12-04 角动量与 Breit 共享库批次

- **范围。** Suite `00661c0b`，三个库目录起始干净。核对 CSF 的 `2J+1`／`2K+1` 编码、Wigner 例程的两倍角动量、准自旋项码、轨道和费米置换相位、Breit 直接与交换配对、径向阶数与分支槽位。明确 MCP 通道 30 的稀疏定位、通道 31 的单电子 T、通道 `32+k` 的 Coulomb V，以及 LBL 列校验。说明 Breit 收集器用有符号的径向积分类型标识闭壳层贡献。 [角动量与 T/V](../../src/lib/spin_angular/readme.md) · [Breit 角核](../../src/lib/breit_angular_support/readme.md) · [LBL 复用](https://github.com/YenochQin/relatom/blob/22f48d3a86ed960f830c1d9e4eebd6f61e657c80/src/lib/spin-angular_support/lbl_angular_reuse.f90)
- **有效源码。** 逐文件比对 `breit_angular_support` 的 3 份、`spin_angular` 的 89 份和 `spin-angular_support` 的 7 份 Fortran 源码，分别有 3、19 和 5 份只改注释。有效语句、字符串、续行和 OpenMP 指令一致，三个 CMake 文件和 `legacy-rangular.mk` 逐字节一致。限定路径的 `git diff --check` 通过。
- **诊断。** GNU Fortran 16.2.0 的 Check 和 Audit 各比对 111 条前后编译记录，含 JJ2LSJ OpenMP 目标复用的 12 份源码。73 条 Check 和 81 条 Audit 既有警告的消息、位置和次数一致，其中改动文件分别涉及 2 和 8 条。同步 26 份已登记源码摘要，包含三份清理前就与登记值不同的源码。`lbl_angular_reuse.f90` 两种配置均无诊断，基线覆盖留待完整配置矩阵复核。警告基线工具的 10 项测试通过。 [警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 21 项 CTest，其中各有 7 项 MPI 用例。覆盖单壳层张量、`nmtejj` 项选择、Breit 回调和截止、串行及双进程 Breit 径向契约、MPI CI Breit、MCP 身份和缓存、LBL 复用、Landé 因子、跃迁及 JJ2LSJ OpenMP。全相互作用与一阶限制下，串行和 1、2、4 进程 MPI 的有符号 T/V 贡献均精确一致，解析相位检查通过。
- **本地记录。** 工作区 `temp/tests/p0010-angular-libs.WszKPp/` 保存前后源码、有效源码和诊断对照、定向构建及 CTest 日志和 JUnit 结果。夹具使用较短的 `temp/tests/al.KK0aqI/`，相关目标复用现有 Check 和 Audit 构建树。

### 2026-12-04 Davidson 批次

- **范围与有效源码。** Suite `00661c0b`，`src/lib/davidson_eigensolver/` 起始干净。逐文件比对 11 份 Fortran 源码，9 份只改普通注释。有效语句、字符串、续行和编译指令一致，原版权注释完整，CMake 文件逐字节一致。核对下三角块初猜、CI/MCDHF 上三角稀疏列及矩阵乘法回调、试探基扩展、高低谱端选根和重启。修正 README 中的收敛说明，Ritz 值变化与最新基列系数为残差检查排序，子空间尚未达到全空间阶数时以目标根的全空间残差范数作为接受判据。限定路径的 `git diff --check` 通过。 [Davidson 说明](../../src/lib/davidson_eigensolver/readme.md)
- **诊断。** GNU Fortran 16.2.0 的 Check 和 Audit 各对照 11 条前后编译记录，既有警告均为 8 条。`davidson_iteration.f90` 的三条字符截断警告从第 123 行移到第 124 行，`davidson_sparse_initial_estimates.f90` 的三条从第 83 行移到第 86 行。警告类型、消息、列和预算一致，同步 9 份源码摘要及上述位置。警告基线工具的 10 项测试通过。 [警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **Davidson 单测。** Check 和 Audit 的 `f2018_davidson_contracts`、`f2018_davidson_early`、`f2018_davidson_cluster` 均通过。近简并用例检查了 72 次矩阵向量乘积的冷启动重启和只需 3 次乘积的热启动。两种配置的目标根残差均小于 $6.6\times10^{-13}$，正交性和子空间检查通过。
- **CI 和 MCDHF 回归。** 两种配置各通过 14 项调用方和源码样式测试，含 11 项 CI 存储分支、串行与 MPI 的 MCDHF/CI 状态工作流和源码样式检查。CI 存储探针调用生产块对角化过程，覆盖串行稀疏内存与磁盘，以及 1、2、4 进程的稀疏、稠密和磁盘路径。此前本机默认 Apple BLAS 后端曾在 MPI 稀疏探针中触发 `SIGILL`，本批的三个 MPI 稀疏用例使用 FlexiBLAS 的 `OPENBLASOPENMP` 后端通过，其余用例沿用本机默认后端。
- **本地记录。** 工作区 `temp/tests/p0010-davidson.h1Iz4p/` 保存前后源码、有效源码和诊断对照、定向构建、三组 CTest 日志和 JUnit 结果。夹具位于 `temp/tests/dv.hVYiAU/`，相关目标复用现有 Check 和 Audit 构建树。

### 2026-12-04 biorthogonal_common 批次

- **范围与源码对照。** Suite `c147c194`，`src/lib/biorthogonal_common/` 起始干净。逐文件对照 CMake 登记的 30 份 Fortran 源码，23 份只修改普通注释。有效语句、字符串、续行及编译指令一致。库目录的 CMake 文件和 `legacy-biorthogonal.mk` 逐字节一致。核对两态的轨道匹配、有限核与点核的原点指数、Aitken 插值与归一化、LU／UL 的打包和 CI 反变换、角系数记录和每个 rank 的缓存完成记录。同步修正两个应用 README 中的矩阵与轨道说明。[串行说明](../../src/apps/biorthtransform/README.md) · [MPI 说明](../../src/apps/biorthtransform_mpi/README.md)
- **诊断。** Linux x86-64、GNU Fortran 16.2.1 的 Check 和 Audit 各核对了 30 对编译记录，分别保有 23 和 27 条既有警告。消息、类型、列和次数一致。更新 23 个源码摘要和 27 项警告的位置，各配置的警告预算一致。`sort_biorthogonal_mcp.f90` 的摘要在清理前已有差异，本批以实际源码副本及两种配置的前后诊断复核。[警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 12 项无需 MPI 启动的测试及 4 项双进程测试。覆盖矩阵求逆、原点指数、双正交态、角缓存、常规和相位跃迁、多电子跃迁、描述符双基组交接、源码样式、溯源、防篡改和警告基线工具。MPI 使用 Open MPI 5.0.11。双基组用例首轮构建缺少性质程序，补齐 `gj`、`hyperfine`、`isotope` 的串行和 MPI 目标后通过。限定路径的 `git diff --check` 通过。
- **并行修改与本地记录。** 验证时出现了 Plan 0009 的 `nucleus` 变量命名改动和快照，定向用例读取各自夹具的 `nucleus.nml`。工作区 `temp/tests/p0010-biorthogonal-common.dLUoO9/` 保存前后源码、有效源码与诊断对照、并行修改清单、定向构建与 CTest 日志及 JUnit 结果，夹具位于 `temp/tests/bc.7dUNtA/`。

### 2026-12-04 transition_common 批次

- **范围与源码对照。** Suite `c147c194`，`src/lib/transition_common/` 起始干净。比对 CMake 登记的 25 份 Fortran 源码，其中 24 份只修改普通注释。有效语句、字符串、续行及编译指令一致，CMake 文件和 `legacy-transition.mk` 逐字节一致。核对共同轨道映射、混合流的独立块游标、角缓存的进程布局和完成记录、球 Bessel 阶次、规范振幅及发射方向的 CSV。明确 MPI 先合并带符号振幅，再计算跃迁率和线强。同步修正三份应用说明。[串行说明](../../src/apps/transition/README.md) · [相位说明](../../src/apps/transition_phase/README.md) · [MPI 说明](../../src/apps/transition_mpi/README.md)
- **诊断。** Linux x86-64、GNU Fortran 16.2.1 的 Check 和 Audit 各复核 25 对编译记录。两种配置各有一条既有 `-Wunused-parameter`，`sort_transition_angular_coefficients.f90` 中 `nca` 的位置从 `43:31` 移至 `36:31`。消息、列和次数一致。更新 18 份已登记源码的摘要，其中 3 份早于本批已有差异。另有 6 份源码在两种配置均无诊断，完整矩阵覆盖待复核。警告基线工具的 10 项测试通过。[警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 11 项无需启动 MPI 的用例及 4 项双进程用例。覆盖跃迁率阈值、库安装升级、旧式 Makefile、描述符合并、常规与相位报告、角缓存、多电子跃迁、双基组交接和源码样式。MPI 使用 Open MPI 5.0.11。限定路径的 `git diff --check` 通过。
- **并行修改与本地记录。** 批次期间工作树另有 `isotope-line-shift` 重命名及对应测试和警告基线变更。已核对双基组夹具使用的 `isotope` 与 `isotope_mpi`，并复核当前警告基线中的本批摘要、位置和预算。工作区 `temp/tests/p0010-transition-common.qegnUQ/` 保存前后源码、诊断和测试记录。夹具位于 `temp/tests/tc.AOUwbw/`，构建复用上一批的 Check 和 Audit 构建树。

### 2026-12-04 transition_serial 批次

- **范围与源码对照。** Suite `c147c194`，`src/lib/transition_serial/` 起始干净。比对 CMake 登记的 12 份 Fortran 文件，11 份只改普通注释。有效语句、字符串、续行及编译指令一致，CMake 文件逐字节一致。核对初态 CSF 备份、末态加载、跨态清单及读锁、多极阶数与算符宇称编码、径向网格默认值，以及同 $\kappa$ 轨道的重叠诊断。同步修正普通串行与相位入口的说明。[串行说明](../../src/apps/transition/README.md) · [相位说明](../../src/apps/transition_phase/README.md)
- **诊断。** Linux x86-64、GNU Fortran 16.2.1 的 Check 和 Audit 各核对 12 对编译记录。各有 3 条既有未用形参警告，均位于 `read_transition_angular_coefficients.f90`，从第 15 行移至第 11 行。消息、列和次数一致。更新 10 份已登记源码的摘要，其中 7 份在本批开始前已有差异。`transition_serial_driver.f90` 在两种配置均无诊断，源文件覆盖及 4 条本批编译未重现的历史诊断留待完整配置矩阵复核。[警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 9 项无需启动 MPI 的 CTest 和 1 项双进程多电子跃迁 CTest。涵盖描述符合并、角缓存、常规和相位报告、双基组交接、归档升级、源码样式及警告基线工具。双进程用例还调用 `transition_phase` 对照 MPI 结果。两个配置中均用旧式 Makefile 成功构建 `transition` 和 `transition_phase`。限定路径的 `git diff --check` 通过。
- **另行登记。** 串行启动文字仍列出退役的 `*.lsj.labels` 输入。多极输入提示要求阶数 1 至 9，当前单字符整数读取也能接受 `E0` 和 `M0`。[共享驱动](../../src/lib/transition_serial/transition_serial_driver.f90) · [多极输入](../../src/lib/transition_serial/read_multipole_options.f90)
- **本地记录。** 工作区 `temp/tests/p0010-transition-serial.nGorA7/` 保存前后源码、有效源码及诊断对照、构建和测试日志。夹具位于 `temp/tests/ts.xVTjJu/`，构建复用前两批的 Check 和 Audit 构建树。

### 2026-12-04 ci-solver_common 批次

- **范围与有效源码。** Suite `c147c194`，`src/lib/ci-solver_common/` 起始干净。对照 `rci_common` 和专用 `rci_breit_collector` 的 66 份 Fortran 文件，其中 48 份只改注释。有效语句、字符串、续行及编译指令一致。文件清单、CMake 和旧式 Makefile 相关文件逐字节一致。澄清续算记录的 rank 跨步与对角元末项、Slater 与 Breit 积分的打包和分派、真空极化工作区及自能所用近核密度比，保留公式依据。同步修正两个 CI 入口的说明。[串行说明](../../src/apps/ci-solver/README.md) · [MPI 说明](../../src/apps/ci-solver_mpi/README.md)
- **诊断。** Linux x86-64、GNU Fortran 16.2.1 的 Check 和 Audit 各核对 66 对编译记录，分别保有 6 和 7 条既有警告。消息、列和次数一致。更新 48 份源码摘要及 7 条既有警告的位置。4 份旧摘要在本批开始前已有差异。`rci_matrix_reuse.f90` 在两种配置下均无诊断，其警告基线覆盖留待完整矩阵复核。警告基线工具测试通过。[警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 9 项无需启动 MPI 的测试和 14 项 MPI 测试。覆盖串行和 1、2、4 进程续算、稀疏和磁盘路径、MPI 稠密路径、Breit 截止、Slater 分派、自能边界、子矩阵复用、源码样式及诊断基线。MPI 使用 Open MPI 5.0.11。两种配置下 `ci-solver` 和 `ci-solver_mpi` 的旧式 Makefile 构建均通过，核对了显式链接的 RCI 专用 Breit 收集器。限定路径的 `git diff --check` 通过。
- **本地记录。** 工作区 `temp/tests/p0010-ci-solver-common.t8X5SD/` 保存前后源码、有效源码及诊断对照、构建和 CTest 日志、JUnit 结果及旧式 Makefile 日志。夹具位于 `temp/tests/cc.mYvocy/`，构建复用已有 Check 和 Audit 构建树。

### 2026-12-04 mcdhf_common 批次

- **范围与有效源码。** Suite `c147c194`，`src/lib/mcdhf_common/` 起始干净。对照 `rmcdhf_common` 的 33 份 Fortran 文件，其中 28 份只改普通注释。有效语句、字符串、续行和编译指令一致，CMake 文件及 `legacy-rmcdhf.mk` 逐字节一致。核对 AL/EOL 权重、归约前的乘子缩放、非齐次源与径向匹配、同 κ 正交化和 SCF 汇总。保留径向算法和角系数公式的出处，同步修正串行与 MPI 说明。[串行说明](../../src/apps/mcdhf/README.md) · [MPI 说明](../../src/apps/mcdhf_mpi/README.md)
- **溯源与诊断。** 在应用变量命名快照之后追加共享库注释快照。28 份源文件分别登记串行和 MPI 历史路径，共 56 条前后摘要。源码溯源校验通过，防篡改测试拒绝修改共有源码和新快照。Linux x86-64、GNU Fortran 16.2.1 的 Check 和 Audit 各核对 35 对编译记录，含两个 AL 权重探针复用的源码。两种配置各有 7 条既有警告，消息、列和次数一致。同步 28 份源码摘要和 7 条警告的行号，各配置预算一致。[共享库注释快照](../reference/rmcdhf_shared_comment_cleanup_snapshot.json) · [警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 13 项无需启动 MPI 的用例和 6 项 MPI 用例。覆盖 AL 和描述符权重、串行和 1、2、4 进程 CI 阻尼、零范数、状态工作流、MCP 路径、旧式 Makefile、源码样式、溯源和警告基线。MPI 使用 Open MPI 5.0.11。MPI 状态工作流首轮缺少 `jj2lsj_omp`，补齐构建依赖后两种配置均复跑通过。限定路径的 `git diff --check` 通过。
- **另行登记。** `write_scf_energies` 的可选能差模式直接相减扣除块平均能量后的本征值。跨块比较时需要补入两端的块平均能量差。当前汇总入口使用模式 0，绝对能量表已逐级恢复各自的块平均能量。[能量汇总](../../src/lib/mcdhf_common/write_scf_energies.f90)
- **本地记录。** 工作区 `temp/tests/p0010-mcdhf-common.GfVg8h/` 保存前后源码、有效源码及诊断对照、构建和 CTest 日志与 JUnit 结果。夹具位于 `temp/tests/mc.0B6x5J/`，构建复用已有 Check 和 Audit 构建树。

### 2026-12-04 mpi 批次

- **范围与有效源码。** Suite `c147c194`，`src/lib/mpi/` 起始干净。对照 `grasp_mpi` 的 23 份 Fortran 文件，其中 19 份只改普通注释。有效语句、字符串、续行和编译指令一致，CMake 文件逐字节一致。明确 `mpi_f08` 状态、描述符所有权和批量上限、稀疏列的本地位置、工作目录、MCP 分片发布与旧布局回退，以及 RCI 复用的按 rank 摘要校验。更新库 README 的现行符号和 CSF 分批公式。[MPI 库说明](../../src/lib/mpi/readme.md)
- **诊断。** Linux x86-64、GNU Fortran 16.2.1 的 Check 和 Audit 各核对 23 对编译记录。两种配置各有 3 条既有 Davidson 初值调用的字符截断警告，位置、消息及次数一致。更新 17 份已登记源码的摘要，其中 4 份旧摘要在本批开始前已有差异。`mpi_nucleus_input.f90` 和 `mpi_reuse_checksum.f90` 在两种配置均无诊断，基线覆盖待完整配置矩阵复核。源码溯源、警告基线工具和限定路径的 `git diff --check` 均通过。[警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **定向回归。** Check 和 Audit 各通过 10 项无需启动 MPI 的用例及 20 项 MPI 用例。覆盖 1、2、4 进程接口和描述符分批广播、通信计数溢出、错误与维度不匹配、核输入、工作进程输出、路径与分片、空 rank、稀疏矩阵乘、RCI 子矩阵复用、MCDHF 状态流程和多电子跃迁。MPI 使用 Open MPI 5.0.11。
- **另行登记。** 当前编号工作子目录使用 `I3.3`，四位 rank 会得到 `***`。工作目录查询失败时进入含 barrier 的集体退出路径，单个 rank 失败时的传播有待专项验证。[工作路径](../../src/lib/mpi/mpi_work_paths.f90) · [目录查询](../../src/lib/mpi/mpi_current_directory.f90)
- **本地记录。** 工作区 `temp/tests/p0010-mpi.Uc0M8z/` 保存前后源码、有效源码及诊断对照、全树警告基线现况、构建和 CTest 日志与 JUnit 结果。夹具位于 `temp/tests/mp.zMIJ4L/`，构建复用已有 Check 和 Audit 构建树。

## 已处理的应用批次

下表记录已执行的批次。各批有效语句对照和定向回归在当时的工作树上通过，复跑时以当前的构建与测试注册为准。

| 已处理目录 | 已执行的代表性回归 |
| --- | --- |
| `biorthtransform`、`biorthtransform_mpi` | 串行与双进程双正交态回归。 |
| `ci-solver`、`ci-solver_mpi` | 串行与 1、2、4 进程续算，MPI Breit 回归。 |
| `gj`、`hyperfine`、`isotope` | Landé 因子、超精细常数、同位素移位的串行与 MPI 回归，角缓存及 FICAL 单位处理。 |
| `mcdhf`、`mcdhf_mpi` | 串行与 MPI 状态工作流、MCP 路径及身份、CI 阻尼、零范数和源码防篡改。 |
| `rdensity` | 自然轨道单元测试、串行回归及 1、2、4 进程 MPI 回归。 |
| `nucleus`、`wfn-estimator` | 点核和有限核输入、双进程 MPI 核数据广播、TOML 头文件、默认网格、Ni/Zn 高角动量初猜。 |
| `spin-angular`、`spin-angular_mpi` | 串行 MCP 身份和缓存、串行与 1、2、4 进程 MPI 的角系数对照、LBL 复用、空 rank 和分片读取。 |
| `transition`、`transition_mpi`、`transition_phase` | 串行、相位和 MPI 辐射跃迁，双基组交接、描述符合并、多电子跃迁及跃迁率阈值。 |
| `jj2lsj`、`rlevels` | LS–jj 变换、OpenMP 并行一致性、组分排序、唯一标签读写和多文件能级表。 |

首轮整理时，`rdensity` 的源码摘要与登记的警告基线一致。首轮其他程序族的部分文件摘要与登记值不同，包含清理之后的并行源码变更。后续诊断构建应按实际文件与目标核对警告位置、消息及次数。

各应用批次的诊断基线核对范围见下文。

### 2026-12-04 核输入与径向初猜批次

- **范围。** Suite `00661c0b`，两个应用目录的工作树起初干净。核对目标 `nucleus`、`wfn-estimator` 及核输入的串行和 MPI 探针。澄清点核 Fermi 参数、数值输入和写入失败处理，以及默认网格、屏蔽电荷偏移、保存轨道匹配和径向方程的续接。保留径向步进和渐近级数的算法文献依据。 [核输入说明](../../src/apps/nucleus/README.md) · [初猜说明](../../src/apps/wfn-estimator/README.md)
- **源码对照。** 逐文件比对了 19 份 Fortran 源码，11 份改动仅涉及普通注释。对照识别字符串内的感叹号和成对引号，保留续行、格式字面量和编译指令。文件清单、两份 CMake 文件及 `wfn-estimator` 的 `Makefile` 和 `BUILDCONF.sh` 字节一致。限定路径的 `git diff --check` 通过。
- **诊断。** macOS arm64 上用 GNU Fortran 16.2.0 分别完成前后 Check 和 Audit 定向构建。两个配置各有一条已有的 `-Wcompare-reals`，均在 `integrate_radial_tail.f90:114:16`，消息及次数一致。警告基线同步了 10 份已登记的 `wfn-estimator` 文件的源码摘要。`nucleus_main.f90` 在两个配置中均无 Fortran 编译诊断，现有基线尚未登记该目标，覆盖范围留待完整配置矩阵更新。 [警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **回归。** Check 和 Audit 各通过 8 项 CTest，覆盖核数据串行生成与读取、2 进程 MPI、4 项 `wfn-estimator_*` 用例，以及 `f2018_mcdhf_provenance` 和 `f2018_numeric_provenance`。MPI 用例使用 Open MPI 5.0.11 的默认本机接口，在可绑定本机端口的环境下复跑通过。
- **本地记录。** 工作区 `temp/tests/p0010-nw.SVoEF6/` 保存清理前副本、`working-tree-comparison.json`、两种配置的编译诊断及 CTest 日志和 JUnit 结果。

### 2026-12-04 角系数与 MCP 批次

- **范围。** Suite `00661c0b`，两个目标目录起初干净。核对了串行和 MPI 的生成、排序、稀疏结构及 MCDHF 读取路径。移除旧例程名、历史修订和注释掉的代码，保留堆排序依据。说明 T 与 V 的筛选、积分标签、稀疏位置、MPI 按步长分配列和空 rank 的处理，以及串行 `MC2` 通道与 MPI `GMCPIDX1` 分片的记录格式和完成顺序。 [串行格式](../../src/apps/spin-angular/README.md#串行-mcp-格式) · [MPI 格式](../../src/apps/spin-angular_mpi/README.md#mpi-mcp-分片格式)
- **源码对照。** 逐文件核对 27 份 Fortran 源码，其中 26 份列入 CMake 构建，21 份只修改普通注释。有效语句、续行、字符串和编译指令一致。两套 CMake、Makefile 和 `BUILDCONF.sh` 与清理前字节一致。限定路径的 `git diff --check` 通过。
- **诊断。** macOS arm64、GNU Fortran 16.2.0 的 Check 和 Audit 各核对了 29 次编译，包含复用应用源码的两个夹具目标。每种配置各有 4 条原有 Fortran 编译警告。内存排序的未用形参从 `22:66` 移到 `11:66`，MPI 分片初始化的未用导入从 `23:12` 移到 `18:12`。警告类型、消息、列和次数均一致。基线更新 21 个源码摘要和这两条警告的位置，各配置的警告预算一致。警告基线工具的 10 项测试通过。本次使用定向构建。 [警告基线](../reference/f2018/gfortran16-warning-baseline.json)
- **回归。** Check 和 Audit 各通过 4 项串行及 6 项含 MPI 的 CTest。覆盖描述符、串行 MCP 身份与角系数缓存、全相互作用和一阶限制下 1、2、4 进程的 T/V 系数及相位、LBL 复用、分片读取和 2、4 进程的空 rank。MPI 使用本机 Open MPI 5.0.11。
- **文件对照。** 用 Check 构建复用同一四块描述符夹具。全相互作用和一阶限制各对照一次，清理前后的串行 6 份通道文件逐字节一致。双进程的两份分片通过读入校验，将文件头和完成尾标的生成批次号归一化后逐字节一致。
- **并行修改。** 工作树另有 `ci-solver`、`ci-solver_mpi` 的变量命名工作、命名快照及相应的诊断基线更新。用复核后的 MPI CI 源码重建夹具依赖，Check 和 Audit 的 `spin-angular_mpi_descriptors` 均复跑通过。保存了该依赖的源码副本、编译摘要和二进制摘要，并复核了角系数基线条目。
- **本地记录。** 工作区 `temp/tests/p0010-angular.N6dful/` 保存清理前副本、有效源码对照、编译诊断、CTest 日志和 JUnit 结果，以及清理前后的 MCP 对照文件。

### 2026-12-04 跃迁接口批次

- **范围。** Suite `00661c0b`，三个目标目录起初干净。核对常规及相位入口的共享串行驱动、MPI 多极选项广播、跨态描述符与径向输入、振幅求和及 CSV 列。删除旧过程名、修订记录及名不副实的径向网格说明。MPI 轨道重叠例程逐对计算同 `κ` 的重叠，结果存于局部变量。串行例程逐对打印。 [常规跃迁](../../src/apps/transition/README.md) · [MPI 跃迁](../../src/apps/transition_mpi/README.md) · [带符号矩阵元](../../src/apps/transition_phase/README.md)
- **对照与诊断。** 逐文件比对 10 份 Fortran 源码，8 份只修改注释。有效语句、续行和字符串一致，构建及脚本文件逐字节一致。Check 与 Audit 各有一条原有 `mpi_logical` 未使用警告，从 `28:12` 移到 `24:12`，类型、消息和次数一致。同步 8 个源码摘要。现有完整矩阵基线仍含已迁库的旧跃迁条目，且尚未纳入这条清理前即存在的警告。完整覆盖和预算留待配置矩阵复核。

### 2026-12-04 能级和 LSJ 后处理批次

- **范围。** Suite `00661c0b`，两个目标目录起初干净。清理 LS–jj 变换表及转换例程的历史签注，核对混合能量基准、LSJ 标签字段和能级排序。保留版权原文、变换表字段和 OpenMP 指令。说明 `rlevels` 如何区分用于标签匹配的块内序号和能级表显示的根号。 [LSJ 变换](../../src/apps/jj2lsj/README.md) · [能级表](../../src/apps/energy-levels/README.md)
- **对照与诊断。** 逐文件比对 12 份 Fortran 源码，9 份只修改注释。数值表、有效语句、续行、字符串与 OpenMP 指令一致。GNU Fortran 16.2.0 的 Check 和 Audit 分别复核 28 和 34 条原有诊断，消息及次数一致。警告基线同步 9 个源码摘要及 32 项已复核的诊断位置，各配置预算一致。两批的 `git diff --check` 和警告基线工具的 10 项测试通过。

### 跃迁与后处理批次的验证结果

- **定向验证。** GNU Fortran 16.2.0 的 Check 和 Audit 各通过 18 项，其中跃迁 11 项、LSJ 和能级表 7 项。Audit 的两项双基组用例在补齐串行及 MPI 性质程序后复跑通过。
- **补充全量运行。** 同一 macOS arm64 主机上，启用串行应用、MPI 和 `jj2lsj` OpenMP 的 Check 配置全量编译通过，注册的 154 项 CTest 通过 150 项。MPI 稀疏 CI 的 1、2、4 进程用例在默认 Apple BLAS 下触发 SIGILL，清理前的 Suite `00661c0b` 也复现。当前构建在测试进程中选用 OpenBLAS 后三项均通过。`cross_basis_interrupted_retry` 在当前工作树和清理前提交上都在双进程 `spin-angular_mpi --save-lbl-source` 阶段触发同一个 60 秒超时。全量结果对应这一个 Check 配置。
- **本地记录。** 工作区 `temp/tests/p0010-final.0yirBG/` 保存清理前源码、`final-source-comparison.json`、两种配置的诊断、全量与定向 CTest 日志，以及清理前提交的对照结果。

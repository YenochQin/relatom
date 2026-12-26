# Plan 0037 · RelAtom 源码目录、基础库改名与应用模块归属

**2026-12-26 结项归档。** 9 组应用完成目录调整，原 74 个共享模块已逐项核对，`relatom_base` 现有 28 个模块。现行目录、链接参数、拆分接口和退役清单见[设计 0047](../implemented/design-0047-application-layout.md)。[实施记录](#results)保留迁移期间的构建和回归证据。[结项范围](#closeout)说明全新构建的验收条件与尚未验证的内容。

源码基线是 RelAtom `3e9094ca637f3d4544af9533936c8957f0932a12` 加当时工作树中尚未提交的内存管理修改。下文的调用次数、目录、目标和模块名如未标为现行均指基线。链接已指向对应实现，退役源码保留基线版本。

**先统一基础库目标和产物，再按应用一次迁入三个目录。** [grasp_shared](../../src/lib/relatom_base/readme.md) 的目标改为 `relatom_base`，Unix 静态库改为 `librelatom_base.a`。9 组应用按 [common、serial、mpi 三目录方案](#three-directories) 分批整理。每组的专用库、串行入口、MPI 入口和相关路径同批切换。随后拆分 `wavefunction_quality`。
原 74 个模块按以下五阶段处理。专用模块从基线目录直接迁入最终位置，最后只给留在基础层的源码换目录名。全过程保持数值算法、输入、文件格式、默认策略和并行合并顺序。

| 基线模块的唯一分类 | 数量 | 计划动作 |
| --- | ---: | --- |
| 公共数据与基础接口 | 27 | 保留模块，阶段五复核少数专用字段 |
| 专用目标已有全部生产调用方 | 21 | 阶段一整文件迁移 |
| 基础数值过程维护的数据 | 5 | 阶段二整文件迁入 `core` |
| 存在跨层或库内依赖 | 12 | 阶段四解除依赖，迁移或合并 |
| 多种职责混在同一模块 | 8 | 阶段三、四按字段或过程拆分 |
| 只有写入证据 | 1 | 阶段五核查外部接口后决定是否退役 |
| **合计** | **74** | 阶段一后预计 53 个，阶段二后预计 48 个 |

27 是建议保留的**原模块**数量。拆分可能产生新的公共模块，最终数量由字段归属决定，不把减少文件数作为验收指标。
[实施顺序与验收](#implementation)按依赖先后排列。§2–7 按归属分类，同一原模块只计一次。按模块名反查调用方和库内依赖见[附录 A](#dependencies)。

## 1. 基线与判断方法

### 1.1 统计范围

1. 从 [顶层构建清单](../../CMakeLists.txt) 和 [共享库清单](../../src/lib/relatom_base/CMakeLists.txt) 出发，取串行、MPI 和 jj2lsj 配置的并集。统计 `src` 下 720 份现有 `.f90`，其中 719 份进入 41 个生产目标（含对象库）。另一个 [ci_davidson_checks](../../src/apps/ci-solver/mpi/ci_davidson_checks.f90) 只供 [MPI 测试](../../test/f2018/CMakeLists.txt) 编译。生成的配置模板单查，不计入 720。
2. 合并 Fortran 续行，去除注释，忽略标识符大小写，扫描模块和内部过程中的 `use`。按源文件路径与被引用模块去重。对跨目录复用源码，文件只计一次，检查依赖时保留每个编译目标。例如 gJ 编译部分 hyperfine 源码，jj2lsj 线程内核重编部分角动量和 CSF 过程。
3. 清单中的**库外**是直接引用该模块的生产源文件数，限于 `grasp_shared` 之外。**库内**是直接引用它的其他共享模块数。前者共 510 份不同文件、1,908 对文件与模块，后者共 46 对模块。不同模块的引用文件有交集。测试、脚本和外部调用单独核查。数字不代表运行次数、耗时或实际装入内存的数组数。
4. 对混合模块追踪 `only`、别名、转导、赋值、读取和释放位置。静态引用能证明编译依赖，不能保证分支运行，也无法排除仓外用户。尤其要区分同名不同模块的变量，见 §5.3。引用数量保留本节基线，不能直接与迁移后的模块逐项相加。

### 1.2 现有构建边界

箭头表示使用方依赖提供方。表中列出本计划相关的直接 Fortran 依赖，省去外部数学库、Rust 读库和 MPI 运行库。除首行外，表中所列生产库还直接依赖 `grasp_shared`。

| 源码目录或目标 | 除 `grasp_shared` 外的项目内直接依赖 |
| --- | --- |
| `grasp_shared`、[core](../../src/lib/core/CMakeLists.txt) | 前者是基础层，后者依赖前者 |
| [davidson_eigensolver](../../src/lib/davidson_eigensolver/CMakeLists.txt)、[breit_angular_support](../../src/lib/breit_angular_support/CMakeLists.txt)、[wavefunction_quality](../../src/apps/wavefunction-quality/CMakeLists.txt)、[spin-angular_support](../../src/apps/spin-angular/common/CMakeLists.txt)（`rangular_support`） | `core` |
| [spin_angular](../../src/lib/spin_angular/CMakeLists.txt) | `core`、`breit_angular_support` |
| [mpi](../../src/lib/mpi/CMakeLists.txt)（`mpi_module`） | `core`、`davidson_eigensolver` |
| [mcdhf_common](../../src/apps/mcdhf/common/CMakeLists.txt)（`rmcdhf_common`） | `core`、`wavefunction_quality` |
| [ci-solver_common](../../src/apps/ci-solver/common/CMakeLists.txt)（`rci_common`） | `spin_angular`、`breit_angular_support`、`core`。同目录的 `rci_breit_collector` 对象库只额外依赖 `breit_angular_support` |
| [biorthogonal_common](../../src/apps/biorthtransform/common/CMakeLists.txt)、[transition_common](../../src/apps/transition/common/CMakeLists.txt) | `spin_angular`、`core` |
| [transition_serial](../../src/apps/transition/serial/CMakeLists.txt) | `transition_common`、`spin_angular`、`breit_angular_support`、`core` |
| [jj2lsj_conversion 与 jj2lsj_thread_kernels](../../src/apps/jj2lsj/CMakeLists.txt) | `spin_angular`、`core` |

判定整文件迁移时，逐一检查所有编译该调用文件的目标。调用方必须等于接收目标，或已能从该目标获得模块和链接符号。还要逆向检查原模块导入的数据在新位置是否可见，以及原库是否仍有调用方。阶段一、二的 26 个模块均无库内调用方，外部生产目标已有所需直接依赖。测试和安装接口仍需同步处理。

沿用 [Plan 0007](plan-0007-shared-application-procedures.md) 的应用共用过程归属原则和[共享库命名约定](../implemented/design-0006-shared-library-naming.md)。不通过让 `core` 反向链接求解器、串行库引入 MPI 或重复编译同一份全局状态消除依赖错误。

<a id="src-layout"></a>

### 1.3 整个 src 的归属规则

§1.1、§1.2 和附录 A 记录迁移前的事实。实际执行结果见[实施记录](#results)。每批先建立“当前源码路径 → 最终源码路径 → 编译目标”清单，再按[实施顺序](#implementation)切换。

- **单一可执行文件独占**时，源码放在 `src/apps/<应用>/` 中。只有一套入口、没有其他库级用户的实现可直接编进该应用。保留独立目标须说明测试、外部接口或特定编译选项的需求。
- **同一应用有串行和 MPI 两套实现**时，以应用名为唯一根目录。`common/` 持有两种实现共同使用的源码，`serial/` 和 `mpi/` 各自持有入口、专用实现与构建清单。保留独立可执行目标及命令名。多入口共享的文件只存一份，各目标按依赖选择编译方式。
- **跨独立计算共用**时，保留在 `src/lib/`。同时核对直接链接、经其他库可达的入口、实际 `use` 的模块和外部过程绑定。单个库包含互不相交的调用链时，先按过程拆分。测试和仓外接口单独记录。
- 严格逐个可执行文件计，当前 `src/lib` 中没有仅一个入口可达的完整静态库。按应用功能划分，6 个专用静态库归入 5 个应用，另 4 组应用原地划分子目录。1 个混合库按 §1.7 拆开，6 个跨应用静态库保留在 `src/lib/`。

### 1.4 基础库改名

建议采用 **`relatom_base`**。名称涵盖公共原子数据、容量、输入错误处理和 BLAS/LAPACK 接口。`core` 继续拥有径向积分、数值算法与通用文件服务。两个库维持 `core → relatom_base` 的依赖方向。保留 [cal_constants](../../src/lib/relatom_base/cal_constants.f90) 和 [grasp_parameters](../../src/lib/relatom_base/grasp_parameters.f90) 的模块名及唯一参数来源。不存在要求所有调用方导入的同名 Fortran 总模块。

| 接口 | 基线 | 拟采用 |
| --- | --- | --- |
| 源码目录 | `src/lib/grasp_shared/` | `src/lib/relatom_base/` |
| CMake 静态目标、模块目录键 | `grasp_shared` | `relatom_base` |
| Unix 构建和安装静态库 | `lib/libgrasp_shared.a` | `lib/librelatom_base.a` |
| 外部链接选项 | `-lgrasp_shared` | `-lrelatom_base` |
| 构建模块搜索目录 | `<build>/modules/grasp_shared/` | `<build>/modules/relatom_base/` |
| 安装模块搜索目录 | `<prefix>/lib/grasp_shared/` | `<prefix>/lib/relatom_base/` |

0A 先改目标和编译安装接口，仍从 `src/lib/grasp_shared/` 注册 `relatom_base`，保持 74 个模块的内容、模块名与 `use` 不变。继续用 [setup_fortran_modules 与 target_link_libraries_Fortran](../../CMakeLists.txt) 从目标名生成路径，保持 `STATIC`、`PUBLIC LAPACK::LAPACK` 和各平台静态库命名规则。阶段五再将剩余源码目录改为 `src/lib/relatom_base/`，不把待迁出的文件先搬进新目录。套件选项 `GRASP_*`、环境变量、可执行文件及数据文件不随库改名。

### 1.5 生产目标与调用证据

`src/lib` 中 13 个静态库及 1 个对象库，`src/apps` 中 25 个可执行目标、1 个静态库与 1 个对象库，共 41 个生产目标。下表按全部支持配置的并集静态统计。**直接**为显式链接该库的可执行目标数，**可达**包含经其他库间接链接的入口，均对目标去重。可达不等于最终链接器抽取了每一个归档成员，更不等于运行中调用了所有过程。

| 现有静态目标 | 直接 | 可达 | 调用证据与决定 |
| --- | ---: | ---: | --- |
| `grasp_shared` | 23 | 25 | `nucleus` 经 Core、`jj2lsj_omp` 经转换库可达。改名后留在公共层。 |
| `core` | 24 | 25 | 基础数值、输入与文件服务覆盖全套入口，保留。 |
| `davidson_eigensolver` | 7 | 13 | CI 与 MCDHF 都使用 Davidson，另有 MPI 包装。保留，不把所有经 MPI 可达的程序都计作实际求解者。 |
| `mpi_module` | 9 | 9 | 9 个 MPI 入口直接使用，保留通用通信过程。求解器专用状态见 §6。 |
| `spin_angular` | 18 | 19 | 自旋角生成、CI、HFS、gJ、同位素、双正交、跃迁和 jj2lsj 共享角代数。与生成应用的 `rangular_support` 分开。 |
| `breit_angular_support` | 15 | 19 | [自旋角过程](../../src/lib/spin_angular/fixed_occupations.f90)与 [RCI 闭壳层过程](../../src/apps/ci-solver/common/accumulate_closed_shell_breit.f90)均使用 Breit 权重和缓冲。保留公共实现与默认收集器。 |
| `biorthogonal_common` | 2 | 2 | `biorthtransform` 和 `biorthtransform_mpi` 共用初末态读取、变换和角缓存。归双正交应用。 |
| `rangular_support` | 2 | 2 | `spin-angular` 和 `spin-angular_mpi` 独占列组织、排序和输出。归自旋角生成应用。 |
| `rci_common` | 2 | 2 | `ci-solver` 和 `ci-solver_mpi` 独占积分表、修正与重启。专用收集对象同行。 |
| `rmcdhf_common` | 2 | 2 | `mcdhf` 和 `mcdhf_mpi` 独占势收缩、轨道更新及 SCF 报告。归 MCDHF 应用。 |
| `transition_common` | 3 | 3 | 两个串行入口通过 `transition_serial` 调用公共过程，MPI 直接使用。三者也都直接链接公共库。 |
| `transition_serial` | 2 | 2 | [标准入口](../../src/apps/transition/serial/rtransition_main.f90)与[相位入口](../../src/apps/transition/serial/rtransition_phase_main.f90)调用同一驱动，只改变 `signed_elements`。归跃迁应用的串行实现。 |
| `wavefunction_quality` | 1 | 3 | 检查工具直接链接，两个 MCDHF 入口经 `rmcdhf_common` 可达。按 §1.7 拆成两条实际调用链。 |
| `jj2lsj_conversion` | 1 | 1 | 已在 `src/apps/jj2lsj/`，保持现状。其 OpenMP 对象库另有编译条件。 |

两种对象库需单查。[RCI 收集器](../../src/apps/ci-solver/common/collect_breit_angular_coefficient.f90) 提供外部过程而非模块。`rci_breit_collector` 同时出现在 `rci_common` 的归档输入和两个 CI 入口的 `TARGET_OBJECTS` 中，必须先于默认收集器解析，保留过滤阈值和跟踪逻辑。`jj2lsj_thread_kernels` 经转换库向 `jj2lsj_omp` 提供对象，只针对并行调用范围重编已有源码，不迁走公共算法或重复定义模块状态。

[Rust 读库](../../rust/CMakeLists.txt)在 `rust/` 定义导入目标 `csf_descriptor`，由 Core 链接，不计入上述 41 个目标。`src/lib/csf_descriptor/` 本地构建残留和空的 `src/tool/` 没有跟踪源码，不作为库搬移或清理。跨应用构建辅助文件仍由 `src/lib/` 统一维护。

### 1.6 应用内目录与构建目标

| 现有目录（相对 `src/lib/`） | 建议归属（相对 `src/apps/`） | CMake 目标与 Unix 产物 |
| --- | --- | --- |
| `biorthogonal_common/` | `biorthtransform/common/` | `biorthogonal_common`、`libbiorthogonal_common.a` |
| `spin-angular_support/` | `spin-angular/common/` | `rangular_support`、`librangular_support.a` |
| `ci-solver_common/` | `ci-solver/common/` | `rci_common`、`librci_common.a` 以及对象目标 `rci_breit_collector` |
| `mcdhf_common/` | `mcdhf/common/` | `rmcdhf_common`、`librmcdhf_common.a` |
| `transition_common/` | `transition/common/` | `transition_common`、`libtransition_common.a` |
| `transition_serial/` | `transition/serial/` | `transition_serial`、`libtransition_serial.a` |
| `wavefunction_quality/` | `wavefunction-quality/` 和 `mcdhf/common/` | 拆分后拟移除独立的 `wavefunction_quality` 目标及 `libwavefunction_quality.a`。退役条件见 §1.7。 |

前六项迁移实现目录，保留现有静态目标、归档名和安装接口，专用库继续由同一应用的多个入口复用。后续 §3、§5、§6 中以目标表示的接收方一律按此表落位。例如 `scf_stopping` 最终落在 `src/apps/mcdhf/common/scf_stopping.f90`，`breit_frequency_scale` 落在 `src/apps/ci-solver/common/breit_frequency_scale.f90`。源码目录名 `common` 不作为跨应用的 CMake 目标名。

<a id="three-directories"></a>

#### 1.6.1 三目录结构和入口归属

应用根目录保留 `CMakeLists.txt`、使用说明和应用级配置。以 MCDHF 为例，以下是 0B-1 的目标布局，数字取自当前编译清单，尚未计入 0C 及后续新增模块。

```text
src/apps/mcdhf/
├── CMakeLists.txt
├── README.md
├── common/                 50 份源码，rmcdhf_common
│   ├── CMakeLists.txt
│   ├── angular_contractions.f90
│   └── solve_radial_orbital.f90
├── serial/                 21 份源码，mcdhf
│   ├── CMakeLists.txt
│   ├── serial_mpi_context.f90
│   ├── run_scf_iterations.f90
│   └── rmcdhf_main.f90
└── mpi/                    24 份源码，mcdhf_mpi
    ├── CMakeLists.txt
    ├── rmcdhf_mcp_io.f90
    ├── mcp_density_contractions.f90
    ├── run_scf_iterations_mpi.f90
    └── rmcdhf_mpi_main.f90
```

**一次迁到最终位置。** 对前五个应用，将 §1.6 的库目录、`src/apps/<应用>/` 内的串行实现和 `src/apps/<应用>_mpi/` 内的 MPI 实现一起迁移。后四个应用已共用一个根目录，按编译目标划分文件。表中“串行独有、MPI 独有、两者共编”按两个可执行目标直接编译的 `.f90` 路径差集与交集计数，不含已编入静态库或对象库的文件。同名不同路径计入各自独有列，跨应用复用不重复搬文件。

| 应用 | 串行独有 | MPI 独有 | 两者共编 | 批次与最终落点 |
| --- | ---: | ---: | ---: | --- |
| [mcdhf](../../src/apps/mcdhf/CMakeLists.txt) | 21 | 24 | 0 | 0B-1。按上图一次迁移 95 份源码。保留[并行入口](../../src/apps/mcdhf/mpi/CMakeLists.txt)的通信、角数据读取和归约。 |
| [ci-solver](../../src/apps/ci-solver/CMakeLists.txt) | 19 | 22 | 0 | 0B-2。公共库与专用 Breit 收集对象归 `common/`。两套组装和求解实现分开。[并行目录](../../src/apps/ci-solver/mpi/CMakeLists.txt)中的 `ci_davidson_checks.f90` 随迁至 `mpi/`，仍仅供测试。 |
| [spin-angular](../../src/apps/spin-angular/CMakeLists.txt) | 8 | 10 | 0 | 0B-2。生成器支持库与配置模板归 `common/`，[并行排序和输出](../../src/apps/spin-angular/mpi/CMakeLists.txt)归 `mpi/`。公共角代数库留在 `src/lib/spin_angular/`。 |
| [biorthtransform](../../src/apps/biorthtransform/CMakeLists.txt) | 14 | 12 | 0 | 0B-2。双正交公共库归 `common/`，串行和 [MPI](../../src/apps/biorthtransform/mpi/CMakeLists.txt) 各自加载、调度和写出。 |
| [transition](../../src/apps/transition/CMakeLists.txt) | 1 | 8 | 0 | 0B-2。此行配对标准串行和 [MPI](../../src/apps/transition/mpi/CMakeLists.txt)。额外的 [transition_phase](../../src/apps/transition/serial/CMakeLists.txt) 主文件与标准主文件、8 份串行库源码一起归 `serial/`，两个主文件各自链接同一驱动，保留三个可执行文件。 |
| [hyperfine](../../src/apps/hyperfine/CMakeLists.txt) | 2 | 2 | 8 | 0B-3。两套主程序和矩阵元实现分别归 `serial/`、`mpi/`，其余归 `common/`，其中 5 份还供 gJ 使用。 |
| [gj](../../src/apps/gj/CMakeLists.txt) | 2 | 2 | 6 | 0B-3。与 hyperfine 同批调整。仅 `write_lande_g_factors.f90` 归 `gj/common/`，另外 5 份引用 hyperfine 的唯一实现。 |
| [isotope](../../src/apps/isotope/CMakeLists.txt) | 2 | 13 | 24 | 0B-3。直接共编文件归 `common/`。按目标划分 MPI 独有的组通信、直接分块和行计算等无后缀文件。独立入口 `isotope_line_shift_main.f90` 留在应用根目录，保持 `isotope-line-shift` 原有构建条件。 |
| [radial-density](../../src/apps/radial-density/CMakeLists.txt) | 1 | 1 | 6 | 0B-3。共用主程序和计算文件归 `common/`。两个 `density_parallel_*.f90` 各归其入口，按 §1.6.2 选择实现。 |

gJ 与 HFS 共用的 `read_hyperfine_options`、`read_mixing_blocks`、`hyperfine_one_electron_element`、`hyperfine_radial_integral`、`configure_debug_output` 在本方案中均由 `hyperfine/common/` 提供。一次更新四个目标的源清单，不在 gJ 下复制。若实施前确认要提取跨应用库，先定最终提供方再直接落位，本计划不预设新增库。

三批完成后，`src/apps/` 的一级应用目录预计由 20 个减为 14 个。现有 5 个独立 `*_mpi/` 目录和 `transition_phase/` 的内容全部核清后不再单独注册。仅有一种实现的 `nucleus`、`wfn-estimator`、`energy-levels`、`jj2lsj`、`wavefunction-quality` 保持原布局，不建空目录。全配置并集仍为 25 个可执行目标。

#### 1.6.2 目录、编译目标和同名模块

顶层每个应用只注册一次。应用根负责按依赖顺序注册子目录。下面以 MCDHF 示意，顶层无条件注册 `src/apps/mcdhf`，替换原来的独立公共库和两套入口注册。0C 前应先注册其依赖的 `wavefunction_quality`。

```cmake
add_subdirectory(common)
if(GRASP_BUILD_SERIAL_APPS)
    add_subdirectory(serial)
endif()
if(TARGET mpi_module)
    add_subdirectory(mpi)
endif()
```

- **独立公共目标。** 公共过程不依赖任一入口实现时，沿用 §1.6 的专用静态库。MCDHF 串行和 MPI 分别直接导入公共库中的 32、34 个模块，未见公共库反向导入任一入口或 `mpi_module`。保留测试所需的公共目标，即使两个入口都关闭也要核对现行目标清单。
- **共用源码按目标编译。** `common/` 表示源码归属，不强制新建静态库。后四个应用先保留逐目标编译方式。径向密度的[串行](../../src/apps/radial-density/serial/density_parallel_serial.f90)与 [MPI](../../src/apps/radial-density/mpi/density_parallel_mpi.f90)文件都定义 `density_parallel`。共用的主程序、密度计算、调试配置和混合文件读取依赖该接口，必须为每个目标选定一套实现后分别编译。
- **同名模块隔离。** [构建验收配置](../../cmake/FortranAcceptance.cmake)按目标分配模块目录。MCDHF 继续分别使用 `modules/rmcdhf_common/`、`modules/mcdhf/`、`modules/mcdhf_mpi/`。禁止递归收集整个应用树给同一目标，禁止把两套变体的模块搜索路径互相加入。应用的 `mpi/` 与全套共用的 `src/lib/mpi/` 分开。
- **保留真实变体。** MCDHF 的 9 对同名模块与[变体清单](../../test/rmcdhf/check_source_layout.py)一致。仅 `check_orbital_damping.f90` 两份文件逐字节相同。以 [串行 MCP 连接](../../src/apps/mcdhf/serial/connect_mcp_files.f90)和 [MPI MCP 连接](../../src/apps/mcdhf/mpi/connect_mcp_files.f90)为例，同一模块名分别调用本地和 MPI 输入接口。0B 保留全部变体，包括内容相同的包装。CI、双正交和自旋角生成也分别有 15、11、2 对同名模块。实现去重须另查依赖、状态和运算次序，不与路径迁移混做。
- **跃迁安装。** [公共库安装函数](../../src/apps/transition/common/CMakeLists.txt)当前依赖父子目录作用域。可将安装函数提升至应用根并按原条件调用，或由 `common/` 唯一注册相邻的 `serial/` 并指定独立构建目录。两条路径只选其一。保留关闭串行时的公共库安装、旧归档检查以及开启时两个静态库的同步刷新。

### 1.7 wavefunction_quality 的实际拆分边界

[质量库清单](../../src/apps/wavefunction-quality/CMakeLists.txt)中只有 5 个模块。按模块导入追踪，它们在生产程序中分为两组。整体移入检查工具会使 MCDHF 依赖一个可关闭的串行入口。

| 模块 | 生产使用者 | 计划落位 |
| --- | --- | --- |
| `quality_report_format` | [命令处理](../../src/apps/wavefunction-quality/wavefunction_quality_command.f90)和[报告表](../../src/apps/wavefunction-quality/inspect_report_tables.f90) | `src/apps/wavefunction-quality/` |
| `mixing_snapshot_inspection` | 同一工具的混合文件检查和报告 | `src/apps/wavefunction-quality/` |
| `radial_snapshot_inspection` | 同一工具的径向文件检查和报告 | `src/apps/wavefunction-quality/` |
| `radial_grid_identification` | 仅由上项识别默认网格，经该模块服务检查工具 | `src/apps/wavefunction-quality/` |
| `radial_equation_defects` | [scf_radial_assessment](../../src/apps/mcdhf/common/scf_radial_assessment.f90) 直接调用 `evaluate_radial_defects`，检查工具没有读取它 | `src/apps/mcdhf/common/`，并入 `rmcdhf_common` |

将前四项编进 [wavefunction-quality 可执行目标](../../src/apps/wavefunction-quality/CMakeLists.txt)。把第五项连同 `defect_measure` 作为只读诊断保留在 MCDHF 内部，保留离散和微分残差、不可用标记、峰值位置和分量。切断 `rmcdhf_common → wavefunction_quality`。移除原库的 `PUBLIC` 传递依赖前逐项核查 Core 和基础层的直接可见性。保持 [radial_defects 测试](../../test/f2018/radial_defects.f90)通过求解器目标访问该模块。

原库目前安装归档和模块。先验证已知外部用户能迁到新提供方，列出从可执行目标无法再直接获得的链接接口。若发现外部依赖前四项，保留应用目录内的静态目标供其链接，直到迁移完成。无独立用户且测试已切换后才退役旧库、旧模块目录及验收目标条目，避免丢失公共接口。

## 2. 保留的公共模块（27 个）

下列模块承载多个独立调用方之间的公共数据，或提供底层统一接口。保留模块不代表每个历史字段都有实际用途。专用字段的核查条件见 §7。

### 2.1 常量与基础接口（9 个）

| 原模块 | 库外 | 库内 | 调用依据与处理边界 |
| --- | ---: | ---: | --- |
| [cal_constants](../../src/lib/relatom_base/cal_constants.f90) | 1 | 1 | 集中定义网格、轨道容量和编码槽。库外直接用户是波函数质量检查，其他调用方经 `grasp_parameters` 取值。[网格脚本](../../scripts/patch_grasp_grid.py) 同时定位这两个文件。 |
| [grasp_parameters](../../src/lib/relatom_base/grasp_parameters.f90) | 138 | 26 | 统一转导 `cal_constants` 的容量和编码常量。径向网格、轨道、CSF 以及 SCF 各层按同一上限声明数组，不在接收库复制参数。 |
| [numeric_constants](../../src/lib/relatom_base/numeric_constants.f90) | 71 | 1 | 自旋角代数、jj2lsj、RCI 和独立的 Breit 收集器共用数值及角容差。保留现有初始化属性，不借迁移改成编译期参数。 |
| [blas_lapack_interfaces](../../src/lib/relatom_base/blas_lapack_interfaces.f90) | 23 | 0 | Core、Davidson、MPI、RCI 和 MCDHF 共用 LP64 显式接口。绑定、整数宽度和精度须一致。 |
| [input_error_handling](../../src/lib/relatom_base/input_error_handling.f90) | 118 | 3 | 输入读取、提示刷新与中止回调跨程序共用。还被文件单元、调试设置及 SCF 策略导入，保持串行接口独立于 MPI。 |
| [atomic_calculation_state](../../src/lib/relatom_base/atomic_calculation_state.f90) | 146 | 1 | 机器精度、单位、核电荷、电子数和计算光速跨原子程序共用。SCF 的选态和修正量另按字段核查。 |
| [calculation_input_defaults](../../src/lib/relatom_base/calculation_input_defaults.f90) | 51 | 0 | Core、求解器、角系数、双正交和跃迁入口共享输入选项及混合文件种类。保留读取和初始化时序。 |
| [calculation_file_units](../../src/lib/relatom_base/calculation_file_units.f90) | 72 | 0 | 计算日志和摘要由多种入口及 Core 报告例程共同维护。保留默认单元和按需打开行为，专用缓存单元另查。 |
| [debug_output_settings](../../src/lib/relatom_base/debug_output_settings.f90) | 96 | 0 | 径向、角系数、Breit 收集器、性质计算和 MPI 共用诊断控制。保留相同开关和输出条件。 |

### 2.2 核参数与径向数据（6 个）

| 原模块 | 库外 | 库内 | 调用依据与处理边界 |
| --- | ---: | ---: | --- |
| [nuclear_model_parameters_state](../../src/lib/relatom_base/nuclear_model_parameters_state.f90) | 31 | 0 | 核模型参数由 Core 读取并经 MPI 传递，初猜、MCDHF、RCI、双正交及跃迁均访问。保留点核与有限核分支。 |
| [nuclear_potential_state](../../src/lib/relatom_base/nuclear_potential_state.f90) | 11 | 0 | Core 构造的核势供初猜、MCDHF 直接势、单电子积分和 RCI 重启使用。保持存储量为 −`rV_nuc`。 |
| [isotope_properties](../../src/lib/relatom_base/isotope_properties.f90) | 7 | 0 | 核输入和 MPI 广播提供核自旋、磁偶极矩和电四极矩，HFS 与 gJ 读取。仅凭模块名称不能归入 isotope 应用。 |
| [radial_grid_state](../../src/lib/relatom_base/radial_grid_state.f90) | 93 | 0 | 初猜、方程求解、性质积分和波函数质量检查共用同一活动网格、导数和点数。区分活动点与额外十个工作点。 |
| [radial_wavefunctions](../../src/lib/relatom_base/radial_wavefunctions.f90) | 81 | 0 | 正式 P/Q、原点参数和末网格点供多种求解及性质程序使用。当前、初态、末态轨道集保持独立，与单轨道试解分开。 |
| [radial_quadrature_workspace](../../src/lib/relatom_base/radial_quadrature_workspace.f90) | 44 | 0 | 径向积分和多类调用者共用被积函数数组、辅助数组与有效末点。保留填充区及复用次序。积分权重另归 Core。 |

### 2.3 CSF 与自旋角公共数据（6 个）

| 原模块 | 库外 | 库内 | 调用依据与处理边界 |
| --- | ---: | ---: | --- |
| [orbital_csf_basis](../../src/lib/relatom_base/orbital_csf_basis.f90) | 195 | 3 | Core 读入轨道量子数和占据表，角系数、MCDHF、RCI 与性质程序按相同轨道和 CSF 序号访问。保留双基组布局与索引种类。 |
| [csf_coupling_data](../../src/lib/relatom_base/csf_coupling_data.f90) | 13 | 0 | 描述符读取和查询、基组合并、角系数、CI 及双正交共用子壳层与累积耦合编码。保留字节宽度、总 J 和宇称槽。 |
| [csf_pair_angular_state](../../src/lib/relatom_base/csf_pair_angular_state.f90) | 35 | 0 | [CSF 对量子数](../../src/lib/core/csf_pair_quantum_numbers.f90) 和闭壳层过程与 `spin_angular`、RCI、jj2lsj 共用当前 bra/ket 占据及耦合，不能使 Core 依赖 `spin_angular`。 |
| [angular_coefficient_buffer_state](../../src/lib/relatom_base/angular_coefficient_buffer_state.f90) | 10 | 0 | [Core 缓冲管理](../../src/lib/core/angular_coefficient_buffer.f90)、MCP 输出、Breit、角系数生成、RCI 及同位素程序共用标签和数值，必须保持同一实例。 |
| [angular_symmetry_labels](../../src/lib/relatom_base/angular_symmetry_labels.f90) | 16 | 0 | Core、RCI、MCDHF、HFS、gJ、径向密度及跃迁报告共同格式化 J、宇称和能级编号。保持输出列宽。 |
| [first_order_csf_cutoffs](../../src/lib/relatom_base/first_order_csf_cutoffs.f90) | 10 | 0 | Core 的角文件输入、性质报告、HFS、gJ、MCDHF 和跃迁读取一级截断。阶段三核定与通用一级开关的关系，区别于按块的截断数组。 |

### 2.4 矩阵、本征态及初末态（6 个）

| 原模块 | 库外 | 库内 | 调用依据与处理边界 |
| --- | ---: | ---: | --- |
| [hamiltonian_symmetry_blocks](../../src/lib/relatom_base/hamiltonian_symmetry_blocks.f90) | 46 | 1 | CSF 读取、角系数生成、MCDHF 和 RCI 共用块维数与选根数。保留块首哨兵和数组所有权，区分 EOL 专用偏移。 |
| [sparse_hamiltonian_storage](../../src/lib/relatom_base/sparse_hamiltonian_storage.f90) | 20 | 0 | MCDHF 和 RCI 组装矩阵，[串行乘法](../../src/lib/core/sparse_symmetric_matvec.f90)及 [MPI 乘法](../../src/lib/mpi/mpi_sparse_matrix_product.f90)访问同一存储约定。保留本地列、对角末项和 64 位偏移。 |
| [eigenstate_expansions](../../src/lib/relatom_base/eigenstate_expansions.f90) | 50 | 1 | 两个求解器与性质、跃迁程序共用能量平移及每根连续排列的混合系数。保留初态、末态及活动态各自的所有权。 |
| [selected_level_indices](../../src/lib/relatom_base/selected_level_indices.f90) | 35 | 0 | RCI、双正交、HFS、同位素和跃迁共同使用选定能级编号。与 SCF 的 EOL 选根权重及块映射分别核定。 |
| [level_symmetry_metadata](../../src/lib/relatom_base/level_symmetry_metadata.f90) | 33 | 0 | 混合文件、性质、jj2lsj 及跃迁按能级读取 2J+1 和宇称。保留各套能级与对应能量数组的次序。 |
| [biorthogonal_orbital_sets](../../src/lib/relatom_base/biorthogonal_orbital_sets.f90) | 22 | 0 | 双正交和跃迁两组独立目标均读取初末态量子数、能量及原点指数。保留公共轨道集，避免跃迁库依赖整个双正交求解库。合并基组反向映射仅跃迁使用，可在阶段五另查。 |

## 3. 可整体迁移的专用模块（21 个）

| 原模块 | 库外 | 库内 | 接收目标 | 调用依据与处理边界 |
| --- | ---: | ---: | --- | --- |
| [angular_recoupling_backup](../../src/lib/spin_angular/angular_recoupling_backup.f90) | 3 | 0 | `spin_angular` | 仅单电子标量、单电子张量和双电子角系数过程保存与恢复重耦合状态。依赖 `grasp_parameters` 和 `numeric_constants`。 |
| [high_j_subshell_term_data](../../src/lib/spin_angular/high_j_subshell_term_data.f90) | 2 | 0 | `spin_angular` | 仅 `jj_subshell_term_decoding` 和 `jj_subshell_term_lookup` 查高 j 项表。保留 2j=9 与 11 至 37 的分表索引。 |
| [subshell_term_multiplicities](../../src/lib/spin_angular/subshell_term_multiplicities.f90) | 2 | 0 | `spin_angular` | 同一对解码和查找过程读取低 j 项编码。与高 j 表一并移动，保留编码和表序。 |
| [jj_reduced_coefficients](../../src/lib/spin_angular/jj_reduced_coefficients.f90) | 8 | 0 | `spin_angular` | 低 j 的中间项范围只供 jj 中间项、CFP 和约化 W 过程使用，保留按占据奇偶分类的上下界。 |
| [jj_reduced_coefficients_9](../../src/lib/spin_angular/jj_reduced_coefficients_9.f90) | 4 | 0 | `spin_angular` | 三个中间项选择过程及高 j 的 W 矩阵元读取 2j=9 表，保持 301 至 306 的外部编号。 |
| [jj_reduced_coefficients_11](../../src/lib/spin_angular/jj_reduced_coefficients_11.f90) | 4 | 0 | `spin_angular` | 同一组调用者访问 2j≥11 表，保留与高 j 编码表之间的对应关系。 |
| [jj_tensor_coupling_tables](../../src/lib/spin_angular/jj_tensor_coupling_tables.f90) | 15 | 0 | `spin_angular` | 仅当前子壳层态、单电子张量及多壳层电子转移等自旋角过程使用 bra/ket 表。与角文件生成和排序分开。 |
| [correlation_orbital_flags](../../src/apps/mcdhf/common/correlation_orbital_flags.f90) | 6 | 0 | `rmcdhf_common` | 串行和 MPI 的 EOL 输入设置关联轨道，正交化、径向试解、阻尼和快照读取。按现有轨道容量分配。 |
| [expected_orbital_nodes](../../src/apps/mcdhf/common/expected_orbital_nodes.f90) | 3 | 0 | `rmcdhf_common` | 两个 SCF 选项入口设置目标节点数，`solve_radial_orbital` 检查试解。通用节点计数阈值归 Core。 |
| [orbital_inversion_flags](../../src/apps/mcdhf/common/orbital_inversion_flags.f90) | 6 | 0 | `rmcdhf_common` | 两套选项入口设置是否抑制径向解反转，`damp_orbital_update` 和径向求解使用。保留各轨道标志。 |
| [scf_orbital_order](../../src/apps/mcdhf/common/scf_orbital_order.f90) | 8 | 0 | `rmcdhf_common` | EOL 输入、两套主循环、同 κ 正交化、乘子配对和报告共用更新顺序。保持轨道编号与更新位置的区别。 |
| [scf_orthogonality_control](../../src/apps/mcdhf/common/scf_orthogonality_control.f90) | 11 | 0 | `rmcdhf_common` | 两套入口、选项、轨道改善和主循环读写正交控制，快照保存。与通用正交化数值过程分离。 |
| [scf_stopping](../../src/apps/mcdhf/common/scf_stopping.f90) | 4 | 0 | `rmcdhf_common` | 两套主循环调用停止决策，`scf_diagnostics` 与 `scf_report` 读取状态。与仍受 Core 调用的 `scf_policy` 分批处理。 |
| [hydrogenic_screening](../../src/apps/wfn-estimator/hydrogenic_screening.f90) | 2 | 0 | `wfn-estimator` | 仅 `set_hydrogenic_screening` 和 `estimate_hydrogenic_orbitals` 使用屏蔽常量，属于初猜生成。 |
| [initial_orbital_selection](../../src/apps/wfn-estimator/initial_orbital_selection.f90) | 5 | 0 | `wfn-estimator` | 已有波函数、类氢及 Thomas–Fermi 三条初猜路径与生成和未初始化报告共用完成标志。后续求解器不读取。 |
| [initial_orbital_source](../../src/apps/wfn-estimator/initial_orbital_source.f90) | 5 | 0 | `wfn-estimator` | 相同三条初猜路径、生成控制和摘要维护来源与读取标志。保留原路径容量和来源记录。 |
| [ls_jj_subshell_terms](../../src/apps/jj2lsj/ls_jj_subshell_terms.f90) | 4 | 0 | `jj2lsj_conversion` | 仅 `jj2lsj_conversion` 与 `low_j`、f6、f7 系数表使用项类型。加入现有转换静态库，不向线程内核复制一份状态。 |
| [breit_frequency_scale](../../src/apps/ci-solver/common/breit_frequency_scale.f90) | 6 | 0 | `rci_common` | 串行和 MPI 选项及报告、Breit Bessel 核与 RCI 重启记录使用同一频率缩放。跃迁不读取。 |
| [biorthogonal_subshell_layout](../../src/apps/biorthtransform/common/biorthogonal_subshell_layout.f90) | 17 | 0 | `biorthogonal_common` | 双正交库 5 份源码及串行、MPI 各 6 份源码按 κ 分组及旋转轨道。保留原点系数与有效末点同步更新。 |
| [transition_matrix_workspace](../../src/apps/transition/common/transition_matrix_workspace.f90) | 14 | 0 | `transition_common` | 跃迁公共库 10 份源码、串行和 MPI 各 2 份源码管理多极选项、角系数、两种电跃迁规范和磁矩阵元缓存。 |
| [transition_off_diagonal_flags](../../src/apps/transition/common/transition_off_diagonal_flags.f90) | 6 | 0 | `transition_common` | 跃迁公共库 4 份源码及两套多极选项读取过程筛选 M1/E2 的不同 J，保持原筛选语义。 |

接收目标基于 §1.2 的依赖关系，迁移目录采用 §1.6 的映射。三个初猜模块直接加入 [wfn-estimator](../../src/apps/wfn-estimator/CMakeLists.txt)，不新增静态库。自旋角查找表进入计算库 `spin_angular`，不放入负责文件生成的 `rangular_support`。

## 4. 随基础算法迁入 core 的模块（5 个）

| 原模块 | 库外 | 库内 | 调用依据与处理边界 |
| --- | ---: | ---: | --- |
| [radial_derivative_stencil](../../src/lib/core/radial_derivative_stencil.f90) | 2 | 0 | 只有 `radial_stencil_weights` 写入 13 点微分模板，`radial_wavefunction_derivatives` 使用。权重和微分过程归同一库。 |
| [radial_stepping_coefficients](../../src/lib/core/radial_stepping_coefficients.f90) | 2 | 0 | Core 初始化起步权重，初猜的 `integrate_homogeneous_radial_segment` 读取。后者已链接 Core。 |
| [radial_quadrature_weights](../../src/lib/core/radial_quadrature_weights.f90) | 4 | 0 | Core 初始化并在求积和 Hartree Y/Z 中使用，RCI 的 `evaluate_breit_hartree_z` 复用部分权重，已能访问 Core。 |
| [radial_node_count_settings](../../src/lib/core/radial_node_count_settings.f90) | 5 | 0 | Core 的 `radial_node_count` 使用阈值和跟踪信息。初猜、两套 SCF 选项及波函数质量检查均依赖 Core。保留诊断 rank 和阈值初始化顺序。 |
| [log_factorial_cache](../../src/lib/core/log_factorial_cache.f90) | 4 | 0 | Core 的 `log_factorial_table` 初始化，`relativistic_three_j` 与两个 Racah 实现读取。重编 Racah 的 jj2`lsj_thread_kernels` 也已直接依赖 Core。 |

前三项由 [radial_stencil_weights](../../src/lib/core/radial_stencil_weights.f90) 共同维护。移动时保留表的初值、建立顺序及共享实例，不在不同应用中分别生成数值表。

## 5. 拆分混合职责（8 个）

### 5.1 分拆清单

| 原模块 | 库外 | 库内 | 调用依据与处理边界 |
| --- | ---: | ---: | --- |
| [bessel_function_workspace](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/lib/grasp_shared/bessel_function_workspace.f90) | 6 | 0 | RCI 4 份与跃迁 2 份源码读取两组互不相交的数组。按 §5.2 分入两个专用库。 |
| [hamiltonian_correction_flags](../../src/apps/ci-solver/common/hamiltonian_correction_flags.f90) | 28 | 0 | 仅一级微扰开关跨应用，其他五个修正开关专属 RCI。将通用开关和截断语义放在一起，重启序列保持不变。 |
| [csf_block_cutoffs](../../src/apps/spin-angular/common/csf_block_cutoffs.f90) | 19 | 0 | 角系数生成按块索引，RCI 使用当前块的标量及完整重启数组。分入 `rangular_support` 和 `rci_common`。 |
| [transition_basis_blocks](../../src/apps/transition/common/transition_basis_blocks.f90) | 28 | 0 | 同时容纳公共基组、jj2lsj、双基组跃迁及 RCI 映射，按 §5.3 划分，避免同名索引误合并。 |
| [radial_dirac_workspace](../../src/apps/mcdhf/common/radial_dirac_workspace.f90) | 17 | 0 | Core 和初猜只需方程系数。试解、末点、原点参数和源项归 `mcdhf_common`。 |
| [scf_radial_potentials](../../src/apps/mcdhf/common/scf_radial_potentials.f90) | 20 | 0 | 初猜与 MCDHF 共用 Y 势，非齐次原点解另需交换源。阶段四调整原点接口后分离。 |
| [radial_difference_coefficients](../../src/lib/core/radial_difference_coefficients.f90) | 10 | 1 | 积分表和原点边界由 Core 维护。按 0C 后的调用方重新判定延迟修正的归属，见 §5.4。 |
| [radial_status](../../src/lib/core/radial_status.f90) | 18 | 0 | Core 匹配、MPI 失败传递和 MCDHF 检查共用错误接口。仅 `check_occupations` 读取 SCF 及冻结轨道状态，先拆该过程。 |

### 5.2 RCI、跃迁和一级截断

| 字段 | 调用证据与归属 |
| --- | --- |
| `breit_photon_wave_numbers`、`breit_phi_minus_one`、`breit_psi_minus_one` | [Breit 核构造](../../src/apps/ci-solver/common/build_breit_bessel_kernels.f90)、积分表及库仑与横向积分使用。进入 `rci_common`。 |
| `transition_spherical_bessel_values`、`cross_component_product_difference`、`same_component_product_sum` | [单粒子跃迁矩阵元](../../src/apps/transition/common/single_particle_transition_element.f90)和跃迁 Bessel 构造使用。进入 `transition_common`。两个新模块均从 `grasp_parameters` 直接取得容量，消除调用方经旧工作区间接导入容量的路径。 |
| `use_first_order_csf_perturbation` | [性质输入](../../src/lib/core/property_radial_grid.f90)、报告、HFS、gJ、跃迁选项和 RCI 都访问。可并入 `first_order_csf_cutoffs`，开关和截断值分别保留原输入语义，不自动关联不同程序的设置。 |
| `include_transverse_interaction`、`include_vacuum_polarization`、`estimate_self_energy`、`include_normal_mass_shift`、`include_specific_mass_shift` | 只在 RCI 选项、积分准备、组装及[重启记录](../../src/apps/ci-solver/common/rci_restart_records.f90)中使用。模块余部归 `rci_common`。 |
| `active_csf_cutoffs`、`csf_cutoff_by_block` | [角系数生成](../../src/apps/spin-angular/serial/compute_mcp_angular_coefficients.f90)按对称块使用前者，保留 MPI 广播及输入摘要。RCI 在[切换块](../../src/apps/ci-solver/serial/solve_hamiltonian_blocks.f90)时把后者的当前项复制到前者第一个元素。RCI 改为显式传递当前截断值，保留按块数组供重启、检查和复用。对照多块不同截断，避免把第一块的值沿用于全部块。 |

### 5.3 分清块计数和两套同名映射

| `transition_basis_blocks` 内字段 | 建议接收方及核查点 |
| --- | --- |
| `transition_block_count`、`cumulative_csf_counts` | 保留公共基组块信息。[完整基组读取](../../src/lib/core/csf_full_basis_reader.f90)、[混合文件](../../src/lib/core/mixing_file_format.f90)、MPI、双正交、性质和跃迁使用。保留现有累计数的边界及顺序。 |
| `transition_level_counts_by_block`、`transition_csf_counts_by_block`、`transition_two_j_by_block` | 仅 [jj2lsj 读块](../../src/apps/jj2lsj/read_mixing_blocks.f90)和转换使用，归 `jj2lsj_conversion`。 |
| `transition_csf_basis_ids`、`initial_transition_block_count`、`final_transition_block_count`、`initial_cumulative_csf_counts`、`final_cumulative_csf_counts` | 仅跃迁两侧基组加载、角缓存及线强使用，归 `transition_common`。保留初末态次序、基组身份和原数组范围。 |
| `level_block_indices` | 这是 `real(real64)` 指针。[RCI 串行](../../src/apps/ci-solver/serial/read_ci_mixing_coefficients.f90)和 [MPI](../../src/apps/ci-solver/mpi/read_ci_mixing_coefficients_mpi.f90) 有分配及写入，未见有效读取。先隔离于 RCI，按阶段五核定退役。 |
| `mixing_file_electron_count`、`mixing_file_csf_count`、`mixing_file_orbital_count`、`mixing_file_level_count`、`mixing_file_block_count` | 未见生产引用。按阶段五检查外部接口，未定前保留声明。 |

另一个 `transition_block_indices` 中的 `level_block_indices` 是**整数指针**，由 [EOL 选态](../../src/apps/mcdhf/serial/read_eol_average_options.f90)分配和赋值，[混合更新](../../src/apps/mcdhf/serial/update_scf_mixing.f90)确实按它访问目标根所属的块。两个对象不得因同名而合并、改型或一起删除。

### 5.4 径向接口的拆分顺序

- **方程与试解。** [径向方程系数](../../src/lib/core/radial_dirac_coefficients.f90)和[初猜齐次积分](../../src/apps/wfn-estimator/integrate_homogeneous_radial_segment.f90)使用 `large_equation_coefficients`、`small_equation_coefficients`，归 `core`。两条 `trial_*_component`、两个 `trial_*_origin_parameter`、`trial_orbital_last_grid_index` 及 `large_radial_source`、`small_radial_source` 仅属 MCDHF。保留试解与正式 P/Q 分离，失败时不能用部分试解覆盖正式轨道。
- **直接势与交换源。** `orbital_y_potential` 供 Thomas–Fermi 初猜、Core 和 MCDHF 使用，归 Core 径向接口。`large_exchange_source`、`small_exchange_source` 由 MCDHF 持有，按 §6.2 传给非齐次求解路径。不得使齐次初猜依赖已分配的 SCF 数组。
- **错误和判据。** 把 `check_occupations` 移至 `mcdhf_common`，保留跳过冻结轨道、检出首个非法权重和记录轨道号的行为。`radial_issue`、`match_problem`、`positive_finite`、`binding_problem` 随通用径向检查归 Core。[MPI 错误传递](../../src/lib/mpi/mpi_radial_status.f90)仍使用同一类型及阶段、原因、点号、轨道和 rank。
- **积分表和差分。** `radial_status` 导入 `scf_origin_last`，所以先迁出通用错误模块或与差分模块同批迁移。Core 维护 `five_point_weights` 与 `six_point_weights`，RCI 的 [Breit Hartree Z](../../src/apps/ci-solver/common/evaluate_breit_hartree_z.f90) 复用前者。原点边界由 Core 持有。基线的 `deferred_correction` 由 [MCDHF 计算](../../src/apps/mcdhf/common/calculate_deferred_corrections.f90)与[径向残差评价](../../src/apps/mcdhf/common/radial_equation_defects.f90)共同调用。0C 后两个过程均属 `rmcdhf_common`，若复查仍只有它们调用，将修正函数随之归入该目标。若有独立使用者，保留在 Core 并由上层调用。保留端点模板、有效支撑、运算次序和修正范围。

## 6. 解除依赖后迁移或合并（12 个）

| 原模块 | 库外 | 库内 | 调用依据与处理边界 |
| --- | ---: | ---: | --- |
| [scf_iteration_state](../../src/apps/mcdhf/common/scf_iteration_state.f90) | 40 | 2 | 最终由 `rmcdhf_common` 持有每轮误差、试解历史、势系数和释放过程。Core 原点解及 MPI 收集当前直接访问，库内还有 `radial_status` 与 `scf_policy` 两个调用方。 |
| [scf_policy](../../src/apps/mcdhf/common/scf_policy.f90) | 22 | 0 | 两套 SCF 入口和公共迭代过程使用。Core 的 `orbital_multiplier` 读取 `difference_weight`，策略自身又使用阻尼历史。与乘子过程一起归 `rmcdhf_common`。 |
| [scf_damping_factors](../../src/apps/mcdhf/common/scf_damping_factors.f90) | 8 | 1 | 两套输入与求解以及阻尼诊断使用。`release_eol_selection` 释放混合阻尼数组，随其所有者归 `rmcdhf_common`，保留轨道阻尼与混合阻尼的区别。 |
| [block_mean_energies](../../src/apps/mcdhf/common/block_mean_energies.f90) | 9 | 1 | 仅 MCDHF 主循环、分块求解、混合更新及诊断输出使用，`release_scf_workspace` 释放。随迭代状态迁入 `rmcdhf_common`。 |
| [symmetry_block_offsets](../../src/apps/mcdhf/common/symmetry_block_offsets.f90) | 13 | 1 | MCDHF 的全局 CSF、根和展开列偏移由迭代状态释放。随之归 `rmcdhf_common`，保持前面各块累计大小及一基索引。 |
| [transition_block_indices](../../src/apps/mcdhf/common/eol_level_blocks.f90) | 9 | 1 | 实际只有 EOL 选择、混合与报告使用整数块映射，`release_eol_selection` 释放。归 `rmcdhf_common`，现名 `eol_level_blocks`，见 §5.3。 |
| [orbital_lagrange_multipliers](../../src/apps/mcdhf/common/orbital_lagrange_multipliers.f90) | 6 | 1 | 两套乘子计算、势收缩、约束及快照使用，迭代结束时释放轨道对和乘子。归 `rmcdhf_common`。 |
| [fixed_orbital_flags](../../src/apps/mcdhf/common/fixed_orbital_flags.f90) | 17 | 1 | 两套 SCF 与公共求解器维护冻结轨道，库内只有 `check_occupations` 引用。在 §5.4 移出该检查后归 `rmcdhf_common`。 |
| [closed_core_subshells](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/lib/grasp_shared/closed_core_subshells.f90) | 4 | 0 | 两套 MCDHF 主程序、Core 描述符输入和 MPI 输入校验闭壳层数。通过显式输入传递或收回 MCDHF 输入状态，保留独立来源交叉检查。 |
| [rmcdhf_mcp_options](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/lib/grasp_shared/rmcdhf_mcp_options.f90) | 4 | 0 | Core 安装角文件头时写入，SCF 选项和摘要分别读取对角限制与一级标志。收归 MCDHF 输入接口，避免重复状态。 |
| [mcp_file_metadata](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/lib/grasp_shared/mcp_file_metadata.f90) | 2 | 0 | Core 写最大多极阶数，MCDHF 势回放读取。优先从角文件头查询，文件单元数组另核，见 §6.3。 |
| [biorthogonal_transition_selection](../../src/apps/biorthtransform/common/biorthogonal_transition_selection.f90) | 6 | 0 | 双正交程序与公共库选择 J，只有 Core 报告分支阻止迁移。分离报告后归 `biorthogonal_common`。 |

### 6.1 关键依赖路径

箭头表示左侧直接导入右侧。图中只列阻碍迁移的路径。

```text
core/orbital_multiplier → scf_policy → scf_iteration_state
core/radial_origin_solution → scf_iteration_state
mpi/mpi_origin_partners → scf_iteration_state
core/radial_dirac_coefficients → radial_status
    radial_status → scf_iteration_state、fixed_orbital_flags、radial_difference_coefficients
scf_iteration_state
    release_eol_selection → scf_damping_factors、transition_block_indices
    release_scf_workspace → orbital_lagrange_multipliers、block_mean_energies、symmetry_block_offsets
```

[迭代状态](../../src/apps/mcdhf/common/scf_iteration_state.f90)还从 `grasp_parameters`、`orbital_csf_basis`、`atomic_calculation_state`、`hamiltonian_symmetry_blocks` 和 `eigenstate_expansions` 取得公共数据。迁移后保留调用方拥有 CSF 基组、EOL 选择独立释放、SCF 工作区按分配状态释放的约定。避免重复分配或两方释放同一对象。

### 6.2 解除 SCF 与 Core、MPI 的耦合

1. [orbital_multiplier](../../src/apps/mcdhf/common/orbital_multiplier.f90) 的生产调用方只有[串行](../../src/apps/mcdhf/serial/calculate_lagrange_multipliers.f90)和 [MPI](../../src/apps/mcdhf/mpi/calculate_lagrange_multipliers_mpi.f90) 乘子计算。把过程与 `scf_policy` 一起移到 `rmcdhf_common`。先允许策略读取仍在共享层的阻尼历史。保留 `difference_weight`、两个投影分别积分及复制动能项按进程数分摊的顺序。
2. [原点解](../../src/lib/core/radial_origin_solution.f90) 仍归 Core。[初猜](../../src/apps/wfn-estimator/solve_homogeneous_radial_equation.f90)走齐次分支 1，[轨道求解](../../src/apps/mcdhf/common/solve_radial_orbital.f90)和[径向评价](../../src/apps/mcdhf/common/scf_radial_assessment.f90)另需非齐次分支。向分支 2 显式提供 `direct_coefficient_count`、`direct_orbital_indices`、`direct_coefficients` 及交换源。核对零项、未分配数组、点核、有限核及变分分支 3，保留原点回退和失败语义。不得把容量当作有效项数。
3. [mpi_origin_partners](../../src/lib/mpi/mpi_origin_partners.f90) 仅由 [improve_orbital_mpi](../../src/apps/mcdhf/mpi/improve_orbital_mpi.f90) 调用。保留 MPI 辅助过程，显式传入索引、系数、计数与容量。将成对扩容操作下移或交给调用方，消除对 SCF 扩容过程的直接导入。保留单 rank、全空、局部空缓冲分支，按 rank 顺序收集、首次出现顺序建表、原顺序累加重复项。对照逐项索引和系数位模式。
4. 确认 §5.4 的占据检查已移出。迭代状态及两个释放过程关联的五个模块同批迁入 `rmcdhf_common`，核对 `fixed_orbital_flags` 无共享层引用。反复启动、重置和释放，检查残留历史、二次释放与提前退出。

### 6.3 输入和报告的交界

- [角输入](../../src/lib/core/angular_solver_input.f90) 的 `install_angular_metadata` 从 `angular_input%file%header` 提取 `max_multipole_rank` 及 `interaction_flags` 的第 0、1 位。让[角势回放](../../src/apps/mcdhf/common/angular_potential_replay.f90)、对角限制检查和摘要共用头部查询。核对串行与 [MPI 输入](../../src/lib/mpi/mpi_mcp_calculation_input.f90)中头部的有效期和可见性，再消除全局副本。`mcp_input_units` 未见生产读取，另做退役核查。
- [Core 描述符输入](../../src/lib/core/rmcdhf_csf_input.f90)、[MPI 描述符输入](../../src/lib/mpi/mpi_rmcdhf_csf_input.f90)与两套主程序核对闭壳层数。显式传递预期计数，保留描述符和角文件不一致时的错误路径，不能拿同一来源的值互相比较。
- [report_pair_inputs](../../src/lib/core/biorthogonal_state_files.f90) 仅在双正交报告的相应分支访问 J 选择。[跃迁报告](../../src/apps/transition/common/transition_line_report.f90) 传入 `include_transformed=.true.`。由双正交层提供选择数据或输出独有字段，Core 保留通用文件报告。分别核对同态、不同态、全部 J、选择 J 及变换后清单输出。

## 7. 退役候选与保留模块的字段复查

### 7.1 只发现写入的模块（1 个）

| 原模块 | 库外 | 库内 | 调用依据与处理边界 |
| --- | ---: | ---: | --- |
| [active_symmetry_block](https://github.com/YenochQin/relatom/blob/3e9094ca637f3d4544af9533936c8957f0932a12/src/lib/grasp_shared/active_symmetry_block.f90) | 2 | 0 | 仅有 `active_block_index`。两套 MCDHF 分块对角化赋值，未发现生产读取。核实外部接口后再决定是否连同两处赋值退役。 |

[串行赋值](../../src/apps/mcdhf/serial/diagonalize_hamiltonian_block.f90)与 [MPI 赋值](../../src/apps/mcdhf/mpi/diagonalize_hamiltonian_block_mpi.f90) 都来自当前块号。按 [Plan 0012](plan-0012-grasp-shared-legacy-fields.md) 复查整模块导入、重命名、转导、测试、安装、已知外部用户及链接符号。发现实际读取时重新评估归属，优先考虑 MCDHF 私有状态。核查后已移除两处只写赋值及旧模块。

### 7.2 字段级复查

| 模块 | 复查项和决策条件 |
| --- | --- |
| `atomic_calculation_state` | 分别查迭代上限、轨道更新次数、最少径向迭代、两条延迟修正数组和 EOL 权重。仅在排除其他求解器或 Core 访问后收归 MCDHF，保持 ACCY 与网格输入初始化顺序。 |
| `calculation_file_units` | 公共日志、摘要及混合输出继续共享。按打开、写入和关闭者评估 `angular_log_unit`、`hyperfine_output_unit`、`one_body_cache_unit` 和 `two_body_cache_unit`。注意 gJ 重用 hyperfine 源码。 |
| `isotope_properties` | 保留核自旋和两种核矩。复核 `hfsi`、`hfsd`、`hfsq` 和三项 `legacy_sms_*` 的仓外及历史用途。 |
| `biorthogonal_orbital_sets` | `merged_to_initial_orbital_index`、`merged_to_final_orbital_index` 仅见跃迁公共库导入。确认无转导用户后可移至跃迁的基组合并过程。 |

同批复查 §5.3 的实数指针与混合文件计数字段、§6.3 的文件单元数组。分别记录保留、迁移或退役的证据。

<a id="implementation"></a>

## 8. 实施顺序与验收

每阶段开始前记录源码版本、已有工作树差异、构建选项、调用矩阵及基线测试结果。每阶段单独留存变更和验收记录，分别对照上阶段和初始基线。出现差异时定位首个变化的过程、块、根或轨道，暂停依赖该结果的后续迁移。需回退时限定在本批源码、构建、测试及安装清单，保留无关工作树改动。

### 8.0 基础库目标改名与应用目录迁移

按 **0A → 0B-1 → 0B-2 → 0B-3 → 0C → 阶段一至五** 推进。0B 以应用为最小切换单位。每批都将原文件直接移至 §1.6 的最终目录，避免先单独搬库、后重排入口。预先核对重名文件，禁止把两套实现先合并到一个临时目录。

| 顺序 | 实施内容 | 验收条件 |
| --- | --- | --- |
| 0A · 基础库目标与产物 | 按 §1.4 改 CMake 目标、归档、模块搜索路径、链接选项及消费者。保留源码目录至阶段五。 | 原 74 份模块源码和公开接口不变。新建与升级安装均能从新库编译链接外部调用例。 |
| 0B-1 · MCDHF | 先将 `src/lib/mcdhf_common/`、`src/apps/mcdhf/` 的串行文件和 `src/apps/mcdhf_mpi/` 的 MPI 文件同批切换至 `mcdhf/{common,serial,mpi}/`。同步根构建、布局检查和两套网格路径。 | 三个目标分别对应 50、21、24 份源码，9 对同名模块仍按目标隔离。先验证本批，再推广至其他应用。 |
| 0B-2 · 其余已有专用库的应用 | 按 CI、自旋角生成、双正交、跃迁的次序逐应用迁移。专用对象、模板、Make 片段和各入口一起切换。跃迁一次处理两个库和三个可执行目标。 | 连同 0B-1 的 6 个静态库均有唯一提供方。核实 CI 收集器绑定顺序、生成器模板、双正交接口、跃迁安装和两种串行输出。 |
| 0B-3 · 已共用应用根的程序 | HFS 与 gJ 联动迁移，再按目标拆分 isotope 和 radial-density。保留原有共编方式、独立线位移入口和按目标选择的并行接口。 | 一级应用目录 20 → 14。核对 HFS/gJ 四个目标的 5 份共用文件无副本，径向密度各目标只见一个 `density_parallel`。全配置并集保持 25 个可执行目标。 |
| 0C · 拆分质量库 | 按 §1.7 分离检查工具与 MCDHF 诊断，核查包外接口，满足条件后退役旧目标。 | 比较检查工具 JSON、CSV、错误退出和径向残差。仅 MPI 构建可以独立编译诊断。未安装串行工具时不引用其私有模块。原 74 项数量不变。 |

**各批次随源码同时更新的调用方**

- **0A** 同步 [F2018 目标清单](../../test/f2018/required.json)、[清单测试](../../test/f2018/test_acceptance.py)、[输入精度检查](../../test/f2018/check_input_precision.py)及各应用 `Makefile`、`BUILDCONF.sh` 的库名。[通用 Make 规则](../../src/lib/legacy-application.mk)以同一名称推导模块、归档和链接参数。区分构建模块目录与源码目录，后者到阶段五才改名。
- **0B-1** [布局检查](../../test/rmcdhf/check_source_layout.py)和[反例测试](../../test/rmcdhf/test_source_layout.py)分别以 `common/`、`serial/`、`mpi/` 为三个互斥扫描根。按编译数据库核对目标，继续拦截漏编、重复和未审查变体。网格选项改为 `src/apps/mcdhf/serial/read_scf_options.f90` 与 `src/apps/mcdhf/mpi/read_scf_options_mpi.f90`。
- **0B-2** 调整 [RCI 专用 Make 规则](../../src/apps/ci-solver/common/legacy-rci.mk)、[QED 边界](../../test/f2018/check_qed_boundary.py)、[双正交接口](../../test/f2018/check_bndinv_interface.py)和[跃迁安装刷新](../../cmake/RefreshTransitionInstall.cmake)。按新目录定位 CI 和双正交的两套网格入口、跃迁的两个选项读取文件及 CI 公共重启模块。
- **0B-3** 核对 [gJ 源清单](../../src/apps/gj/CMakeLists.txt)和[直接编译应用源码的测试](../../test/CMakeLists.txt)。按实际目标取 isotope 的公共与 MPI 文件。保留径向密度串行及 MPI 各自的模块目录。
- **所有 0B 批次** 同步 [F2018 测试中的变体路径](../../test/f2018/CMakeLists.txt)、入口说明、Makefile、`BUILDCONF.sh` 和 [Makefile 生成器](../../src/lib/generate_legacy_makefile.sh)的相对路径。以入口子目录为工作目录时，公共 Make 支持路径从 `../../lib/` 变为 `../../../lib/`。核对跨目录包含规则和旧对象失效。[基线采集脚本](../../scripts/capture_angular_baseline.py)按实际目标和构建目录筛选编译与链接记录，不能再假定目标名等于应用目录名。
- **0C** [测试构建清单](../../test/f2018/CMakeLists.txt)、F2018 必需目标、MCDHF 两套入口的 Make 链接及[检查工具回归](../../test/wavefunction_quality/test_inspect.py)同步更新。不要通过关闭检查或把串行工具加入 MPI 构建来解决依赖。
- **贯穿各批** [网格脚本](../../scripts/patch_grasp_grid.py)及[测试](../../test/test_patch_grasp_grid.py)只换本批路径，复核默认值、显式修改、未给参数和 ACCY 时序。分别检查仅串行、仅 MPI、二者共建及均关闭时的目标清单。按路径映射比对源码内容、编译选项、提供者和安装产物。保留版本化历史证据，更新现行说明及链接。
- **阶段五** 将剩余源码目录改名并同步顶层注册、[LP64 配置探针](../../cmake/BlasLapackLP64.cmake)、网格容量定义与转导路径、[工作进程输出检查](../../test/f2018/check_worker_output.py)及 [jj2lsj I/O 检查](../../test/jj2lsj/check_unique_io.py)。复查活动构建和测试清单，旧路径仅可留在历史证据、退役规则或明确的迁移说明中。

按安装清单识别旧 `libgrasp_shared.a`、原模块和旧构建目录，复核升级路径、安装暂存根及按组件安装。旧 `.mod` 与归档分别处理，只清理本项目有证据拥有的产物。避免同时留下新旧库两份状态，不能将过时库的存在当成升级成功。对外公布新旧路径和重新编译要求。在 0C 已完成的配置中，阶段一至五用新目录追踪依赖，附录 A 继续保留为改动前基线。

### 8.1 模块迁移五阶段

| 阶段 | 实施次序与前置条件 | 结束条件 |
| --- | --- | --- |
| 一 · 专用目标 | 按 §3 分批迁入自旋角、MCDHF、初猜、jj2lsj、RCI、双正交和跃迁目标。保留模块名、公开符号、初值和算法，同步调整分目标编译的测试夹具。 | 21 个模块各有唯一生产提供方，原库剩 53 个。无新增生产库之间的链接。验证角系数及下游求解、SCF 决策、初猜、LSJ、Breit、双正交和跃迁。 |
| 二 · Core | 迁移 §4 的 5 个模块。核查 RCI、波函数质量、初猜、两套 SCF 和重编 Racah 的线程内核可见性。 | 原库剩 48 个。核对默认及替代容量、权重、导数、节点计数和角代数。检查独立编译与增量升级。 |
| 三 · 独立字段 | 逐组拆分 §5.2、§5.3 的四个模块。同步生产、测试与重启读写调用方，保留精度、边界和顺序。 | 两套 Bessel 工作区互不引用。多块截断、一级开关、Breit/QED/NMS/SMS、重启复用、初末态与 jj2lsj 块映射分项通过，实数与整数映射无混用。 |
| 四 · 径向与 MCDHF 依赖 | 先迁乘子和策略、移出占据检查，按 §5.4 迁错误接口、差分和试解。按 §6.2 显式传原点数据、改 MPI 接口后迁迭代状态。§6.3 输入与报告可独立实施。 | 另 4 个混合模块和 12 个受阻模块逐项有归属。Core 不导入求解器策略，MPI 不导入 SCF 全局数组。比较原点、更新、合并顺序、EOL 释放、停机及异常路径。 |
| 五 · 退役与源码目录收尾 | 按 §7 核实退役项和外部接口，再将留在基础层的源码目录一次改名为 `src/lib/relatom_base/`。同步源码路径、模块对照、使用说明和安装记录。 | 74 项逐项对账，未决项写明阻碍及复核条件。确认没有待迁移文件经过中间目录。升级安装与外部编译通过，完成全套回归并单列物理量验收状态。 |

### 8.2 每阶段的构建和接口核查

- 更新提供方和消费方的 CMake 源清单、模块目录及静态库顺序。[顶层辅助函数](../../CMakeLists.txt) 为所列依赖添加模块搜索路径。不要依赖旧构建残留的 `.mod` 或偶然的间接可见性。检查 [Legacy Make 入口](../../src/lib/legacy-application.mk)、应用对象顺序及 [MCDHF 规则](../../src/apps/mcdhf/common/legacy-rmcdhf.mk)。
- 用独立目录检查串行、启用 MPI、关闭串行应用及 jj2lsj OpenMP 开关。按[构建配置](../implemented/design-0002-fortran-build-profiles.md)分别记录 Release 与检查构建。初猜测试直接编译应用源码，要在没有 `wfn-estimator` 可执行目标的配置下也能找到所需模块。检查 jj2lsj 转换库与应用私有模块的安装可用性，外部调用方须按新模块的提供目标链接。
- 同时检查全新构建、已有构建升级、空安装前缀和覆盖旧前缀。按[退役规则](../../cmake/RetiredFortranModules.cmake)清理原提供方的过期模块，核查[跃迁安装刷新](../../cmake/RefreshTransitionInstall.cmake)。用安装产物编译、链接并运行外部调用例，记录旧模块、新目录、所需库、重编译要求或退役替代。不要遗留两份全局对象。
- 更新 [F2018 测试目标](../../test/f2018/CMakeLists.txt)。重点检查 `hydrogenic_limits` 的独立初猜编译、`array_memory` 目前只链接共享库、`scf_state_lifecycle` 仅链接 Core 和共享库、`scf_radial_mpi` 还依赖 MPI 的情况。复核[替代容量源清单](../../test/standard_grasp/alternate_capacity.py)和[数值常量检查路径](../../test/f2018/check_numeric_literals.py)。保留[容量唯一来源](../implemented/design-0003-shared-grid-parameters.md)，不重写历史快照来消除失败。

### 8.3 数值和物理结果的验收边界

下表区分了构建、数值回归和物理验证。已执行的本地回归与适用范围见[实施记录](#results)。真实体系计算和作业提交仍需单独授权。

| 比较对象 | 固定条件及判定依据 |
| --- | --- |
| 结构与文件 | 对照模块提供者、调用目标和外部符号。检查[角缓存与重启格式](../implemented/design-0034-cache-restart-mcp-names.md)、混合文件及波函数可双向读回。核对分块、索引、标签、顺序及数值载荷，分开记录时间和路径等非数值差异。 |
| 自旋角到 MCDHF/RCI | 固定输入、CSF 次序、轨道来源、网格、根选择、编译器、数学库、rank 与线程布局。分别作串行前后、相同 MPI 布局前后对照。比较有序角系数、矩阵、每轮能量和轨道误差、最差轨道、停止原因、选定能量、CI 向量及 P/Q。区分收敛、固定轮数、达到上限及失败。 |
| 径向和异常路径 | 覆盖点核与有限核、三种原点分支、冻结及关联轨道、无效占据、匹配失败、空 rank 与多 rank 重复轨道。核对节点、原点系数、有效末点、错误阶段及报告 rank。遵循[径向求解与同轮双收敛](../implemented/design-0044-mcdhf-radial-scf.md)，不借迁移调整默认策略或容差。 |
| 下游性质 | 同一物理态分别比较 LSJ 标签和成分、HFS、同位素效应、双正交结果及两种规范的跃迁振幅和跃迁率。按[跨体系验收计划](../plans/plan-0035-mcdhf-observable-validation.md)区分数值一致性与物理精度。不得从能量一致推断性质一致。 |

纯迁移在固定环境和布局下以数值载荷逐位一致为预期。记录逐位差异数、首个差异位置和最大绝对差。整体相位或简并根变化须同时保留原始对照及对齐依据。出现偏差先查归约次序、初始化、数组别名和生命周期，不临时设放宽阈值。每阶段将构建、回归、实际计算、物理验证和未完成项分栏记录。尚未取得的证据标为待验。

<a id="results"></a>

## 9. 实施记录

### 9.1 模块对账

| 阶段 | 已完成的变更 |
| --- | --- |
| 0A | 目标、归档、模块目录和调用方切换至 `relatom_base`，74 个模块的 GNU `.mod` 逐字节相同。旧归档与新归档的成员清单和公开符号一致。 |
| 0B | 9 组应用按三目录归位，一级应用目录从 20 个减为 14 个。保留 25 个命令名。按目标、文件名和源码 SHA-256 比较了编译数据库中来自 `src` 的 857 项记录，包含测试复用，基础库目标名归一后完全一致。 |
| 0C | 拆开检查工具和 SCF 诊断，退役 `libwavefunction_quality.a`。检查工具的 4 个模块随程序编译，残差评价归 MCDHF。全功能配置下生产目标为 25 个可执行目标、13 个静态库和 2 个对象库，不含 Rust 导入目标。 |
| 一、二 | 21 个模块迁给专用目标，5 个迁给 Core。基础库依次剩 53 和 48 个模块。 |
| 三 | 拆分 Bessel 数组、Hamiltonian 修正开关、CSF 截断和基组分块。RCI 显式传递本块截断，删除未读的实数映射并保留选根数检查。基础库剩 45 个模块。 |
| 四 | 拆分 4 个径向模块，迁移或合并 12 个受阻模块。Core 原点接口仅在非齐次分支接收直接系数及交换源，MPI 合并显式接收表和容量。共用的阻尼历史、EOL 选择、SCF 状态和原点诊断有唯一持有方。基础库剩 29 个模块。 |
| 五 | 清理只写模块及未消费的旧字段。按实际用户迁移迭代控制、权重、延迟修正数组、专用文件单元和轨道反向映射。最后将保留的 27 个原模块及新 `csf_basis_blocks` 迁入 [relatom_base](../../src/lib/relatom_base/CMakeLists.txt)，合计 28 个。 |

没有合并同名串行和 MPI 变体，也没有改变角文件、重启、混合及波函数格式。原始命名与导入快照仍按当时版本解释。已查工作区的现有消费者，不能据此保证未接入的外部 Fortran 程序无需调整。

### 9.2 验证结果

使用 GNU Fortran 16.2.1、Open MPI 5.0.11、LP64 OpenBLAS 和同一 V3 描述符转换器。基线与候选分别构建，沿用本机已有的 Rust 读库。下列数字来自本次工作树，历史记录不作本次通过证据。

- **构建与安装。** 串行、MPI、jj2lsj OpenMP 三个开关与 Release、Check、Audit 三种编译配置共 24 种组合全部构建完成。工作树的全功能 Release 通过 253/253 项 CTest。在关闭开发测试的生产配置下，原构建目录覆盖升级与干净安装各有 25 个程序，551 个安装文件的相对路径一致，511 个模块文件逐字节相同。旧归档已退役，额外放入的无关模块保留，外部 Fortran 调用例可用新接口编译、链接并运行。12 个传统 Make 入口均通过编译，重新生成的 Makefile 与源码清单中的版本一致。未使用旧目录中的 `.mod` 补齐依赖。
- **同布局数值回归。** [单轮夹具](../../test/f2018/compare_first_sweep.py)的 4 份二进制结果（角文件排除代次）及科学文本和诊断一致。另用[停止策略夹具](../../test/f2018/check_scf_stopping.py)的 1s² 单根和 1s²、2s² 双根，以及[性质与跃迁夹具](../../test/test_descriptor_pipeline.py)对照迁移前后的原生构建。串行 62 项、双进程 MPI 52 项逐字节对照均无差异，包含输入身份、迭代记录、能量、CI 向量、P/Q、RCI、双正交、gJ、HFS、同位素效应与跃迁产物。统计项中含同一产物的多个字段和副本，不能当作独立物理样本数。单根在第 24 轮到达上限，双根按 2∶1 权重固定运行 3 轮。两者均不构成物理收敛证明。
- **截断和重启。** [三块夹具](../../test/test_v3_calculation_boundaries.py)分别使用 5、2、3 个 CSF，截断为 1、2、2。检查每块的列伙伴、对角末项和所选根。迁移前后的串行与双进程 MPI 各自混合文件逐字节一致。排除本次运行标识后，串行 34 条、MPI 两个分片各 30 和 28 条解析记录分别一致。
- **严格警告。** 原 GNU 16.2 预算来自更早的 715 份文件。迁移前的全功能配置已有 825 份输入，且旧采集器不能定位构建目录内的模板产物，缺少按需编译的 Davidson 回放对象记录。用修复后的相同采集规则构建前后两份源码。旧预算和导入快照保留。[新预算](../reference/f2018/gfortran16-application-layout.json)及[逐文件索引](../reference/f2018/evidence-0124-gnu16-application-layout.md)覆盖 16 个 Check/Audit 配置的 829 份输入，12,400 项编译记录。按迁移后的目标、路径、源码行、列、选项、消息、类别和出现次数对照。原 5,776 项次中 5,768 项次对应，未增加诊断。8 个含串行目标的配置各减少一条描述符测试未使用 MPI 状态变量的警告。原预算中 `column_ends` 的独立历史记录保留在 [Plan 0016 预算](../reference/f2018/gfortran16-warning-baseline.json)，本次对照的两份实现均已没有该位置。已有正确性警告仍须按问题单独核实。
- **失败与复验。** 初次 MPI 回归受本机套接字限制，换到允许本地通信的环境后基线失败项全部通过。收缩测试曾用临时值改写角文件头，导致缓存偏移不符，已改为检查原头部。单轮对照器改为识别同一轮的两条互补上限提示，仍拒绝重复或相互矛盾的提示。严格检查在迁移前后均复现 SMS 测试故意触发的 `0 × ∞` 陷阱。只在该断言范围内暂时关闭无效操作的停机模式，显式核查异常标志和 NaN 后恢复。生产运算与编译器捕获选项不变。

回归只覆盖上述夹具与配置。串行与 MPI 各自对照同布局基线，未要求不同布局之间逐位一致。没有在真实大体系上评估模型精度、跨节点结果或性能。

### 9.3 配置矩阵验收

2026-12-26，按[配置矩阵](../../test/f2018/matrix.py)逐组核对验收摘要、JUnit 测试名与状态、编译输入和 [GNU 16.2 诊断预算](../reference/f2018/gfortran16-application-layout.json)。每个编译配置下，串行应用、MPI 和 jj2lsj OpenMP 三个开关独立组合。表格中的每个单元格列出 OpenMP 开启、关闭各一组测试的合计。关闭两套入口时仍会构建独立程序和适用的测试。

| 编译配置 | 串行和 MPI | 仅串行 | 仅 MPI | 两者均关闭 | 通过项次 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Check | 2 × 253 | 2 × 162 | 2 × 188 | 2 × 113 | 1,432 |
| Audit | 2 × 253 | 2 × 162 | 2 × 188 | 2 × 113 | 1,432 |
| Release | 2 × 253 | 2 × 162 | 2 × 188 | 2 × 113 | 1,432 |

**24 个配置分别取得完整通过报告，合计 4,296 项次。** 首轮主矩阵通过 22 组。两组同时启用串行和 MPI 的 Check 在修复测试夹具前已启动，失败清单均只有 `sms_contraction`。修复后的独立复验中，开启和关闭 OpenMP 的各一次尝试分别在完成 252、233 项后中断。保留原失败和中断日志，未计入通过项次。两组随后各有完整 253/253 报告，包含修复后的 SMS 异常断言。按配置只计一次，也不重复计入 §9.2 的独立 Release 回归。

这是跨运行核验，原始主矩阵的 `full_matrix_acceptance` 仍为 `false`。16 个 Check/Audit 配置均通过各自的严格检查，已有警告的正确性风险仍按单项追踪。

<a id="closeout"></a>

### 9.4 结项范围

本次按新版源码在空构建目录中完整编译、链接并安装到新前缀验收。旧前缀覆盖升级、只安装跃迁子库和仓外程序链接内部转换库均不在结项范围内。使用套件提供的 `jj2lsj_omp` 无需另行安装转换归档。

结项前从 `3e9094c` 和本计划的改动生成独立源码副本，排除并行开发的内存管理和 SCF 记录修改。用 GNU Fortran 16.2.1、Open MPI 5.0.11 和 LP64 OpenBLAS，开启串行、MPI 与 jj2lsj OpenMP，复用未改动的 Rust 读库。

- Release 关闭开发测试，40 个生产目标构建成功，25 个程序安装到空前缀，动态依赖和符号解析检查全部通过。
- Check、Audit 完整构建成功，各通过 12 项定向测试，覆盖源码归属、格式、网格容量、径向边界、延迟修正与警告检查。两种配置分别记录 427 和 501 项警告，均在预算内。
- 结项副本与 §9.3 工作树的编译输入相差 5 份源码。核对 16 种诊断配置中对应的 72 条编译命令，去除目录差异后，均与本次 Check 或 Audit 的对应命令一致。更新这 5 份源码的摘要。排除内存管理改动后，`memory_settings.f90` 中 `mode` 的既有警告由第 93 行移至第 71 行，类别和次数不变。§9.3 的 4,296 项次仍为迁移期间的记录。

§9.2 的串行 62 项和双进程 MPI 52 项是同布局的迁移前后对照。该夹具的 HFS A、B、SMS 和 E1 的 Coulomb 规范结果为零。两组性质检查都为 HFS 和同位素效应选择了 MCDHF 混合系数。这些项目的非零结果、RCI 混合系数下的 HFS 和同位素效应，以及 LSJ 成分仍缺少这类前后对照。独立专项测试的结果与真实体系的物理精度分别记录。

<a id="dependencies"></a>

## 附录 A · 按模块反查直接依赖

左列为基线模块。中列列出哪些生产目标编译了直接导入它的源码，右列列出它自身直接导入的其他 `grasp_shared` 模块。右列不列 Fortran 内建模块，空项用“—”表示。中列不展开传递链接。例如 `transition` 通过 `transition_serial` 使用工作区，直接导入发生在后者。实施时既要检查中列的消费者，也要在右列反查还有哪些共享模块依赖待迁项。

| 基线模块 | 库外直接使用目标 | 本模块导入的共享模块 |
| --- | --- | --- |
| `active_symmetry_block` | `mcdhf`、`mcdhf_mpi` | — |
| `angular_coefficient_buffer_state` | `breit_angular_support`、`ci-solver`、`ci-solver_mpi`、`core`、`isotope`、`isotope_mpi`、`spin-angular`、`spin-angular_mpi` | — |
| `angular_recoupling_backup` | `spin_angular` | `grasp_parameters`、`numeric_constants` |
| `angular_symmetry_labels` | `ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`radial-density`、`radial-density_mpi`、`rci_common`、`rmcdhf_common`、`transition_common` | — |
| `atomic_calculation_state` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`jj2lsj_conversion`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`rangular_support`、`rci_common`、`rmcdhf_common`、`spin-angular`、`spin-angular_mpi`、`transition_common`、`transition_mpi`、`transition_serial`、`wavefunction_quality`、`wfn-estimator` | `grasp_parameters` |
| `bessel_function_workspace` | `rci_common`、`transition_common` | `grasp_parameters` |
| `biorthogonal_orbital_sets` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`transition_common`、`transition_mpi`、`transition_serial` | `grasp_parameters` |
| `biorthogonal_subshell_layout` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi` | `grasp_parameters` |
| `biorthogonal_transition_selection` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`core` | — |
| `blas_lapack_interfaces` | `ci-solver`、`ci-solver_mpi`、`core`、`davidson_eigensolver`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`radial-density`、`radial-density_mpi`、`rmcdhf_common` | — |
| `block_mean_energies` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | — |
| `breit_frequency_scale` | `ci-solver`、`ci-solver_mpi`、`rci_common` | — |
| `cal_constants` | `wavefunction_quality` | — |
| `calculation_file_units` | `ci-solver`、`ci-solver_mpi`、`core`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`mcdhf`、`mcdhf_mpi`、`rangular_support`、`rci_common`、`rmcdhf_common`、`spin-angular`、`spin-angular_mpi`、`wfn-estimator` | `input_error_handling` |
| `calculation_input_defaults` | `biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`mcdhf`、`mcdhf_mpi`、`radial-density`、`radial-density_mpi`、`spin-angular`、`spin-angular_mpi`、`transition_common`、`transition_mpi`、`transition_serial`、`wfn-estimator` | — |
| `closed_core_subshells` | `core`、`mcdhf`、`mcdhf_mpi`、`mpi_module` | — |
| `correlation_orbital_flags` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | `grasp_parameters` |
| `csf_block_cutoffs` | `ci-solver`、`ci-solver_mpi`、`rangular_support`、`rci_common`、`spin-angular`、`spin-angular_mpi` | — |
| `csf_coupling_data` | `biorthtransform`、`ci-solver`、`core`、`jj2lsj_thread_kernels`、`spin-angular`、`transition_serial` | `grasp_parameters` |
| `csf_pair_angular_state` | `core`、`jj2lsj_conversion`、`rci_common`、`spin_angular` | `grasp_parameters` |
| `debug_output_settings` | `biorthogonal_common`、`breit_angular_support`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`radial-density`、`radial-density_mpi`、`rci_breit_collector`、`rci_common`、`rmcdhf_common`、`spin-angular`、`spin-angular_mpi`、`spin_angular`、`transition_common`、`transition_serial`、`wavefunction_quality`、`wfn-estimator` | `input_error_handling` |
| `eigenstate_expansions` | `biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`jj2lsj_conversion`、`mcdhf`、`mcdhf_mpi`、`radial-density`、`radial-density_mpi`、`rci_common`、`rmcdhf_common`、`transition_common` | — |
| `expected_orbital_nodes` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | `grasp_parameters` |
| `first_order_csf_cutoffs` | `core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`rmcdhf_common`、`transition_mpi`、`transition_serial` | — |
| `fixed_orbital_flags` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | `grasp_parameters` |
| `grasp_parameters` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`radial-density`、`radial-density_mpi`、`rangular_support`、`rci_common`、`rmcdhf_common`、`spin-angular`、`spin-angular_mpi`、`spin_angular`、`transition_common`、`transition_mpi`、`transition_serial`、`wavefunction_quality`、`wfn-estimator` | `cal_constants` |
| `hamiltonian_correction_flags` | `ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`rci_common`、`transition_mpi`、`transition_serial` | — |
| `hamiltonian_symmetry_blocks` | `ci-solver`、`ci-solver_mpi`、`core`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`rangular_support`、`rci_common`、`rmcdhf_common`、`spin-angular`、`spin-angular_mpi` | — |
| `high_j_subshell_term_data` | `spin_angular` | — |
| `hydrogenic_screening` | `wfn-estimator` | `grasp_parameters` |
| `initial_orbital_selection` | `wfn-estimator` | `grasp_parameters` |
| `initial_orbital_source` | `wfn-estimator` | `grasp_parameters` |
| `input_error_handling` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`breit_angular_support`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope-line-shift`、`isotope_mpi`、`jj2lsj_conversion`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`radial-density`、`radial-density_mpi`、`rangular_support`、`rci_common`、`rmcdhf_common`、`spin-angular`、`spin-angular_mpi`、`transition_common`、`transition_mpi`、`transition_serial`、`wavefunction-quality`、`wfn-estimator` | `grasp_parameters` |
| `isotope_properties` | `core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`mpi_module` | — |
| `jj_reduced_coefficients` | `spin_angular` | — |
| `jj_reduced_coefficients_11` | `spin_angular` | — |
| `jj_reduced_coefficients_9` | `spin_angular` | — |
| `jj_tensor_coupling_tables` | `spin_angular` | — |
| `level_symmetry_metadata` | `biorthtransform`、`biorthtransform_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`jj2lsj_conversion`、`mcdhf_mpi`、`mpi_module`、`radial-density`、`radial-density_mpi`、`rmcdhf_common`、`spin-angular`、`spin-angular_mpi`、`transition_common` | — |
| `log_factorial_cache` | `core`、`jj2lsj_thread_kernels`、`spin_angular` | — |
| `ls_jj_subshell_terms` | `jj2lsj_conversion` | — |
| `mcp_file_metadata` | `core`、`rmcdhf_common` | — |
| `nuclear_model_parameters_state` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`core`、`isotope`、`isotope_mpi`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`rci_common`、`rmcdhf_common`、`transition_common`、`transition_mpi`、`transition_serial`、`wfn-estimator` | — |
| `nuclear_potential_state` | `ci-solver`、`ci-solver_mpi`、`core`、`mcdhf`、`mcdhf_mpi`、`rci_common`、`rmcdhf_common`、`wfn-estimator` | `grasp_parameters` |
| `numeric_constants` | `jj2lsj_conversion`、`jj2lsj_thread_kernels`、`rci_breit_collector`、`rci_common`、`spin_angular` | — |
| `orbital_csf_basis` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`breit_angular_support`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`jj2lsj_conversion`、`jj2lsj_thread_kernels`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`radial-density`、`radial-density_mpi`、`rangular_support`、`rci_common`、`rmcdhf_common`、`spin-angular`、`spin-angular_mpi`、`spin_angular`、`transition_common`、`transition_mpi`、`transition_serial`、`wfn-estimator` | `grasp_parameters` |
| `orbital_inversion_flags` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | `grasp_parameters` |
| `orbital_lagrange_multipliers` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | — |
| `radial_derivative_stencil` | `core` | — |
| `radial_difference_coefficients` | `core`、`rci_common`、`rmcdhf_common`、`wavefunction_quality` | — |
| `radial_dirac_workspace` | `core`、`rmcdhf_common`、`wfn-estimator` | `grasp_parameters` |
| `radial_grid_state` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`mcdhf`、`mcdhf_mpi`、`radial-density`、`radial-density_mpi`、`rci_common`、`rmcdhf_common`、`transition_common`、`transition_mpi`、`transition_serial`、`wavefunction_quality`、`wfn-estimator` | `grasp_parameters` |
| `radial_node_count_settings` | `core`、`mcdhf`、`mcdhf_mpi`、`wavefunction_quality`、`wfn-estimator` | — |
| `radial_quadrature_weights` | `core`、`rci_common` | — |
| `radial_quadrature_workspace` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`mcdhf`、`mcdhf_mpi`、`rci_common`、`rmcdhf_common`、`transition_common`、`wfn-estimator` | `grasp_parameters` |
| `radial_status` | `core`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`rmcdhf_common` | `fixed_orbital_flags`、`grasp_parameters`、`orbital_csf_basis`、`radial_difference_coefficients`、`scf_iteration_state` |
| `radial_stepping_coefficients` | `core`、`wfn-estimator` | — |
| `radial_wavefunctions` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`radial-density`、`radial-density_mpi`、`rci_common`、`rmcdhf_common`、`transition_common`、`transition_mpi`、`transition_serial`、`wavefunction_quality`、`wfn-estimator` | `grasp_parameters` |
| `rmcdhf_mcp_options` | `core`、`mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | — |
| `scf_damping_factors` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | `grasp_parameters` |
| `scf_iteration_state` | `core`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`rmcdhf_common` | `atomic_calculation_state`、`block_mean_energies`、`eigenstate_expansions`、`grasp_parameters`、`hamiltonian_symmetry_blocks`、`orbital_csf_basis`、`orbital_lagrange_multipliers`、`scf_damping_factors`、`symmetry_block_offsets`、`transition_block_indices` |
| `scf_orbital_order` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | `grasp_parameters` |
| `scf_orthogonality_control` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | — |
| `scf_policy` | `core`、`mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | `input_error_handling`、`orbital_csf_basis`、`scf_iteration_state` |
| `scf_radial_potentials` | `core`、`mcdhf`、`mcdhf_mpi`、`rmcdhf_common`、`wfn-estimator` | `grasp_parameters` |
| `scf_stopping` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | — |
| `selected_level_indices` | `biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`jj2lsj_conversion`、`radial-density`、`radial-density_mpi`、`rci_common`、`transition_common` | — |
| `sparse_hamiltonian_storage` | `ci-solver`、`ci-solver_mpi`、`core`、`mcdhf`、`mcdhf_mpi`、`mpi_module`、`rci_common`、`rmcdhf_common` | — |
| `subshell_term_multiplicities` | `spin_angular` | — |
| `symmetry_block_offsets` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | — |
| `transition_basis_blocks` | `biorthogonal_common`、`biorthtransform`、`biorthtransform_mpi`、`ci-solver`、`ci-solver_mpi`、`core`、`gj`、`gj_mpi`、`hyperfine`、`hyperfine_mpi`、`isotope`、`isotope_mpi`、`jj2lsj_conversion`、`mpi_module`、`transition_common`、`transition_mpi`、`transition_serial` | — |
| `transition_block_indices` | `mcdhf`、`mcdhf_mpi`、`rmcdhf_common` | — |
| `transition_matrix_workspace` | `transition_common`、`transition_mpi`、`transition_serial` | — |
| `transition_off_diagonal_flags` | `transition_common`、`transition_mpi`、`transition_serial` | — |

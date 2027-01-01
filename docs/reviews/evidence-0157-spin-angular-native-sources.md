# 证据 0157 · spin-angular 原生源码分离与计算复核

2026-12-31。对应 [Plan 0040-1](../archive/plan-0040-application-separation-completed.md#plan-0040-1) 在
[首次分离](evidence-0155-spin-angular-separation.md)和[接口清理](evidence-0156-spin-angular-interfaces.md)后的架构调整。
RelAtom 基线提交为 `3d9fd2ebf2437a7aaedfa997cb0bd210f3957371`。正式比较使用未提交工作树快照。
本轮保留问答、计算选项和已有的[单层配置](../../manual/spin-angular.md)，未启用 `-c cal.toml` 唯一入口。

## 1. 变更边界

- [串行](../../src/apps/spin-angular/serial/rangular_main.f90)与[MPI](../../src/apps/spin-angular/mpi/rangular_mpi_main.f90)
  主程序只调用计算、普通输出和资源释放过程。[诊断目录](../../src/diagnostics/apps/spin-angular/)另外提供两个入口与独立报告参数。
  撤销 13 个文件内的 193 个插入标记、13 份片段、CMake 展开函数和双电子参数宏。14 个库文件中原有的 131 个版本条件块不再存在。
- [基础模块](../../src/lib/core/CMakeLists.txt)和[角代数](../../src/lib/spin_angular/CMakeLists.txt)分别共享 8 和 82 个对象。
  13 个壳层计算单元按所用的具体 `pair_terms` 类型编译同一份源码。
  [正式实现](../../src/apps/spin-angular/runtime/two_electron_output.f90)保存相互作用种类和有效项数。
  [完整库](../../src/lib/spin_angular/two_electron_output.f90)在入口绑定 bra、ket 编号，继续支持 CI 的外部 Breit 收集器。
  [筛选与壳层计算](../../src/lib/spin_angular/two_electron_shells.f90)仍用 CSF 编号取得量子数。
- [列遍历](../../src/apps/spin-angular/common/angular_generation.f90)、[稳定排序与编码](../../src/apps/spin-angular/common/angular_window_core.f90)、
  [父层导入](../../src/apps/spin-angular/common/angular_prefix_reader.f90)、[文件发布](../../src/apps/spin-angular/common/angular_file_output.f90)
  和 [MPI 授权](../../src/lib/mpi/mpi_memory_domain.f90)各保留一套算法。
  正式分配接口不带台账、报告模式和计时上下文。保留共享内存单次计费、50% 预留、地址空间限制和失败传播。
  正式域内回复为四个整数，诊断版另带限制作用域。
- [构建关系](../../src/apps/spin-angular/runtime.cmake)保留 `mpi_runtime.f90` 的 Open MPI 共享窗口平台选项。
  [容量配置](../../src/apps/spin-angular/common/angular_staging_config.f90.in)只生成两端相同的批量和分段常量。
  二者均不选择正式或诊断行为。

## 2. 构建、安装和隔离

Linux 单节点，GNU Fortran 与 MPI 包装器 16.2.1，Open MPI 5.0.11，LP64 OpenBLAS，`rcsfs` 4.3.4。
Release 和 Audit 采用 `-O2`。Check 采用 `-O0 -fcheck=all`、回溯和浮点异常捕获。
构建使用本地预编译 Rust 读库。控制对照中读库 SHA-256 为
`212af46a9b68360a671d284e43cbc784b448e1640b76cd3d0f99e61ba7e10120`。

| 验证 | 结果 |
| --- | --- |
| 正式发布副本 | 移走测试和生成器诊断目录后，串行单开、MPI 单开均能构建。只构建正式目标时无需编译完整 `core`、`mpi_module` 和 `spin_angular` 归档 |
| 同一目录切换 | 依次仅开诊断、全部关闭、仅开测试。两端正式二进制的 SHA-256 在三个配置中各自相同 |
| 安装 | 旧版覆盖升级与空目录安装均无诊断程序、诊断库或已退役的生成器接口。两种前缀分别通过串行和 MPI 传统 Make 构建 |
| GNU 告警 | [8 个专用目标](../../src/apps/spin-angular/CMakeLists.txt)的 163 个 Fortran 编译单元在 Check、Audit 各为零告警。原 16 项形参告警均无复现，未放宽编译选项 |
| 对象与链接 | [实际源文件检查](../../test/rangular/test_producer_interfaces.py)通过。三套构建各检查 206 个正式应用、运行库及角代数对象的未定义引用和重定位。两个正式程序均未链接阶段计时、堆采样、排序前记录、内存账本、预算旁路或旧打印模块 |

共享 jj 代数的 9 条既有未使用物理形参告警仍在，涉及少电子矩阵元、`j=9/2` 的 CFP 和三类中间项枚举。
没有对整个仓库的全部编译矩阵作零告警声明。保留原有的物理选择错误、输入错误和普通运行起止时间。

**实际文件访问。** 最终文件中 `/proc/self/maps`、`/proc/self/fd` 字符串也存在于 Rust 读库，
因此另用 GDB 观察 Check 构建的 Ge I 进程打开文件。串行跟踪完整运行，MPI 在初始化后至应用收尾前跟踪两个 rank。
正式程序仅就所查项目而言，`maps`、`fd`、`smaps_rollup`、`/proc/self/io`、计时 CSV 和 `fort.99` 的打开次数均为零。
必要的 `/proc/meminfo` 与 `/proc/self/status` 在串行各读 3 次，两个 rank 合计各读 6 次。
开启内存明细时，串行和 MPI 的 `maps` 分别为 17 和 34 次，PSS 采样为 20 和 40 次。
在串行回溯中可定位到 `angular_heap_observation`。初次在 MPI 初始化期间设置系统调用捕获时，启动器连接中断，
改在初始化后观察应用路径。没有把 MPI 启动器本身的文件访问计入上述结果。

## 3. 回归与失败归因

首轮发现三个问题。独立窗口夹具结束后标签数组已释放，账本仍留有 8 字节记录。改由持有块标签的
[诊断写出器](../../src/diagnostics/apps/spin-angular/common/angular_output.f90)在关闭块时释放记录。
安装时移除共用角代数模块的重复副本，补充[旧接口清理验证](../../test/test_base_install.py)。
MPI 帮助恢复 3 行和 5 行的接口，保留逐 rank 文件示例。
优化告警检查后，显式初始化策略缺省值，固定单次流操作的计时选择，合并预加载缓冲和对应记账对象的寿命。最终构建复跑计算。

| 环境 | 结果 | 范围 |
| --- | --- | --- |
| 当前工作树 Release | 99/105 | 名称含 `spin-angular` 的 13 项全部通过。还检查正式和完整收集器、内存、稀疏空 rank、分窗、重开、CI Breit、下游求解和传统 Make |
| 当前工作树 Check / Audit | 各 38/38 | 覆盖实际编译输入、错误分支、接口、1/2/4 rank 固定预算、缓存、发射记录和窗口验证 |
| 本轮开始时的外部应用及输入夹具 | 102/102 | 单独构建，保留当时的配置读库和其他程序的交互输入。`spin-angular` 的 76 个 Fortran/C 文件和本轮变更的角代数、分窗、内存数值逻辑与当前版本一致 |

工作期间其他程序的输入改造删除了多处问答。直接验证角文件的夹具现向估算程序、求解器及 CI 提供与原设置等价的配置，
保留原物理结果和格式断言。当前 Release 扩展集仍有六项失败，分别为 `isotope_cache_reuse_serial`、
`isotope_line_shift_mixed_mass_shift_units`、`isotope_shifts_serial`、`isotope_shifts_mpi`、
`f2018_scf_stopping_serial`、`f2018_scf_stopping_mpi`。它们沿用旧标准输入，在其他程序读取缺失的 `config.toml` 时失败。
合入本轮重构前的同一工作树快照可逐项复现。没有更改这些程序的输入或移除测试。上表三个环境的结果分别报告。

## 4. 固定输入的数值对照

使用[证据 0155](evidence-0155-spin-angular-separation.md)的 V3 基组、核输入、初始 WFN、根选择和优化顺序。
每组分别运行串行和 MPI 双进程，每进程一线程。每种布局各比较改前正式、改后正式、诊断关闭及开启
`--timings`、`--timing-detail`、`RELATOM_MEMORY_REPORT=detail` 的四条路径。

三套对照各 16 次。第一套固定本轮开始时的 MCDHF 读者和应答。第二套固定当前 MCDHF 读者，用等价的单层配置复现求解设置。
第三套用合入重构前的并行配置工作树作基线，两端链接相同 Rust 读库、读取同一份 TOML，不供给问答。
逐一核对输入散列、分片集合、头尾代次、结构和载荷，按[已有方法](../../scripts/compare_rangular_versions.py)仅排除两处运行代次。
求解阶段检查逐轮打印能量、停止信息、最终根能量、混合向量、每条轨道的 P/Q 及完整 MIX、WFN 字节。

| 输入 | 块长 | 选择与设置 | 48 次计算中的对应结果 |
| --- | --- | --- | --- |
| Ge I 偶 AS0 | 2、1、2 | 5 根等权，全部 12 条轨道参与变分，固定阻尼 −0.72，径向最少 20 轮 | 各路第 61 轮 `both`，每路 310 条打印能量 |
| Zn I 奇 SrDT-SS 2p AS1 | 619、1662、2215 | 8 根标准权重，变分 5s、5p、5p−、4d、4d−、4f、4f−，共 19 条轨道，`joint` | 各路第 17 轮 `both`，每路 144 条打印能量 |

同一布局内，所有上述比较均无差异，结果与 0155、0156 的保留记录一致。
跨布局时按块、通道、标签和全局 CSF 对重建，按配对键稳定排序后比较系数的 64 位模式。
Ge 6 条、Zn 1,770,820 条均相同。不同 rank 布局的分片物理顺序无法直接比较。
Ge 的 5 个根跨布局最大能差为 `9.095e-13` Eh，Zn 的 8 个根无位差。
混合向量及 P/Q 存在原有跨布局位差，差异个数与最大绝对差均未变化。

**复用与诊断。** 130 和 19 个 CSF 的两块夹具使用 8 MiB 串行缓存、64 MiB 排序上限。
8411 条排序前记录及缓存 CSV 逐字节相同。62 条阶段记录去除耗时字段、206 条分配事件去除时钟字段后逐项一致。
额外用已安装 MPI 程序、窗宽 2、双进程和带空格的配置路径验证三层 LBL。无父分片时首层全算，后两层复用 12、21 对。
逐层与全算比较，分片内容、顺序、归一化字节均相同。删除夹具中的一个分片后，程序拒绝复用并保留已有分片。

**共享库。** 在当前配置入口下另用 `data/test_desc.parquet` 的 Ni I 五块、1042 个 CSF 和 9 个能级核对
改前与改后。串行、双进程各使用给定 MCDHF MIX 及启用 Breit 的 CI MIX。
每种布局内 CI 混合文件、同位素电子因子报告、单体和双体缓存逐字节相同。重新读取缓存所得报告与首次计算相同。
这项检查覆盖具体的核函数和数值输出，不能代替上述六项完整的旧输入回归。结果也不证明未打印的中间量或其他原子模型的物理精度。

## 5. 性能和复现条件

同一台机器、CPU 7、单线程、相同 Rust 读库和默认窗口。每次使用独立目录，
启动后由父进程计时并用 `wait4` 读取进程资源。全部计时后再解码文件，减少验证器影响。
Zn I 奇 AS1 做两组六轮。每组遍历改前、改后正式及诊断关闭三种程序的全部排列，第二组翻转次序。
每轮另测开启详细计时和内存明细的程序，共 48 份输出，归一化散列一致。

| 路径 | 墙钟中位数及范围，秒 | 用户 CPU 中位数，秒 | 峰值 RSS 中位数，KiB | 输入 / 输出块中位数 |
| --- | ---: | ---: | ---: | ---: |
| 改前正式 | 1.6140 [1.5129, 1.6325] | 1.4831 | 65670 | 96 / 43368 |
| 改后正式 | 1.6264 [1.5423, 1.6561] | 1.4991 | 66640 | 96 / 43368 |
| 诊断关闭 | 1.6933 [1.5737, 1.9252] | 1.5649 | 64214 | 96 / 43368 |
| 诊断开启 | 2.1759 [2.0392, 2.2705] | 2.0061 | 65820 | 96 / 43648 |

正式版的墙钟中位数增加约 0.77%，12 轮中有 11 轮略慢。另一组仅重排已编译的运行库对象，
改前、改后、重排的六轮中位数分别为 1.5083、1.5361 和 1.5558 秒，重排没有消除差值。
临时副本还对照了逐字段写入和移动配对筛选过程的影响，未能稳定定位单一原因。
未将实验版本合入源码。输入输出块是操作系统对进程的计数，不能据此推断物理盘吞吐量。
这是一台机器上的小算例，未测试其他编译器、大规模作业和多节点环境。

**复核入口。** 在含有匹配 Rust 读库、GNU Fortran 16 和 MPI 的工作区中，
从 RelAtom 子仓库运行以下命令可复核应用接口和主要数值夹具。`RUST_READER_LIB` 须指向支持配置读取的预编译归档。
真实 Ge、Zn 的输入与原始输出只保存在工作区测试目录。

```fish
mkdir -p ../temp/tests
set -lx TMPDIR (mktemp -d "$PWD/../temp/tests/native-angular.XXXXXXXX")
set -lx OMP_NUM_THREADS 1
set -lx OPENBLAS_NUM_THREADS 1
set -l build "$TMPDIR/build"
cmake -S "$PWD" -B "$build" -DCMAKE_BUILD_TYPE=Release \
    -DCMAKE_Fortran_COMPILER=(command -v gfortran) \
    -DGRASP_BUILD_SERIAL_APPS=ON -DGRASP_ENABLE_MPI=ON \
    -DBUILD_TESTING=ON -DRELATOM_BUILD_ANGULAR_DIAGNOSTICS=ON \
    -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DRUST_READER_LIB="$RUST_READER_LIB" \
    -DPython3_EXECUTABLE="$PWD/../relatom-workflows/.venv/bin/python" \
    -DRCSFS_TEST_CLI="$PWD/../relatom-workflows/.venv/bin/rcsfs"
cmake --build "$build" --parallel 4
ctest --test-dir "$build" --output-on-failure \
    -R '^(spin-angular|config_spin-angular|angular_producer_interfaces|angular_collectors|angular_memory|memory_ledger|windowed_csc)'
```

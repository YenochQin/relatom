# jj2lsj_omp：普通 CSF 的 OpenMP jj–LS 转换

状态：2026-11-02 已实施；完成合成回归和 Gd I 真实输入兼容性验证，已有单次性能观测；不代表原子物理精度或收敛验收。
suite 修改前基线：`a4661441492e38beb99293182cb9257326d2dcef`。

## 来源与适用范围

普通 GRASP `jj2lsj` 源码来自工作区的 `grasp` 快照，文件头最新标注 January 2025；
没有可确认的独立上游提交号，因此用[来源文件 SHA-256 清单](../reference/jj2lsj/source-manifest.json)
锁定导入前的内容。保留原作者与 MIT 许可；此清单不是集成后源码的哈希。

新程序是 `jj2lsj_omp`，读取 `nucleus.nml`、配套的 CSF 描述符和头文件、`name.mix` 或 `name.cimix`。
保留默认阈值和文本记录格式。零省略量脚本须按[输入迁移说明](../../src/apps/jj2lsj/README.md#零省略量输入迁移)删除缓存回答。标签及其他文本报告按 MCDHF 或 CI 命名，
详见[程序输出](../../src/apps/jj2lsj/README.md#可选输出)。

## 构建与运行

从 suite 仓库根目录执行：

```fish
cmake -S . -B build -DGRASP_JJ2LSJ_OPENMP=ON
cmake --build build --target jj2lsj_omp test.jj2lsj_coefficients --parallel 4
ctest --test-dir build -R '^jj2lsj_' --output-on-failure
cmake --install build --component jj2lsj_omp
```

新目标默认构建，不依赖 MPI 或 `GRASP_BUILD_SERIAL_APPS`。
`GRASP_JJ2LSJ_OPENMP` 默认为 `ON`；找不到 OpenMP Fortran 时明确警告并构建串行版本。
显式 `-DGRASP_JJ2LSJ_OPENMP=OFF` 可关闭 OpenMP。
已验证 Linux / GNU Fortran 16.2.1；其他编译器尚未验证。

在计算输入目录中运行已安装的程序，例如：

```fish
OMP_NUM_THREADS=8 /path/to/relatom/bin/jj2lsj_omp < jj2lsj.inp > jj2lsj.log
```

`/path/to/relatom` 是需要替换的安装位置，不是新的输入格式。
`OMP_NUM_THREADS=1` 使用保留的串行转换路径；也可设置 `JJ2LSJ_SERIAL=1`
在不改变线程环境的情况下强制走串行路径，以便同一构建做对照。
其他 `JJ2LSJ_SERIAL` 值按未启用处理。
并行路径报告一次最大线程数，并逐块报告每批 LS 行数。
不需要用 `mpirun` 启动此程序。

## 并行与数值契约

实现位于 [jj2lsj_conversion.f90](../../src/apps/jj2lsj/jj2lsj_conversion.f90)：

- [第 4.4 节](../plans/plan-0023-6-jj2lsj-transformation-storage.md#shared-row-kernel)移除了独立的串行变换循环。串行调度一次只处理一行，直接调用 `transform_ls_row`，不进入 OpenMP 区域。
- `transform_ls_row` 完整计算一行 LS-CSF 的所有所选能级系数。每行保持原来的
  jj-CSF 相对次序、阈值和角动量计算。串行和 OpenMP 按[结构零判据](../plans/plan-0023-6-jj2lsj-transformation-storage.md#structural-zeros)选择候选列，仍由单线程完成整行求和。
- `transform_asf_to_ls` 在并行模式用 OpenMP `parallel do` 动态分配批内各行。
  两种调度共用按 LS 行序提交的循环，写入带符号振幅并逐根累计权重。
  仅启用早停且所有根都严格越过目标时停止，等号继续。批内后续预计算行不写入零尾部。
- 每批最多 256 行，通常为最大线程数的四倍，并将系数缓冲限制在约 8 MiB。
  所选能级、累计权重、标志数组和线程缓存另有小额内存开销。
- 各省略量均直接计算。输入、LS 基生成、标签输出和唯一标签分配串行执行。
  同块全部所选能级共用按原 jj 序排列的[保留列索引](../plans/plan-0023-6-jj2lsj-transformation-storage.md#retained-columns)，行线程只读。转换后的[稳定排序](design-0029-jj2lsj-postprocessing.md)可按能级并行。

为了隔离历史静态变量，[应用 CMake](../../src/apps/jj2lsj/CMakeLists.txt) 仅在自身目录
去掉 `-fno-automatic`，GNU 构建加 `-frecursive`。串行控制例程用显式 `SAVE`
保留原工作区行为；变换函数和每行工作区可重入。

`jj2lsj_thread_kernels` 是一个 **object target**，从现有共享源码重编并发调用闭包：
`nine/nine0/sixj/sixj1/2/3/35/4/5/dracah/ittk/ixjtik/iq/jqs/itjpo/ispar`。
这些对象直接链接到调用程序，先于历史静态库解析同名符号。
没有复制 `relatom_base`、`libcore` 或它们的全局状态；其他 suite 程序继续使用原库。
转换库的接口会将这些对象传递给测试驱动，避免测试误链接旧的静态内核。

共享 [sixj.f90](../../src/lib/spin_angular/wigner_6j.f90) 只加入 `!$OMP THREADPRIVATE(RACA)`：
OpenMP 专用对象中的惰性缓存由各线程独占，普通 suite 构建将这条指令视作注释。
`FACTT` 在启动线程前初始化的阶乘表，以及输入数组、常量表，只读共享。

导入时同时处理三处局部生命周期/边界问题：释放 LS-CSF 的 `w` 数组；显式初始化
唯一标签循环的 `New_J`；在 [packLS.f90](../../src/apps/jj2lsj/pack_ls_subshell_label.f90) 中使用有边界保护的
前一个占据数，避免 Fortran 非短路逻辑表达式访问 `Q(0)`。
后者由 `-fcheck=all` 检查发现；修复后的参考输出保持不变。

## 已完成验证

下列为 2026-11-02 的历史记录。移除磁盘缓存后的回归见 [Plan 0023-6](../plans/plan-0023-6-jj2lsj-transformation-storage.md#direct-baseline)。

[回归说明](../../test/jj2lsj/README.md) 和 [测试脚本](../../test/jj2lsj/check.py)
记录合成输入与预期结果的来源。测试不需要 SCF、RCI、外部 Python 包或集群作业。

1. Release OpenMP 构建及 `jj2lsj_parallel_regression`：48 组系数/输出比较，
   覆盖 1/2/4/4 线程配置（4 线程冷启动重复），逐字节比较完整带符号双精度系数及输出文件。
2. Debug `-g -fcheck=all -fbacktrace` 构建；同一回归，包括 OpenMP 关闭后的串行构建。
3. 完整变换的独立正交归一检查；默认截断、自定义截断、跨批次、非整批尾部、
   跳过 block、非顺序选择能级、唯一标签、当时支持的 `.lsj.T` 写入和回读。
4. 以原始 GRASP 可执行文件对照三个体系 × 四种选择/截断设置，
   `.lsj.lbl/.lsj.c/.lsj.j` 输出一致；默认标签参考保存在测试目录。
5. 当时的共享库回归包括通过的 `lib9290_quad` 和 `shared_grid_capacity`。

另对仓库已有 `data/test.c`、`data/test.m` 做默认模式回放，原始 GRASP、新串行路径、
4 线程结果的标签文件一致。此样例三条路径均报告相同的 `IEEE_DIVIDE_BY_ZERO`
浮点状态提示；它是对照中已有的现象，未作为本次并行实现的物理验证结果。

同日以提交 `3630f42` 测试 Gd I 的六套真实输入，18 个输出文件与历史结果一致。
ZF-AS1、RCI-AS4 共 994,894 个默认筛选后的 LS 系数在 4/8 线程下与串行逐位一致，
包含 AS1 的实际提前停止分支。单次转换核加速约为 4 线程 3.8×、8 线程 5.5–5.9×；
完整设置、端到端时间及既有提示见[真实输入验证报告](../reviews/evidence-0002-jj2lsj-gd-i-validation.md)。

## 限制与后续

当前只有单次性能观测，没有重复统计的性能基准或真实原子精度/收敛结论。合成回归及上述真实输入
验证仅覆盖所测路径，不能推广到所有组态、编译器或线程配置；合成测试使用人为构造的混合向量。

总体速度仍可能受串行 `setLS` 去重/递归生成、排序、I/O 和唯一标签限制。
输入 `EVEC` 与 LS 结果仍沿用原来的全局分配方式，唯一标签也保留原固定容量。
未实施 MPI、大规模数据布局压缩、占据数预筛或重新排序。
下一步应在固定环境中重复计时，并进一步拆分输入和排序的开销，再决定是否扩展优化。
2026-11-04 已增加[分阶段计时和 ASF 稳定排序](design-0029-jj2lsj-postprocessing.md)。
唯一标签协调和跨 block 异步流水线的原讨论见
[后处理并行与异步方案](../archive/design-0030-jj2lsj-postprocessing-pipeline.md)。

# Plan 0040-2 · mcdhf 自洽场求解

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[mcdhf]`。`levels_by_block` 和 `varied_orbitals` 定义根与变分轨道。`stopping_mode` 独立接受 `joint`、`joint2`、`legacy`、`fixed`。密度、势索引、Davidson 工作区和 MPI 读取批量分别由 `density_mode`、`potential_index`、`davidson_profile`、`spin_angular_read_batch` 选择。

[独立诊断程序](../../src/diagnostics/README.md)为 `mcdhf_diag` 和 `mcdhf_mpi_diag`，与正式程序读取相同的计算表。

## 正式流程

读取 ANG-CSFS、行号借用和归还、Hamiltonian 装配、收缩与势函数、轨道更新、Davidson 迭代、停止判据和 MIX/WFN 发布。两个入口共用同一套分窗解码和预留算法。

[rmcdhf_main.f90](../../src/apps/mcdhf/serial/rmcdhf_main.f90) · [rmcdhf_mpi_main.f90](../../src/apps/mcdhf/mpi/rmcdhf_mpi_main.f90) · [angular_window_operations.f90](../../src/apps/mcdhf/common/angular_window_operations.f90) · [scf_policy.f90](../../src/apps/mcdhf/common/scf_policy.f90)

## 源码分离

把求解阶段计时、额外的分片读取跟踪和位模式文件、势函数计数、堆与分配报告、逐轨道跟踪、相位探针、SCF 捕获及离线重放放入诊断实现。正式输入保留影响轨道、相位和停止模式的选项，不能因关闭跟踪而改变 joint、joint2、legacy、fixed 的语义。

## 落地实现

[作业初始化](../../src/apps/mcdhf/common/scf_job.f90)和[每轮状态](../../src/apps/mcdhf/common/scf_sweeps.f90)由两种布局共用。正式径向更新和求解器不接收跟踪或打印形参。详细判据、相位探针、快照和回放由[诊断实现](../../src/diagnostics/apps/mcdhf/)持有。正式程序保留真实残差核验、rank 间决策核对和最终收敛报告。

## 验收

固定初始轨道和根选择，比较逐轮打印能量、停止轮次和原因、最终根、混合向量、每条轨道 P/Q。分别覆盖串行预载、MPI 流读、直接收缩和缓存回放，测试坏分片、空 rank、内存缺口和诊断输出。

[专项测试](../../test/f2018/check_scf_stopping.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

Ge I 偶 AS0、Zn I 奇 AS1 在串行和双进程下分别于第 61、17 轮以 `both` 退出。同布局下各轮能量、最终根、混合系数和完整径向文件一致。另以 Davidson 达到迭代上限的夹具逐位比较返回值。

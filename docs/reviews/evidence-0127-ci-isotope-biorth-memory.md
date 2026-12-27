# 证据 0127 · CI、同位素和双正交变换的内存试验

2026-12-27，基于 `042aa0b` 的工作树，对应 [Plan 0024 第 5、6 节](../plans/plan-0024-adaptive-memory-management.md#5-ci-solver-先识别存储分支)。
本轮独立于[角系数与 MCDHF 试验](evidence-0126-angular-memory-redesign.md)。未改公共额度算法、原子输入和求解参数。

## 1. 运行开关

| 程序 | 默认行为 | 试验路径 |
| --- | --- | --- |
| `ci-solver`、`ci-solver_mpi` | 沿用直接解、稀疏、重启流和 MPI 打包矩阵的原选路条件 | 仅旁路比较，不自动切换存储 |
| `isotope_mpi` | `RELATOM_ISOTOPE_INDEX_BUDGET=legacy` | `shared` 分开核实根构造与共享发布 |
| `biorthtransform`、`biorthtransform_mpi` | `RELATOM_BIORTH_BUDGET=legacy` | `coordinated` 在每个态开始重建前确定额度 |

两项试验要求对应程序使用有效的 `auto` 策略，未设置 `RELATOM_MEMORY_POLICY` 时已满足。
显式 `fixed` 或 `report` 与新试验开关组合会被拒绝。保持全局策略未设置可避免影响其他程序的求解预检。
所有 rank 使用相同选项。单独打开 `RELATOM_MEMORY_REPORT=detail` 可收集详细日志，保留原选路规则。
详细日志存在计时开销，端到端性能需另做不开详细报告的配对。

以下 fish 命令从 RelAtom 根目录读取单次运行的 stderr。每份输入来自同一次启动的全部 rank，输出须为新文件。

```fish
../relatom-workflows/.venv/bin/python -B scripts/analyze_application_memory.py run.stderr --json run-memory.json
```

[离线分析](../../scripts/analyze_application_memory.py)按程序、块和阶段先累加各 rank 的局部时间，再报告最慢 rank。
CI 的重复求解按各 rank 对同一块的访问序号匹配。缺 rank 或缺候选时保留不完整标记。
单批磁盘乘法的定位、读校验、局部计算和归约已包含在 Davidson 时段内，不能再加到总墙钟。

## 2. CI 的选路和磁盘批次

[存储模型](../../src/apps/ci-solver/common/ci_storage_plan.f90)统一串行与 MPI 的分支判定。
`CI storage` 保存阈值单位、实际比较值、最大与本地条目、选择原因和重启流状态。

- 先比较直接解阶数。串行迭代按 `E+ceil(E/2)+n+1` 个字与限制比较，等于上限时仍用稀疏矩阵。
  [串行入口](../../src/apps/ci-solver/serial/diagonalize_hamiltonian_block.f90)移除了之前一直被固定逻辑跳过的迭代打包分支。
  直接解保留打包三角。磁盘和稀疏路径共用一次 Davidson 调用，保留各自的乘法回调及初猜来源。
- [MPI 入口](../../src/apps/ci-solver/mpi/diagonalize_hamiltonian_block.f90)先比较最重 rank 的条目与限制，
  超限走磁盘。在限内，小于原稠密估计时选稀疏，等于或超过时用局部打包三角。
  `CI candidate` 使用生产求解器的工作区公式，直接解计完整三角，打包迭代按实际循环列计。
  `fits_recorded_share` 只回答候选能否放入原预检记录的本地额度。超额时尚未试过重新分配，缺测记为空值。
- [重启记录](../../src/apps/ci-solver/common/rci_restart_records.f90)按 rank 区分冷启动、部分恢复与完整恢复。
  每块头 16 B，每行计数和能移共 12 B，每个矩阵条目 12 B。`CI restart` 只计块内逻辑字节。
  求解各分支都复用已打开的流，额外文件数和增量盘空间均为零。冷装配创建原重启流仍需要文件和空间。
- [磁盘乘法](../../src/apps/ci-solver/common/rci_disk_product.f90)按批读取本地三角行。12 阶四 rank 夹具中，
  每批四份流分别读取 112、124、124、124 B。一次求解每 rank 18 批共处理 27 个右端，合计逻辑读 8,712 B。
  这些数不包括初猜读取和物理设备流量。

## 3. isotope 的共享边界

[固定分组](../../src/apps/isotope/common/isotope_fixed_groups.f90)维持 384 组、列顺序和归约树。
根进程原位收集时持有全部槽，其他进程仅持有本地槽。根独写时其他成员不分配。
每槽主体为 `8 × levels × (9 + points)` B。详细日志区分一体和 SMS 命中、根独写、索引、算符扫描与收集。

[直接索引](../../src/apps/isotope/mpi/isotope_direct_rows.f90)沿用 [Plan 0025](../plans/plan-0025-isotope-mpi-direct-calculation.md)
的 D1、D2 选择与有序遍历。显式 `RELATOM_ISOTOPE_INDEX_MIB=0` 始终关闭，正值限制索引整体的建表和发布峰值。
`shared` 路径保留原等额授权用于比较，再由根单独请求建表空间，两个授权不会相加。
构造完成后重采样，此时根保留的构造数组已在进程内。新请求只含每个进程的必需缓冲、私有堆和一份共享表。
表的物理页在组长所属层级记一次，每个地址空间核对完整映射。不可用时共同退回原有筛选遍历。

[构造器](../../src/apps/isotope/mpi/isotope_group_index.f90)记录扩容旧副本和 D2 临时数组所在的构造峰值，
取它与“发布时根私有量加共享表加所有堆”的较大者。180 CSF、4 rank 夹具中，两种方法的模型峰值都为 23,640 B，
其中发布时根私有量 11,792 B、共享表 10,728 B、每 rank 的堆 280 B。
在同一受限快照上，旧路径回退，试验路径建立索引。两条路径逐列与完整筛选结果核对行号和次序。
额外测试一名工作 rank 的映射少 1 B，全体均报告 1 B 缺口。

## 4. biorthtransform 的重建参与者

[协调入口](../../src/apps/biorthtransform/mpi/biorthogonal_budget_mpi.f90)在同一代次判定完成、
命中者进入结果归约之前执行。初态、末态独立核实。命中者的弹性需求为零。
各块在原额度内进行本地压力复核，块和 κ 组循环内不新增 MPI 调用。
已有 `RELATOM_ANGULAR_SORT_MIB` 继续限制每个进程。试验路径对未知或零授权不扩张，空组仍可写空目录。

[分阶段模型](../../src/apps/biorthtransform/common/biorthogonal_budget.f90)按收集时 `20n` 加当前暂存、
稳定排序时 `28n+8D` 加剩余暂存、输出时 `16n+8min(n,W)` 加剩余暂存分别核算。
`D` 是实占标签跨度，`W` 是输出窗容量。只有收集完成后才移除当前组暂存。
[排序器](../../src/apps/biorthtransform/common/sort_biorthogonal_mcp.f90)保持输入次序、稳定排列和原权重位型。
排空后仍不足时明确拒绝。临时流累计写入、同时存活字节和当前输出位置分别记录。
`simultaneous_B` 是本 rank 生成中的逻辑文件和暂存流共存量，未包含旧代次、文件系统分配粒度或其他进程。

## 5. 验证范围

Linux 单节点，GNU Fortran 16.2.1、Open MPI 5.0.11、OpenBLAS LP64。
修改前三个程序的串行与 MPI 版构建通过，34 项原有合成检查通过。
完成改造后，F2018 Debug 开详细报告、Release 使用默认报告级别，各通过 48/48 项检查。
定向夹具按需在子进程中显式设置报告级别。Debug 的 27 份含诊断输出的单测日志可由离线脚本逐份读取。

[CI 边界](../../test/ci_storage_plan_test.f90)、[合成矩阵](../../test/f2018/rci_storage.F90)、
[重启定位](../../test/f2018/rci_restart_position.f90)、[固定分组](../../test/ris4/isotope_group_collectives_test.f90)、
[有序行](../../test/ris4/isotope_direct_rows_test.f90)、[双正交排序](../../test/biorthogonal_sort.f90)、
[混合命中](../../test/biorthogonal_budget_mpi_test.f90)及[合成内存域](../../test/test_application_budgets.py)
覆盖路径与边界。只运行例程级夹具，未启动真实原子计算或提交作业。

### CI 逐位对照

首轮比较中，Debug 串行稀疏夹具的正交性误差为 `4.441e-16`，Release 为 `3.331e-16`。
为排除不同编译配置的影响，在独立的修改前后副本中核对源码清单，给同一份
[`rci_storage.F90`](../../test/f2018/rci_storage.F90) 的对角化调用后加入相同的临时二进制输出。
逐 rank 保存阶数、选根数、根号、Hamiltonian 能移、移位本征值和 CI 向量。
修改前后，Debug 均打印 `4.441e-16`，Release 均打印 `3.331e-16`。
这组对照中两种构建保存的本征对字节也相同，差异出现在夹具对正交性误差的计算结果中。

每种构建对照 15 组，含串行稀疏、磁盘、选根与根跨度，MPI 1、2、4 rank 的稀疏、打包、磁盘，以及
MPI 2 rank 的选根与根跨度。统计包括 MPI 重入和各 rank 持有的同一结果副本。
Debug 和 Release 各有 29 对 rank 文件，每种构建共 62 次对角化返回、127 个移位本征值和 1,251 个系数，修改前后逐位一致。

真实节点的定额、分配器与 MPI 库附加空间、共享盘峰值、CI 重启工况、同位素各物理能级的 NMS、SMS、场移、
密度及双正交变换后系数仍需固定输入配对。现有结果不足以切换默认策略。

# Plan 0034 · SCF 稳定性开发阶段审查

2026-12-24。审查范围从 RelAtom `3793c37` 到 `f06459a` 及后续稳定性工作树，含串行、MPI、
共享径向路径、诊断、回放和相关测试。工作流侧核查了初算与重算的输入、完成条件及跨层态分析。
[生产契约](../implemented/design-0044-mcdhf-radial-scf.md)说明当前行为，
[Plan 0034](../plans/plan-0034-scf-acceleration-scheduling.md)保留逐项实验记录和暂缓条件。

## 规范与实现审查

| 发现 | 整理及验证 |
|---|---|
| Fortran 逻辑表达式不保证短路，非有限范数、跳量或分母可能在错误上报前触发有序比较异常。 | [共享检查](../../src/lib/grasp_shared/radial_status.f90)先判有限，再与原边界比较。覆盖阻尼、积分、匹配与诊断。用 [NaN、阈值等号及普通值](../../test/f2018/radial_boundaries.f90)检查浮点标志。 |
| 探针数字读入失败后仍可能引用未定义的整数。 | [MPI 选择器](../../src/apps/mcdhf_mpi/scf_phase_probe_mpi.f90)只在解析成功后验证轨道顺序，保留[超长整数和无效选择器测试](../../test/f2018/scf_phase.f90)。 |
| 按更新数量声明的相位数组却按轨道编号寻址。部分更新顺序可能越界。 | [正交化](../../src/lib/mcdhf_common/orthogonalize_same_kappa_orbitals.f90)使用实参数组长度，在修改轨道前核查索引上界。[夹具](../../test/f2018/correlation_phase.f90)覆盖单项前缀指向第 2 列及缓冲区不足。正式路径原本传完整排列。 |
| 阻尼和正交化模块重复导入容量常量。 | 统一从 grasp_parameters 导入，未修改容量。 |

## 任务要求与验收审查

- 跨层核查遇到同层失败日志时，旧完成标记不能覆盖超限、重复或缺失的双通过记录。补测了状态名错配和第零轮伪通过。
- 重复复核遇到无合法映射的基底时，空表也要写出列名，防止沿用上一次的交叉内积或冻结轨道数据。
- [策略测试](../../test/f2018/scf_decisions.f90)现用临时输入单元直接调用读入与记录过程，
  覆盖省略定相、显式默认、空回答、原点对照与 adaptive 组合，核对回读后的策略。
- 原始 S、容差、方法 3 匹配公式、谱学规则及恢复权重不变。无跨轮回退，没有启用在线加速。

## 验证范围

GNU Fortran 16.2.1，Debug 与 Release 均构建 `mcdhf`、`mcdhf_mpi`、`wfn-estimator`。
每种构建分别通过 18 项本地单元和离线分析检查，另通过一项双进程 MPI 合成检查。
覆盖策略、历史重置、周期检测、边界、定相、合成稀疏收缩、快照解析、停止评价及 MPI 故障归属和符号一致性。
两种构建没有执行原子求解器。不能用这些检查代替真实计算或并行规模验证。

只读回放 Zn 奇 AS1–AS2 与 Cd 偶 AS1–AS4，输入文件内容未变。复现 Cd 偶 AS2 → AS3 的 J=2 换序，
AS3 → AS4 顺序保持。26 项交叉内积与归档最大差 1.45e−15 以内，14 项同态总能增量一致。
历史生产证据见 [Zn 相位回归](../plans/plan-0034-scf-acceleration-scheduling.md#job-150--连续定相回归与-p21-结项)、
[Cd 默认入口](../plans/plan-0034-scf-acceleration-scheduling.md#job-154--默认-overlap-定相切换结项)
及 [Cd 深层分层](../plans/plan-0034-scf-acceleration-scheduling.md#job-155--cd-偶-as3as4-深层分层验证)。
这些作业早于本次防护整理。整理后版本的生产验证、二级恢复收益与可观测量精度仍待实测。

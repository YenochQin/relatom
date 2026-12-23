# Plan 0022 · MCDHF 径向自洽性评价与变分轨道按需更新

**已并入 [Plan 0019](plan-0019-wavefunction-quality-and-orbital-damping.md)。** Plan 0019 当前阶段已结项。本页保留旧章节对照。后续工作见[Plan 0029](plan-0029-scf-discrete-variation.md)、[Plan 0030](plan-0030-scf-radial-boundaries.md)、[Plan 0031](plan-0031-scf-stopping-validation.md)、[Plan 0034](plan-0034-scf-acceleration-scheduling.md)。

## 当前待办

[后续研究分工](plan-0019-wavefunction-quality-and-orbital-damping.md#当前待办)

## 1. 现状与必须保留的行为

[Plan 0019 §3. 当前程序实现与已有问题](plan-0019-wavefunction-quality-and-orbital-damping.md#3-当前程序实现与已有问题)

### 1.1 轨道收敛联合实施顺序

[Plan 0019 §5.1 约束平台与强阻尼对照](plan-0019-wavefunction-quality-and-orbital-damping.md#51-约束平台与强阻尼对照)

### 1.2 P0 作业 112 逐轮回放

[Plan 0019 §14.2 P0 作业 112 逐轮回放](plan-0019-wavefunction-quality-and-orbital-damping.md#142-p0-作业-112-逐轮回放)

### 1.3 P1 结果与后续验证

[Plan 0019 §14.3 P1 结果与后续验证](plan-0019-wavefunction-quality-and-orbital-damping.md#143-p1-结果与后续验证)

### 1.4 P2.0 框架与作业 113

[Plan 0019 §14.4 P2.0 框架与作业 113](plan-0019-wavefunction-quality-and-orbital-damping.md#144-p20-框架与作业-113)

### 1.5 P2.2 作业 116 的独立裁尾回放

[Plan 0019 §14.5 P2.2 作业 116 的独立裁尾回放](plan-0019-wavefunction-quality-and-orbital-damping.md#145-p22-作业-116-的独立裁尾回放)

### 1.6 P2.3 作业 117 的 Ni 联合驻定性

[Plan 0019 §14.6 P2.3 作业 117 的 Ni 联合驻定性](plan-0019-wavefunction-quality-and-orbital-damping.md#146-p23-作业-117-的-ni-联合驻定性)

### 1.7 作业 118 的跨体系乘子回归

[Plan 0019 §14.7 作业 118 的跨体系乘子回归](plan-0019-wavefunction-quality-and-orbital-damping.md#147-作业-118-的跨体系乘子回归)

### 1.8 实验 119 的旋转导数与网格对照

[Plan 0019 §14.8 实验 119 的旋转导数与网格对照](plan-0019-wavefunction-quality-and-orbital-damping.md#148-实验-119-的旋转导数与网格对照)

### 1.9 实验 120 的径向求积互易性

[Plan 0019 §14.9 实验 120 的径向求积互易性](plan-0019-wavefunction-quality-and-orbital-damping.md#149-实验-120-的径向求积互易性)

### 1.10 实验 121 的交换积分与单电子动能

[Plan 0019 §14.10 实验 121 的交换积分与单电子动能](plan-0019-wavefunction-quality-and-orbital-damping.md#1410-实验-121-的交换积分与单电子动能)

### 1.11 实验 122 的共同内积与离散伴随

[Plan 0019 §14.11 实验 122 的共同内积与离散伴随](plan-0019-wavefunction-quality-and-orbital-damping.md#1411-实验-122-的共同内积与离散伴随)

### 1.12 实验 123 的 H 装配精度与分项核对

[Plan 0019 §14.12 实验 123 的 H 装配精度与分项核对](plan-0019-wavefunction-quality-and-orbital-damping.md#1412-实验-123-的-h-装配精度与分项核对)

### 1.13 实验 124 的对角补偿与轨道更新

[Plan 0019 §14.13 实验 124 的对角补偿与轨道更新](plan-0019-wavefunction-quality-and-orbital-damping.md#1413-实验-124-的对角补偿与轨道更新)

### 1.14 实验 125 的大块 Davidson 与 MPI 对照

[Plan 0019 §14.14 实验 125 的大块 Davidson 与 MPI 对照](plan-0019-wavefunction-quality-and-orbital-damping.md#1414-实验-125-的大块-davidson-与-mpi-对照)

## 2. A · 分解非零平台

[Plan 0019 §6. 径向方程与正交约束改进](plan-0019-wavefunction-quality-and-orbital-damping.md#6-径向方程与正交约束改进)

## 3. B · 建立可复核的同轮快照

[Plan 0019 §3.4 同轮快照与恢复](plan-0019-wavefunction-quality-and-orbital-damping.md#34-同轮快照与恢复)

## B1. 绑定文件与物理状态

[Plan 0019 §3.4.1 为什么还需要控制清单](plan-0019-wavefunction-quality-and-orbital-damping.md#341-为什么还需要控制清单)

## B2. 在同一快照上重建场

[Plan 0019 §3.4.2 保存与恢复顺序](plan-0019-wavefunction-quality-and-orbital-damping.md#342-保存与恢复顺序)

## 4. C · 对同一个保存态进行三项检查

[Plan 0019 §6. 径向方程与正交约束改进](plan-0019-wavefunction-quality-and-orbital-damping.md#6-径向方程与正交约束改进)

### 4.1 同一 κ 只有一条变分轨道

[Plan 0019 §6.1 同一 κ 只有一条变分轨道](plan-0019-wavefunction-quality-and-orbital-damping.md#61-同一-κ-只有一条变分轨道)

### 4.2 同一 κ 有多条变分轨道

[Plan 0019 §6.2 同一 κ 有多条变分轨道](plan-0019-wavefunction-quality-and-orbital-damping.md#62-同一-κ-有多条变分轨道)

### 4.3 允许方向如何影响更新决策

[Plan 0019 §10.1 允许方向如何影响更新决策](plan-0019-wavefunction-quality-and-orbital-damping.md#101-允许方向如何影响更新决策)

## 5. D · 用途预算与判据验证

[Plan 0019 §11.1 用途预算与判据验证](plan-0019-wavefunction-quality-and-orbital-damping.md#111-用途预算与判据验证)

### 5.1 Cd I 异常平台和正常终点复验

[Plan 0019 §11.2 Cd I 异常平台和正常终点复验](plan-0019-wavefunction-quality-and-orbital-damping.md#112-cd-i-异常平台和正常终点复验)

### 5.2 AS0 全谱学轨道重启与父层验收

[Plan 0019 §8.1 AS0 全谱学轨道重启与父层验收](plan-0019-wavefunction-quality-and-orbital-damping.md#81-as0-全谱学轨道重启与父层验收)

### 5.3 径向匹配与范数修正

[Plan 0019 §6.5 径向匹配与范数修正](plan-0019-wavefunction-quality-and-orbital-damping.md#65-径向匹配与范数修正)

### 5.4 分离容差与网格误差

[Plan 0019 §6.6 分离容差与网格误差](plan-0019-wavefunction-quality-and-orbital-damping.md#66-分离容差与网格误差)

### 5.5 暂缓的约束径向 Newton 法

[Plan 0019 §13.1 暂缓的约束径向 Newton 法](plan-0019-wavefunction-quality-and-orbital-damping.md#131-暂缓的约束径向-newton-法)

## 6. E · 暂缓单轮跳过实验

[Plan 0019 §10.2 暂缓单轮跳过实验](plan-0019-wavefunction-quality-and-orbital-damping.md#102-暂缓单轮跳过实验)

### 6.1 候选条件与调度状态

[Plan 0019 §10.2 暂缓单轮跳过实验](plan-0019-wavefunction-quality-and-orbital-damping.md#102-暂缓单轮跳过实验)

### 6.2 与 SCF 决策和 MPI 的衔接

[Plan 0019 §10.2 暂缓单轮跳过实验](plan-0019-wavefunction-quality-and-orbital-damping.md#102-暂缓单轮跳过实验)

### 6.3 对照和退出条件

[Plan 0019 §10.2 暂缓单轮跳过实验](plan-0019-wavefunction-quality-and-orbital-damping.md#102-暂缓单轮跳过实验)

## 7. 交付与追踪

[Plan 0019 §11.9 交付与追踪](plan-0019-wavefunction-quality-and-orbital-damping.md#119-交付与追踪)

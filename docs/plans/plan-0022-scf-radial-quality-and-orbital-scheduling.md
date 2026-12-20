# Plan 0022 · MCDHF 径向自洽性评价与变分轨道按需更新

2026-12-20 · 对照 RelAtom `7d8ef54` 和现有工作树。[现行实现](../implemented/design-0039-mcdhf-scf-contract.md) · [公式与核验方法](../reference/design-0040-scf-quality-metrics.md) · [实验记录](../reviews/evidence-0093-scf-experiment-register.md) · [暂缓方案](../plans/plan-0027-deferred-scf-methods.md) · [复现规范](../reference/design-0043-experiment-reproducibility.md)

只按本页「当前待办」安排工作。保留原章节编号供证据页回链。**已实现**指已有可用路径，**已验证**限于所引样本；
**待验证**须补证，**暂缓**须满足重启条件，**已被替代**的旧设想只保留出处。

## 当前待办

本计划负责径向平台归因与跨模型验证。[Plan 0019](plan-0019-wavefunction-quality-and-orbital-damping.md)
负责保存态质量和停止规则。实验 125 已制包，实际结果待验证。已有串行小块证据不足以更改生产默认值。
按 [§1.1](#11-轨道收敛联合实施顺序) 排序，先看 [实验 125 验收项](#114-实验-125-的大块-davidson-与-mpi-对照)，
再看 [用途与留出清单](#5-d--用途预算与判据验证)。下文的历史对照不要求全部重跑。

## 1. 现状与必须保留的行为

保留原始 `SC_error`、全量变分轨道更新、停止、裁尾和文件格式。[同轮评价接口](../implemented/design-0039-mcdhf-scf-contract.md#2-现有评价入口及独立性) 与 [兼容边界](../implemented/design-0039-mcdhf-scf-contract.md)。

### 1.1 轨道收敛联合实施顺序

1. **实验 125。** 按 [§1.14](#114-实验-125-的大块-davidson-与-mpi-对照) 核对实际迭代、归并与首差。隔离累加方式时，固定布局、权重和输入，并分开初始差与迭代反馈。
2. **独立的径向验证。** 核对反对称模板对光滑函数、真实 P/Q 点值和两端边界的影响。已有方向导数改善不能代替此项。
3. **用途标定。** 按 [§5](#5-d--用途预算与判据验证) 登记预算与新留出，再核对强阻尼和同 κ 多变分的迁移性。按需复核 AS0 父层和网格敏感性。

旧 P0–P3 与实验编号的对应关系见[原阶段表](../reviews/evidence-0093-scf-experiment-register.md#11-轨道收敛联合实施顺序)。以下 §1.2–1.13 仅为证据入口。

### 1.2 P0 作业 112 逐轮回放

逐轮回放与 η 分解。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#12-p0-作业-112-逐轮回放)。

### 1.3 P1 结果与后续验证

候选筛查与开发集边界。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#13-p1-结果与后续验证)。

### 1.4 P2.0 框架与作业 113

固定预算采集与强阻尼反例。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#14-p20-框架与作业-113)。

### 1.5 P2.2 作业 116 的独立裁尾回放

分开比较两次裁尾和正交化。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#15-p22-作业-116-的独立裁尾回放)。

### 1.6 P2.3 作业 117 的 Ni 联合驻定性

Ni 同 κ 乘子缺对的诊断。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#16-p23-作业-117-的-ni-联合驻定性)。

### 1.7 作业 118 的跨体系乘子回归

共享配对与跨体系回归。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#17-作业-118-的跨体系乘子回归)。

### 1.8 实验 119 的旋转导数与网格对照

旋转方向与重采样。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#18-实验-119-的旋转导数与网格对照)。

### 1.9 实验 120 的径向求积互易性

直接单极项的积分次序。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#19-实验-120-的径向求积互易性)。

### 1.10 实验 121 的交换积分与单电子动能

区分均值和谐波。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#110-实验-121-的交换积分与单电子动能)。

### 1.11 实验 122 的共同内积与离散伴随

联合修正的适用范围见[证据 0090](../reviews/evidence-0090-scf-discrete-adjoint.md)。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#111-实验-122-的共同内积与离散伴随)。

### 1.12 实验 123 的 H 装配精度与分项核对

对角累加归因见[证据 0091](../reviews/evidence-0091-scf-hamiltonian-precision.md)，旧 27 个低位差按下一节更正。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#112-实验-123-的-h-装配精度与分项核对)。

### 1.13 实验 124 的对角补偿与轨道更新

[证据 0092](../reviews/evidence-0092-scf-neumaier-downstream.md) 解释了中点取整。串行小块 late 和 wide 的轨迹一致。[方案与结果](../reviews/evidence-0093-scf-experiment-register.md#113-实验-124-的对角补偿与轨道更新)。

### 1.14 实验 125 的大块 Davidson 与 MPI 对照

[作业 144](../reviews/evidence-0092-scf-neumaier-downstream.md)的小块串行对照中，late 与 wide
逐轮一致。块内等权及完整根集可能掩盖 CI 变化对密度的影响。本次在原求解设置下扩大验证范围。

- [x] 制作 `SCF-Davidson-125`。Zn 奇 AS2 的 1135、3066、4131 维块分别取最低 2、4、2 根，
  后两块超过[默认直接求解上限](../../src/lib/core/solver_dimensions.f90)。Cd 偶 AS1 的
  350、930、1278、1316 维块分别取 2、2、2、1 根作直接求解对照。制包记录不含原子求解结果。
- [x] 标准权重与模式 9 逐块保持相同权重和。后者用 Zn 的 3、1 / 9、5、5、5 / 11、9
  以及 Cd 的 3、1 / 7、5 / 11、9 / 14。每组比较 base、平移后合并补偿 late、real128 累加
  已舍入乘积的 wide。串行及多 rank 全覆盖，另设 Zn 非等权单 rank MPI。27 条固定 20 轮轨迹。
- [ ] 核查[分列组装和块均值](../../src/apps/mcdhf_mpi/solve_hamiltonian_blocks_mpi.f90)、
  [初始子矩阵](../../src/lib/mpi/mpi_initial_eigenvectors.f90)、
  [Davidson 对角向量](../../src/apps/mcdhf_mpi/diagonalize_hamiltonian_block_mpi.f90)
  与[矩阵向量积归并](../../src/lib/mpi/mpi_sparse_matrix_product.f90)。分开比较同次组装的三套候选值、
  不同布局的第 0 轮和后续含轨道反馈的矩阵。核对实际迭代次数、乘积数及热启动。
- [ ] 比较双向重叠、选根子空间、残差、阻尼前后 CI、密度作用、占据数与逐轮 P/Q。
  以相同方法和布局下的权重对照解释传播。固定预算不证明收敛，不改变生产停止和裁尾策略。

## 2. A · 分解非零平台

先定位非零平台的来源。[核验细则](../reference/design-0040-scf-quality-metrics.md#2-a--分解非零平台)。

## 3. B · 建立可复核的同轮快照

同轮快照已实现首版，扩展反例按需核验。[核验细则](../reference/design-0040-scf-quality-metrics.md#3-b--建立可复核的同轮快照)。

### B1. 绑定文件与物理状态

[核验细则](../reference/design-0040-scf-quality-metrics.md#b1-绑定文件与物理状态)。

### B2. 在同一快照上重建场

[核验细则](../reference/design-0040-scf-quality-metrics.md#b2-在同一快照上重建场)。

## 4. C · 对同一个保存态进行三项检查

区分试解、方程和接纳步长。[核验细则](../reference/design-0040-scf-quality-metrics.md#4-c--对同一个保存态进行三项检查)。

## 5. D · 用途预算与判据验证

**正式标定前须确认下表。** [历史轨迹](../reviews/evidence-0061-scf-drift-and-calibration-inputs.md)
和证据 0062 已用于选择候选指标。现有 Zn 参考线仅用于复现事后对照。

| 登记项 | 预注册内容 | 状态 |
|---|---|---|
| 用途与容差 | 指定根、间隔和目标算符；逐项给出单根 Eh、间隔 cm⁻¹、混合向量与 P/Q 距离、目标性质各自允许的迭代漂移及来源 | 待确认，不能由本批平台倒推 |
| 比较窗口 | 预定继续全量迭代的长度、逐轮或稀疏采样、后续最坏漂移和终点差、根匹配与近零量处理 | 待随预算冻结，末轮本身无后续证据 |
| 开发与回归 | Zn 奇 AS2、Cd AS1–AS3 已参与迁移探索；Cd AS0 用于机制，Zn 偶 AS1 用于同 κ 慢收敛与阻尼对照 | 均不得充当盲留出 |
| 独立留出 | 核查 Ge I AS5 是否未参与本规则选择，或选新体系。Ge AS5 变分 κ 互异，另需未参与调参的同 κ 多变分算例 | 名单待确认；先封存输入与规则摘要，再查结果。调参后重选留出 |

[Zn 奇 AS2 既有轨迹与标定要求](../reviews/evidence-0094-scf-radial-controls.md)。

### 5.1 Cd I 异常平台和正常终点复验

按已登记的用途预算复核 AS2、AS3 的候选停止点。[历史基线与配对轮次](../reviews/evidence-0094-scf-radial-controls.md#51-cd-i-异常平台和正常终点复验)。

### 5.2 AS0 全谱学轨道重启与父层验收

非默认回放和父层敏感性单独验收。[父层放行条件](../reviews/evidence-0094-scf-radial-controls.md#52-as0-全谱学轨道重启与父层验收)。

### 5.3 径向匹配与范数修正

保留方法 3。需要时先做同一场的单轨道对照。[方法 3/4 与交换源修复记录](../reviews/evidence-0094-scf-radial-controls.md#53-径向匹配与范数修正)。

### 5.4 分离容差与网格误差

[原网格试验](../reviews/evidence-0094-scf-radial-controls.md#54-分离容差与网格误差)只支持敏感性判断。[全面拆分容差](../plans/plan-0027-deferred-scf-methods.md#54-全面拆分容差)暂缓。

### 5.5 暂缓的约束径向 Newton 法

冻结投影本身不足以启动 Method 5。[重启条件与方程](../plans/plan-0027-deferred-scf-methods.md#55-暂缓的约束径向-newton-法)。

## 6. E · 暂缓单轮跳过实验

只评估 Cd AS3 可节省的墙钟，暂缓调度开发。[计时要求](../plans/plan-0027-deferred-scf-methods.md#6-e--暂缓单轮跳过实验)。

### 6.1 候选条件与调度状态

[候选资格](../plans/plan-0027-deferred-scf-methods.md#61-候选条件与调度状态)。

### 6.2 与 SCF 决策和 MPI 的衔接

[完整复核与联合计数](../plans/plan-0027-deferred-scf-methods.md#62-与-scf-决策和-mpi-的衔接)。

### 6.3 对照和退出条件

[试验顺序与退出条件](../plans/plan-0027-deferred-scf-methods.md#63-对照和退出条件)。

## 7. 交付与追踪

按[复现规范](../reference/design-0043-experiment-reproducibility.md)保存来源。按运行、快照、轮次、轨道键或块与根号关联记录。
新增采集项须留存单位、有效区间、计算阶段、缺失原因和来源。比较结果给出每条轨道、每个根和最大偏差的位置。

- 按需将 A–C 的数值正反例登记到 [CTest](../../test/f2018/CMakeLists.txt) 和[验收清单](../../test/f2018/required.json)。
  D 的标定结论与 E 的性能结论分别归档，注明版本、输入摘要、计算布局和未覆盖范围。
- 构建、快照、日志及计算副本放入工作区 `temp/tests/`。仅将设计、复核方法和汇总证据写入仓库。
  实际原子计算和 SLURM 提交按 [Plan 0021 第 5 节](../plans/plan-0021-runtime-correctness-and-scaling.md) 分别取得授权。

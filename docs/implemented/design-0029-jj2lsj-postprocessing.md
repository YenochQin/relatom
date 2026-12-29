# jj2lsj 分阶段计时与 ASF 排序优化

状态：2026-11-04 已实现分阶段计时、稳定归并排序和 ASF 级排序并行。
修改前基线：`9807b2806e9821e5d383b5de446e68f3d697d5c9`。
跨 block 异步流水线经过真实输入计时评估后暂缓；唯一标签和输出保持有序串行。
这属于程序兼容性和性能工作，不是原子物理收敛验证。

## 使用方式

当时的排序优化保持问答、文件格式和脚本生成器接口不变。
默认在转换结束后对各 ASF 的 LS 系数进行稳定排序，多个 ASF 可并行排序。
只有一个 ASF 或没有 OpenMP 时自动顺序执行。`OMP_NUM_THREADS` 控制线程预算。

```fish
# 在已有输入目录运行；替换安装路径和问答文件。
OMP_NUM_THREADS=8 OMP_DYNAMIC=FALSE JJ2LSJ_PROFILE=1 \
    /path/to/relatom/bin/jj2lsj_omp < jj2lsj.inp > jj2lsj.log
```

`JJ2LSJ_PROFILE=1` 在当前目录写出 `S.mcdhf.lsj.profile.csv` 或 `S.ci.lsj.profile.csv`，
其中 `S` 为输入的状态名。重复转换同一状态和来源时会覆盖对应的计时文件。默认关闭计时。

`JJ2LSJ_POST_SERIAL=1` 仅让新排序按 ASF 顺序执行，可用于隔离排序并发的影响；
`JJ2LSJ_SERIAL=1` 同时关闭转换和排序的并发。两种模式都使用新的稳定归并排序，
不是恢复旧的二次复杂度插入排序。与旧算法对照应使用改动前的可执行文件。

## 计时内容及解释

计时模块为 [jj2lsj_profile.f90](../../src/apps/jj2lsj/jj2lsj_profile.f90)，使用 `SYSTEM_CLOCK`。
CSV 列为 `phase,block,level,items,seconds`；`block`、`level` 为 0 表示不适用。
能级编号为输入 mixing 数据中的全局编号。`total` 包括交互等待，应使用固定问答文件做性能对照。

[Plan 0023-6 第 5.1 节](../plans/plan-0023-6-jj2lsj-transformation-storage.md#intermediate-j)移除了全局中间角动量表。
旧版的 `jcoup` 记录分配与填表耗时，新版不再输出该行。跨版本比较输入初始化时，旧版累加
`csf_read_parse`、`jcoup` 和 `mix_read`，新版累加 `csf_read_parse` 和 `mix_read`。
按需查询的开销分别计入调用它的 `transform` 和 `jj_stdout`。

| phase | 范围或 items 含义 |
| --- | --- |
| `csf_read_parse` | CSF 文件读取和解析；items 为 jj-CSF 数 |
| `mix_read` | 读取并校验块目录，分配[紧凑数组](../plans/plan-0023-6-jj2lsj-transformation-storage.md#compact-mixing)，加载全部根的能量和系数。items 为输入能级数 |
| `mix_release` | 最后一个所选块完成后，解除所有块视图并释放混合系数数组。全程一次，独立于各块的 `release` |
| `screen`、`ls_basis` | 筛选和 LS 基生成；items 分别为入选 jj-CSF 数、LS-CSF 数 |
| `f5_index`、`f6_index`、`f7_index` | 首次尝试构建相应有效占据的[只读目录](../plans/plan-0023-6-jj2lsj-transformation-storage.md#f-table-index)。items 是目录数据字节数，失败回退时为 0。未尝试建表时无记录 |
| `workspace`、`release` | 主要转换工作区分配、释放 |
| `jj_rank` | 单个 ASF 的 jj 主要成分选择 |
| `transform` | 一个 block 的全部 ASF 的 jj–LS 转换 |
| `ls_rank_wall` | 整个 block 的新排序墙钟时间，包括线程启动与等待；items 为请求的线程组大小 |
| `ls_rank_asf` | 各 ASF 的排序及原顺序范数累加时间；items 为 LS-CSF 数 |
| `ls_rank_gather` | 把排序索引整理为已有输出流程需要的数组 |
| `candidate_select` | 打印候选选择，包含范数警告检查；items 为打印成分数 |
| `jj_stdout`、`ls_stdout` | 控制台格式化与输出，含主要成分描述准备 |
| `label_format`、`label_write` | `.lsj.labels` 的标签字符串准备及记录写入 |
| `csf_write`、`vector_write` | 可选 `.lsj.csf-list` 和 `.lsj.expansion` 输出 |
| `unique_read` | 当前块的目录与组分分配、文本读回和读取缓冲释放。items 为块内 ASF 数 |
| `unique_assign_summary` | 重排暂存的申请与释放、唯一标签协调及 `.lsj.unique-labels.summary` 写入 |
| `unique_write` | `.lsj.unique-labels` 的最终输出 |
| `unique_total` | 整个唯一标签过程，包含头部处理、上述三个子阶段和块末目录及组分释放 |
| `output_flush` | 计时模式中测量输出大小前的缓冲刷新 |
| `*_bytes` | 已生成的对应输出文件大小，items 为字节数、seconds 为 0 |
| `total` | 主程序完整墙钟时间，包含诊断开销 |

这些时间不是一组可全部相加的互斥区间：`ls_rank_asf` 在并行情况下重叠，
`ls_basis` 已包含本块首次建立 f 壳目录的开销，`unique_total` 包含其子阶段，`total` 包含全部工作。
格式化与写入时间包含运行库开销，不能直接当作磁盘设备服务时间。
原排序计时基线的 `ls_sort` 对应优化后的 `ls_rank_wall` 加 `ls_rank_gather`；
不能把所有 ASF 的并发时间相加后当作新的墙钟时间。

## 数值和线程契约

[jj2lsj_postprocess.f90](../../src/apps/jj2lsj/jj2lsj_postprocessing.f90) 对 LS 索引进行迭代归并排序：

- 按系数平方降序排列，只有右项严格大于左项时才先取右项，保留相等权重的原始 LS 顺序。
- 正负系数和正负零均从原向量按索引读取，不对原向量进行重排或筛选。
- 范数按原始 LS 顺序逐项累加，保持原串行求和次序。
- 每个 ASF 有独立的排序索引和临时数组，复杂度为 `O(N_LS log N_LS)`。
- 非有限输入系数会明确报错；不对 NaN/Inf 的未定义排序行为作兼容承诺。

原先的 `ithresh`、LS 枚举、转换核、共同提前停止点和打印阈值保持原算法。
转换结束后才开始 ASF 排序；排序完成后按原能级顺序执行格式化和输出，
最后由[唯一标签模块](../../src/apps/jj2lsj/jj2lsj_unique_labels.f90)从 `.lsj.labels` 读回已舍入的数值。
同块内严格按当前首项权重从大到小选择，并列时先选文件中靠前的能级。标签冲突时，
下一可用组分移到首位，重新参与块内选择。最终保留获选项在首位，其余项恢复原相对次序。
[第 5.4 节](../plans/plan-0023-6-jj2lsj-transformation-storage.md#unique-workspace)改为按块分配，写完即释放。
未请求唯一标签时不进入该阶段。

并行排序和转换不重叠，也不建立嵌套线程组。多 ASF 排序沿用转换的最大线程组大小，
避免主动改变相邻活动并行区的团队大小；有几个 ASF 才有几个排序任务，闲置线程不会增加有效并行度。
继续使用 `OMP_DYNAMIC=FALSE`。线程私有数据跨并行区的保留条件见
[OpenMP threadprivate 规范](https://openmp.org/spec-html/5.2/openmpse24.html)。

额外持久排序存储约为 `sizeof(integer) × N_LS × 所选ASF数`，
每个活动排序任务还需一份实数平方数组和整数临时索引。工作区在当前 block 结束时释放。

[第 5.3a 节](../plans/plan-0023-6-jj2lsj-transformation-storage.md#selected-ls-vectors)保留全局能级编号，仅为当前块所选根分配 LS 向量。
[第 5.3b 节](../plans/plan-0023-6-jj2lsj-transformation-storage.md#ranking-workspace)将 jj 和 LS 共用的值、索引数组长度定为
`max(1000, N_LS+1)`，LS 权重数组长度为 `max(5, N_LS)`。jj 插入保留前 999 项，搬移可写至第 1,000 项。
LS 收集覆盖全部有效行，终端固定读五项，缺少的权重和编号补零。入选标签直接使用排名索引的前缀。
这些数组在各根间复用，和每根的归并排序索引分别计量。

## 验证及范围决定

验证包含稳定排序对旧插入排序的独立对照、相同权重、正负零、原顺序范数的位模式、
84,000 行零系数平台、非有限值错误路径；2026-11-04 的系数和文件回归另检查多 ASF 并发、
计时开关、输出字节数、唯一标签、当时的 `.lsj.T` 读写和早停。当前程序只做[直接变换](../../src/apps/jj2lsj/README.md#零省略量输入迁移)。
另用改动前程序对照 15 组小型输入/模式的结果文件，包括完整向量和变换文件。
Release、带 `-fcheck=all` 的 Debug、无 OpenMP 构建均进行相应检查。

真实输入的设置、结果与新增方案的取舍见
[2026-11-04 后处理验证报告](../reviews/evidence-0003-jj2lsj-postprocessing-validation.md)。
基线实测中唯一标签和标签输出只占极少时间，稳定排序之后可供后台隐藏的工作更少；
因此本次没有加入跨 block 异步流水线，也没有并发调用仍带静态工作区的格式化例程。
如果后续多 ASF 输入或不同文件系统显示这些阶段确有显著开销，再按
[原方案](../archive/design-0030-jj2lsj-postprocessing-pipeline.md)评估独立上下文、有界缓冲和异步提交。

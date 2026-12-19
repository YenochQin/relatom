# GRASP 辅助脚本

2026-11-16：网格工具同时识别原版及语义变量名，命令行/TOML 参数保持不变。
`atomic-suite` 覆盖登记的网格入口和两个 RCI 续算入口。串行 `rtransition` 与 `rtransition_phase` 共用 [transition_serial 的网格入口](../src/lib/transition_serial/read_transition_options.f90)。`hyperfine`、`gj`、`isotope`、`radial-density` 的串行和 MPI 版共用 [core 的性质计算网格入口](../src/lib/core/property_radial_grid.f90)。
集中配置及 `grasp_parameters` 转导的正式名称见[共同参数说明](../docs/implemented/design-0003-shared-grid-parameters.md)。

大规模 RMCDHF MPI 停顿采样使用 [sample_rmcdhf_mpi.py](sample_rmcdhf_mpi.py)，
只读附着到指定 Linux PID 树，记录线程状态、等待位置、I/O、缺页和系统压力。
用法、原版流程对照及验证边界见 [RMCDHF MPI 诊断](../docs/implemented/design-0021-rmcdhf-mpi-diagnostics.md)。

当前生产 CSF 输入与构建方式见[原生描述符说明](../docs/implemented/design-0001-native-csf-descriptors.md)。
计算程序直接链接 Rust reader，不调用下列开发/对照脚本。

- [compare_rangular_versions.py](compare_rangular_versions.py) 比较默认和显式描述符路径及不同程序版本；
  两个程序都读取 `--descriptors` 与 `--header` 指定的 V3 文件对。
- [compare_rangular_mpi_inputs.py](compare_rangular_mpi_inputs.py) 对照同一 MPI 程序的默认/显式原生输入，
  要求 `--descriptors`、`--header`；保留逐 rank 计时和自旋角系数哈希。
- [verify_csf_descriptors.py](verify_csf_descriptors.py) 调用不安装的测试 oracle，核对原文本与原生数组。
- [旧 GCSDESC1 转换器](archive/prepare_csf_descriptors.py) 已归档，仅服务历史格式夹具；当前程序拒绝其输出。

角系数文件的解析、统计和原版/候选程序对比见
[自旋角系数解析与比较工具](../docs/implemented/design-0024-mcp-compare.md)，入口为
[spin_angular_compare.py](spin_angular_compare.py)。支持普通串行、旧 MPI 分片、版本 1
`.spin-angular` 主文件与平铺 MPI 分片，以及 JSON 全局 rank 路径映射；不运行原子计算。
`export` 输出原序贡献与结构/通道标记，`compare` 分别报告逐片原序和全局物理比较。
- [verify_angular_records.py](verify_angular_records.py) 读取 `spin-angular`/`spin-angular_mpi` 的
  `--presort-records` 发射记录，独立重建标签和稀疏位置，与旧文件核对内容、原始位、重复键计数和发射顺序。
- [capture_angular_baseline.py](capture_angular_baseline.py) 按 JSON 规范收集基准提交、构建/二进制摘要、
  输入和串行 MC2/MPI 单 rank/多 rank 协议样本，写出带 SHA256SUMS 的新归档目录；不运行计算。
- [analyze_angular_profile.py](analyze_angular_profile.py) 归一化生成器阶段计时、求解器 trace/串行 profile
  和 `sample_rmcdhf_mpi.py` 的 `/proc` 样本，分开报告应用字节、进程 I/O 计数、设备字节和页缓存。
  记录格式与各阶段约定见 [design-0037](../docs/implemented/design-0037-angular-presort-record-check.md) 和
  [design-0038](../docs/implemented/design-0038-angular-baseline-and-timing.md)。

## 内存诊断与部署

[Plan 0024](../docs/plans/plan-0024-adaptive-memory-management.md) 的诊断沿用现有计时 CSV。
六个程序均接受 `RELATOM_MEMORY_REPORT=off|summary|detail`，未设置时关闭。MPI 各 rank 需使用相同设置。
Linux 单节点上，未设置 `RELATOM_MEMORY_POLICY` 时，串行和 MPI 的角系数排序与 MCDHF 收缩缓存均按 `auto` 工作。
求解器默认检查尺寸，开启报告可查看估算。显式指定 `auto` 或 `fixed` 还会让 MCDHF 和 CI 求解器在已知预算不足时提前停止。
`report` 恢复旧排序与缓存策略。上限可分别用 `RELATOM_ANGULAR_SORT_MIB` 和 `RELATOM_CONTRACTION_MIB` 约束。

以下示例采集默认策略的诊断，计时和外部内存采样时关闭详细输出。

```fish
begin
    # 如已导出 RELATOM_MEMORY_POLICY，请在未设置该变量的环境中采集默认策略。
    set -lx RELATOM_MEMORY_REPORT detail
    # 在这里调用已有的作业脚本，将标准错误单独保存到 memory.log
end
```

在 relatom 根目录用共享 Python 环境离线读取已有的标准错误日志和生成器计时文件。
两类输入都可单独使用。`--json` 要求目标文件尚不存在。

```fish
../relatom-workflows/.venv/bin/python scripts/analyze_angular_profile.py \
    --memory-log memory.log --generation generation*.csv --json report.json
```

- `memory.events` 按输入编号和行号保存各次决策。`stage=node` 每次协调按共享域记录一行。
  `owner` 是组长的全局 rank。`mandatory_B` 包含各 rank 私有增量及一份共享新增量。
  `reserve_B` 是主机层预留，`min_cgroup_B` 取可见成员约束最小值，不能当作可借用的节点配额。
  求解器的 `elastic_B` 只表示查询到的余量。不同成员限制不同可显示 `mixed`。
- `detail` 追加带采样时钟的 RSS、PSS、虚拟空间和压力信号。`ticks` 按 `ticks_per_s` 换算，仅适合进程内时间差。
  `stage=sort_usage` 记录封批前的实际数组容量、外排批数、压力回退和扩容失败次数。
  `stage=density` 的 `mode=replay` 表示本周期无法保留组表。
- JSON 中 `_B` 为字节。无上限、未知、无效、读取失败都保留为 `null` 并由 `missing` 说明原因。
  `shortfall_event_indices` 是已知缺口的记录索引，同一次跨 rank 拒绝可能对应多条记录。
- `generation.sort_resources` 保留每条记录的 rank、块号和来源。`merge_bytes_each_direction` 是所有归并轮次
  每个方向的逻辑字节数，包含帧头尾。未采集记为 `null`。`max_single_observation` 是单次最大值。
  不能把旧 `stage_totals.records` 的跨块和当作峰值，也不能把不同 rank 的峰值相加作为节点实测值。
- Linux 采样依赖可读的 procfs 和 cgroup v2。SLURM 配额只用于诊断。日志只保存作用域类型，不输出完整 cgroup 路径。
  部署前需按实际作业系统核对单节点内存限制的可见性，保留原有分支和显式上限作为对照。

## 跨基组 LBL 角系数复用

同一次 `csfs-split` 拆出的相邻层、全相互作用且 MPI 进程布局相同时，可在 [spin-angular_mpi 交互输入](../src/apps/spin-angular_mpi/README.md#全相互作用-lbl-复用) 中依次选择 `s`、`y` 直接复用分片，无需运行本节的准备脚本。以下流程继续支持串行、进程数变化和没有拆分清单的精确匹配。

源层和目标层各使用独立的工作目录。源作业在全相互作用计算时加 `--save-lbl-source`，结束时写出 `spin-angular.lbl-source`（串行）或每个 `RRR/mpi_RRR.spin-angular-index.lbl-source`（MPI）。这些文件把实际通道或分片与基组、计算约定和 SHA-256 绑定。旧作业缺少该记录时，需要用源层描述符重新生成一次才能作为来源。复用生成的目标也可同时加此选项，供下一层使用。

下例从含 `AS1/`、`AS2/` 的计算目录运行。两层描述符均以 `atom` 命名，`suite` 指向 RelAtom 源码目录。`PATH` 中需要有 `spin-angular` 和 RelAtom CSF 4.3 或兼容版本提供的 `rcsfs`。准备步骤使用含 NumPy 的 Python 3.11 或以上版本。

```fish
pushd AS1
printf 'atom\ny\n' | spin-angular --save-lbl-source
popd

python "$suite/scripts/prepare_lbl_angular.py" \
    --source AS1/atom_desc.parquet --source-header AS1/atom_header.toml \
    --target AS2/atom_desc.parquet --target-header AS2/atom_header.toml \
    --source-output AS1 --output AS1-to-AS2

pushd AS2
printf 'atom\ny\n' | spin-angular --lbl-reuse ../AS1-to-AS2
popd
```

MPI 源的 `--source-output` 指向包含各 rank 编号子目录的临时根目录。若 `disks` 将 ranks 分配在不同根目录，先按 `RRR/mpi_RRR.spin-angular-index` 收齐各分片及同目录的 `.lbl-source` 完成记录。已有的整套平铺数据也可读取。目标 `spin-angular_mpi` 接受相同的 `--lbl-reuse`，所有 rank 须能读取该目录；相对路径按作业启动目录解析。MPI 的交互问题是是否采用 zero-first 分区，全相互作用回答 `n`。目标按自己的 rank 数分配列。LBL 和 RCI 复用相同的 MPI 校验方式。rank 0 顺序读取整块，核对已发布的 SHA-256，同时为每个 rank 生成其负责行或列的摘要。其余 rank 只读取块头、行列目录及自己的载荷进行校验，空分片只需校验元数据。

[准备程序](prepare_lbl_angular.py) 调用 `rcsfs match-csfs` 读取并验证两组实际描述符和 header。自 RelAtom CSF 4.3.4 起，程序自动读取相邻层 header 内的 `[lbl]`。独立基组按精确行匹配提取同序前缀。重复对称块可传入 `--block 旧块=新块`（从 0 开始）。程序校验源文件后用临时 SQLite 文件将积分组转为稀疏列，写出各块校验和和 `provenance.json`，全部成功后才发布新的输出目录。各块使用准备主机的字节序。保持已发布目录只读，保留源层普通角系数文件和完成记录以便追溯。

目标程序核对块文件 SHA-256、目标基组、块号、行数、通道上限、标签基数和阈值。块文件缺失或不兼容时，该块回到原生成内核；合法前缀之后的列也由原内核生成。每个 rank 按块分两行打印 `reused_pairs` 和 `regular_pair_visits`，后者是进入原成对循环的次数。两行都标有块号和 rank，解析时按这两个字段配对。源制品或分片不完整时，准备程序返回非零并报告原因；目标可直接运行全算。[计划与数值对照](../docs/archive/plan-0008-cross-basis-csf-pair-reuse.md)

## 固定轨道的 RCI 子矩阵复用

`ci-solver` 和 `ci-solver_mpi` 可在两次固定轨道、全相互作用的 RCI 计算间复用共同 CSF 的主子矩阵。支持 Dirac–Coulomb、Breit、真空极化、正常与比质量位移，以及写入矩阵对角元的自能。源层使用 `--save-matrix-source`，正常完成冷启动后，每个普通 `.restart` 文件旁会出现 `.restart.source`。它记录基组、生成批次、rank 布局、筛选阈值、工作精度及分片 SHA-256。rank 0 的完成记录还绑定最终 `.cimix` 的 SHA-256。带修正的冷启动还写出 `.restart.settings`，记录各块的满壳层分类及实际逐轨道自能积分，其 SHA-256 写入完成记录。准备程序要求全部源分片及其配套文件。

重启文件使用 `ci-restart` 签名。准备器核对源分片的基组、自能截止和共同运行标识。计算跨作业物理头摘要时保留签名，仅将运行标识归零。完成记录校验磁盘原始字节。重新冷启动并封存后，可为下一轮重新准备复用包。

以下纯 Coulomb 串行示例从计算目录运行。两个单块算例各自已有 `case_desc.parquet`、`case_header.toml`、`case.wfn` 和 `nucleus.nml`，并选取第一根。`suite`、`tools_root` 分别指向 RelAtom 和 RelAtom Workflows 的源码目录，两个有绑定的 NPY 来自同一全池。

```fish
pushd previous
printf '%s\n' y case n n n n n n 1 | ci-solver --save-matrix-source
popd

env PYTHONPATH="$tools_root" "$tools_root/.venv/bin/python" "$suite/scripts/prepare_rci_matrix.py" \
    --source previous/case_desc.parquet --source-header previous/case_header.toml \
    --target next/case_desc.parquet --target-header next/case_header.toml \
    --source-restart previous/case.rci.restart --output rci-common \
    --pool pool_desc.parquet --source-indices previous/case_sampled_idxs.npy \
    --target-indices next/case_sampled_idxs.npy

pushd next
printf '%s\n' y case n n n n n n 1 | ci-solver --reuse-matrix ../rci-common
popd
```

- **匹配与准备。** `--pool` 路径调用 Tools 的 `match_sampled_rounds` 校验两个 NPY、伴随 JSON 和实际描述符行。独立生成的基组可省略三个全池参数，程序调用 `rcsfs match-csfs` 做精确匹配。若两侧为带 `[lbl]` 的相邻拆分层，程序直接使用已验证的前缀映射。重复对称块可用 `--block 旧块=新块` 显式对应。两轮须有相同的有序 core、peel 轨道表。准备程序逐行校验源矩阵，按目标块和下三角坐标重排稀疏项，只保存两端都留用的元素。完整数据和 `provenance.json` 一起发布到新目录。[准备程序](prepare_rci_matrix.py)
- **计算与续算。** 目标作业使用自己的实际输入。准备程序根据源头记录构造预期目标头，仅替换基组身份、块数及全相互作用的逐块行数。目标比较自己刚写出的头摘要，核对核势、光速、网格、有效径向轨道 P/Q 等记录，并核对数值阈值。每个 rank 按块分两行打印 `reused_pairs` 和 `computed_pairs`。解析时按块号和 rank 配对。普通 RCI 装配写出目标稀疏行、重新累计能量位移并求解所选根。随后可从目标的标准重启文件续算；目标冷启动同时加 `--save-matrix-source` 可供下一轮使用。
- **MPI 与回退。** MPI 源向 `--source-restart` 传入所有 rank 的文件，例如 `previous/*/case.rci.rank*.restart`。目标进程读取同一已发布目录，按本轮 rank 数分行。沿用 RCI 对每个显式块至少一个 CSF/rank 的要求。当前准备器支持 RelAtom 的小端 GNU 顺序无格式重启文件（4 字节记录标记和整数、binary64 数值）。源数据或索引绑定校验失败时，准备程序报错。目标包损坏、径向输入或设置不符时，目标重算相应范围。zero-first、预运行筛选和普通 restart 使用原计算路径。

带修正的两轮计算使用相同的物理选项。目标先校验实际核质量、横向光子频率比例、算符、网格及径向头记录，再逐块核对满壳层掩码、自能最大主量子数及逐轨道积分。分类发生变化的块全量重算。分类相同时，Breit 块的第一个对角元仍走内核，为本轮生成独立的闭壳层位移。旧稀疏行中的对角元已经含自能，复用时保留原值；新增对角元加上本轮自能。输出中的 `reused_pairs` 统计实际跳过的候选对。

Tools 生成的生产 ML 作业可通过 `server_settings.rci_matrix_preparer` 指定本仓库的 `scripts/prepare_rci_matrix.py` 来启用这条路径。第一轮保存源分片，后续轮通过实际发布的采样绑定做准备并继续保存下一轮的来源。缺少可验证的前轮数据时，作业记录原因，继续全算。不同算例的对照见 [plan-0008](../docs/archive/plan-0008-cross-basis-csf-pair-reuse.md)。

**中断与恢复。** LBL 或 RCI 源文件写出中断后，可在本轮目录使用相同输入与保存来源的选项冷启动重试。若中断的是准备程序，向同一尚未发布的 `--output` 路径重新运行即可。进程被强制停止后，私有暂存目录或 MPI 角系数的 `.part-*` 文件可能保留；读取器从正式发布路径读取。

Tools 启用跨轮矩阵复用且要求跳过已完成步骤时，使用以下检查核对混合文件的完成签名、基组、块目录、文件长度及 rank 0 封存的混合文件 SHA-256，以及全部源分片的完成记录、批次、修正元数据和实际文件 SHA-256。任一检查失败就重跑 RCI。手工核验示例（MPI 分片位于各编号目录）：

```fish
python "$suite/scripts/prepare_rci_matrix.py" verify-source \
    --source case_desc.parquet --mixing case.cimix \
    --source-restart mpi_tmp/*/case.rci.rank*.restart
```

## 批量修改 RelAtom 径向网格

`patch_grasp_grid.py` 根据脚本文件的实际位置找到与 `scripts/` 同级的 `src/`。
要修改某个 RelAtom 副本，请运行该副本 `scripts/` 中的脚本。命令行 `--nnnp` 和 TOML
`nnnp` 都设置 [cal_constants.f90](../src/lib/grasp_shared/cal_constants.f90)
中的编译期容量 `max_radial_points`。工作区容量按 `max_radial_points + 10` 自动派生。
只传容量时，脚本只修改该中央定义。有限核默认点数引用 `max_radial_points`，因此会随容量改变。
如需指定有限核运行时的默认点数，使用 `--n` 或 TOML `n`。

脚本使用 Python 3.11 或以上版本的标准库。本工作区使用 `relatom-workflows/.venv`。
每组参数使用独立的 RelAtom 源码副本。修改完成后，按[构建说明](../README_ZH.md)全量重编译
所有实际使用的串行和 MPI 程序。交互输入和RCI 续算文件 可覆盖新默认网格，
`GRASP_COUNT_ACCY` 可覆盖工作容差。数值收敛须通过独立计算验证。
见[容量和默认值](../docs/implemented/design-0003-shared-grid-parameters.md)及[网格实验方案](../docs/plans/plan-0001-radial-grid-validation.md)。

### TOML 配置

将 [config.example.toml](config.example.toml) 复制为脚本同目录的 `config.toml`。
备份和恢复的相对路径以配置所在目录为基准，也可使用绝对路径或 `~/`。
本地配置由 Git 忽略。

```toml
RUN_MODE = "preview"
PRINT_DIFF = true

[GRID_PARAMETERS]
nnnp = 1990
```

`GRASP_SOURCE` 和 `SOURCE_LAYOUT` 已移除。使用旧配置时，删除这两个字段。
`RUN_MODE` 默认为 `"preview"`，`PRINT_DIFF` 默认为 `true`。
正常修改需在 `[GRID_PARAMETERS]` 中填写至少一个参数。省略的网格参数保留原赋值。

```fish
../relatom-workflows/.venv/bin/python scripts/patch_grasp_grid.py
```

先预览改动，再设置 `RUN_MODE = "apply"` 写入，最后可用 `RUN_MODE = "check"` 验证。
检查一致时退出 0，需要修改时退出 1，配置错误或源码布局不匹配时退出 2。

### 命令行

显式命令行请求独立于 `config.toml`。以下命令预览当前脚本所属 RelAtom 的容量修改。

```fish
../relatom-workflows/.venv/bin/python scripts/patch_grasp_grid.py --nnnp 1990 --diff
```

在同一命令后加 `--apply` 写入，或加 `--check` 检查。以下选项控制各入口的默认值。

| CLI / TOML | 默认值的作用范围 |
| --- | --- |
| `--n` / `n`、`--h` / `h`、`--rnt-scale` / `rnt_scale` | 有限核分支和 RCI 的公共初始化。尺度系数除以核电荷后得到 `radial_grid_scale`。 |
| `--point-n` / `point_n`、`--point-h` / `point_h`、`--point-rnt-scale` / `point_rnt_scale` | 有点核分支的入口。 |
| `--hp` / `hp` | 两种核模型的公共渐近步长。设为 0 时选用指数网格。 |
| `--accy` / `accy` | 工作容差，包括两个 RCI 续算入口。设为 0 时使用 `transformed_grid_step**6`。 |

脚本检查登记的网格入口、串行与 MPI 共用的 RCI 续算容差赋值和六项共享容量的转导，并扫描整个 `src/`，
发现未知网格初始化或重复的容量定义时退出。显式设置 H（包括点核 H）或 ACCY 时，
脚本在 RMCDHF 的 ACCY 交互提示前同步容差。

### 扩容并固定有限核默认点数

使用 [config.capacity-only.example.toml](config.capacity-only.example.toml) 中的
`CAPACITY_ONLY = true`，或传入 `--capacity-only`。该模式要求同时提供 `nnnp` 和 `n`，
且只接受这两个网格参数。下面以扩容到 1990 并保留 590 个有限核默认点为例。

```fish
../relatom-workflows/.venv/bin/python scripts/patch_grasp_grid.py \
  --capacity-only --nnnp 1990 --n 590 --diff
```

### 备份与恢复

应用补丁时，可通过 `--backup-dir /path/to/new-backup` 或 TOML 顶层
`BACKUP_DIRECTORY` 指定尚不存在的备份目录。脚本保存改动文件的原始字节和校验和。
预览、检查及无变化的重复应用不会创建备份。

```fish
../relatom-workflows/.venv/bin/python scripts/patch_grasp_grid.py \
  --restore /path/to/new-backup --diff
```

预览后追加 `--apply` 执行恢复。使用 TOML 时，把 `RESTORE_DIRECTORY` 放在
`[GRID_PARAMETERS]` 之前，先用 `RUN_MODE = "preview"`，再用 `RUN_MODE = "apply"`。
恢复模式忽略网格参数和备份目录。恢复完成后删除 `RESTORE_DIRECTORY`。

请用生成备份的 RelAtom 副本中的脚本执行恢复。脚本核对源码路径和校验和以保护后续改动。
完整修改计划在写入前生成，写入使用逐文件原子替换，遇到异常会回滚已完成的文件。
强制终止后可使用备份或保留的源码副本恢复。运行脚本时避免并发编辑同一源码树。

### 离线验证

```fish
../relatom-workflows/.venv/bin/python test/test_patch_grasp_grid.py
```

Fortran 编译器可用时，测试会编译最小用例，验证中央容量经转导后能用于共享数组。

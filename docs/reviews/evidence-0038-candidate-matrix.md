# 候选版 Linux 24 配置的 CTest 与严格构建告警

候选 `2224205d` 在 Linux 目标机完成 24 组构建，注册的 2,364 项次 CTest 全部通过。上轮的 28 个边界告警身份在同配置下均已消除，isodata 的 `path_length` 继续为零。8 组 Release 通过原矩阵。16 组严格配置随后在原构建目录使用已审查预算复验，全部通过。[Linux 逐组结果](#2224205d-linux-复采) · [定向复验](#2224205d-严格告警预算定向复验)

2026-11-30，Suite 候选 `ec4e727fe79a91affb03bc6da5dd54fc6765f0f9` 的 24 个配置均构建成功，全部注册的 CTest 共通过 **2,262/2,262 项次**，失败、跳过和禁用均为零。8 个 Release 配置通过原矩阵验证。8 个 Check 和 8 个 Audit 配置均在 CTest 前因历史告警基线的源文件覆盖变化退出，随后在各自构建目录补跑了完整 CTest。原矩阵记录 `full_matrix_acceptance=false`。正确性审查已复现一个文件错误处理缺陷，本轮保留原告警预算，候选版整体验收待签收。[实施计划](../archive/plan-0004-f2018-follow-up-validation.md) · [249 个正确性诊断的逐项审查表](../reference/f2018/ec4e727f-correctness-review.tsv)

## 各配置结果

同一行代表三个独立构建。CTest 栏给出通过数与注册数；告警栏给出该次构建中全部诊断次数与其中归为 `correctness-review` 的次数。Release 使用生产编译选项，严格告警只在 Check、Audit 采集。所有配置关闭 CSFG。

| 串行应用 | MPI | jj2lsj OpenMP | Check CTest | Audit CTest | Release CTest | Check 告警（全部 / 正确性） | Audit 告警（全部 / 正确性） |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| 开 | 开 | 开 | 142/142 | 142/142 | 142/142 | 559 / 172 | 654 / 249 |
| 开 | 开 | 关 | 142/142 | 142/142 | 142/142 | 560 / 172 | 655 / 249 |
| 开 | 关 | 开 | 84/84 | 84/84 | 84/84 | 400 / 138 | 466 / 190 |
| 开 | 关 | 关 | 84/84 | 84/84 | 84/84 | 401 / 138 | 467 / 190 |
| 关 | 开 | 开 | 99/99 | 99/99 | 99/99 | 411 / 131 | 478 / 182 |
| 关 | 开 | 关 | 99/99 | 99/99 | 99/99 | 412 / 131 | 479 / 182 |
| 关 | 关 | 开 | 52/52 | 52/52 | 52/52 | 252 / 97 | 290 / 123 |
| 关 | 关 | 关 | 52/52 | 52/52 | 52/52 | 253 / 97 | 291 / 123 |
| **合计** | | | **754/754** | **754/754** | **754/754** | **3,248 / 1,076** | **3,780 / 1,488** |

目标环境为单节点 Linux x86_64（CachyOS），GNU Fortran 和 MPI Fortran 包装器均为 16.2.1，Open MPI 5.0.11，CMake/CTest 4.5.1，Tools Python 3.15.2，rcsfs 4.1.0。24 组的 BLAS 与 LAPACK LP64 配置探针均通过，链接记录指向 OpenBLAS。逐组比对了实际开关、编译命令和目标清单，原始注册、补跑注册（适用时）及 JUnit 的测试名逐项一致。统计范围为该提交注册的测试。工作树中另行验证的多电子 E1 对照见其独立记录。[多电子 E1 实测](evidence-0036-multielectron-biorthogonal-e1.md)

## 严格告警基线

16 个严格配置均报告 `Warning source coverage changed`。按全部配置取源文件路径并集，历史基线覆盖 918 个，本次覆盖 771 个，新增路径 189 个，移出路径 336 个，包含源码迁移和退役。按目标、文件、行列、选项和消息组成的精确身份比较，历史有 707 种，本次有 654 种，其中新增 325 种、移出 378 种。重命名、移动代码和同一消息出现在不同目标都可能改变身份；程序行为变化需要结合源码判读。[诊断身份与预算实现](../../test/f2018/warning_inventory.py)

对两个严格 profile 的 11,000 份逐对象编译记录核对了命令、目标和候选源码摘要，并从原始诊断重新计算身份、次数及各配置的分类。重算与 16 份 `warnings.json` 和候选快照一致。7,028 次告警中，2,564 次属于正确性审查，跨配置去重后为 249 个身份，分布于 78 个文件。

| 正确性诊断 | 历史身份 | 候选身份 | 新见身份 | 移出身份 |
| --- | ---: | ---: | ---: | ---: |
| `-Wmaybe-uninitialized` | 86 | 79 | 62 | 69 |
| `-Wuninitialized` | 0 | 3 | 3 | 0 |
| `-Wdo-subscript` | 28 | 21 | 20 | 27 |
| `-Wconversion` | 81 | 79 | 8 | 10 |
| `-Wcharacter-truncation` | 24 | 26 | 13 | 11 |
| `-Wsurprising` | 46 | 41 | 33 | 38 |
| **合计** | **265** | **249** | **139** | **155** |

逐项表保留每个身份、位置、编译器消息、配置数、出现次数、与历史的匹配情况和处理依据。103 项在当前调用路径上可解释，例如双正交循环单独处理首组后才读前一组，LAPACK 单字符选项取得预期首字母。117 项依赖输入或调用约束，28 项需要边界验证，1 项已在固定源码上复现。后两类中还包括三个跃迁入口的 `mixing_file` 临时量诊断，以及 RMCDHF 阻尼后向量范数为零时的主分量选择。后续工作树已在本机完成全部 28 项边界审查，涵盖三个跃迁入口、RMCDHF 的 6 个主分量诊断及其余 19 项。后续 Linux 候选 `2224205d` 的实测结果见本页末节。静态大数组的判断限于本次按进程调用的属性程序。[19 项边界复核](../archive/plan-0004-f2018-follow-up-validation.md#p1--剩余-19-项严格告警边界) · [CI 零范数复核](../archive/plan-0004-f2018-follow-up-validation.md#p1--rmcdhf-的-ci-零范数与主分量) · [跃迁混合流复核](../archive/plan-0004-f2018-follow-up-validation.md#p1--跃迁混合流的未初始化告警) · [逐项审查表](../reference/f2018/ec4e727f-correctness-review.tsv)

## 已复现的 isodata 失败路径

`read_isotope_data` 只在文件不存在的分支设置 `path_length`。当文件存在、底层 OPEN 返回失败时，该例程用 `isotope_file_path(1:path_length)` 输出诊断。异常输入共用的 `open_calculation_file` 返回了失败状态，调用端可以实际到达这条语句。[候选源码诊断位置](https://github.com/YenochQin/relatom/blob/ec4e727fe79a91affb03bc6da5dd54fc6765f0f9/src/lib/core/isotope_data_input.f90#L35) · [打开文件及返回状态](https://github.com/YenochQin/relatom/blob/ec4e727fe79a91affb03bc6da5dd54fc6765f0f9/src/lib/core/file_open.f90)

用候选提交中的原例程、依赖模块和自带 Ni 的 `data/isodata` 在本机 GNU Fortran 16.2.0 上做隔离对照。正常运行在两种整数初值下均读到核电荷 28。将测试进程的文件描述符上限设为 64，再打开临时文件直至耗尽，保持 `isodata` 存在。在 `-fcheck=all` 下，仅改变用于暴露未赋值整数的编译选项，即得到两种结果。

| 整数哨兵 | 输出及退出 |
| --- | --- |
| `-finit-integer=1` | 错误路径仅打印文件名首字母 `i`，退出码 0 |
| `-finit-integer=4096` | 第 35 行报告子串上界 4096 超过路径长度 7，退出码 2 |

该结果证实一处失败路径读取未定义长度。目标机 2,262 项测试均通过；上述故障注入属于回传复核时在本机追加的独立用例。后续工作树已在 Check 和 Release 下验证该故障报告完整路径并以状态 1 退出，合法输入与旧版逐字节一致。[isodata 修复验收](../archive/plan-0004-f2018-follow-up-validation.md#p1--isodata-打开失败路径)

## 回传证据与签收条件

回传件位于工作区 `temp/plan-0004/matrix-results.tar.gz`，SHA-256 为 `57e7ae336643ca758ca3f7a5aad5565ce7d05205cafa7cd49881510e267d1620`。外部摘要及包内清单列出的 11,485 份文件均已核对。24 份验收摘要中的提交、无改动摘要以及 1,298 份源码树文件摘要均与固定候选匹配。检查原始判定可读 `matrix/matrix-validate.json`；Release 的 JUnit 在各配置的 `audit/acceptance/ctest.xml`，Check/Audit 的 JUnit 在 `audit/supplemental/ctest.xml`。

首轮使用的历史告警基线 SHA-256 为 `6a3ea460244592a0f20517b2892c32aaecb9b5423bd1cc1d278e9e13390b5d41`。首轮目标机采集的 `evidence/candidate-warnings-UNREVIEWED.json` 摘要为 `f3851148ae5a100e95869d49ed3ced07346f5b3cb16230cdc1af547243ca80c1`。下文以此观测值比较同机两轮的增减。

## db419139 Linux 复验

2026-11-30，Suite `db419139c604231a1afd1cd96f446e3d1cf76420` 在同一 Linux x86_64 环境完成 24 组构建，GNU Fortran 与 MPI Fortran 包装器均为 16.2.1。逐组核对 CMake 功能开关、编译命令、CTest 注册名、日志与 JUnit。每组比首轮增加一项 `f2018_isodata_input`，覆盖合法 Ni 输入、文件描述符耗尽和文件缺失。两条失败路径均要求打印完整路径并以非零状态退出。共通过 2,286/2,286 项次，失败、跳过和禁用均为零。[回归用例](../../test/f2018/check_nucleus_data_input.py)

每行包含 Check、Audit、Release 三个独立配置，CSFG 均关闭。告警栏为编译器告警总次数及其中归为 `correctness-review` 的次数。最后一列按 Check、Audit 顺序列出生产读取例程的 `path_length` 告警次数。上轮每行的这两项均为 1。

| 串行应用 | MPI | jj2lsj OpenMP | Check CTest | Audit CTest | Release CTest | Check 告警（全部 / 正确性） | Audit 告警（全部 / 正确性） | `path_length`（Check / Audit） |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 开 | 开 | 开 | 143/143 | 143/143 | 143/143 | 558 / 171 | 653 / 248 | 0 / 0 |
| 开 | 开 | 关 | 143/143 | 143/143 | 143/143 | 559 / 171 | 654 / 248 | 0 / 0 |
| 开 | 关 | 开 | 85/85 | 85/85 | 85/85 | 399 / 137 | 465 / 189 | 0 / 0 |
| 开 | 关 | 关 | 85/85 | 85/85 | 85/85 | 400 / 137 | 466 / 189 | 0 / 0 |
| 关 | 开 | 开 | 100/100 | 100/100 | 100/100 | 410 / 130 | 477 / 181 | 0 / 0 |
| 关 | 开 | 关 | 100/100 | 100/100 | 100/100 | 411 / 130 | 478 / 181 | 0 / 0 |
| 关 | 关 | 开 | 53/53 | 53/53 | 53/53 | 251 / 96 | 289 / 122 | 0 / 0 |
| 关 | 关 | 关 | 53/53 | 53/53 | 53/53 | 252 / 96 | 290 / 122 | 0 / 0 |
| **合计** | | | **762/762** | **762/762** | **762/762** | **3,240 / 1,068** | **3,772 / 1,480** | **0 / 0** |

从 11,016 份严格编译原始记录重算告警身份、分类与次数，与各组 `warnings.json` 及候选快照完全一致。每组都找到了 `core` 对 `src/lib/core/isotope_data_input.f90` 的编译命令和对应记录，源码摘要与固定提交匹配，原始诊断列表为空。对照首轮同一组的原始记录，唯一减少的是 `-Wmaybe-uninitialized` 的 `'path_length' may be used uninitialized`（身份 `b0ce31057e81d2a22dad`），16 组各减少一次。其余诊断逐组身份和次数一致。

严格告警共 7,012 次，其中正确性告警 2,548 次，跨配置去重后为 248 个正确性身份。沿用首轮逐项审查，103 项已有调用路径解释，117 项依赖输入或调用约束，28 项需验证边界。8 组 Release 通过原矩阵验证。16 组 Check/Audit 在 CTest 前均重现 `Warning source coverage changed`，随后在各自构建目录补跑完整清单并通过。原矩阵仍记录 `full_matrix_acceptance=false`，严格签收待其余条目审查及审核后的预算复验。[首轮逐项审查表](../reference/f2018/ec4e727f-correctness-review.tsv)

回传包 `temp/plan-0004/matrix-results-db419139.tar.gz` 的 SHA-256 为 `db39c62595d2aba12d367030e4c58b0b15260c462b25cfecd90b293a6bce1ef4`。已验证包内清单的 11,517 份文件及 24 组验收摘要中的 1,300 份候选源码树文件摘要。每组 `audit/isodata-review.json` 给出两轮差异及本组原始记录的位置和摘要。Release 的 JUnit 在 `audit/acceptance/ctest.xml`，Check/Audit 的补跑结果在 `audit/supplemental/ctest.xml`。本轮告警快照 SHA-256 为 `3806e430143759ec7b726d1d65db243584db7f388762cff80b2bf04ef3a26a33`。

## 2224205d Linux 复采

2026-11-30，在同一台 Linux x86_64 测试机上，GNU Fortran 及 MPI Fortran 包装器均为 16.2.1。24 份验收摘要均对应 `2224205dc07bcb79b88eb1566b99dd6dd515c7b4`，Git 树为 `04ce99d25dc606e6b1cd770c09085d989710fba0`。核对每组的源码摘要、CMake 功能开关、编译命令、已注册测试名、CTest 日志与 JUnit 后，确认 **2,364/2,364 项次通过**，失败、跳过及禁用均为零。与 `db419139` 相比，多出 78 项次。所有配置均增加严格告警边界和串行 CI 零范数回归，启用相应目标时再增加 MPI CI 零范数、多电子串行或 MPI 跃迁回归。[测试清单](../../test/f2018/required.json)

每行对应相同开关下的三个独立配置，CSFG 均关闭。告警栏为该配置的“总次数 / 正确性次数”。最后两列为 28 个边界身份在各组的“上轮次数 → 本轮次数”。更早已修复的 `path_length` 在两轮的 16 个严格配置中均为零。

| 串行应用 | MPI | jj2lsj OpenMP | Check CTest | Audit CTest | Release CTest | Check 告警 | Audit 告警 | Check 边界项 | Audit 边界项 |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 开 | 开 | 开 | 148/148 | 148/148 | 148/148 | 545 / 161 | 622 / 220 | 10 → 0 | 28 → 0 |
| 开 | 开 | 关 | 148/148 | 148/148 | 148/148 | 546 / 161 | 623 / 220 | 10 → 0 | 28 → 0 |
| 开 | 关 | 开 | 88/88 | 88/88 | 88/88 | 386 / 127 | 439 / 166 | 10 → 0 | 23 → 0 |
| 开 | 关 | 关 | 88/88 | 88/88 | 88/88 | 387 / 127 | 440 / 166 | 10 → 0 | 23 → 0 |
| 关 | 开 | 开 | 103/103 | 103/103 | 103/103 | 397 / 120 | 452 / 159 | 10 → 0 | 22 → 0 |
| 关 | 开 | 关 | 103/103 | 103/103 | 103/103 | 398 / 120 | 453 / 159 | 10 → 0 | 22 → 0 |
| 关 | 关 | 开 | 55/55 | 55/55 | 55/55 | 238 / 86 | 269 / 105 | 10 → 0 | 17 → 0 |
| 关 | 关 | 关 | 55/55 | 55/55 | 55/55 | 239 / 86 | 270 / 105 | 10 → 0 | 17 → 0 |
| **合计** | | | **788/788** | **788/788** | **788/788** | **3,136 / 988** | **3,568 / 1,300** | **80 → 0** | **180 → 0** |

对 11,040 份严格编译记录，按编译命令、目标与候选源码摘要配对，从原始诊断重算各组清单以及候选汇总。3 个跃迁 `mixing_file`、6 个 RMCDHF 主分量 `ia` 和其余 19 个边界身份合计由 260 次降至 0 次。对每组启用的目标均核对了实际编译记录，识别时也检查了行号移动、重复消息及编译器临时量编号变化。同机两轮相比，每个严格配置的源码清单都新增 `ci_root_phase.f90` 和 `strict_warning_boundaries.f90`。[相位与归一化例程](../../src/apps/mcdhf/common/ci_root_phase.f90) · [边界回归](../../test/f2018/strict_warning_boundaries.f90)

全部告警由 7,012 降至 6,704 次，正确性告警由 2,548 降至 2,288 次。另减少的 48 次一般告警来自文本解析器的两个未使用导入和径向变分求解器的一处实数比较。按目标、源文件、告警选项和消息逐组比较，未发现新增类别或次数上升。剩余 220 个正确性身份可分别配对到上轮的 103 项“当前路径可解释”和 117 项“依赖输入或调用约束”，每项在每个配置中的次数相同。[逐项审查表](../reference/f2018/ec4e727f-correctness-review.tsv)

剩余正确性诊断中有 20 个身份因报告位置变化而更换。19 项仍指向原语句。另 1 项是 MPI CI 测试目标的 `column_ends.dim[0].ubound`（原 `20b013d8feb4918effb1`，现 `3cf748282e68c08b68d4`）。原位置是稀疏读取的数组切片，现位置是初始化 `column_ends(0)`。固定候选的列数经过索引验证，分配范围包含第 0 项，紧邻赋值前的分配失败分支终止计算。该项保留原调用路径解释。[收缩工作区](../../src/apps/mcdhf/mpi/mcp_density_contractions.f90) · [输入失败处理](../../src/lib/relatom_base/input_error_handling.f90)

8 组 Release 通过原矩阵。16 组 Check/Audit 均在运行 CTest 前记录 `Warning source coverage changed`。用候选自带的同一历史预算独立比较，逐组复现该判定。随后在原构建树补跑的完整 CTest 全部通过。此次原矩阵记录 `full_matrix_acceptance=false`。[矩阵与告警预算流程](../../test/f2018/README.md)

回传件 `temp/plan-0004/matrix-results-2224205d.tar.gz` 的 SHA-256 为 `395cabed7e8b5df88db72d9220247b69ba32906a8a5fb66da06905f470754316`。外部校验和、包内清单的 11,542 份文件及 24 份摘要中的 1,309 个源码树文件均已核对。每个严格配置的 `audit/strict-review.json` 保存诊断配对，`audit/warning-records/` 保存逐对象原始记录。候选告警快照的 SHA-256 为 `adfc21d70e5036f52555313fd5c423b3a8cf87b655085a14dcc5399971c44a89`。独立重算的逐组摘要和 20 个身份的映射在工作区 `temp/tests/p4-recapture/verified-return.json`。

## 2224205d 严格告警预算定向复验

2026-11-30，同一 Linux x86_64 测试机在候选 `2224205d` 的原构建目录重新检查 8 个 Check 和 8 个 Audit 配置。使用上轮逐项审查后固定的预算 `reviewed-baseline.json`，SHA-256 为 `adfc21d70e5036f52555313fd5c423b3a8cf87b655085a14dcc5399971c44a89`。目标机校验了源码版本、编译器、编译命令和原始告警记录，并逐对象核对源码及目标文件摘要。复核时将回传的 16 份诊断清单分别与上轮同配置的 `audit/warnings.json` 对齐，再用候选提交的 `compare` 重算。每组的源码覆盖、各目标编译数、告警身份与次数均与预算一致。[告警比较实现](../../test/f2018/warning_inventory.py)

| 配置 | 预算检查通过 | 编译记录 | 告警次数 | 其中正确性告警次数 |
| --- | ---: | ---: | ---: | ---: |
| Check | 8/8 | 5,520 | 3,136 | 988 |
| Audit | 8/8 | 5,520 | 3,568 | 1,300 |
| **合计** | **16/16** | **11,040** | **6,704** | **2,288** |

回传件 `temp/plan-0004/gate-only-results-2224205d.tar.gz` 的 SHA-256 为 `0c3b5ed4b122f82af97de0d5b99875d4580cd51252f01b93c706bad0fc970fc7`。外部校验文件与包内 17 份 JSON 的摘要全部匹配。`report.json` 记录 `all_strict_gates_passed=true`、`ctest_executed=0`。24 组的 2,364 项次 CTest 和 8 组 Release 的矩阵判定来自上轮。该轮使用历史预算，记录 `full_matrix_acceptance=false`。[上轮逐组结果](#2224205d-linux-复采)

## b4ca4e49 整合版 Linux 定向验收

2026-11-30，将默认告警预算与 MPI MCP 批量读取整合后的 Linux 复验固定到 `b4ca4e49d5c3c9bfe6730d129001a17cb36300f0`。该提交与 `f9bf389f` 之间只有文档变更。原 24 配置离线包在工作区 `temp/plan-0004/plan-0004-integration-b4ca4e49.tar.gz`，SHA-256 为 `2bfd0675b097f7cb3c416f49b12bc2bbc0743fb2d9729bc91a5cb15e73e13414`。本机已验证包内清单、固定 Git 树的离线还原、三份 MPI MCP 源码的摘要及失败回传路径。另用上轮回传件核对 24 组预期测试名和 16 组默认预算的历史回放。离线包对应固定提交，本轮新增的高多极与多文件能级用例另有本机记录。[整合源码范围](../archive/plan-0004-f2018-follow-up-validation.md#p1--默认告警预算与-mpi-自旋角系数批量读取复验)

本轮使用增量包 `temp/plan-0004/plan-0004-mcp-audit-b4ca4e49.tar.gz`，SHA-256 为 `8f9cdaa645bf3124f66e43e9b8e5092687f093cab9ad6d0daf60764ee7b592d4`。目标机沿用 GNU Fortran 16.2.1、Open MPI 和 LP64 OpenBLAS。矩阵执行器只构建 `audit-s1-m1-c0-o0`，核对该配置的完整告警预算；CTest 只运行 `rmcdhf_mcp_paths` 和 `state_workflow_mpi`。包内 `test-scope.md` 逐项列明 148 个测试的保留或省略依据，上轮 Linux 次数已与 24 份 JUnit 核对。目标机回传报告记录 `targeted_checks_passed`，两项 JUnit 均已执行并通过。本轮范围为单配置定向验收，报告记录 `full_matrix_acceptance=false`。[本轮选择依据](../archive/plan-0004-f2018-follow-up-validation.md#验收记录与复验条件) · [矩阵执行器](../../test/f2018/matrix.py)

本机从包内同一固定源码建立干净的 macOS arm64 Audit 构建，GNU Fortran 16.2.0 的 884 份编译记录符合默认预算，两个选定用例均通过。另验证了离线还原、压缩包及失败回传的校验清单，并用缺项、跳过、未执行和多出用例的 JUnit 检查签收条件。工作区 `temp/tests/p4-slim/qa/macos.json` 和 `package.log` 保存本机结果。

Linux 回传件 `mcp-audit-results-b4ca4e49.tar.gz` 的 SHA-256 为 `938cc9a520b3847c87882945b68aec99e19ca104d4b724356f3ce7616643ad29`。已验证包内 909 份文件的摘要，并用固定提交核对了编译命令、774 个源文件及 884 份逐对象编译记录。从原始诊断重算的 623 次告警中，403 次为一般告警，220 次属正确性审查类。仓库默认预算通过。JUnit 记录 `rmcdhf_mcp_paths` 和 `state_workflow_mpi` 均已运行且通过。工作区 `temp/tests/p4-prebuilt/qa/linux-return.json` 保存复核摘要。

以后在其他测试机复测时，可使用 `plan-0004-mcp-audit-prebuilt-b4ca4e49.tar.gz`，SHA-256 为 `c37e3782ae46fbbb8c64debf0232c4f1e69a1d2e192b51a87aac51a5187dc0b8`。运行时设置 `SUITE_REPO` 指向测试机的 Suite 仓库，脚本校验读取库的源码和构建清单，找到已有的 `libcsf_descriptor.a` 后按 SHA-256 复用。构建目录在仓库之外，或仓库中有内容不同的多个库时，可通过 `SUITE_RUST_ARCHIVE` 指定文件。`2224205d` 与 `b4ca4e49` 的整个 `src/lib/csf_descriptor` Git 子树一致。在 macOS arm64 上用已有静态库链接，GNU Fortran 16.2.0 的 884 份编译记录通过预算，两项 MPI 测试均通过，全程未调用 Cargo。Linux 签收使用上一段的原增量包；复用版的本机结果保存在工作区 `temp/tests/p4-prebuilt/qa/macos.json`。

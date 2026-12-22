# 证据 0110 · Zn 奇 AS2 Davidson 对照作业 141 启动失败

2026-12-22 · [Plan 0019](../plans/plan-0019-wavefunction-quality-and-orbital-damping.md#p3a-validation) · [作业 140 参考轨迹](evidence-0109-zn-as2-long-drift.md)

**有效分支 0/13。** 工作区 `temp/tests/p3a-job141/` 保存原件、副本校验文件、解包目录和 verify.log。
`znci-141-iyn22nax-return.tar.gz` 的 SHA-256 为 `57f56ced3a0056e0337a26ad6a69b8011077e21637ebc61765988c07bfdac8fb`。
内外校验通过，发包清单相符。未见单独调度日志。GNU Fortran 16.2.1，48 进程各 1 线程。
base 的 scf.in、核参数、初始 WFN、CSF 描述符、头和分片清单与 140 逐字节相同。
1.302 s 后进程 0 触发 MPI_ABORT，返回码 1，MIX 只有 256 字节 GRMIXTMP 临时头，未保存第 0 轮。
基线失败触发停止，后续 12 条分支未启动。不能比较轨迹、归因反弹或评估精度与成本。

## 故障与处理

临时包 run.py 将 pulse.in 写在分支目录。mpi_work_paths 的 prepare_mpi_work_directories 把进程切换至 MPI_TMP 下各编号目录，临时 solve_hamiltonian_blocks_mpi 仍按相对路径打开 pulse.in，打开失败直接调用 abort_input_mpi，原日志未输出 I/O 状态。
独立提取相同 Fortran 读取段，在分支目录通过，切到编号目录后复现失败。原件保留，正式代码未改。

修订包 `temp/tests/p3a-zn-ci-r2.0qVGTgo9/P3a-Zn-CI-R2.tar.gz` 以 RELATOM_CI_SCHEDULE 传入绝对路径，记录参数和读取失败原因，13 个分支及 4900 轮设计不变。
test_paths.py、paths.log、build.log 记录独立读入测试、错误路径测试、模拟日志检查和解包编译。未运行原子求解器，需服务器实测。

## 后续比较基准

仅取自 140。含初始求解的 0–1000 轮 B2/B3 分别 1951/1454 次 Davidson 迭代、5955/3456 次矩阵向量乘积，0–100 轮为 1455/756 次乘积。第 33–1000 轮各块合计 7746 次乘积。第 38 轮 B3 比相邻轮多两次乘积。32–999 轮每一轮 B2 和 B3 的块内最大交付残差均大于 1e−10 Eh，交付残差与内层候选残差须分列。记录见 cost140.log 和 residual140.log。

重跑优先核验 base 的 1001 个保存态及各分支干预前缀。比较单轮收紧、放宽、跨块干预的实际 CI 差及下一步 6s 响应。区分峰值转移、漂移降低与几何预测改善。按等长区间比较各块乘积数和同包耗时，不由失败启动时间估算成本。

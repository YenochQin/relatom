# Plan 0040-5 · biorthtransform 双正交变换

沿用 [Plan 0040-1 的源码分离原则](plan-0040-1-spin-angular-diagnostic-separation.md)，以包含[证据 0157](../reviews/evidence-0157-spin-angular-native-sources.md)和现有输入实现的工作树为起点。

**现行输入**　计算参数从启动目录的 [relatom.toml](../../manual/config.md) 读取，`-c FILE` 显式选择其他文件。当前程序读取 `[biorthtransform]`。`conf` 选择初态，`final_state` 选择末态，`source` 在 MCDHF 与 CI 间选择。可成对指定 `initial_two_j` 和 `final_two_j`。`batch_size` 默认 4096，`budget` 默认 `legacy`。

[独立诊断程序](../../src/diagnostics/README.md)为 `biorthtransform_diag` 和 `biorthtransform_mpi_diag`，与正式程序读取相同的计算表。

## 正式流程

保留初、末态基组配对、占据转移、非奇异性检查、变换次序、角缓存的命中与发布，以及实际内存预留和回退。

[biorthtransform_main.f90](../../src/apps/biorthtransform/serial/biorthtransform_main.f90) · [biorthtransform_mpi_main.f90](../../src/apps/biorthtransform/mpi/biorthtransform_mpi_main.f90) · [biorthogonal_transfers.f90](../../src/apps/biorthtransform/common/biorthogonal_transfers.f90) · [sort_biorthogonal_mcp.f90](../../src/apps/biorthtransform/common/sort_biorthogonal_mcp.f90)

## 源码分离

拆出 RELATOM_BIORTH_PROFILE 计时、追踪和回放检查。分别处理缓存探测、配对、暂存、排序和系数变换，去掉正式循环中的报告参数和统计。dump_angular_data 继续控制后续计算所需的缓存。

## 落地实现

[共用轨道变换](../../src/apps/biorthtransform/common/transform_orbital_sets.f90)使用实际工作区长度。[闭壳层缩放](../../src/apps/biorthtransform/common/transfer_powers.f90)从组的 κ 得到满占据数 `2*abs(κ)`，消除全非活动组访问下一轨道的风险。向量更新不再重叠传递读写实参。[诊断实现](../../src/diagnostics/apps/biorthtransform/)单独记录重叠矩阵和转移步骤。

## 验收

验证双基组、不同轨道顺序、空分片、冷启动与缓存命中。比较变换后波函数、混合向量和跨轨道重叠，检验下游跃迁输入。

[专项测试](../../test/test_biorthogonal_states.py) · [验收记录](../reviews/evidence-0158-application-separation.md)

全非活动组有独立边界用例。强线、弱线与相位翻转三组夹具在串行和双进程布局下均对比初末态的两份变换轨道和两份混合文件。四个文件均与基准逐字节一致。

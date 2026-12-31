# jj2lsj_omp

为 MCDHF 或 RCI 波函数生成 LSJ 组成和能级标签。运行目录需要 `nucleus.nml`、描述符文件对
和所选的 `name.mix` 或 `name.cimix`。例如使用四个 OpenMP 线程：

```fish
OMP_NUM_THREADS=4 "$RELATOM_BIN_DIR/jj2lsj_omp"
```

在[单层配置](config.md)中用 `conf` 和 `[jj2lsj]` 的 `source` 选择输入。默认转换全部已存能级并生成唯一标签。若 `all_levels = false`，用 `levels_by_block` 指定各块中已存 ASF 的位置。

MCDHF 输出 `name.mcdhf.lsj.labels`，CI 输出 `name.ci.lsj.labels`。
把对应文件留在混合文件附近供 [`energy-levels`](energy-levels.md) 使用。
若需单线程对照，可设置 `OMP_NUM_THREADS=1`。
核对 `[configurations]` 中的混合来源、标记选择和适用的自定义选项。
`[LS coupling conversion]` 开头显示一次后端配置。并行批量大小可以随块变化，处理行数按实际截断位置报告。
权重告警写到标准错误。读取变换缓存时，路径出现在输入摘要中，只有新写出的缓存才进入 `[Output]`。

[可选输出及缓存](../src/apps/jj2lsj/README.md#可选输出) ·
[OpenMP 与控制选项](../docs/implemented/design-0028-jj2lsj-openmp.md#构建与运行)

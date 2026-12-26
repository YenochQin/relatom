# jj2lsj_omp

为 MCDHF 或 RCI 波函数生成 LSJ 组成和能级标签。运行目录需要 `nucleus.nml`、描述符文件对
和所选的 `name.mix` 或 `name.cimix`。例如使用四个 OpenMP 线程：

```fish
OMP_NUM_THREADS=4 "$RELATOM_BIN_DIR/jj2lsj_omp"
```

1. 输入状态名，选择混合系数来源。MCDHF 回答 `n`，RCI 回答 `y`。
2. 回答是否生成唯一标签。常规能级表使用的标签文件由程序自动写出。
3. 选择默认设置时转换输入混合文件中的全部能级。自定义设置可选择能级、转换阈值、
   输出 LS 展开、写出或回读变换缓存。变换缓存模式使用串行转换路径。

MCDHF 输出 `name.mcdhf.lsj.labels`，CI 输出 `name.ci.lsj.labels`。
把对应文件留在混合文件附近供 [`energy-levels`](energy-levels.md) 使用。
若需单线程对照，可设置 `OMP_NUM_THREADS=1`。
在问答结束后，核对 `[Input]` 中每块的能级数、截断阈值、d 壳层标记和输出选择。
`[LS coupling conversion]` 开头显示一次后端配置。并行批量大小可以随块变化，处理行数按实际截断位置报告。
权重告警写到标准错误。读取变换缓存时，路径出现在输入摘要中，只有新写出的缓存才进入 `[Output]`。

[可选输出及缓存](../src/apps/jj2lsj/README.md#可选输出) ·
[OpenMP 与控制选项](../docs/implemented/design-0028-jj2lsj-openmp.md#构建与运行)

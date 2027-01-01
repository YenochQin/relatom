# gj / gj_mpi

在计算目录准备 `nucleus.nml`、描述符文件对、`name.wfn` 和 `name.mix` 或 `name.cimix`。

在[单层配置](config.md)中设置 `conf` 与混合来源。`source = "mcdhf"` 选择 `name.mix`，`source = "ci"` 选择 `name.cimix`。

```toml
conf = "name"
mpi_tmp = "mpi_tmp"
[gj]
source = "mcdhf"
```

串行和 MPI 读取相同的表。任选一种方式运行。

```fish
"$RELATOM_BIN_DIR/gj"
mpiexec -n 2 "$RELATOM_BIN_DIR/gj_mpi" -c relatom.toml
```

从 `[configurations]` 核对混合来源和适用的自定义参数，`[Landé g factors]` 报告 CSF 进度。
`[Output]` 列出 `name.gj`（MCDHF）或 `name.cigj`（CI）。需要额外调试输出时使用[独立诊断程序](build.md#诊断程序)。
主报告列出普通磁矩项、反常磁矩修正与总 Landé 因子。

## 运行仓库样例

设置好 [`RELATOM_BIN_DIR`](build.md#配置编译与设置路径) 后，从 RelAtom 仓库根目录执行。
仓库提供的 `test.mix` 已与样例描述符配套。使用 MCDHF 混合系数。

```fish
set suite_root (pwd)
mkdir -p ../temp/tests
set gj_work (mktemp -d ../temp/tests/gj-example.XXXXXXXX)
cp data/nucleus.nml data/test_desc.parquet data/test_header.toml data/test.mix data/test.wfn "$gj_work/"
cd "$gj_work"
printf '%s\n' 'conf = "test"' '[gj]' 'source = "mcdhf"' > relatom.toml
"$RELATOM_BIN_DIR/gj"
diff -u "$suite_root/data/test.gj" test.gj
cd "$suite_root"
```

[样例参考输出](../data/test.gj) · [Landé 因子数值验证](../docs/reviews/evidence-0029-lande-g-factors.md)

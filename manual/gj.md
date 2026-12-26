# gj / gj_mpi

在计算目录准备 `nucleus.nml`、描述符文件对、`name.wfn` 和 `name.mix` 或 `name.cimix`。

```fish
"$RELATOM_BIN_DIR/gj"
```

串行版先询问默认设置，再读取状态名和是否使用 CI 混合系数。
MPI 版交互时只接受默认设置，也接受命令行指定的状态名和显式来源。

```fish
mpiexec -n 2 "$RELATOM_BIN_DIR/gj_mpi" name --nonci
mpiexec -n 2 "$RELATOM_BIN_DIR/gj_mpi" name --ci
```

从 `[Input]` 核对混合文件和网格，`[Landé g factors]` 报告 CSF 进度。
`[Output]` 列出 `name.gj`（MCDHF）或 `name.cigj`（CI）及实际创建的调试文件。
主报告列出普通磁矩项、反常磁矩修正与总 Landé 因子。

## 运行仓库样例

设置好 [`RELATOM_BIN_DIR`](build.md#配置编译与设置路径) 后，从 RelAtom 仓库根目录执行。
仓库提供的 `test.mix` 已与样例描述符配套。问答依次是采用默认设置、选择状态 `test`、
读取 MCDHF 混合系数。

```fish
set suite_root (pwd)
mkdir -p ../temp/tests
set gj_work (mktemp -d ../temp/tests/gj-example.XXXXXXXX)
cp data/nucleus.nml data/test_desc.parquet data/test_header.toml data/test.mix data/test.wfn "$gj_work/"
cd "$gj_work"
printf '%s\n' y test n | "$RELATOM_BIN_DIR/gj"
diff -u "$suite_root/data/test.gj" test.gj
cd "$suite_root"
```

[样例参考输出](../data/test.gj) · [Landé 因子数值验证](../docs/reviews/evidence-0029-lande-g-factors.md)

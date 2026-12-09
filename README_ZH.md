# RelAtom

中文 | [English](README.md)

RelAtom 是基于 GRASP 的 Fortran 相对论原子结构与性质计算程序套件。
它通过多组态 Dirac–Hartree–Fock（MCDHF）方法优化径向轨道，并通过相对论组态相互作用（RCI）计算原子态和能级。

套件包含核参数输入、初猜轨道、自旋角系数、能级整理、jj–LSJ 标签和双正交变换工具。
性质程序可计算辐射跃迁、超精细常数、Landé 因子、同位素位移、径向电子密度和自然轨道。
套件提供串行和 MPI 程序，以及支持 OpenMP 的 jj–LSJ 转换程序。
读取组态态函数（CSF）基组的程序采用 V3 Parquet 描述符及配套 TOML 头文件。

## 下载与构建

版本发布后，在 [GitHub Releases](https://github.com/YenochQin/relatom/releases)
的 **Assets** 栏下载 **Source code (tar.gz)** 并解压。

首次发布前，或需要 `main` 分支的当前源码时，可以浅克隆。

```fish
git clone --depth 1 --branch main https://github.com/YenochQin/relatom.git
cd relatom
```

在解压或克隆后的源码目录中，按[构建与安装指南](manual/build.md)操作。

| 目录 | 内容 |
| --- | --- |
| [`manual/`](manual/README.md) | 构建安装、计算流程和各程序的使用手册。 |
| [`src/apps/`](src/apps/) | 应用程序源码和实现说明。 |
| [`src/lib/`](src/lib/) | 公共数值计算、文件读写和并行运行库。 |
| [`docs/`](docs/README.md) | 技术设计、验证证据和开发记录。 |
| [`data/`](data/) 与 [`test/`](test/) | 样例输入、参考输出和测试。 |
| [`scripts/`](scripts/README.md) | 径向网格配置和开发工具。 |

本仓库采用 [MIT 许可证](LICENSE)，上游为
[Froese Fischer、Gaigalas、Jönsson 和 Bieroń 的 GRASP2018](https://doi.org/10.1016/j.cpc.2018.10.032)。

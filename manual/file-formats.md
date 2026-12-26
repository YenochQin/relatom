# 二进制文件格式

本页记录径向波函数和 ASF 混合系数的字节布局，并提供 NumPy 读取示例。计算所需的状态文件及其来源见[计算流程](workflow.md)。
角系数缓存和 RCI 重启流的签名、字段与复用条件见[文件格式规范](../docs/implemented/design-0034-cache-restart-mcp-names.md)。

## 径向波函数流

初猜、优化、双正交和自然轨道均使用 `RAD--WFN` 二进制流。
整数是小端有符号 32 位值，浮点数是小端 IEEE binary64。字节偏移从 0 开始。
读取器校验 `RAD--WFN` 签名。若已有的是 Fortran 顺序记录 `G92RWF`，请重新生成 RelAtom 流文件。

| 字节偏移 | 数据 |
| --- | --- |
| 0 | 8 个 ASCII 字节 `RAD--WFN` |
| 8 | 整数 `K`（轨道数）与 `L`（各轨道有效点数的最大值） |
| 16 | `K` 条连续的 32 字节轨道记录，依次为 `n`、`kappa`、`point_count`、保留的零整数、`energy`、`origin_parameter` |
| `16 + 32*K` | `float64` 矩阵，C/NumPy 形状为 `(2*K+1, L)`，Fortran 形状为 `(L, 2*K+1)` |

NumPy 矩阵的第 0 行是共享径向坐标，单位 bohr。随后按轨道记录次序保存每条轨道的
`P` 和 `Q`。每条轨道的前 `point_count` 个样点有效，剩余样点补零。
轨道能量参数使用 RelAtom 的结合能符号约定，单位 Hartree。

```python
import struct

import numpy as np

filename = "state.wfn"
with open(filename, "rb") as stream:
    magic, count, longest = struct.unpack("<8sii", stream.read(16))
    if magic != b"RAD--WFN":
        raise ValueError("Unknown wavefunction format")

orbitals = np.memmap(
    filename, mode="r", offset=16, shape=(count,),
    dtype=[
        ("n", "<i4"), ("kappa", "<i4"), ("point_count", "<i4"),
        ("reserved", "<i4"), ("energy", "<f8"), ("origin_parameter", "<f8"),
    ],
)
radial = np.memmap(
    filename, mode="r", dtype="<f8", offset=16 + 32 * count,
    shape=(2 * count + 1, longest),
)
index = 0
points = int(orbitals[index]["point_count"])
r = radial[0, :points]
p = radial[2 * index + 1, :points]
q = radial[2 * index + 2, :points]
```

## ASF 混合系数流

MCDHF 的 `.mix` 与 RCI 的 `.cimix` 共用 `CSF--MIX` 格式。
整数是小端有符号 64 位值，浮点数是小端 IEEE binary64。字节偏移与表的行索引从 0 开始。
描述符 SHA-256 为 64 个小写 ASCII 十六进制字符。

| 区域 | 编码 |
| --- | --- |
| 文件头 | 8 个 ASCII 字节 `CSF--MIX`、5 个整数（电子数、轨道数、块数、CSF 总数、ASF 根总数），随后为描述符 SHA-256 |
| 块目录 | 每个描述符块对应 48 字节，依次为物理 `2J`、宇称 `+1/-1`、CSF 数、根数、能级表首行索引、本块系数的字节偏移 |
| 能级表 | 每根 16 字节，记录从 1 开始的原块内根号和绝对能量，单位 Hartree |
| 系数 | 按描述符顺序存放有符号 binary64。同一根的各 CSF 系数连续存放，块内 NumPy/C 形状为 `(n_roots, n_csfs)`，Fortran 形状为 `(n_csfs, n_roots)` |

块目录从字节 112 开始，能级表从 `112 + 48*n_blocks` 开始。
给定某根在块内能级表的零基位置 `root_row`，其首个系数位于本块系数偏移加
`8*n_csfs*root_row`。能级表可单独读取。读取器校验 `CSF--MIX` 签名，
每轮完整写入暂存并核验长度后发布。只接受 `CSF--MIX`，不使用旧签名或半成品。若已有的是 Fortran 顺序记录 `G92MIX`，请重新生成 RelAtom 流文件。
双正交的 `*.biorth.mix` 和 `*.biorth.cimix` 使用相同格式，并保留来源基组的 SHA-256。
[有序态对交接](../docs/reviews/evidence-0033-output-file-formats.md#有序态对交接与跃迁报告)

```python
from struct import unpack

import numpy as np

filename = "state.cimix"
block_index = 0
with open(filename, "rb") as stream:
    magic, electrons, orbitals, blocks, csfs, levels, basis_sha = unpack(
        "<8s5q64s", stream.read(112)
    )
    if magic != b"CSF--MIX" or not 0 <= block_index < blocks:
        raise ValueError("Unknown mixing format or block index")
    stream.seek(112 + 48 * block_index)
    two_j, parity, n_csfs, n_roots, first_level, coefficients_offset = unpack(
        "<6q", stream.read(48)
    )

level_table = np.memmap(
    filename, mode="r", offset=112 + 48 * blocks + 16 * first_level,
    dtype=[("root", "<i8"), ("energy_hartree", "<f8")], shape=(n_roots,),
)
coefficients = np.memmap(
    filename, mode="r", offset=coefficients_offset,
    dtype="<f8", shape=(n_roots, n_csfs),
)
first_root = level_table[0]
first_root_coefficients = coefficients[0]
```

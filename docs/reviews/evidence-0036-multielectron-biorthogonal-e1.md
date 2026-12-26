# 类氦 Ni XXVII 的多电子双正交与 E1 跃迁

2026-11-29，Suite `ec4e727fe79a` 在 F2018 Check 和 Release 下分别用串行及 2-rank MPI 跑通了两套独立优化轨道的 E1 跃迁。四组均重建出原来的两个多电子态，Coulomb 与 Babushkin 约化矩阵元分别复现共同正交轨道的直接计算。验收范围为这一对固定模型态的轨道变换、系数补偿和跃迁计算。活性空间收敛与实验谱线精度另行验证。[生产入口回归](../../test/test_multielectron_transition.py)

## 两套轨道和独立对照

取仓库的镍-58 有限核数据，保留两个电子。偶态只含 `1s²`，选 `J=0⁺` 第 1 根并优化 `1s`。奇态含 `1s 2p₁/₂`、`2s 2p₁/₂` 两个 CSF，选 `J=1⁻` 第 1 根，优化 `1s` 和 `2p₁/₂`，固定 `2s`。两态在独立目录分别运行 `rwfnestimate`（Thomas–Fermi 初猜）、`rangular` 和串行 `rmcdhf`。网格均为 590 点，`H=0.05`，`RNT=2×10⁻⁶/28` Bohr。偶、奇态分别在第 5、3 轮收敛，能量为 −774.691616542794 和 −488.784604156654 Ha。四组对照逐文件核对并复用同一份 SCF 输出，常规 CTest 则从头生成两态。[核数据](https://github.com/YenochQin/relatom/blob/3812644b921c4645a90b922520ef75e98ad8a2cd/data/isodata) · [混合流读取器](../../test/mixing_stream.py) · [径向流读取器](../../test/rmcdhf/compare_rwfn.py)

令 `g` 为偶态的 1s，`a,b,p` 为奇态的 1s、2s、2p₁/₂，`v = c₁a + c₂b`。固定角耦合后，偶态和奇态的独立径向乘积分别为 `c₀ g⊗g` 和 `v⊗p`，相应交换项由反对称性确定。独立读取两分量 P、Q，以对数坐标的积分权重 `H(r+RNT)` 计算重叠，并比较变换前后双电子径向乘积的加权 L² 范数差。交叉重叠与矩形单位阵的逐元绝对误差、补偿后的态误差均要求低于 `1e−10`。

跃迁对照只读取原始 SCF 轨道和混合系数。先归一化 `g`，将 `v` 投影到 `g` 及其正交余量上，再归一化 `p` 并将各归一化因子并入两态的系数。这给出同一组正交轨道上的两个完整态。用 `rtransition_phase` 的同文件入口直接计算 E1，绕过双正交程序，并与不同文件入口逐规范、逐字段比较。两个入口共用 Suite 的 E1 算符。

## 四种运行组合的结果

变换前的交叉重叠行 `(⟨g|a⟩, ⟨g|b⟩)` 为 `(0.999933774857, −0.008640486240)`。变换后，对角元与 1 相差至多 `2.44e−12`，非对角元绝对值至多 `2.19e−13`。两态的基组摘要、块身份、根编号与根能量通过逐项核对。

| 态 | 原始 CSF 系数 | 双正交补偿后的系数 | 补偿后的最大态误差 | 沿用原系数时的态误差 |
| --- | --- | --- | ---: | ---: |
| 偶态 | 1 | 0.999867554105 | 4.85e−16 | 1.32e−4 |
| 奇态 | 0.999999469781，−0.001029775647 | 1.000008368133，−0.001029775647 | 1.73e−16 | 8.90e−6 |

在所存 SCF 根相位下，发射线为 `1⁻ → 0⁺`，波数 62,749,336.15 cm⁻¹。四种组合的普通谱线报告逐字节一致，相位报告也分别逐字节一致。下表使用同一方向，即偶态先读入。未舍入的双正交矩阵元与共同轨道对照的最大绝对差为 `9.1e−14` a.u.。

| 规范 | 双正交约化矩阵元 (a.u.) | 共同轨道约化矩阵元 (a.u.) | 线强 S (a.u.) | A (s⁻¹) |
| --- | ---: | ---: | ---: | ---: |
| Coulomb | +0.03734543091054 | +0.03734543091045 | 0.00139468 | 2.32728e14 |
| Babushkin | +0.03728714385874 | +0.03728714385866 | 0.00139033 | 2.32002e14 |

## MPI 归约与复验

普通 MPI 报告提供线强。在两个构建的临时观测副本中，另记录两次 `MPI_Allreduce` 的本地输入与归约后带符号振幅，并在串行相位入口记录舍入前的约化矩阵元。插桩前后的正式报告逐字节一致。按原顺序只有 rank 0 有非零贡献。再把奇态的两个 CSF 与系数一起逆序，并先读奇态，非零贡献全部移到 rank 1。两次归约中各 rank 的结果与本地贡献之和相同，换序后两规范都复现正式报告的六位有效数字。交换读入方向时，未舍入的 Coulomb 矩阵元变化 `5.08e−9` a.u.，Babushkin 变化小于 `2e−17` a.u.。[MPI 角系数分配](../../src/apps/transition/common/transition_angular_generation.f90) · [归约入口](../../src/apps/transition/mpi/rtransition_mpi_main.f90)

本机环境为 macOS arm64、GNU Fortran 16.2.0、Open MPI 5.0.11、OpenBLAS 0.3.34 LP64，线程数为 1。工作区 `temp/tests/be.UGfXEG/` 中，`inputs/{even,odd}/` 保存独立 SCF 输入和日志，`inputs/SHA256SUMS` 保存 9 份冻结文件的摘要，该清单自身的 SHA-256 为 `dc79473b4edcdb4fc250af1841cb797faa91596bf847f8e1778c84b1a088137d`。各构建与布局目录中的 `comparison.json` 保存测量结果，`probe-{check,release}/` 保存 MPI 正向及换序归约，`phase-{check,release}/elements.json` 保存串行相位与共同轨道的高精度对照。

从 Suite 根目录复验以下七项定向 CTest，两种构建各通过 7/7。新增用例需要 V3 夹具转换器和含 NumPy、PyArrow 的测试 Python 环境。[CTest 入口](../../test/CMakeLists.txt) · [验收清单](../../test/f2018/required.json)

```fish
set -gx TMPDIR (realpath ../temp/tests)
set -gx RCSFS_TEST_CLI (realpath ../relatom-workflows/.venv/bin/rcsfs)
set -gx OMP_NUM_THREADS 1
set -gx OPENBLAS_NUM_THREADS 1
for build in ../temp/tests/fv.raqrp1/check ../temp/tests/rci-p1/release
    ctest --test-dir "$build" --output-on-failure -R '^(multielectron_transition_(serial|mpi)|biorthogonal_states_(serial|mpi)|radiative_transitions_(serial|phase|mpi))$'
end
```

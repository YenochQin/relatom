# grasp_shared 角矩阵元旧字段核定

**Plan 0012 已于 2026-12-05 完成并归档。** 在 Suite `f633c5c3` 核查了退役前后的使用情况，并验证了安装和外部调用方迁移。Suite 现有程序均未使用该模块，退役不影响其计算流程。两个整数的历史语义仍待考。
2026-12-04 从 Plan 0009 分出的两个字段随 `angular_matrix_element_workspace` 在 `fe0f0984` 中移除。
Suite 继续维持这项退役决定，新版 `grasp_shared` 不提供旧模块或其链接符号。
[退役提交](https://github.com/YenochQin/relatom/commit/fe0f09846466724a963700047f85e81804fb150a) · [构建与安装清理规则](../../src/lib/grasp_shared/CMakeLists.txt) · [Plan 0009 旧字段复核](plan-0009-fortran-variable-naming.md#旧字段复核)

## 字段证据

GRASP2018 的 `AME_C` 声明了两个整数，以及两组各含 2,000 项的索引和值数组。
Suite 退役前保留了相同的类型和形状。`inumb_int1` 的赋值、初值和重置时机，以及
`inumb_int2` 记录的对象和它与第一组的区别，均缺少直接读写证据。两个整数是否表示条目数仍待考。
发现同一接口的历史定义或实际读写代码后，可重新核定其语义。
[上游声明](https://github.com/compas/grasp/blob/9006157730a82ac839f2b4ff4e938bcba63a539e/src/lib/libmod/AME_C.f90#L5-L7) · [Suite 退役前声明](https://github.com/YenochQin/relatom/blob/30a46d0b3cb05ada2d9c4473d3424307e008430b/src/lib/grasp_shared/angular_matrix_element_workspace.f90#L11-L13)

## 下游使用范围

以工作区 `f574619a` 记录的子项目版本为基线，对跟踪文本按大小写不敏感地检索上游及 Suite 模块名、两个整数和 Suite 的四个数组名。
模块名检索也覆盖整模块导入、重命名导入、构建条目和编译器符号引用。

| 已核范围 | 结果 |
| --- | --- |
| Suite 退役前 `30a46d0b` 与当前 `f633c5c3` 的应用、库、测试和归档源码 | 退役前只有模块自身和构建清单命中。当前只有 CMake 退役清单命中。两个版本均未找到消费该模块的源码。 |
| 工作区协调仓库、GraspKit、Tools、rCSFs、nist_data，以及工作区的算例、径向波函数和微调辅助程序 | 未找到旧模块或字段引用。 |
| GRASP2018 上游 `90061577` 和本地参考版本 `488e875d` | 只有 `AME_C.f90` 的声明和三份构建清单命中。 |

此次核查仅覆盖上述可取得的源码。工作区之外的私有程序和只分发目标文件的调用方，使用情况未知。

## 外部调用方迁移

只导入旧模块的程序可删除相应的 `use` 后重编。实际读写旧字段的程序需按自身的赋值和读取逻辑接管所用状态。
若多个过程共享数据，应让它们引用同一份调用方工作区。随后用新版的模块文件重新编译所有依赖单元，并链接新版 `libgrasp_shared.a`。
只有旧目标文件且引用了旧符号的调用方，需要使用与该目标文件匹配的旧库，直至能从源码迁移。[共享库命名及安装目录](../implemented/design-0006-shared-library-naming.md)

## 安装验证

使用 GNU Fortran 16.2.0 分别构建并安装 `30a46d0b` 和 `f633c5c3` 的 `grasp_shared`。
外部探针写入并读回两个整数和四个数组，同时引用保留模块 `atomic_calculation_state` 中的 `ionic_charge`。

| 安装方式 | 探针结果 |
| --- | --- |
| 退役前版本，全新前缀 | 旧模块和六个导出符号均存在。外部源码编译、链接并运行成功，保留其目标文件用于升级验证。 |
| 当前版本，全新前缀及覆盖旧前缀 | 两种安装均无旧 `.mod` 和归档中的旧符号。旧源码因缺少模块而编译失败，旧目标文件因六个未定义符号而链接失败。 |
| 迁移后的调用方，两种当前安装 | 探针将所用数据移入自己的 Fortran 模块，重新编译并链接新版库。两次运行读回的七个值均与退役前一致。 |

同一当前版本通过了串行 `f2018_library_modules` 和 1、2、4 进程的 `f2018_mpi_contracts`，共四项定向 CTest。[测试注册](../../test/f2018/CMakeLists.txt)

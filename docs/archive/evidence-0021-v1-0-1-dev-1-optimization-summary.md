# `1.0.1-dev.1` Branch Optimization Summary

> 文档状态：历史分支总结、保留项已核对并修正误记。
> 核查日期：2026-10-05；源码基准：`8b298a6`。
> HFSGG 外层/零贡献筛选与 DIAGA3/DIAGA4 快速路径仍在；RECOP2 独立 IRE=0 分支已在 505d7f4 删除。性能数字为历史记录，本次未重跑；本文已修正该项的保留状态。
> 全部文档状态见[分类索引](../README.md)。

## 1. Scope

`1.0.1-dev.1` focused on the hot path of `RHFS_MPI -> HFSGG_MPI`, especially the large number of one-particle matrix-element evaluations and the recoupling precheck chain behind `ONEPARTICLEJJ2/RECOP2`.

This branch contains three kinds of work:

- retained optimizations that are now in `main`
- temporary profiling/instrumentation used to locate the hotspot
- optimization attempts that were later reverted because they did not help

An earlier phase-1 writeup is already in [evidence-0023-rhfs-mpi-hfsgg-optimization.md](evidence-0023-rhfs-mpi-hfsgg-optimization.md). This document is the branch-level summary for the full `1.0.1-dev.1` line.

## 2. Optimizations And Current Retention Status

### 2.1 `HFSGG_MPI` outer-loop prefilter and zero screening

File:

- [src/appl/rhfs90/hfsgg_mpi.f90](https://github.com/YenochQin/relatom/blob/8b298a6efbe647a5f8e7891a87adf755002cfa5c/src/appl/rhfs90/hfsgg_mpi.f90)

Main retained changes:

- Before calling `ONEPARTICLEJJ`, the code now performs cheap outer-loop rejection:
  - `ITRIG(...)` triangular-condition screening
  - parity screening
  - occupation-difference scan between `IC` and `IR`
- The old idea of relying on deeper routine rejection was replaced by rejecting impossible pairs earlier in `HFSGG_MPI`.
- `ELEMFAC`, `GJFAC`, and `DGJFAC` are precomputed once and then reused in the hot accumulation loop.
- When a pair differs in exactly two occupations, the code now checks whether the corresponding matrix-element factors are already zero before calling the expensive one-particle path.
- During shell accumulation, zero matrix-element factors are skipped directly instead of multiplying through the full expression every time.

Why this matters:

- It cuts down the number of expensive `ONEPARTICLEJJ` calls.
- It removes work items that would later collapse to zero anyway.
- It shortens the cost of the remaining shell-to-element accumulation path.

Related commits:

- `cf197a2` `Pre-filter HFSGG MPI one-particle calls`
- `a2ec419` `Optimize HFSGG MPI zero-element screening`

### 2.2 `HFSGG_MPI` correctness fix that protects the optimized path

File:

- [src/appl/rhfs90/hfsgg_mpi.f90](https://github.com/YenochQin/relatom/blob/8b298a6efbe647a5f8e7891a87adf755002cfa5c/src/appl/rhfs90/hfsgg_mpi.f90)

Retained change:

- `delta g_J` precompute order was fixed so that `DGJFAC` is formed after the needed angular/radial pieces are prepared.

Why this matters:

- This is not a speed optimization by itself.
- It is a correctness fix for the optimized precompute path and prevents using partially prepared data.

Related commit:

- `abf4e07` `Fix HFSGG MPI delta g_J precompute order`

### 2.3 `RECOP2` fast precheck experiment for `IRE = 0` (not retained)

File:

- [src/lib/librang90/recop2.f90](https://github.com/YenochQin/relatom/blob/8b298a6efbe647a5f8e7891a87adf755002cfa5c/src/lib/librang90/recop2.f90)

Historical change and current outcome:

- `f414fb6` added a dedicated early path for `IRE = 0`.
- `505d7f4` subsequently removed that branch while adding diagnostic instrumentation.
- The current `RECOP2` still executes the common chain and coefficient-product updates;
  it does not contain this independent fast path. The fast paths in `DIAGA3/DIAGA4` remain.

Why this matters:

- The hotspot analysis showed that `RECOP2(..., IRE=0)` was executed very frequently.
- The proposed boolean-style path sought to remove coefficient arithmetic, but it cannot
  be counted among the final retained optimizations in this checkout.

Related commits:

- `f414fb6` `Optimize RECOP2 precheck path`
- `505d7f4` `Instrument RECOP2 precheck failure stages` (also removes the fast path)

### 2.4 `DIAGA3` fast path for `IRE = 0`

File:

- [src/lib/librang90/diaga3.f90](https://github.com/YenochQin/relatom/blob/8b298a6efbe647a5f8e7891a87adf755002cfa5c/src/lib/librang90/diaga3.f90)

Main retained changes:

- For `IRE = 0`, `DIAGA3` now uses only `IXJTIK(...)` feasibility checks.
- It returns `REC = 1` once the chain is confirmed admissible.
- It avoids the heavier `SIXJ` work that is only needed when the actual coefficient must be formed.

Why this matters:

- Profiling showed that this path dominated the `RECOP2` precheck time.
- This change keeps the cheap logical gate and skips the expensive coefficient build.

Related commit:

- `d2da0dd` `Optimize DIAGA3 precheck path`

### 2.5 `DIAGA4` fast path for `IRE = 0`

File:

- [src/lib/librang90/diaga4.f90](https://github.com/YenochQin/relatom/blob/8b298a6efbe647a5f8e7891a87adf755002cfa5c/src/lib/librang90/diaga4.f90)

Main retained changes:

- For `IRE = 0`, `DIAGA4` now replaces the `NINE(...)` call with a sequence of `ITTK(...)` checks.
- Only when the real coefficient is needed does the code call the full `NINE(...)` path.

Why this matters:

- This removes repeated heavy recoupling work from the precheck-only stage.
- It complements the `RECOP2` and `DIAGA3` fast paths and shortens the full precheck chain.

Related commit:

- `77620c2` `Optimize DIAGA4 precheck path`

## 3. Temporary Diagnostic Work On This Branch

These changes were useful during tuning, but they are not part of the final runtime behavior:

- `f008da6` `Add HFSGG MPI profiling detail`
- `8258998` `Track HFSGG MPI zelem split`
- `5c335e7` `Fix HFSGG MPI zelem split tracking`
- `95db5b9` `Track ONEPARTICLEJJ2 failure reasons`
- `505d7f4` `Instrument RECOP2 precheck failure stages`

They were used to answer questions such as:

- where `HFSGG_MPI` time was actually spent
- how many candidate pairs were rejected before `ONEPARTICLEJJ`
- how much time was consumed in `RECOP2(..., IRE=0)`
- which `DIAGA*` stage dominated the precheck chain

Final cleanup:

- `3d067e7` `Remove HFSGG MPI profiling logs`

That cleanup removed the extra timing/logging/statistics output and restored the normal runtime output, keeping only the standard completion lines such as:

- `RHFS_MPI: Execution complete.`
- `Wall time: ... seconds`

## 4. Attempts That Were Not Kept

### 4.1 `DIAGA1` precheck optimization

Commits:

- `d793e69` `Optimize DIAGA1 precheck path`
- `c04d204` `Revert "Optimize DIAGA1 precheck path"`

Summary:

- `DIAGA1` was optimized in the same style as `DIAGA3/DIAGA4`.
- The measured result was not stable enough and showed regression in the observed run.
- The branch therefore reverted this change and kept the older `DIAGA1` implementation.

### 4.2 `RECOP00` hot-path simplification

Commits:

- `494c3ad` `Simplify RECOP00 hot path checks`
- `ac84879` `Revert RECOP00 hot path simplification`

Summary:

- This was another explored direction on the recoupling precheck path.
- It was not retained in the final branch state.

### 4.3 `ONEPARTICLEJJ2` cache experiment

Commit:

- `e6b853b` `Cache ONEPARTICLEJJ2 early recoupling checks`

Summary:

- This branch temporarily experimented with caching early recoupling-precheck results inside `ONEPARTICLEJJ2`.
- The final branch result did not keep this machinery as a runtime-facing feature; the branch was cleaned up afterward together with the profiling infrastructure.

## 5. What The Branch Ultimately Improved

In final retained form, `1.0.1-dev.1` improved the code in two layers:

1. In `HFSGG_MPI`, it reduces the number of expensive one-particle evaluations and skips zero-contribution work earlier.
2. In `DIAGA3/DIAGA4`, it converts the high-frequency `IRE = 0` path into a cheap feasibility check instead of a full coefficient-construction path. The independent `RECOP2` branch was not retained.

In short:

- fewer useless calls enter `ONEPARTICLEJJ`
- fewer zero terms survive into shell accumulation
- less recoupling algebra is executed during precheck-only calls

## 6. Observed Performance Notes

From the validated runs recorded during this branch:

- after the kept `DIAGA3/DIAGA4` work and after reverting the `DIAGA1` attempt, the stable good result was around:
  - `HFSGG_MPI kernel wall time`: about `798.5 - 798.9 s`
  - `HFSGG_MPI reduce wall time`: about `18.4 - 19.5 s`
  - total wall time: about `818 - 821 s`
- the `DIAGA1` optimization attempt regressed in the observed run to roughly:
  - `HFSGG_MPI kernel wall time`: `821.929 s`
  - `HFSGG_MPI reduce wall time`: `37.832 s`

This is why the branch kept the `DIAGA3/DIAGA4` path changes but explicitly rolled back the `DIAGA1` experiment.

## 7. Final Commit Map

Core retained branch results:

- `cf197a2` `Pre-filter HFSGG MPI one-particle calls`
- `a2ec419` `Optimize HFSGG MPI zero-element screening`
- `abf4e07` `Fix HFSGG MPI delta g_J precompute order`
- `d2da0dd` `Optimize DIAGA3 precheck path`
- `77620c2` `Optimize DIAGA4 precheck path`
- `3d067e7` `Remove HFSGG MPI profiling logs`

Exploration / instrumentation:

- `f414fb6` (RECOP2 fast-path attempt, removed by `505d7f4`)
- `f008da6`
- `8258998`
- `5c335e7`
- `95db5b9`
- `505d7f4`
- `e6b853b`

Tried and reverted:

- `494c3ad` -> `ac84879`
- `d793e69` -> `c04d204`

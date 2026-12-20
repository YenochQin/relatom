"""Offline, common-grid diagnostics for fixed EOL histories."""

from __future__ import annotations

import numpy as np


def nodes(p: np.ndarray, fraction: float) -> tuple[int, int]:
    """Mirror radial_node_count for a nonzero spinor and ordinary working tolerances."""
    if not 0 < fraction <= 1 or not np.isfinite(p).all() or len(p) < 2:
        raise ValueError("unusable node input")
    values = p[1:]
    parts = np.split(values, np.flatnonzero(np.diff(np.signbit(values))) + 1)
    peaks = np.array([a[np.argmax(np.abs(a))] for a in parts])
    if not np.any(peaks):
        return -1, 0
    retained = peaks[np.abs(peaks) >= fraction * np.abs(peaks).max()]
    return int(np.count_nonzero(np.diff(np.signbit(retained)))), int(
        np.sign(retained[0])
    )


def weighted_columns(pq: np.ndarray, grid: np.ndarray) -> np.ndarray:
    """Columns are P and Q on a shared trapezoid grid, including zero tails."""
    dr = np.diff(grid)
    weights = (np.append(dr, 0.0) + np.insert(dr, 0, 0.0)) / 2
    return (pq * np.sqrt(weights)).reshape(len(pq), -1).T


def group_change(old: np.ndarray, new: np.ndarray) -> tuple[float, float]:
    """Weighted columns in fixed orbital order. Return max sin(angle), internal rotation."""

    def basis(x: np.ndarray) -> np.ndarray:
        q, r = np.linalg.qr(x, mode="reduced")
        if np.linalg.matrix_rank(r) != x.shape[1]:
            raise ValueError("rank-deficient orbital group")
        return q * np.sign(r.diagonal())

    left, right = basis(old), basis(new)
    phase = np.sign(np.sum(left * right, axis=0))
    if not phase.all():
        raise ValueError("undefined orbital phase")
    right = right * phase
    cross = left.T @ right
    u, s, vt = np.linalg.svd(cross)
    if s[-1] <= np.finfo(float).eps * len(s):
        raise ValueError("ambiguous group rotation")
    # Project differences rather than subtracting nearly unit singular values.
    delta = right - left
    residual = delta - left @ (left.T @ delta)
    return float(np.linalg.norm(residual, 2)), float(
        np.linalg.norm(u @ vt - np.eye(len(s)))
    )


def future_distances(data: np.ndarray) -> np.ndarray:
    """Max phase-aligned L2 drift over all later states and columns, computed in bounded batches."""
    result = np.zeros(len(data))
    for k, x in enumerate(data[:-1]):
        for start in range(k + 1, len(data), 32):
            y = data[start : start + 32]
            phase = np.sign(np.einsum("tij,ij->tj", y, x))
            if not phase.all():
                raise ValueError("ambiguous phase in future window")
            delta = y * phase[:, None, :] - x
            result[k] = max(result[k], np.einsum("tij,tij->tj", delta, delta).max())
    return np.sqrt(result)

#!/usr/bin/env python3
"""Compare two same-layout CI cold runs. Read only one sparse row and bounded root batches."""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import struct
from contextlib import ExitStack
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, BinaryIO

import numpy as np
from numpy.typing import NDArray
from verify_rci_restart_matrix import (
    BLOCK_HEADER,
    CI_IDENTITY_TEXT,
    LEGACY_MPI,
    MIX_BLOCK,
    MIX_HEADER,
    MIX_LEVEL,
    MPI_SIGNATURE,
    RESTART_BASIS,
    Basis,
    Mixing,
    Residuals,
    RestartRecords,
)

Values = NDArray[np.float64]
Columns = NDArray[np.int32]


@dataclass(frozen=True)
class Block:
    two_j: int
    parity: int
    rows: int
    roots: tuple[int, ...]
    offset: int


class Mix:
    def __init__(self, path: Path, stack: ExitStack):
        self.file = stack.enter_context(path.open("rb"))
        size = path.stat().st_size
        magic, ne, nw, nb, nc, nr, digest = MIX_HEADER.unpack(
            self.file.read(MIX_HEADER.size)
        )
        table = MIX_HEADER.size + nb * MIX_BLOCK.size
        end = table + nr * MIX_LEVEL.size
        if (
            magic != b"CSF--MIX"
            or not 1 <= nb <= nr <= nc
            or min(ne, nw) < 1
            or end > size
            or not re.fullmatch(rb"[0-9a-f]{64}", digest)
        ):
            raise ValueError(f"{path}: invalid mixing header")
        self.basis = Basis(ne, nc, nw, digest.decode())
        self.blocks: list[Block] = []
        self.energies: list[Values] = []
        rows = levels = 0
        for i in range(nb):
            self.file.seek(MIX_HEADER.size + i * MIX_BLOCK.size)
            j, parity, n, count, first, pos = MIX_BLOCK.unpack(
                self.file.read(MIX_BLOCK.size)
            )
            if (
                j < 0
                or parity not in (-1, 1)
                or (first, pos) != (levels, end)
                or not 1 <= count <= n
                or levels + count > nr
                or rows + n > nc
            ):
                raise ValueError(f"{path}: invalid block {i + 1} directory")
            self.file.seek(table + first * MIX_LEVEL.size)
            entries = np.fromfile(
                self.file, dtype=[("root", "<i8"), ("energy", "<f8")], count=count
            )
            roots = tuple(map(int, entries["root"]))
            if (
                len(roots) != count
                or len(set(roots)) != count
                or min(roots) < 1
                or max(roots) > n
                or not np.isfinite(entries["energy"]).all()
            ):
                raise ValueError(f"{path}: invalid levels in block {i + 1}")
            self.blocks.append(Block(j, parity, n, roots, pos))
            self.energies.append(entries["energy"].copy())
            rows += n
            levels += count
            end += 8 * n * count
        if (rows, levels, end) != (nc, nr, size):
            raise ValueError(f"{path}: inconsistent mixing dimensions or file length")

    def batch(self, i: int, start: int, stop: int) -> Mixing:
        b = self.blocks[i]
        self.file.seek(b.offset + 8 * b.rows * start)
        vectors = np.fromfile(
            self.file, dtype="<f8", count=(stop - start) * b.rows
        ).reshape(-1, b.rows)
        if len(vectors) != stop - start or not np.isfinite(vectors).all():
            raise ValueError(f"block {i + 1}: short or nonfinite vector")
        return Mixing(self.basis, self.energies[i][start:stop], vectors)


class Shard(RestartRecords):
    def __init__(self, path: Path, stream: BinaryIO, mix: Mix, ranks: int, *, legacy: bool):
        super().__init__(path, stream)
        b = mix.basis
        nb = len(mix.blocks)
        self.mpi = self.read_exact(8) == (LEGACY_MPI if legacy else MPI_SIGNATURE)
        self.cutoff = RESTART_BASIS.unpack(self.read_exact(RESTART_BASIS.size))[5]
        stream.seek(0)
        self.generation = self.read_identity(
            b.electrons,
            b.csfs,
            b.orbitals,
            nb,
            b.sha256.encode(),
            self.cutoff,
            mpi=self.mpi,
            legacy_analysis=legacy,
        )
        nuclear, options, radial = self.read_settings(nb, b.orbitals, check_finite=True)
        self.settings = hashlib.sha256(nuclear + options + radial).hexdigest()
        self.first_order = bool(struct.unpack_from("<i", options, 8)[0])
        self.breit = bool(struct.unpack_from("<i", options, 12 + 4 * nb)[0])
        self.sms = bool(struct.unpack_from("<i", options, len(options) - 4)[0])
        self.cutoffs = struct.unpack_from(f"<{nb}i", options, 12)
        self.ranks = ranks
        pos = stream.tell()
        self.rank = BLOCK_HEADER.unpack(self.read_exact(BLOCK_HEADER.size))[2]
        stream.seek(pos)
        if not self.mpi and ranks != 1:
            self.fail("multiple serial shards")

    def begin(self, i: int, n: int) -> int:
        header = BLOCK_HEADER.unpack(self.read_exact(BLOCK_HEADER.size))
        if (
            n < self.ranks
            or not 0 <= self.cutoffs[i] <= n
            or header != (n, self.cutoffs[i], self.rank, self.ranks)
        ):
            self.fail(f"block {i + 1}: invalid order, cutoff or rank layout {header}")
        return self.stream.tell()


def shards(paths: list[Path], mix: Mix, stack: ExitStack, *, legacy: bool = False) -> list[Shard]:
    group = [
        Shard(p, stack.enter_context(p.open("rb")), mix, len(paths), legacy=legacy) for p in paths
    ]
    group.sort(key=lambda s: s.rank)
    if [s.rank for s in group] != list(range(len(paths))):
        raise ValueError("missing or duplicate rank")
    if len({s.generation for s in group}) != 1:
        raise ValueError("mixed restart generations")
    return group


def ordered(bits: int) -> int:
    # Adjacent encodings across signed zero must still compare unequal.
    return (1 << 64) - 1 - bits if bits >> 63 else bits + (1 << 63)


@dataclass
class Differences:
    compared: int = 0
    left_only: int = 0
    right_only: int = 0
    changed: int = 0
    max_ulp: int = 0
    max_abs: float = 0.0
    first: dict[str, Any] | None = None

    def compare(
        self, x: Values, y: Values, where: str, columns: Columns | None = None
    ) -> None:
        self.compared += len(x)
        a, b = x.view("<u8"), y.view("<u8")
        indices = np.flatnonzero(a != b)
        if not indices.size:
            return
        self.changed += len(indices)
        if self.first is None:
            k = int(indices[0])
            self.first = {
                "where": where,
                "index": int(columns[k]) if columns is not None else k + 1,
                "left": f"{a[k]:016x}",
                "right": f"{b[k]:016x}",
            }
        self.max_abs = max(self.max_abs, float(np.max(np.abs(x[indices] - y[indices]))))
        self.max_ulp = max(
            self.max_ulp,
            max(abs(ordered(int(a[k])) - ordered(int(b[k]))) for k in indices),
        )

    def row(self, a: Columns, x: Values, b: Columns, y: Values, where: str) -> None:
        if np.array_equal(a, b):
            self.compare(x, y, where, a)
            return
        common, ia, ib = np.intersect1d(a, b, assume_unique=True, return_indices=True)
        self.left_only += len(a) - len(common)
        self.right_only += len(b) - len(common)
        first = self.first
        self.compare(x[ia], y[ib], where, common)
        if first is None:
            col = int(np.setxor1d(a, b, assume_unique=True)[0])
            if self.first is None or col < self.first["index"]:
                self.first = {
                    "where": where,
                    "index": col,
                    "only": "left" if col in a else "right",
                }


def solver_shifts(path: Path, blocks: list[Block]) -> Values:
    """Read the exact shift record independently of the rounded Average energy."""
    records = re.findall(
        r"^CI_SHIFT_BITS +([0-9]+) +([\da-fA-F]{16}) *$", path.read_text(), re.MULTILINE
    )
    if [int(n) for n, _ in records] != [b.rows for b in blocks]:
        raise ValueError(f"{path}: missing or invalid CI_SHIFT_BITS records")
    values = np.array([int(bits, 16) for _, bits in records], dtype="<u8").view("<f8")
    if not np.isfinite(values).all():
        raise ValueError(f"{path}: nonfinite solver shift")
    return values


def compare(
    left_mix: Path,
    right_mix: Path,
    left: list[Path],
    right: list[Path],
    *,
    batch: int = 4,
    shifts: list[Path] | None = None,
    legacy_left: bool = False,
) -> dict[str, Any]:
    if batch < 1 or not left or len(left) != len(right):
        raise ValueError("require positive batch and matching nonempty layouts")
    diff = {
        k: Differences()
        for k in ("matrix", "row_shift", "diagonal_sum", "energy", "vector")
    }
    reports = []
    with ExitStack() as stack:
        ref, trial = Mix(left_mix, stack), Mix(right_mix, stack)
        if (ref.basis, ref.blocks) != (trial.basis, trial.blocks):
            raise ValueError("different bases, symmetries or requested roots")
        groups = (shards(left, ref, stack, legacy=legacy_left), shards(right, trial, stack))
        if len({(s.mpi, s.settings, s.cutoff) for group in groups for s in group}) != 1:
            raise ValueError("incompatible physical settings, self-energy or layout")
        if shifts is not None:
            x, y = [solver_shifts(p, ref.blocks) for p in shifts]
            diff["solver_shift"] = Differences()
            diff["solver_shift"].compare(x, y, "block")
        for i, block in enumerate(ref.blocks):
            label = f"block {i + 1}"
            starts = [[s.begin(i, block.rows) for s in group] for group in groups]
            sums = np.zeros((2, len(left)))
            core = np.zeros(2)
            diff["energy"].compare(
                ref.energies[i],
                trial.energies[i],
                label,
                np.asarray(block.roots, dtype=np.int32),
            )
            residuals: list[list[dict[str, Any]]] = [[], []]
            for start in range(0, len(block.roots), batch):
                stop = min(start + batch, len(block.roots))
                roots = block.roots[start:stop]
                mixes = [m.batch(i, start, stop) for m in (ref, trial)]
                checks = [Residuals(m) for m in mixes]
                for k, root in enumerate(roots):
                    diff["vector"].compare(
                        mixes[0].coefficients[k],
                        mixes[1].coefficients[k],
                        f"{label} root {root}",
                    )
                for rank, pair in enumerate(zip(*groups, strict=True)):
                    for j, s in enumerate(pair):
                        s.stream.seek(starts[j][rank])
                    for row in range(rank + 1, block.rows + 1, len(left)):
                        where = f"{label} rank {rank} row {row}"
                        try:
                            (a, u, sa), (b, v, sb) = (
                                s.read_matrix_row(row) for s in pair
                            )
                        except ValueError as error:
                            raise ValueError(f"{where}: {error}") from error
                        if not start:
                            diff["matrix"].row(a, u, b, v, where)
                            diff["row_shift"].compare(
                                np.array([sa]), np.array([sb]), where
                            )
                            sums[:, rank] += (u[-1], v[-1])
                            if rank == 0:
                                core[:] = (sa, sb)
                        checks[0].accumulate(row, a, u)
                        checks[1].accumulate(row, b, v)
                for j, check in enumerate(checks):
                    # A repeated row shift is a snapshot, not an additional matrix term.
                    check.hc += core[j] * check.mixing.coefficients
                    for root, energy, c, hc in zip(
                        roots,
                        check.mixing.energies,
                        check.mixing.coefficients,
                        check.hc,
                        strict=True,
                    ):
                        norm = float(np.linalg.norm(c))
                        if not norm:
                            raise ValueError(f"{label} root {root}: zero vector")
                        residuals[j].append(
                            {
                                "root": root,
                                "norm": norm,
                                "energy_ha": float(energy),
                                "residual_l2_ha": float(
                                    np.linalg.norm(hc - energy * c)
                                ),
                            }
                        )
            diff["diagonal_sum"].compare(
                sums[0], sums[1], label, np.arange(len(left), dtype=np.int32)
            )
            reports.append(
                {
                    "block": i + 1,
                    "two_j": block.two_j,
                    "parity": block.parity,
                    "rows": block.rows,
                    "diagonal_sums": sums.tolist(),
                    "closed_shell_ha": core.tolist(),
                    "diagnostic_shift_ha": (
                        sums.sum(axis=1) / block.rows + core
                    ).tolist(),
                    "left": residuals[0],
                    "right": residuals[1],
                }
            )
        for group in groups:
            for shard in group:
                if shard.stream.read(1):
                    shard.fail("unexpected bytes after final row")
        first = groups[0][0]
        return {
            "bitwise_equal": all(d.first is None for d in diff.values()),
            "left_numerical_identity": None if legacy_left else CI_IDENTITY_TEXT,
            "right_numerical_identity": CI_IDENTITY_TEXT,
            "solver_shift_checked": shifts is not None,
            "basis": asdict(ref.basis),
            "mpi": first.mpi,
            "ranks": len(left),
            "settings_sha256": first.settings,
            "self_energy_cutoff": first.cutoff,
            "differences": {k: asdict(v) for k, v in diff.items()},
            "blocks": reports,
        }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    for side in ("left", "right"):
        parser.add_argument(f"--{side}-mix", type=Path, required=True)
        parser.add_argument(
            f"--{side}", nargs="+", type=Path, required=True, metavar="RESTART"
        )
    parser.add_argument("--legacy-left", action="store_true",
                        help="analysis only: require pre-N3 streams on the left, with unknown rule identity")
    parser.add_argument("--batch", type=int, default=4)
    parser.add_argument(
        "--shifts", nargs=2, type=Path, metavar=("LEFT_LOG", "RIGHT_LOG")
    )
    args = parser.parse_args()
    try:
        with np.errstate(over="raise", invalid="raise"):
            result = compare(
                args.left_mix,
                args.right_mix,
                args.left,
                args.right,
                batch=args.batch,
                shifts=args.shifts,
                legacy_left=args.legacy_left,
            )
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, ValueError, FloatingPointError, struct.error) as error:
        parser.error(str(error))
    return 0 if result["bitwise_equal"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

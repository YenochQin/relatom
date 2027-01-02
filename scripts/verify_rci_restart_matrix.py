#!/usr/bin/env python3
"""Stream-compare 1- and 4-rank RCI restart matrices and verify two CSF--MIX roots.

Requires NumPy and little-endian RCI-SER3 or RCI-MPI3 streams.
The input contract is a single J=0 even block without a closed-shell Breit shift.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import struct
from contextlib import ExitStack
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, BinaryIO

import numpy as np
from numpy.typing import NDArray

MIX_HEADER = struct.Struct("<8s5q64s")
MIX_BLOCK = struct.Struct("<6q")
MIX_LEVEL = struct.Struct("<qd")
SERIAL_SIGNATURE = b"RCI-SER3"
MPI_SIGNATURE = b"RCI-MPI3"
RESTART_BASIS = struct.Struct("<64s5i16s")
# Exact little-endian words shared with angular_screening and the Rust digest.
# Angular revision, policy, intermediate and final cutoff, matrix policy and cutoff.
MATRIX_CUTOFF = 1.0e-12
# Bits 0 and 1 select matrix screening. Bit 2 selects Breit Z reciprocal multiplication.
CI_IDENTITY = struct.pack("<2q2dqd", 2, 15, 0.0, 1.0e-12, 7, MATRIX_CUTOFF)
CI_IDENTITY_TEXT = "".join(f"{word:016X}" for word in struct.unpack("<6Q", CI_IDENTITY))
LEGACY_SERIAL = b"RCI-SERL"
LEGACY_MPI = b"RCI-DIST"
HAMILTONIAN_OPTIONS = struct.Struct("<diiidiii")
BLOCK_HEADER = struct.Struct("<4i")
ROW_HEADER = struct.Struct("<id")
COUNT = struct.Struct("<i")
ENTRY_BYTES = 12  # One binary64 value and one int32 partner index.
ROOTS = (1, 2)


@dataclass(frozen=True)
class Basis:
    electrons: int
    csfs: int
    orbitals: int
    sha256: str


@dataclass(frozen=True)
class Mixing:
    basis: Basis
    energies: NDArray[np.float64]
    coefficients: NDArray[np.float64]


def read_mixing(path: Path) -> Mixing:
    with path.open("rb") as stream:
        header = stream.read(MIX_HEADER.size)
        if len(header) != MIX_HEADER.size:
            raise ValueError(f"{path}: short mixing header")
        magic, electrons, orbitals, blocks, csfs, roots, digest = MIX_HEADER.unpack(header)
        if (magic != b"CSF--MIX" or blocks != 1 or roots != len(ROOTS)
                or min(electrons, orbitals) < 1 or csfs < roots
                or re.fullmatch(rb"[0-9a-f]{64}", digest) is None):
            raise ValueError(f"{path}: expected one complete CSF--MIX block with two roots and a basis digest")
        offset = MIX_HEADER.size + MIX_BLOCK.size + roots * MIX_LEVEL.size
        if path.stat().st_size != offset + 8 * csfs * roots:
            raise ValueError(f"{path}: mixing size does not match its dimensions")
        if MIX_BLOCK.unpack(stream.read(MIX_BLOCK.size)) != (0, 1, csfs, roots, 0, offset):
            raise ValueError(f"{path}: expected a J=0 even block with matching dimensions and offsets")
        levels = [MIX_LEVEL.unpack(stream.read(MIX_LEVEL.size)) for _ in ROOTS]
        if tuple(root for root, _ in levels) != ROOTS:
            raise ValueError(f"{path}: expected roots {ROOTS}")
        energies = np.array([energy for _, energy in levels])
        vectors = np.fromfile(stream, dtype="<f8", count=csfs * roots).reshape(roots, csfs)
        if not np.isfinite(energies).all() or not np.isfinite(vectors).all():
            raise ValueError(f"{path}: nonfinite mixing energy or coefficient")
    return Mixing(Basis(electrons, csfs, orbitals, digest.decode("ascii")), energies, vectors)


class RestartRecords:
    """Read bounded native RCI restart records and validate sparse rows."""

    def __init__(self, path: Path, stream: BinaryIO, *, checksum: bool = False):
        self.path = path
        self.stream = stream
        self.file_hash = hashlib.sha256() if checksum else None
        self.rows = 0
        self.entries = 0

    def fail(self, message: str) -> None:
        raise ValueError(f"{self.path} at byte {self.stream.tell()}: {message}")

    def read_exact(self, size: int) -> bytes:
        payload = self.stream.read(size)
        if len(payload) != size:
            self.fail(f"truncated RCI stream, expected {size} bytes")
        if self.file_hash is not None:
            self.file_hash.update(payload)
        return payload

    def read_settings(self, blocks: int, orbitals: int, *, check_finite: bool = False) -> tuple[bytes, bytes, bytes]:
        """Return the nuclear fields, options and radial data for hashing or remapping."""
        def reals(count: int) -> bytes:
            data = self.read_exact(8 * count)
            if check_finite and not np.isfinite(np.frombuffer(data, dtype="<f8")).all():
                self.fail("nonfinite physical setting")
            return data

        charge_mass = reals(2)
        count = self.read_exact(4)
        parameters, = COUNT.unpack(count)
        if parameters not in (0, 2):
            self.fail("invalid nuclear model parameter count")
        nuclear = charge_mass + count + reals(parameters)
        count = self.read_exact(4)
        points, = COUNT.unpack(count)
        if not 0 < points <= ((1 << 26) - 8) // 8:
            self.fail("invalid radial point count")
        nuclear += count + reals(points) + self.read_exact(4)
        options = self.read_exact(36 + 4 * blocks)
        light_speed, first, *rest = struct.unpack(f"<di{blocks}iidiii", options)
        breit, frequency, vacuum, normal, specific = rest[blocks:]
        if check_finite and not (math.isfinite(light_speed) and math.isfinite(frequency)):
            self.fail("nonfinite Hamiltonian option")
        if any(value not in (0, 1) for value in (first, breit, vacuum, normal, specific)):
            self.fail("invalid Hamiltonian flags")
        radial = [reals(3 * (points + 11))]
        for _ in range(orbitals):
            metadata = reals(3) + self.read_exact(4)
            tail, = COUNT.unpack_from(metadata, 24)
            if not 0 < tail <= points:
                self.fail("invalid orbital extent")
            radial.extend((metadata, reals(2 * tail)))
        return nuclear, options, b"".join(radial)

    def read_identity(self, electrons: int, csfs: int, orbitals: int, blocks: int, basis: bytes,
                      self_energy_cutoff: int, *, mpi: bool | None, legacy_analysis: bool = False) -> bytes:
        signature = self.read_exact(len(SERIAL_SIGNATURE))
        signatures = (LEGACY_SERIAL, LEGACY_MPI) if legacy_analysis else (SERIAL_SIGNATURE, MPI_SIGNATURE)
        if signature not in signatures:
            self.fail(f"expected {signatures!r} restart signature, regenerate from a cold run")
        is_mpi = signature == signatures[1]
        if mpi is not None and is_mpi != mpi:
            self.fail("restart signature does not match the requested serial or MPI layout")
        payload = self.read_exact(RESTART_BASIS.size)
        digest, ne, nc, nw, nb, cutoff, run_id = RESTART_BASIS.unpack(payload)
        if (ne, nc, nw, nb, digest) != (electrons, csfs, orbitals, blocks, basis):
            self.fail("restart basis identity differs from the supplied basis")
        if cutoff != self_energy_cutoff or not -1 <= cutoff <= 8:
            self.fail("restart self-energy cutoff differs from the expected setting")
        if any(run_id) != is_mpi:
            self.fail("run identity does not match the restart signature")
        if not legacy_analysis and self.read_exact(len(CI_IDENTITY)) != CI_IDENTITY:
            self.fail("incompatible CI numerical identity")
        return run_id

    def read_row(self, row: int) -> tuple[NDArray[np.int32], NDArray[np.float64]]:
        columns, values, shift = self.read_matrix_row(row)
        if shift != 0.0:
            self.fail(f"CSF row {row}: expected a zero closed-shell Breit shift")
        return columns, values

    def read_matrix_row(self, row: int) -> tuple[NDArray[np.int32], NDArray[np.float64], float]:
        count, closed_shell_shift = ROW_HEADER.unpack(self.read_exact(ROW_HEADER.size))
        if not 1 <= count <= row:
            self.fail(f"CSF row {row}: invalid element count {count}")
        if not math.isfinite(closed_shell_shift):
            self.fail(f"CSF row {row}: nonfinite closed-shell Breit shift")

        payload = self.read_exact(ENTRY_BYTES * count)
        values = np.frombuffer(payload, dtype="<f8", count=count)
        columns = np.frombuffer(payload, dtype="<i4", count=count, offset=8 * count)
        if columns[0] < 1 or columns[-1] != row or np.any(columns[1:] <= columns[:-1]):
            self.fail(f"CSF row {row}: expected strictly increasing columns ending at the diagonal")
        if not np.isfinite(values).all():
            self.fail(f"CSF row {row}: nonfinite matrix element")
        self.rows += 1
        self.entries += count
        return columns, values, closed_shell_shift


class Restart(RestartRecords):
    def __init__(self, path: Path, stream: BinaryIO, basis: Basis, expected_ranks: int, *, mpi: bool):
        super().__init__(path, stream)
        self.run_id = self.read_identity(basis.electrons, basis.csfs, basis.orbitals, 1,
                                         basis.sha256.encode("ascii"), -1, mpi=mpi)

        nuclear, options, radial = self.read_settings(1, basis.orbitals)
        _, first_order, cutoff, breit, _, vacuum, normal_mass, specific_mass = HAMILTONIAN_OPTIONS.unpack(options)
        if cutoff != basis.csfs or any((first_order, breit, vacuum, normal_mass, specific_mass)):
            self.fail("expected the full block without first-order partitioning or Hamiltonian corrections")
        self.settings_sha256 = hashlib.sha256(nuclear + options + radial).hexdigest()

        csfs, cutoff, self.rank, ranks = BLOCK_HEADER.unpack(self.read_exact(BLOCK_HEADER.size))
        if (csfs, cutoff, ranks) != (basis.csfs, basis.csfs, expected_ranks) or not 0 <= self.rank < ranks:
            self.fail("matrix block header does not match the CSF count, cutoff or rank layout")


@dataclass
class MatrixComparison:
    compared_elements: int = 0
    positions_only_mpi1: int = 0
    positions_only_mpi4: int = 0
    different_values: int = 0
    values_above_tolerance: int = 0
    max_abs_difference_ha: float = 0.0
    max_difference: dict[str, int | float] | None = None
    first_unmatched_position: dict[str, int | str] | None = None

    def compare_row(
        self,
        row: int,
        cols1: NDArray[np.int32],
        vals1: NDArray[np.float64],
        cols4: NDArray[np.int32],
        vals4: NDArray[np.float64],
        tolerance: float,
    ) -> None:
        columns = cols1
        if not np.array_equal(cols1, cols4):
            columns, idx1, idx4 = np.intersect1d(cols1, cols4, assume_unique=True, return_indices=True)
            self.positions_only_mpi1 += cols1.size - columns.size
            self.positions_only_mpi4 += cols4.size - columns.size
            if self.first_unmatched_position is None:
                col = int(np.setxor1d(cols1, cols4, assume_unique=True)[0])
                layout = "mpi1" if col in cols1 else "mpi4"
                self.first_unmatched_position = {"row": row, "column": col, "only_in": layout}
            vals1, vals4 = vals1[idx1], vals4[idx4]

        self.compared_elements += columns.size
        differences = np.abs(vals1 - vals4)
        worst = int(np.argmax(differences))  # Both rows have the same diagonal position.
        max_difference = float(differences[worst])
        if max_difference == 0.0:
            return
        self.different_values += int(np.count_nonzero(differences))
        self.values_above_tolerance += int(np.count_nonzero(differences > tolerance))
        if max_difference > self.max_abs_difference_ha:
            self.max_abs_difference_ha = max_difference
            self.max_difference = {
                "row": row, "column": int(columns[worst]),
                "mpi1_ha": float(vals1[worst]), "mpi4_ha": float(vals4[worst]),
            }


class Residuals:
    def __init__(self, mixing: Mixing):
        self.mixing = mixing
        self.hc = np.zeros_like(mixing.coefficients)
        self.matrix_norm_squared = 0.0

    def accumulate(self, row: int, columns: NDArray[np.int32], values: NDArray[np.float64]) -> None:
        csf = row - 1
        partners = columns[:-1] - 1
        off_diagonal = values[:-1]
        diagonal = float(values[-1])
        coefficients = self.mixing.coefficients
        local = coefficients[:, csf]
        # Off-diagonal entries contribute to both components of Hc. Diagonals contribute once.
        self.hc[:, csf] += diagonal * local + np.sum(coefficients[:, partners] * off_diagonal, axis=1)
        self.hc[:, partners] += local[:, None] * off_diagonal
        self.matrix_norm_squared += diagonal * diagonal + 2.0 * float(np.dot(off_diagonal, off_diagonal))

    def report(self, tolerance: float) -> dict[str, Any]:
        vectors = self.mixing.coefficients
        matrix_norm = math.sqrt(self.matrix_norm_squared)
        roots = []
        for root, energy, vector, hc in zip(ROOTS, self.mixing.energies, vectors, self.hc, strict=True):
            residual = hc - energy * vector
            vector_norm = float(np.linalg.norm(vector))
            residual_norm = float(np.linalg.norm(residual))
            denominator = (matrix_norm + abs(float(energy))) * vector_norm
            if vector_norm == 0.0 or denominator == 0.0 or not all(map(math.isfinite, (residual_norm, denominator))):
                raise ValueError(f"root {root}: cannot normalize the residual with these matrix and vector norms")
            normalized = residual_norm / denominator
            worst_csf = int(np.argmax(np.abs(residual)))
            roots.append({
                "root": root, "energy_ha": float(energy), "coefficient_norm": vector_norm,
                "residual_l2_ha": residual_norm, "normalized_residual": normalized,
                "max_abs_residual_ha": abs(float(residual[worst_csf])), "max_residual_csf": worst_csf + 1,
                "passed": normalized <= tolerance,
            })
        return {
            "matrix_frobenius_norm_ha": matrix_norm,
            "max_abs_gram_error": float(np.max(np.abs(vectors @ vectors.T - np.eye(len(ROOTS))))),
            "roots": roots,
        }


def verify(args: argparse.Namespace) -> dict[str, Any]:
    mixes = [read_mixing(path) for path in (args.mpi1_mix, args.mpi4_mix)]
    basis = mixes[0].basis
    if mixes[1].basis != basis:
        raise ValueError("mixing streams have different basis identities")
    if args.expected_basis_sha256 is not None and basis.sha256 != args.expected_basis_sha256:
        raise ValueError(f"basis SHA-256 {basis.sha256} differs from the expected digest")

    comparison = MatrixComparison()
    residual1, residual4 = (Residuals(mix) for mix in mixes)
    with ExitStack() as stack:
        stream = stack.enter_context(args.mpi1_restart.open("rb", buffering=1 << 20))
        mpi1 = Restart(args.mpi1_restart, stream, basis, 1, mpi=True)
        mpi4 = []
        for path in args.mpi4_restart:
            stream = stack.enter_context(path.open("rb", buffering=1 << 20))
            mpi4.append(Restart(path, stream, basis, 4, mpi=True))
        mpi4.sort(key=lambda shard: shard.rank)
        if [shard.rank for shard in mpi4] != list(range(4)):
            raise ValueError("expected MPI 4-rank restart shards for ranks 0, 1, 2 and 3 exactly once")
        if len({shard.run_id for shard in mpi4}) != 1:
            raise ValueError("MPI 4-rank restart shards belong to different runs")
        for shard in mpi4:
            if shard.settings_sha256 != mpi1.settings_sha256:
                raise ValueError(
                    f"{shard.path}: stored nuclear, Hamiltonian, grid or orbital records differ from {mpi1.path}"
                )

        for row in range(1, basis.csfs + 1):
            cols1, vals1 = mpi1.read_row(row)
            cols4, vals4 = mpi4[(row - 1) % 4].read_row(row)
            comparison.compare_row(row, cols1, vals1, cols4, vals4, args.matrix_atol)
            residual1.accumulate(row, cols1, vals1)
            residual4.accumulate(row, cols4, vals4)
        for shard in [mpi1, *mpi4]:
            if shard.stream.read(1):
                shard.fail("unexpected data after the final matrix row")

    matrix = asdict(comparison)
    matrix["mpi1_elements"] = mpi1.entries
    matrix["mpi4_elements"] = sum(shard.entries for shard in mpi4)
    matrix["expected_elements_per_layout"] = args.expected_elements
    matrix["passed"] = (
        comparison.positions_only_mpi1 == comparison.positions_only_mpi4 == comparison.values_above_tolerance == 0
        and (args.expected_elements is None or mpi1.entries == matrix["mpi4_elements"] == args.expected_elements)
    )
    layouts = {}
    for label, mix_path, residual, shards in (
        ("mpi1", args.mpi1_mix, residual1, [mpi1]), ("mpi4", args.mpi4_mix, residual4, mpi4)
    ):
        layouts[label] = residual.report(args.residual_tol) | {
            "mixing_file": str(mix_path),
            "shards": [{"rank": shard.rank, "path": str(shard.path), "rows": shard.rows, "elements": shard.entries}
                       for shard in shards],
        }
    passed = matrix["passed"] and all(root["passed"] for layout in layouts.values() for root in layout["roots"])
    return {
        "passed": passed, "basis": asdict(basis), "block": {"index": 1, "two_j": 0, "parity": 1},
        "restart_settings_sha256": mpi1.settings_sha256,
        "matrix_atol_ha": args.matrix_atol, "normalized_residual_tolerance": args.residual_tol,
        "matrix": matrix, "layouts": layouts,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mpi1-restart", type=Path, required=True, metavar="FILE")
    parser.add_argument("--mpi4-restart", type=Path, required=True, metavar="FILE", nargs=4,
                        help="four restart shards in any order")
    parser.add_argument("--mpi1-mix", type=Path, required=True, metavar="FILE")
    parser.add_argument("--mpi4-mix", type=Path, required=True, metavar="FILE")
    parser.add_argument("--expected-basis-sha256", help="expected lowercase SHA-256 of the V3 basis descriptor")
    parser.add_argument("--expected-elements", type=int, help="expected number of stored triangle entries per layout")
    parser.add_argument("--matrix-atol", type=float, default=0.0, help="absolute matrix tolerance in Ha (default: 0)")
    parser.add_argument("--residual-tol", type=float, required=True, help="maximum dimensionless residual per root")
    args = parser.parse_args()
    if args.expected_basis_sha256 is not None and not re.fullmatch(r"[0-9a-f]{64}", args.expected_basis_sha256):
        parser.error("--expected-basis-sha256 must be 64 lowercase hexadecimal digits")
    if args.expected_elements is not None and args.expected_elements < 1:
        parser.error("--expected-elements must be positive")
    if not all(math.isfinite(tol) and tol >= 0 for tol in (args.matrix_atol, args.residual_tol)):
        parser.error("tolerances must be finite and nonnegative")

    try:
        with np.errstate(over="raise", invalid="raise"):
            report = verify(args)
        print(json.dumps(report, indent=2, allow_nan=False))
    except (OSError, ValueError, struct.error, FloatingPointError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
    return 0 if report["passed"] else 1


if __name__ == "__main__":
    raise SystemExit(main())

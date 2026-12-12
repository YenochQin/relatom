"""Prepare the common principal submatrix for another fixed-orbital RCI run."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import sqlite3
import struct
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
from basis_reuse import (
    Basis,
    checked_common_rows,
    checked_range,
    digest,
    match_descriptors,
    require,
)
from numpy.typing import NDArray
from verify_rci_restart_matrix import (
    BLOCK_HEADER,
    MIX_BLOCK,
    MIX_HEADER,
    MIX_LEVEL,
    RECORD_MARKER,
    RESTART_BASIS,
    RESTART_SIGNATURE,
    RestartRecords,
)

CUTOFF = 1.0e-12
# GRCISUB2 extends this header with flags, self-energy cutoff and the matched source block settings.
# Entries retain their stored diagonal convention; the target computes its own separated Breit shift.
PACKAGE_HEADER = struct.Struct("=8s64s64s2d2i")
ENTRY = struct.Struct("=id")


@dataclass(frozen=True)
class Corrections:
    flags: int = 0
    principal_cutoff: int = 0
    # Per source block: int8 full-shell flags followed by actual binary64 orbital self-energies.
    blocks: tuple[bytes, ...] = ()

    @classmethod
    def read(
        cls, path: Path, checksum: str, basis_id: str, orbital_count: int, block_count: int, generation: int
    ) -> Corrections:
        raw = path.read_bytes()
        require(hashlib.sha256(raw).hexdigest() == checksum, f"correction settings checksum mismatch: {path}")
        header = struct.Struct("<8s64sq4i")
        magic, identity, batch, flags, cutoff, orbitals, blocks = header.unpack_from(raw)
        require(
            (magic, identity, batch, orbitals, blocks)
            == (
                b"GRCIOPS1",
                basis_id.encode(),
                generation,
                orbital_count,
                block_count,
            )
            and 0 < flags < 32,
            "invalid source correction metadata",
        )
        require((0 <= cutoff <= 8) if flags & 16 else cutoff == 0, "unexpected self-energy cutoff")
        stride = 9 * orbitals
        require(len(raw) == header.size + stride * blocks, "invalid correction table size")
        tables = tuple(raw[i : i + stride] for i in range(header.size, len(raw), stride))
        for table in tables:
            shells = np.frombuffer(table, "i1", orbitals)
            energies = np.frombuffer(table, "<f8", orbitals, orbitals)
            require(
                np.all((shells == 0) | (shells == 1)) and (flags & 1 or not shells.any()),
                "invalid Breit shell flags",
            )
            require(
                np.isfinite(energies).all() and (flags & 16 or not energies.any()),
                "invalid orbital self-energies",
            )
        return cls(flags, cutoff, tables)


@dataclass(frozen=True)
class Receipt:
    rank: int
    ranks: int
    generation: int
    accuracy: float
    sha256: str
    corrections: Corrections
    settings_sha256: str | None
    mixing_sha256: str | None

    @property
    def restart_cutoff(self) -> int:
        return self.corrections.principal_cutoff if self.corrections.flags & 16 else -1

    def read_run_id(self, reader: RestartRecords, electrons: int, csfs: int, orbitals: int,
                    blocks: int, basis: bytes) -> bytes:
        # A single supplied shard may come from either serial RCI or a one-rank MPI job.
        return reader.read_identity(electrons, csfs, orbitals, blocks, basis, self.restart_cutoff,
                                    mpi=True if self.ranks > 1 else None)

    @classmethod
    def read(cls, restart: Path, basis_id: str, orbitals: int, blocks: int) -> Receipt:
        lines = Path(str(restart) + ".source").read_text(encoding="ascii").splitlines()
        signature = lines[0] if lines else ""
        require(
            len(lines) >= 6
            and signature in ("GRASP-RCI-DC-2", "GRASP-RCI-CORR-2")
            and lines[1] == basis_id
            and lines[-1] == "complete",
            f"incompatible completed RCI source for {restart}",
        )
        corrected = signature == "GRASP-RCI-CORR-2"
        rank, ranks, generation = map(int, lines[2].split())
        require(len(lines) == 6 + corrected + (rank == 0), f"incomplete source receipt for {restart}")
        mixing_digest = lines[-2] if rank == 0 else None
        if mixing_digest is not None:
            require(re.fullmatch("[a-f0-9]{64}", mixing_digest) is not None, "invalid mixing checksum")
        cutoff, accuracy = map(float, lines[3].split())
        require(
            0 <= rank < ranks
            and cutoff == CUTOFF
            and math.isfinite(accuracy)
            and accuracy > 0
            and re.fullmatch("[a-f0-9]{64}", lines[4]) is not None,
            f"invalid source receipt for {restart}",
        )
        corrections = (
            Corrections.read(Path(str(restart) + ".settings"), lines[5], basis_id, orbitals, blocks, generation)
            if corrected
            else Corrections()
        )
        return cls(
            rank, ranks, generation, accuracy, lines[4], corrections, lines[5] if corrected else None,
            mixing_digest,
        )


def sealed_shards(paths: list[Path], basis_id: str, orbitals: int, blocks: int) -> list[tuple[Path, Receipt]]:
    require(bool(paths), "missing RCI restart shards")
    sources = [(path, Receipt.read(path, basis_id, orbitals, blocks)) for path in paths]
    first = sources[0][1]
    require(
        len(sources) == first.ranks
        and len({s.rank for _, s in sources}) == first.ranks
        and all(
            (s.ranks, s.generation, s.accuracy) == (first.ranks, first.generation, first.accuracy)
            for _, s in sources
        ),
        "missing, duplicate or mixed-generation RCI source shards",
    )
    require(
        all(s.corrections == first.corrections for _, s in sources),
        "inconsistent corrections across source ranks",
    )
    return sources


def verify_source(descriptor: Path, mixing: Path, restarts: list[Path]) -> None:
    """Verify a completed source without preparing a new submatrix or launching RCI."""
    basis_id = digest(descriptor)
    with mixing.open("rb") as stream:
        tag, electrons, orbitals, blocks, csfs, levels, basis = MIX_HEADER.unpack(stream.read(MIX_HEADER.size))
        require(
            tag == b"CSF--MIX"
            and basis == basis_id.encode()
            and min(electrons, orbitals, blocks, csfs, levels) > 0,
            "incomplete mixing stream or different source basis",
        )
        position = MIX_HEADER.size + MIX_BLOCK.size * blocks + MIX_LEVEL.size * levels
        row_count = level_count = 0
        for _ in range(blocks):
            two_j, parity, rows, roots, first, offset = MIX_BLOCK.unpack(stream.read(MIX_BLOCK.size))
            require(
                two_j >= 0
                and parity in (-1, 1)
                and 0 < roots <= rows
                and first == level_count
                and offset == position,
                "invalid source mixing block directory",
            )
            level_count += roots
            row_count += rows
            position += 8 * rows * roots
        require(
            (row_count, level_count, position) == (csfs, levels, os.fstat(stream.fileno()).st_size),
            "incomplete source mixing payload",
        )
        sources = sealed_shards(restarts, basis_id, orbitals, blocks)
        expected = next(receipt.mixing_sha256 for _, receipt in sources if receipt.rank == 0)
        stream.seek(0)
        require(hashlib.file_digest(stream, "sha256").hexdigest() == expected, "source mixing checksum mismatch")
    run_ids = set()
    for path, receipt in sources:
        with path.open("rb") as stream:
            reader = RestartRecords(path, stream)
            run_ids.add(receipt.read_run_id(reader, electrons, csfs, orbitals, blocks, basis))
            require(len(run_ids) == 1, "RCI restart shards belong to different runs")
            stream.seek(0)
            require(
                hashlib.file_digest(stream, "sha256").hexdigest() == receipt.sha256,
                f"source restart checksum mismatch: {path}",
            )


def matrix_mapping(
    match: dict[str, Any], source: Basis, target: Basis
) -> tuple[dict[int, tuple[int, NDArray[np.int32]]], list[NDArray[np.int8]]]:
    require(
        match["format"] == "rcsfs.basis-match.v1"
        and match["index_base"] == 0
        and match["method"] in ("exact", "full_pool", "lbl_prefix"),
        "expected a verified row-level CSF match",
    )
    require(
        (source.core, source.peel, source.electrons) == (target.core, target.peel, target.electrons),
        "fixed-orbital reuse requires identical ordered core and peel tables and electron count",
    )
    common = [np.zeros(b["length"], dtype=np.int8) for b in target.blocks]
    maps = {}
    seen_source: set[int] = set()
    seen_target: set[int] = set()
    for block in match["blocks"]:
        old = checked_range(block, "source", source, seen_source)
        new = checked_range(block, "target", target, seen_target)
        rows = block["rows"]
        if rows["kind"] == "recompute":
            print(f"Recomputing block {new}: {rows['reason']}")
            continue
        old_size = 0 if old is None else source.blocks[old]["length"]
        new_size = 0 if new is None else target.blocks[new]["length"]
        if match["method"] == "lbl_prefix":
            require(
                rows["kind"] == "prefix" and rows["common_prefix_rows"] == old_size <= new_size,
                "invalid LBL prefix for fixed-orbital reuse",
            )
            if old is not None and new is not None:
                maps[old] = (new, np.arange(old_size + 1, dtype=np.int32))
                common[new][:old_size] = 1
            continue
        require(rows["kind"] == "rows", "expected exact or pool row identities")
        pairs = checked_common_rows(rows, old_size, new_size)
        if old is None or new is None:
            continue
        target_row = np.zeros(old_size + 1, dtype=np.int32)
        for src, dst in pairs:
            target_row[src + 1] = dst + 1
            common[new][dst] = 1
        maps[old] = (new, target_row)
    require(
        len(seen_source) == len(source.blocks) and len(seen_target) == len(target.blocks),
        "incomplete block table",
    )
    return maps, common


def expected_target_header(reader: RestartRecords, source: Basis, target: Basis, receipt: Receipt) -> tuple[str, bytes]:
    """Bind target physics and basis while preserving the native identity for source batch validation."""
    flags = receipt.corrections.flags
    expected = hashlib.sha256()

    def append(payload: bytes) -> None:
        marker = RECORD_MARKER.pack(len(payload))
        expected.update(marker)
        expected.update(payload)
        expected.update(marker)

    run_id = receipt.read_run_id(reader, source.electrons, sum(b["length"] for b in source.blocks),
                                 len(source.core + source.peel), len(source.blocks), source.identifier.encode())
    append(RESTART_SIGNATURE)
    append(RESTART_BASIS.pack(target.electrons, sum(b["length"] for b in target.blocks),
                              len(target.core + target.peel), len(target.blocks), receipt.restart_cutoff,
                              bytes(16), target.identifier.encode()))
    nuclear_charge_mass = reader.record(16)
    require(len(nuclear_charge_mass) == 16, "invalid nuclear charge or mass")
    append(nuclear_charge_mass)
    nuclear = reader.record(20)
    require(
        len(nuclear) in (4, 20) and len(nuclear) == 4 + 8 * struct.unpack_from("<i", nuclear)[0],
        "invalid nuclear record",
    )
    append(nuclear)
    potential = reader.record(1 << 26)
    (grid_points,) = struct.unpack_from("<i", potential)
    require(grid_points > 0 and len(potential) == 8 + 8 * grid_points, "invalid nuclear potential")
    append(potential)
    old_sizes = [b["length"] for b in source.blocks]
    new_sizes = [b["length"] for b in target.blocks]

    def layout(blocks: int) -> struct.Struct:
        return struct.Struct(f"<di{blocks}iidiii")

    options = layout(len(old_sizes))
    speed, first, *rest = options.unpack(reader.record(options.size))
    breit, frequency, vacuum, normal, specific = rest[len(old_sizes) :]
    require(
        first == 0
        and rest[: len(old_sizes)] == old_sizes
        and math.isfinite(frequency)
        and (flags & 15)
        == sum(1 << i for i, enabled in enumerate((breit, vacuum, normal, specific)) if enabled),
        "source interaction partition or corrections are incompatible",
    )
    append(layout(len(new_sizes)).pack(speed, first, *new_sizes, breit, frequency, vacuum, normal, specific))
    grid_bytes = 24 * (grid_points + 11)
    grid = reader.record(grid_bytes)
    require(len(grid) == grid_bytes, "invalid radial grid")
    append(grid)
    for _ in source.core + source.peel:
        orbital = reader.record(28)
        (tail,) = struct.unpack_from("<i", orbital, 24)
        require(0 < tail <= grid_points, "invalid orbital extent")
        append(orbital)
        radial = reader.record(16 * tail)
        require(len(radial) == 16 * tail, "truncated P/Q orbital record")
        append(radial)
    return expected.hexdigest(), run_id


def collect_shard(
    path: Path,
    receipt: Receipt,
    source: Basis,
    target: Basis,
    maps: dict[int, tuple[int, NDArray[np.int32]]],
    database: sqlite3.Connection,
) -> tuple[str, bytes, list[float]]:
    shifts = []
    with path.open("rb") as stream:
        reader = RestartRecords(path, stream, checksum=True)
        target_header, run_id = expected_target_header(reader, source, target, receipt)
        for old, block in enumerate(source.blocks):
            size = block["length"]
            require(
                reader.record(16) == BLOCK_HEADER.pack(size, size, receipt.rank, receipt.ranks),
                "incorrect source block layout",
            )
            shift = 0.0
            for row in range(receipt.rank + 1, size + 1, receipt.ranks):
                partners, values, row_shift = reader.read_matrix_row(row)
                if row == 1 and receipt.corrections.flags & 1:
                    shift = row_shift
                require(row_shift == shift, "unexpected rank-local closed-shell Breit shift")
                require(
                    (np.abs(values[:-1]) > CUTOFF).all(), "unscreened off-diagonal entry in a sealed RCI source"
                )
                if old not in maps:
                    continue
                new, mapping = maps[old]
                target_row = int(mapping[row])
                if target_row == 0:
                    continue
                columns = mapping[partners]
                database.executemany(
                    "INSERT INTO elements VALUES (?,?,?,?)",
                    (
                        (new, max(target_row, int(col)), min(target_row, int(col)), float(value))
                        for col, value in zip(columns, values, strict=True)
                        if col
                    ),
                )
            shifts.append(shift)
        require(not stream.read(1), f"unexpected trailing restart records in {path}")
        require(
            reader.file_hash is not None and reader.file_hash.hexdigest() == receipt.sha256,
            f"source restart checksum mismatch: {path}",
        )
        return target_header, run_id, shifts


def write_block(
    stage: Path,
    block: int,
    mask: NDArray[np.int8],
    target: Basis,
    target_header: str,
    receipt: Receipt,
    source_block: int | None,
    database: sqlite3.Connection,
) -> None:
    path = stage / f"block-{block + 1}.bin"
    with path.open("wb") as stream:
        stream.write(
            PACKAGE_HEADER.pack(
                b"GRCISUB2" if receipt.corrections.flags else b"GRCISUB1",
                target.identifier.encode(),
                target_header.encode(),
                CUTOFF,
                receipt.accuracy,
                block + 1,
                len(mask),
            )
        )
        settings = receipt.corrections
        if settings.flags:
            stream.write(struct.pack("=ii", settings.flags, settings.principal_cutoff))
            stream.write(
                settings.blocks[source_block] if source_block is not None else bytes(len(settings.blocks[0]))
            )
        stream.write(mask.tobytes())
        offsets = np.zeros(len(mask) + 1, dtype="=i8")
        directory = stream.tell()
        stream.seek(offsets.nbytes, os.SEEK_CUR)
        for row, column, value in database.execute(
            "SELECT row,col,value FROM elements WHERE block=? ORDER BY row,col", (block,)
        ):
            offsets[row] += 1
            stream.write(ENTRY.pack(column, value))
        require(np.array_equal(offsets[1:] > 0, mask.astype(bool)), "incomplete common principal submatrix")
        np.cumsum(offsets, out=offsets)
        stream.seek(directory)
        stream.write(offsets.tobytes())
    path.with_suffix(".sha256").write_text(digest(path) + "\n", encoding="ascii")


def prepare(args: argparse.Namespace) -> None:
    require(not args.output.exists(), f"choose a new output directory: {args.output}")
    if any((args.pool, args.source_indices, args.target_indices)):
        require(
            all((args.pool, args.source_indices, args.target_indices)) and not args.block,
            "pool matching requires the pool and both published index files",
        )
        from ml_CSFs_selection_scripts.ml_csf_choosing.match_sampled_csfs import (
            match_sampled_rounds,
        )

        match = match_sampled_rounds(
            args.pool, args.source, args.source_indices, args.target, args.target_indices,
            source_header=args.source_header, target_header=args.target_header,
        )
    else:
        match = match_descriptors(
            args.source,
            args.source_header,
            args.target,
            args.target_header,
            args.rcsfs,
            args.output.parent,
            args.block,
        )
    source = Basis.read(args.source_header, match["source"])
    target = Basis.read(args.target_header, match["target"])
    maps, common = matrix_mapping(match, source, target)
    sources = sealed_shards(
        args.source_restart, source.identifier, len(source.core + source.peel), len(source.blocks)
    )
    first = sources[0][1]
    source_for_target = {new: old for old, (new, _) in maps.items()}
    with tempfile.TemporaryDirectory(dir=args.output.parent, prefix=".rci-matrix-") as work:
        stage = Path(work) / "output"
        stage.mkdir()
        database = sqlite3.connect(Path(work) / "matrix.sqlite")
        try:
            database.execute(
                "CREATE TABLE elements(block INTEGER,row INTEGER,col INTEGER,value REAL NOT NULL,"
                "PRIMARY KEY(block,row,col)) WITHOUT ROWID"
            )
            headers = set()
            run_ids = set()
            shifts = []
            for path, receipt in sources:
                header, run_id, rank_shifts = collect_shard(path, receipt, source, target, maps, database)
                run_ids.add(run_id)
                require(len(run_ids) == 1, "RCI restart shards belong to different runs")
                headers.add(header)
                if receipt.rank == 0:
                    shifts = rank_shifts
            require(len(headers) == 1, "ranks used different source physics or radial orbitals")
            target_header = headers.pop()
            for block, mask in enumerate(common):
                write_block(
                    stage, block, mask, target, target_header, first, source_for_target.get(block), database
                )
        finally:
            database.close()
        counts = [int(mask.sum()) for mask in common]
        (stage / "provenance.json").write_text(
            json.dumps(
                {
                    "match": match,
                    "source_restarts": [
                        {"rank": s.rank, "sha256": s.sha256, "settings_sha256": s.settings_sha256}
                        for _, s in sources
                    ],
                    "source_generation": first.generation,
                    "source_restart_run_id": run_ids.pop().hex(),
                    "expected_target_header_sha256": target_header,
                    "source_closed_shell_shifts_ha": shifts,
                    "correction_flags": first.corrections.flags,
                    "self_energy_principal_cutoff": first.corrections.principal_cutoff,
                    "matrix_cutoff": CUTOFF,
                    "working_tolerance": first.accuracy,
                    "common_rows_per_block": counts,
                },
                indent=2,
            )
            + "\n"
        )
        stage.rename(args.output)
    print(
        f"Prepared {sum(n * (n + 1) // 2 for n in counts)} common candidate pairs in {len(counts)} target blocks"
    )


def main() -> None:
    checking = sys.argv[1:2] == ["verify-source"]
    parser = argparse.ArgumentParser(
        description=verify_source.__doc__ if checking else __doc__,
        epilog=None
        if checking
        else "Use verify-source --help to check a completed source without preparing a package.",
    )
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument(
        "--source-restart", type=Path, nargs="+", required=True, help="all sealed serial or MPI restart shards"
    )
    if checking:
        parser.add_argument("--mixing", type=Path, required=True)
    else:
        for name in ("source-header", "target", "target-header", "output"):
            parser.add_argument("--" + name, type=Path, required=True)
        for name in ("pool", "source-indices", "target-indices"):
            parser.add_argument("--" + name, type=Path)
        parser.add_argument(
            "--block", action="append", default=[], help="explicit zero-based SOURCE=TARGET for exact matching"
        )
        parser.add_argument("--rcsfs", default="rcsfs")
    args = parser.parse_args(sys.argv[2:] if checking else None)
    try:
        if checking:
            verify_source(args.source, args.mixing, args.source_restart)
        else:
            prepare(args)
    except (
        OSError,
        RuntimeError,
        ValueError,
        ImportError,
        struct.error,
        sqlite3.Error,
        subprocess.CalledProcessError,
    ) as error:
        action = "verify sealed RCI source" if checking else "prepare cross-basis RCI matrix"
        parser.exit(1, f"Cannot {action}: {error}\n")


if __name__ == "__main__":
    main()

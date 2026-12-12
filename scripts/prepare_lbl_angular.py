"""Prepare verified spin-angular prefix columns for a target LBL calculation."""

from __future__ import annotations

import argparse
import json
import os
import re
import sqlite3
import struct
import subprocess
import tempfile
from collections.abc import Sequence
from pathlib import Path
from typing import Any

from basis_reuse import (
    Basis,
    checked_common_rows,
    checked_range,
    digest,
    match_descriptors,
    require,
)
from spin_angular_compare import Dataset, IndexedShard, orbitals

CUTOFF = 1.0e-10
RECORD = struct.Struct("=iiid")
HEADER = struct.Struct("=8s64s5id")


def exact_prefix(rows: dict[str, Any], source_size: int, target_size: int) -> int:
    common = checked_common_rows(rows, source_size, target_size)
    source_for_target = {target: source for source, target in common}
    prefix = 0
    while source_for_target.get(prefix) == prefix:
        prefix += 1
    return prefix


def block_prefixes(match: dict[str, Any], source: Basis, target: Basis) -> list[tuple[int | None, int]]:
    require(
        match["format"] == "rcsfs.basis-match.v1"
        and match["index_base"] == 0
        and match["method"] in ("lbl_prefix", "exact"),
        "expected verified zero-based LBL or exact matching",
    )
    require(
        source.core == target.core and source.electrons == target.electrons, "incompatible core or electrons"
    )
    result: list[tuple[int | None, int]] = [(None, 0)] * len(target.blocks)
    seen_source: set[int] = set()
    seen_target: set[int] = set()
    for block in match["blocks"]:
        source_index = checked_range(block, "source", source, seen_source)
        target_index = checked_range(block, "target", target, seen_target)
        if target_index is None:
            continue
        source_size = 0 if source_index is None else source.blocks[source_index]["length"]
        target_size = target.blocks[target_index]["length"]
        rows = block["rows"]
        if match["method"] == "lbl_prefix":
            prefix = rows["common_prefix_rows"]
            require(
                rows["kind"] == "prefix" and prefix == source_size and prefix <= target_size,
                "inconsistent common prefix length",
            )
        elif rows["kind"] == "recompute":
            prefix = 0
            print(f"Recompute target block {target_index + 1}: {rows['reason']}")
        else:
            require(rows["kind"] == "rows", "expected exact row mapping")
            prefix = exact_prefix(rows, source_size, target_size)
            if prefix < len(rows["common"]):
                print(
                    f"Target block {target_index + 1}: common rows outside its leading identity prefix use the kernel"
                )
        result[target_index] = (source_index, prefix)
    require(
        len(seen_source) == len(source.blocks) and len(seen_target) == len(target.blocks),
        "incomplete block mapping",
    )
    return result


def source_receipts(dataset: Dataset, source: Basis) -> tuple[int, dict[Path, str]]:
    h = dataset.header
    require(not (h.diag or h.lfordr or h.iccut), "source uses restricted interactions")
    require(
        h.basis_id == source.identifier
        and dataset.ncore == len(source.core)
        and h.nelec == source.electrons
        and h.nw == len(source.core + source.peel),
        "source MCP basis mismatch",
    )
    require(
        dataset.kmax == source.max_rank and dataset.ncfs == tuple(b["length"] for b in source.blocks),
        "source channel or block coverage differs from descriptor",
    )
    for block, label in zip(source.blocks, dataset.ids, strict=True):
        two_j = block["two_j"]
        expected = (f"{two_j}/2" if two_j % 2 else str(two_j // 2)) + ("+" if block["parity"] > 0 else "-")
        require(label == expected, "source MCP symmetry differs from descriptor")
    digests = {}
    radix = None
    for shard in dataset.shards:
        if isinstance(shard, IndexedShard):
            require(not any(shard.cutoffs), "indexed source uses ICCUT")
            paths = [shard.prefix]
        else:
            paths = [
                shard.prefix.with_name(f"{shard.prefix.name}.{unit}") for unit in range(30, dataset.kmax + 33)
            ]
        receipt = shard.prefix.with_name(shard.prefix.name + ".lbl-source")
        lines = receipt.read_text(encoding="ascii").splitlines()
        require(
            len(lines) == 4 + len(paths)
            and lines[:2] == ["GRASP-LBL-SOURCE-1", source.identifier]
            and lines[-1] == "complete",
            f"incomplete or incompatible source receipt {receipt}",
        )
        raw_radix, cutoff = lines[2].split()
        shard_radix = int(raw_radix)
        require(
            shard_radix > h.nw and float(cutoff) == CUTOFF and radix in (None, shard_radix),
            f"incompatible angular settings in {receipt}",
        )
        if isinstance(shard, IndexedShard):
            require(shard.radix == shard_radix, f"radix mismatch in {receipt}")
        radix = shard_radix
        for path, expected in zip(paths, lines[3:-1], strict=True):
            require(
                re.fullmatch("[0-9a-f]{64}", expected) is not None and digest(path) == expected,
                f"source checksum mismatch for {path}",
            )
            digests[path] = expected
    assert radix is not None
    return radix, digests


def remap_label(label: int, channel: int, radix: int, mapping: Sequence[int]) -> int:
    indices = [mapping[i - 1] for i in orbitals(label, channel, radix)]
    require(all(indices), "retained contribution uses an orbital absent from the target")
    if channel == 31:
        a, b = sorted(indices)
        result = a * radix + b
    else:
        a, b, c, d = indices
        ac, bd = sorted((min(a, c) * radix + max(a, c), min(b, d) * radix + max(b, d)))
        result = ac * radix * radix + bd
    require(result <= 2**31 - 1, "target packed orbital label exceeds int32")
    return result


def write_prefixes(
    directory: Path,
    dataset: Dataset,
    target: Basis,
    prefixes: list[tuple[int | None, int]],
    mapping: list[int],
    radix: int,
    database: sqlite3.Connection,
) -> None:
    # Transpose integral groups into columns on disk. Store only actual sparse entries and contributions.
    database.execute(
        "CREATE TABLE records (block INTEGER, col INTEGER, row INTEGER, channel INTEGER, label INTEGER, value REAL)"
    )
    insert = "INSERT INTO records VALUES (?, ?, ?, ?, ?, ?)"
    prefix_by_source = {
        source_index + 1: prefix for source_index, prefix in prefixes if source_index is not None
    }
    for block, size in enumerate(dataset.ncfs, 1):
        for shard in dataset.shards:
            pairs = shard.blocks[block - 1].pairs()
            pairs = pairs[pairs // (size + 1) <= prefix_by_source.get(block, 0)]
            database.executemany(insert, ((block, *divmod(int(pair), size + 1), 30, 0, 0.0) for pair in pairs))
    for channel in range(31, dataset.kmax + 33):
        for block, label, pairs, values in dataset.groups(channel, radix):
            width = dataset.ncfs[block - 1] + 1
            retained = pairs // width <= prefix_by_source.get(block, 0)
            if not retained.any():
                continue
            pairs, values = pairs[retained], values[retained]
            label = remap_label(label, channel, radix, mapping)
            database.executemany(
                insert,
                (
                    (block, *divmod(int(pair), width), channel, label, float(value))
                    for pair, value in zip(pairs, values, strict=True)
                ),
            )
    database.execute("CREATE INDEX by_column ON records(block, col, row, channel)")
    for t, (s, prefix) in enumerate(prefixes):
        path = directory / f"block-{t + 1}.bin"
        length = target.blocks[t]["length"]
        with path.open("wb") as stream:
            stream.write(
                HEADER.pack(
                    b"GLBLPRE1",
                    target.identifier.encode(),
                    t + 1,
                    length,
                    prefix,
                    radix,
                    target.max_rank,
                    CUTOFF,
                )
            )
            table = stream.tell()
            stream.seek(8 * (prefix + 1), os.SEEK_CUR)
            # The first entry is zero and each subsequent entry counts records through that column.
            ends = [0] * (prefix + 1)
            if s is not None:
                cursor = database.execute(
                    "SELECT col,row,channel,label,value FROM records WHERE block=? ORDER BY col,row,channel",
                    (s + 1,),
                )
                for count, (col, row, channel, label, value) in enumerate(cursor, 1):
                    stream.write(RECORD.pack(row, channel, label, value))
                    ends[col] = count
            stream.seek(table)
            for end in ends:
                stream.write(struct.pack("=q", end))
        path.with_suffix(".sha256").write_text(digest(path) + "\n", encoding="ascii")


def prepare(args: argparse.Namespace) -> None:
    require(not args.output.exists(), f"choose a new output directory: {args.output}")
    match = match_descriptors(args.source, args.source_header, args.target, args.target_header, args.rcsfs,
                              args.output.parent, args.block, args.manifest)
    source, target = (
        Basis.read(path, match[key])
        for key, path in (("source", args.source_header), ("target", args.target_header))
    )
    prefixes = block_prefixes(match, source, target)
    target_orbitals = target.core + target.peel
    mapping = []
    if any(prefix for _, prefix in prefixes):
        embeddings = match["orbitals"]
        require(embeddings is not None, "missing ordered orbital embedding")
        common_peel = embeddings["common_peel"]
        for side, basis in (("source", source), ("target", target)):
            embedding = embeddings[side + "_to_common"]
            require(
                embedding == sorted(set(embedding))
                and all(0 <= i < len(common_peel) for i in embedding)
                and [common_peel[i] for i in embedding] == basis.peel,
                f"incompatible {side} orbital embedding",
            )
        # A source-only shell is empty in all matched rows. Reject any retained coefficient that refers to it.
        target_index = {orb: index for index, orb in enumerate(target_orbitals, 1)}
        mapping = [target_index.get(orb, 0) for orb in source.core + source.peel]
        common_indices = [i for i in mapping if i]
        require(common_indices == sorted(set(common_indices)), "recoupling required")
    radix, checksums = source_receipts(Dataset(args.source_output), source)
    # Read structure from the same source generation bracketed by the two digest checks.
    dataset = Dataset(args.source_output)
    require(set(checksums) == set(dataset.paths), "source file set changed during preparation")
    require(radix > len(target_orbitals), "target orbitals exceed packing radix")
    with tempfile.TemporaryDirectory(dir=args.output.parent, prefix=".lbl-") as work:
        stage = Path(work) / "output"
        stage.mkdir()
        database = sqlite3.connect(Path(work) / "columns.sqlite")
        try:
            write_prefixes(stage, dataset, target, prefixes, mapping, radix, database)
        finally:
            database.close()
        for path, expected in checksums.items():
            require(digest(path) == expected, f"source changed while preparing columns: {path}")
        (stage / "provenance.json").write_text(
            json.dumps(
                {
                    "match": match,
                    "source_files": {str(p.relative_to(args.source_output)): v for p, v in checksums.items()},
                    "orbital_index_radix": radix,
                    "angular_coefficient_cutoff": CUTOFF,
                },
                indent=2,
            )
            + "\n"
        )
        stage.rename(args.output)
    print(
        f"Prepared {sum(m * (m + 1) // 2 for _, m in prefixes)} reusable pairs in {len(prefixes)} target blocks"
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("source", "source-header", "target", "target-header", "source-output", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--manifest", type=Path, help="legacy manifest only; current csfs-split headers are matched automatically")
    parser.add_argument("--block", action="append", default=[], help="exact matching: zero-based SOURCE=TARGET")
    parser.add_argument("--rcsfs", default="rcsfs")
    args = parser.parse_args()
    try:
        prepare(args)
    except (ValueError, OSError, subprocess.CalledProcessError, sqlite3.Error) as error:
        parser.exit(1, f"Cannot prepare LBL reuse: {error}\n")


if __name__ == "__main__":
    main()

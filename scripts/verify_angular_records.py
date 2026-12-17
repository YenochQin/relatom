#!/usr/bin/env python3
"""Independently verify pre-sort angular emission records against old spin-angular files.

The witness files are written by spin-angular/spin-angular_mpi with
--presort-records. This checker reconstructs canonical labels and sparse
positions from the raw pair-loop fields and compares the exact coefficient
bits, duplicates and intra-pair emission order with an independently decoded
MC2 or GMCPIDX1 data set. It does not call producer label encoders, position
recovery or group traversal routines.

See docs/implemented/design-0037-angular-presort-record-check.md for the
record format and comparison contract.
"""

from __future__ import annotations

import argparse
import math
import re
import struct
import sys
from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

from angular_report import emit_report

sys.path.insert(0, str(Path(__file__).resolve().parent))
try:
    import spin_angular_compare
except ModuleNotFoundError as exc:
    if exc.name and exc.name.split(".")[0] == "numpy":
        print("SKIP: angular record checker requires NumPy", file=sys.stderr)
        raise SystemExit(77) from exc
    raise

MAGIC = "# angular-presort-records v1"
HEADER = (
    "block,column_csf,row_csf,channel,orbital_a,orbital_b,orbital_c,orbital_d,"
    "multipole_rank,intra_pair_ordinal,coefficient_bits"
)
META_FIELDS = (
    "block", "csf_count", "rank", "rank_count", "orbital_count", "orbital_radix",
    "retained_columns", "initial_position",
)
REQUIRED_META = META_FIELDS[:-2]
MAX_LABEL = 2_147_483_647
RANK_FILE = re.compile(r"\.rank([0-9]{3,})\.csv$")


class RecordCheckError(ValueError):
    """Malformed witness, incompatible metadata or rejected logical reference."""


@dataclass(frozen=True)
class BlockMetadata:
    rank: int
    block: int
    csf_count: int
    rank_count: int
    orbital_count: int
    orbital_radix: int
    retained_columns: int = 0
    initial_position: int = 0


@dataclass(frozen=True)
class WitnessRecord:
    rank: int
    block: int
    column_csf: int
    row_csf: int
    channel: int
    orbital_a: int
    orbital_b: int
    orbital_c: int
    orbital_d: int
    multipole_rank: int
    intra_pair_ordinal: int
    coefficient_bits: int


@dataclass(frozen=True)
class ReconstructedRecord:
    rank: int
    block: int
    channel: int
    label: int
    column_csf: int
    row_csf: int
    local_position: int
    intra_pair_ordinal: int
    coefficient_bits: int


@dataclass
class BlockRecords:
    metadata: BlockMetadata
    records: list[WitnessRecord]


def parse_metadata(path: Path, line_number: int, text: str) -> BlockMetadata:
    values: dict[str, int] = {}
    for token in text.split():
        if "=" not in token:
            raise RecordCheckError(f"{path}:{line_number}: invalid metadata token {token!r}")
        key, raw = token.split("=", 1)
        if key not in META_FIELDS:
            raise RecordCheckError(f"{path}:{line_number}: unknown metadata field {key!r}")
        if key in values:
            raise RecordCheckError(f"{path}:{line_number}: duplicate metadata field {key!r}")
        try:
            values[key] = int(raw)
        except ValueError as error:
            raise RecordCheckError(f"{path}:{line_number}: invalid integer for {key!r}") from error
    missing = [key for key in REQUIRED_META if key not in values]
    if missing:
        raise RecordCheckError(f"{path}:{line_number}: missing metadata fields {missing}")
    for key in ("block", "csf_count", "rank_count", "orbital_count", "orbital_radix"):
        if values[key] < 1:
            raise RecordCheckError(f"{path}:{line_number}: {key} must be positive")
    if not 0 <= values["rank"] < values["rank_count"]:
        raise RecordCheckError(f"{path}:{line_number}: rank outside rank_count")
    for key in ("retained_columns", "initial_position"):
        if values.get(key, 0) < 0:
            raise RecordCheckError(f"{path}:{line_number}: {key} must be nonnegative")
    return BlockMetadata(
        values["rank"], values["block"], values["csf_count"], values["rank_count"],
        values["orbital_count"], values["orbital_radix"],
        values.get("retained_columns", 0), values.get("initial_position", 0),
    )


def parse_coefficient_bits(path: Path, line_number: int, text: str) -> int:
    if not re.fullmatch(r"[0-9a-fA-F]{16}", text):
        raise RecordCheckError(f"{path}:{line_number}: invalid 64-bit coefficient bits {text!r}")
    bits = int(text, 16)
    value = struct.unpack("<d", bits.to_bytes(8, "little"))[0]
    if not math.isfinite(value):
        raise RecordCheckError(f"{path}:{line_number}: non-finite coefficient bits")
    return bits


def record_files(paths: list[Path]) -> list[Path]:
    files: list[Path] = []
    for path in paths:
        if path.is_dir():
            discovered = sorted(item for item in path.glob("*.csv") if item.is_file())
            if not discovered:
                raise RecordCheckError(f"{path}: no record CSV files found")
            files.extend(discovered)
        elif path.is_file():
            files.append(path)
        else:
            raise RecordCheckError(f"{path}: no such record file or directory")
    return files


def read_records(paths: list[Path]) -> dict[tuple[int, int], BlockRecords]:
    blocks: dict[tuple[int, int], BlockRecords] = {}
    for path in record_files(paths):
        lines = path.read_text(encoding="ascii").splitlines()
        if len(lines) < 2 or lines[0].strip() != MAGIC:
            raise RecordCheckError(f"{path}: missing {MAGIC!r} signature")
        if lines[1].strip() != HEADER:
            raise RecordCheckError(f"{path}: unexpected CSV header")
        current: BlockMetadata | None = None
        file_rank: int | None = None
        file_rank_count: int | None = None
        expected_rank: int | None = None
        match = RANK_FILE.search(path.name)
        if match:
            expected_rank = int(match[1])
        for line_number, raw in enumerate(lines[2:], 3):
            line = raw.strip()
            if not line:
                continue
            if line.startswith("#"):
                current = parse_metadata(path, line_number, line[1:].strip())
                if expected_rank is not None and current.rank != expected_rank:
                    raise RecordCheckError(f"{path}:{line_number}: metadata rank differs from filename rank")
                if file_rank is None:
                    file_rank, file_rank_count = current.rank, current.rank_count
                elif (current.rank, current.rank_count) != (file_rank, file_rank_count):
                    raise RecordCheckError(f"{path}:{line_number}: metadata rank changed within file")
                key = (current.rank, current.block)
                if key in blocks:
                    raise RecordCheckError(f"{path}:{line_number}: duplicate metadata for rank {current.rank} block {current.block}")
                blocks[key] = BlockRecords(current, [])
                continue
            if current is None:
                raise RecordCheckError(f"{path}:{line_number}: record before block metadata")
            fields = line.split(",")
            if len(fields) != 11:
                raise RecordCheckError(f"{path}:{line_number}: expected 11 CSV fields")
            try:
                numbers = [int(field) for field in fields[:10]]
            except ValueError as error:
                raise RecordCheckError(f"{path}:{line_number}: invalid integer field") from error
            bits = parse_coefficient_bits(path, line_number, fields[10])
            record = WitnessRecord(current.rank, *numbers, bits)
            if record.block != current.block:
                raise RecordCheckError(f"{path}:{line_number}: record block differs from metadata")
            blocks[(current.rank, current.block)].records.append(record)
    if not blocks:
        raise RecordCheckError("no presort record blocks found")
    return blocks


def canonical_pair(first: int, second: int, metadata: BlockMetadata) -> int:
    if not (1 <= first <= metadata.orbital_count and 1 <= second <= metadata.orbital_count):
        raise RecordCheckError(f"rank {metadata.rank} block {metadata.block}: orbital outside basis")
    low, high = (first, second) if first <= second else (second, first)
    return low * metadata.orbital_radix + high


def reconstruct_label(record: WitnessRecord, metadata: BlockMetadata) -> int:
    if record.channel == 31:
        if record.orbital_a == record.orbital_b:
            raise RecordCheckError(
                f"rank {metadata.rank} block {metadata.block} column {record.column_csf} row {record.row_csf}: "
                "diagonal or equal-orbital T contribution"
            )
        if record.orbital_c != 0 or record.orbital_d != 0 or record.multipole_rank != 0:
            raise RecordCheckError("T contribution must carry zero V orbital fields and multipole rank")
        label = canonical_pair(record.orbital_a, record.orbital_b, metadata)
    elif record.channel >= 32:
        multipole_rank = record.channel - 32
        if record.multipole_rank != multipole_rank:
            raise RecordCheckError("multipole rank differs from V channel number")
        if (multipole_rank == 0 and record.orbital_a == record.orbital_c
                and record.orbital_b == record.orbital_d):
            raise RecordCheckError("direct monopole contribution must not be stored in V(0)")
        first_pair = canonical_pair(record.orbital_a, record.orbital_c, metadata)
        second_pair = canonical_pair(record.orbital_b, record.orbital_d, metadata)
        low, high = (first_pair, second_pair) if first_pair <= second_pair else (second_pair, first_pair)
        radix_squared = metadata.orbital_radix * metadata.orbital_radix
        label = low * radix_squared + high
    else:
        raise RecordCheckError(f"unsupported angular channel {record.channel}")
    if not 0 < label <= MAX_LABEL:
        raise RecordCheckError("packed integral label exceeds 32-bit signed capacity")
    return label


def validate_column(record: WitnessRecord, metadata: BlockMetadata, local_columns: int) -> None:
    rank, rank_count = metadata.rank, metadata.rank_count
    if record.column_csf <= rank or (record.column_csf - 1 - rank) % rank_count != 0:
        raise RecordCheckError(
            f"rank {rank} block {metadata.block}: column {record.column_csf} is not owned by this rank"
        )
    local_column = (record.column_csf - 1 - rank) // rank_count + 1
    if not metadata.retained_columns < local_column <= local_columns:
        raise RecordCheckError(
            f"rank {rank} block {metadata.block}: local column {local_column} outside "
            f"{metadata.retained_columns + 1}..{local_columns}"
        )
    if not 1 <= record.row_csf <= record.column_csf:
        raise RecordCheckError(
            f"rank {rank} block {metadata.block}: row {record.row_csf} outside lower triangle"
        )


def reconstruct_block(block: BlockRecords) -> tuple[dict[tuple[int, int], int], int, list[ReconstructedRecord]]:
    metadata = block.metadata
    local_columns = 0 if metadata.rank >= metadata.csf_count else (
        1 + (metadata.csf_count - 1 - metadata.rank) // metadata.rank_count
    )
    if metadata.retained_columns > local_columns:
        raise RecordCheckError(
            f"rank {metadata.rank} block {metadata.block}: retained columns exceed local columns"
        )
    # Merge the ordered emissions with mandatory diagonals. A sparse block
    # needs one pass over the records and owned columns, not the full triangle.
    positions: dict[tuple[int, int], int] = {}
    reconstructed: list[ReconstructedRecord] = []
    next_column = metadata.rank + 1 + metadata.retained_columns * metadata.rank_count
    position = metadata.initial_position
    previous: tuple[int, int] | None = None
    ordinal = 0
    for record in block.records:
        validate_column(record, metadata, local_columns)
        column, row = pair = (record.column_csf, record.row_csf)
        if pair != previous:
            if previous is not None and pair < previous:
                raise RecordCheckError(f"rank {metadata.rank} block {metadata.block}: pairs out of generation order")
            while next_column < column:
                position += 1
                positions[next_column, next_column] = position
                next_column += metadata.rank_count
            position += 1
            positions[pair] = position
            if row == column:
                next_column += metadata.rank_count
            previous = pair
            ordinal = 0
        ordinal += 1
        if record.intra_pair_ordinal != ordinal:
            raise RecordCheckError(
                f"rank {metadata.rank} block {metadata.block} column {column} row {row}: "
                f"intra-pair ordinal {record.intra_pair_ordinal}, expected {ordinal}"
            )
        reconstructed.append(ReconstructedRecord(
            metadata.rank, metadata.block, record.channel, reconstruct_label(record, metadata),
            column, row, position, ordinal, record.coefficient_bits,
        ))
    for column in range(next_column, metadata.csf_count + 1, metadata.rank_count):
        position += 1
        positions[column, column] = position
    return positions, position, reconstructed


def validate_against_structure(
    block: BlockRecords, shard: Any, pair_positions: dict[tuple[int, int], int],
    final_position: int,
) -> None:
    metadata = block.metadata
    sparse = shard.blocks[metadata.block - 1]
    boundary = int(sparse.ends[metadata.retained_columns - 1]) if metadata.retained_columns else 0
    if metadata.initial_position != boundary:
        raise RecordCheckError("retained sparse positions disagree with column boundary")
    if len(sparse.rows) != final_position:
        raise RecordCheckError(
            f"rank {metadata.rank} block {metadata.block}: old sparse positions {len(sparse.rows)} "
            f"differ from reconstructed {final_position}"
        )
    for (column, row), position in pair_positions.items():
        local = (column - metadata.rank - 1) // metadata.rank_count
        start = int(sparse.ends[local - 1]) if local else 0
        if not start < position <= int(sparse.ends[local]) or int(sparse.rows[position - 1]) != row:
            raise RecordCheckError(
                f"rank {metadata.rank} block {metadata.block}: reconstructed position {position} "
                f"for pair {(column, row)} disagrees with old sparse structure"
            )


def old_records_by_block(dataset: spin_angular_compare.Dataset, keyorb: int) -> dict[tuple[int, int], list[Any]]:
    records: dict[tuple[int, int], list[Any]] = defaultdict(list)
    for shard in dataset.shards:
        rank = shard.header.rank
        for record in dataset.ordered_records(shard, keyorb):
            records[(rank, record.block)].append(record)
    return records


def duplicate_statistics(
    reconstructed_by_block: dict[tuple[int, int], list[ReconstructedRecord]],
) -> dict[str, Any]:
    groups: dict[tuple[int, int, int, int, int], list[ReconstructedRecord]] = defaultdict(list)
    for reconstructed in reconstructed_by_block.values():
        for record in reconstructed:
            key = (record.rank, record.block, record.channel, record.label, record.local_position)
            groups[key].append(record)
    duplicates = []
    record_count = 0
    max_multiplicity = 0
    for key in sorted(groups):
        items = groups[key]
        if len(items) < 2:
            continue
        first = items[0]
        if any((item.column_csf, item.row_csf) != (first.column_csf, first.row_csf) for item in items):
            raise RecordCheckError(f"duplicate key {key} spans multiple CSF pairs")
        record_count += len(items)
        max_multiplicity = max(max_multiplicity, len(items))
        duplicates.append({
            "rank": key[0],
            "block": key[1],
            "channel": key[2],
            "label": key[3],
            "position": key[4],
            "column_csf": first.column_csf,
            "row_csf": first.row_csf,
            "count": len(items),
            "emission_order": [
                {"intra_pair_ordinal": item.intra_pair_ordinal,
                 "coefficient_bits": f"{item.coefficient_bits:016x}"}
                for item in items
            ],
        })
    return {
        "key_count": len(duplicates),
        "record_count": record_count,
        "max_multiplicity": max_multiplicity,
        "items": duplicates,
    }


def contribution_key(
    record: ReconstructedRecord | spin_angular_compare.OrderedRecord,
) -> tuple[int, int, int, int, int]:
    return record.channel, record.label, record.column_csf, record.row_csf, record.local_position


def check(
    dataset_path: Path,
    record_paths: list[Path],
    *,
    keyorb: int = 215,
    max_differences: int = 20,
    full_records: list[Path] | None = None,
) -> dict[str, Any]:
    if keyorb < 2:
        raise RecordCheckError("keyorb must be at least 2")
    if max_differences < 0:
        raise RecordCheckError("max_differences must be nonnegative")
    dataset = spin_angular_compare.load_dataset(dataset_path)
    if dataset.header.nw >= keyorb:
        raise RecordCheckError("orbital count must be less than keyorb")
    blocks = read_records(record_paths)
    full = read_records(full_records) if full_records else None
    if full is not None and full.keys() != blocks.keys():
        raise RecordCheckError("full reference rank/block set differs")
    has_prefix = any(block.metadata.retained_columns for block in blocks.values())
    shards = {shard.header.rank: shard for shard in dataset.shards}
    ranks = set(shards)
    if dataset.header.nprocs != len(shards):
        raise RecordCheckError("dataset rank count differs from loaded shards")
    metadata_by_key = {key: block.metadata for key, block in blocks.items()}
    if {meta.rank for meta in metadata_by_key.values()} != ranks:
        raise RecordCheckError("record metadata ranks differ from dataset shards")
    for (rank, block_index), metadata in metadata_by_key.items():
        if metadata.rank_count != dataset.header.nprocs:
            raise RecordCheckError(
                f"rank {rank} block {block_index}: rank_count {metadata.rank_count} "
                f"differs from dataset {dataset.header.nprocs}"
            )
        if metadata.orbital_count != dataset.header.nw:
            raise RecordCheckError(f"rank {rank} block {block_index}: orbital count differs from dataset")
        if metadata.orbital_radix != keyorb:
            raise RecordCheckError(f"rank {rank} block {block_index}: orbital radix differs from --keyorb")
        if not 1 <= metadata.block <= dataset.header.nblock:
            raise RecordCheckError(f"rank {rank}: block outside dataset")
        if metadata.csf_count != dataset.ncfs[metadata.block - 1]:
            raise RecordCheckError(f"rank {rank} block {block_index}: CSF count differs from dataset")
        shard = shards[rank]
        radix = getattr(shard, "radix", None)
        if radix is not None and radix != metadata.orbital_radix:
            raise RecordCheckError(f"rank {rank}: dataset label radix differs from witness metadata")
    for rank in ranks:
        for block_index in range(1, dataset.header.nblock + 1):
            if (rank, block_index) not in blocks:
                raise RecordCheckError(f"missing block metadata for rank {rank} block {block_index}")
    reconstructed_by_block: dict[tuple[int, int], list[ReconstructedRecord]] = {}
    for key in sorted(blocks):
        block = blocks[key]
        pair_positions, final_position, reconstructed = reconstruct_block(block)
        validate_against_structure(block, shards[block.metadata.rank], pair_positions, final_position)
        if full is not None:
            expected = replace(block.metadata, retained_columns=0, initial_position=0)
            if full[key].metadata != expected:
                raise RecordCheckError(f"rank/block {key}: incompatible full reference metadata")
            positions, end, emitted = reconstruct_block(full[key])
            validate_against_structure(full[key], shards[expected.rank], positions, end)
            # Only the full generation can witness the prefix. Keep the actual
            # reuse run's own emissions for every newly generated column.
            prefix = [item for item in emitted if item.local_position <= block.metadata.initial_position]
            reconstructed = prefix + reconstructed
        reconstructed_by_block[key] = reconstructed
    old_by_block = old_records_by_block(dataset, keyorb)
    differences: list[dict[str, Any]] = []
    difference_count = 0
    order_difference_count = 0
    retained_prefix_records = 0
    compared = 0
    prefix_status = "not_applicable"
    if has_prefix:
        prefix_status = "equal" if full is not None else "unverified"
    content_status = "equal"
    order_status = "equal"

    def add_difference(item: dict[str, Any]) -> None:
        nonlocal difference_count
        difference_count += 1
        if len(differences) < max_differences:
            differences.append(item)

    for key in sorted(set(reconstructed_by_block) | set(old_by_block)):
        if key not in reconstructed_by_block:
            # Every block/rank has metadata from the producer; keep this guard explicit.
            raise RecordCheckError(f"old data contains unverified rank/block {key}")
        metadata = blocks[key].metadata
        reference = reconstructed_by_block[key]
        old_all = old_by_block.get(key, [])
        if metadata.initial_position > 0 or metadata.retained_columns > 0:
            if full is None:
                old = [record for record in old_all if record.local_position > metadata.initial_position]
            else:
                old = old_all
            retained_prefix_records += sum(
                1 for record in old_all if record.local_position <= metadata.initial_position
            )
        else:
            old = old_all
        reference_by_key: dict[tuple[int, int, int, int, int], list[int]] = defaultdict(list)
        for record in reference:
            reference_by_key[contribution_key(record)].append(record.coefficient_bits)
        old_by_key: dict[tuple[int, int, int, int, int], list[int]] = defaultdict(list)
        for record in old:
            old_by_key[contribution_key(record)].append(int(record.coefficient_bits))
        for record_key in sorted(set(reference_by_key) | set(old_by_key)):
            reference_bits = reference_by_key.get(record_key, [])
            old_bits = old_by_key.get(record_key, [])
            if reference_bits == old_bits:
                continue
            if record_key[-1] <= metadata.initial_position:
                prefix_status = "different"
            order_status = "different"
            location = {
                "rank": metadata.rank, "block": metadata.block,
                "channel": record_key[0], "label": record_key[1],
                "column_csf": record_key[2], "row_csf": record_key[3],
                "local_position": record_key[4],
            }
            expected_counts, actual_counts = Counter(reference_bits), Counter(old_bits)
            if expected_counts == actual_counts:
                order_difference_count += 1
                add_difference({
                    **location, "type": "reordered",
                    "reference_bits": [f"{bits:016x}" for bits in reference_bits],
                    "old_bits": [f"{bits:016x}" for bits in old_bits],
                })
                continue
            content_status = "different"
            for kind, counts in (("missing", expected_counts - actual_counts), ("extra", actual_counts - expected_counts)):
                for bits in counts.elements():
                    add_difference({**location, "type": kind, "coefficient_bits": f"{bits:016x}"})
        compared += len(reference)
    status = "equal" if content_status == "equal" and order_status == "equal" else "different"
    if status == "equal" and prefix_status == "unverified":
        status = "incomplete"
    duplicates = duplicate_statistics(reconstructed_by_block)
    return {
        "status": status,
        "content_status": content_status,
        "order_status": order_status,
        "difference_count": difference_count,
        "order_difference_count": order_difference_count,
        "differences": differences,
        "compared_records": compared,
        "retained_prefix_records": retained_prefix_records,
        "retained_prefix_status": prefix_status,
        "coverage": "generated_only" if prefix_status == "unverified" else "all_columns",
        "blocks": [
            {
                "rank": blocks[key].metadata.rank,
                "block": blocks[key].metadata.block,
                "records": len(blocks[key].records),
                "retained_columns": blocks[key].metadata.retained_columns,
                "initial_position": blocks[key].metadata.initial_position,
            }
            for key in sorted(blocks)
        ],
        "duplicates": duplicates,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path, help="old MC2 directory/file or GMCPIDX1 root/rank map")
    parser.add_argument("records", type=Path, nargs="+", help="presort record CSV file(s) or directories")
    parser.add_argument("--full-records", type=Path, nargs="+", help="same-layer full-generation witnesses")
    parser.add_argument("--keyorb", type=int, default=215)
    parser.add_argument("--max-differences", type=int, default=20)
    parser.add_argument("--json", type=Path, help="also save the JSON report")
    args = parser.parse_args(argv)
    try:
        report = check(
            args.dataset, args.records, keyorb=args.keyorb, max_differences=args.max_differences,
            full_records=args.full_records,
        )
        emit_report(report, args.json)
    except (RecordCheckError, spin_angular_compare.SpinAngularError, OSError, ValueError) as exc:
        parser.exit(2, f"error: {exc}\n")
    return 0 if report["status"] == "equal" else 1


if __name__ == "__main__":
    sys.exit(main())

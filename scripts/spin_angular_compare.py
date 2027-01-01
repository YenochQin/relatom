#!/usr/bin/env python3
"""Validate, inspect, export and compare sorted GRASP rangular spin-angular coefficient files.

NumPy handles coefficient arrays in batches. No GRASP executable is needed.
See docs/implemented/design-0024-mcp-compare.md for the format and comparison contract.
"""

from __future__ import annotations

import argparse
import heapq
import json
import math
import re
import struct
import sys
import time
from collections.abc import Iterator, Mapping
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, NoReturn

from angular_report import emit_report
from angular_window_data import decode_windows

import numpy as np
from numpy.typing import NDArray

Array = NDArray[Any]
CHUNK = 1_000_000
SPARSE_SHARD_NAME = re.compile(r"mpi_([0-9]{3,})\.spin-angular")
SPARSE_HEADER_FIELDS = (
    "magic", "basis_sha256", "header_size", "entry_size", "segment_capacity",
    "order_kind", "rank", "rank_count", "orbital_radix", "max_multipole_rank",
    "generation", "block_count", "csf_count", "orbital_count", "electron_count",
    "core_subshell_count", "block_table_start", "footer_start",
    "cutoff", "interaction_flags", "angular_convention",
)
SPARSE_BLOCK_FIELDS = (
    "two_j", "parity", "csf_count", "cutoff", "local_columns", "sparse_positions",
    "group_count", "contribution_count", "sparse_offset", "data_offset",
    "directory_offset", "block_end",
)
ANGULAR_CONVENTION = 2
ANGULAR_CUTOFF = 1.0e-12
SPARSE_HEADER = struct.Struct("<8s64s8i6q2q d2i".replace(" ", ""))
SPARSE_BLOCK_ENTRY = struct.Struct("<2i2q4q4q")
SPARSE_FOOTER = struct.Struct("<2q8s")
SPARSE_MAGIC = b"ANG-CSFS"
SPARSE_FOOTER_MAGIC = b"ANG-DONE"
MAX_LOCAL_POSITION = 2_147_483_646


class SpinAngularError(ValueError):
    """Invalid, incomplete or unsupported spin-angular data."""


@dataclass(frozen=True)
class Header:
    nblock: int
    rank: int
    nprocs: int
    nelec: int
    ncf: int
    nw: int
    diag: bool
    iccut: int
    lfordr: bool
    basis_id: str

    def semantics(self) -> tuple[Any, ...]:
        return (
            self.nblock,
            self.nelec,
            self.ncf,
            self.nw,
            self.diag,
            self.iccut,
            self.lfordr,
        )


@dataclass
class SparseBlock:
    ncf: int
    rank: int
    nprocs: int
    ends: Array
    rows: Array

    def columns(self, positions: Array) -> Array:
        return (
            np.searchsorted(self.ends, positions, side="right") * self.nprocs
            + self.rank
            + 1
        )

    def pairs(self) -> Array:
        result = np.empty(self.rows.size, dtype=np.int64)
        for start in range(0, self.rows.size, CHUNK):
            stop = min(start + CHUNK, self.rows.size)
            cols = self.columns(np.arange(start, stop, dtype=np.int64))
            result[start:stop] = cols * (self.ncf + 1) + self.rows[start:stop]
        return result


@dataclass
class Shard:
    prefix: Path
    header: Header
    blocks: list[SparseBlock]


@dataclass(frozen=True)
class OrderedRecord:
    """One contribution in the producer's stored order for a single shard."""

    block: int
    channel: int
    label: int
    column_csf: int
    row_csf: int
    local_position: int
    group_ordinal: int
    coefficient_bits: int

    def fields(self) -> tuple[int, ...]:
        return (
            self.block, self.channel, self.label, self.column_csf, self.row_csf,
            self.local_position, self.group_ordinal, self.coefficient_bits,
        )

    def export(self, rank: int) -> dict[str, Any]:
        return {
            "kind": "record",
            "rank": rank,
            "block": self.block,
            "channel": self.channel,
            "integral_kind": "T" if self.channel == 31 else "V",
            "k": None if self.channel == 31 else self.channel - 32,
            "label": self.label,
            "column_csf": self.column_csf,
            "row_csf": self.row_csf,
            "local_position": self.local_position,
            "group_ordinal": self.group_ordinal,
            "coefficient_bits": f"{self.coefficient_bits:016x}",
        }


@dataclass
class SparseMasterShard(Shard):
    segment_capacity: int
    order_kind: int
    generation: int
    radix: int
    core: int
    kmax: int
    ids: tuple[str, ...]
    interaction_flags: int
    angular_convention: int
    cutoff_bits: int
    cutoffs: tuple[int, ...]
    channel_offsets: list[Array]
    group_offsets: list[Array]
    labels: list[Array]
    positions: list[Array]
    coefficients: list[Array]


def sparse_block_label(two_j: int, parity: int) -> str:
    half = f"{two_j}/2" if two_j % 2 else str(two_j // 2)
    return half + ("+" if parity > 0 else "-")


def read_sparse_master_shard(path: Path) -> SparseMasterShard:
    """Independently read and validate one ANG-CSFS serial file or MPI shard."""
    def fail(message: str) -> NoReturn:
        raise SpinAngularError(f"{path}: {message}")

    size = path.stat().st_size
    if size < SPARSE_HEADER.size + 88 + 24:
        fail("sparse spin-angular file is too small")
    with path.open("rb") as stream:
        raw_header = stream.read(SPARSE_HEADER.size)
        if len(raw_header) != SPARSE_HEADER.size:
            fail("truncated sparse spin-angular header")
        header = dict(zip(SPARSE_HEADER_FIELDS, SPARSE_HEADER.unpack(raw_header)))
        if header["magic"] != SPARSE_MAGIC:
            fail("invalid sparse spin-angular signature")
        if any(c not in b"0123456789abcdef" for c in header["basis_sha256"]):
            fail("invalid basis digest")
        if (header["header_size"], header["entry_size"], header["block_table_start"]) != (
            SPARSE_HEADER.size, SPARSE_BLOCK_ENTRY.size, SPARSE_HEADER.size
        ):
            fail("unsupported sparse spin-angular header layout")
        if not 1 <= header["segment_capacity"] <= 65536:
            fail("invalid segment capacity")
        if header["order_kind"] != 1 and not 101 <= header["order_kind"] <= 123:
            fail("invalid order kind")
        if not (0 <= header["rank"] < header["rank_count"] and header["rank_count"] >= 1):
            fail("invalid rank metadata")
        if (header["orbital_radix"] < 2 or header["orbital_count"] < 1
                or header["orbital_count"] >= header["orbital_radix"]):
            fail("invalid orbital metadata")
        kmax = header["max_multipole_rank"]
        if header["order_kind"] != 1 and not 1 <= kmax <= 67:
            fail("invalid window multipole rank")
        if kmax < 0 or (kmax != 0 and kmax % 2 == 0):
            fail("invalid multipole rank")
        if (header["generation"] < 0 or header["block_count"] < 1 or header["csf_count"] < 1
                or header["electron_count"] < 0 or header["core_subshell_count"] < 0
                or header["core_subshell_count"] * 2 > header["electron_count"]):
            fail("invalid header counts")
        if header["interaction_flags"] not in (0, 1, 2) or header["angular_convention"] != ANGULAR_CONVENTION:
            fail("invalid interaction flags or angular convention")
        cutoff = header["cutoff"]
        if cutoff != ANGULAR_CUTOFF:
            fail("unexpected angular cutoff for Final")
        if header["footer_start"] != size - 24:
            fail("footer offset does not match file length")
        table_length = 88 * header["block_count"]
        if table_length > size - SPARSE_HEADER.size - 24:
            fail("block table exceeds file bounds")
        stream.seek(SPARSE_HEADER.size)
        table = stream.read(table_length)
        if len(table) != table_length:
            fail("truncated block table")
        stream.seek(size - 24)
        footer = stream.read(24)
        if len(footer) != 24:
            fail("truncated sparse footer")
        stored_length, stored_generation, footer_magic = SPARSE_FOOTER.unpack(footer)
        if footer_magic != SPARSE_FOOTER_MAGIC:
            fail("invalid sparse footer magic")
        if stored_length != size or stored_generation != header["generation"]:
            fail("sparse footer length or generation mismatch")

        channels = kmax + 2
        blocks: list[SparseBlock] = []
        payload_blocks: dict[str, list[Any]] = {
            "channel_offsets": [], "group_offsets": [], "labels": [],
            "positions": [], "coefficients": [],
        }
        ids: list[str] = []
        ncfs: list[int] = []
        cutoffs: list[int] = []
        expected_offset = SPARSE_HEADER.size + table_length
        csf_sum = 0
        for block_index in range(header["block_count"]):
            entry = SPARSE_BLOCK_ENTRY.unpack_from(table, block_index * 88)
            block = dict(zip(SPARSE_BLOCK_FIELDS, entry))
            two_j, parity = block["two_j"], block["parity"]
            if two_j < 0 or two_j % 2 != header["electron_count"] % 2 or parity not in (1, -1):
                fail(f"block {block_index + 1}: invalid symmetry label")
            if not (block["csf_count"] > 0 and 0 <= block["cutoff"] <= block["csf_count"]):
                fail(f"block {block_index + 1}: invalid CSF count or cutoff")
            if header["interaction_flags"] == 0 and block["cutoff"] != 0:
                fail(f"block {block_index + 1}: full interaction requires zero block cutoff")
            rank, rank_count = header["rank"], header["rank_count"]
            if rank >= block["csf_count"]:
                expected_columns = 0
            else:
                expected_columns = 1 + (block["csf_count"] - 1 - rank) // rank_count
            if block["local_columns"] != expected_columns:
                fail(f"block {block_index + 1}: local column count does not match rank partition")
            if any(block[name] < 0 for name in ("local_columns", "sparse_positions",
                                                "group_count", "contribution_count")):
                fail(f"block {block_index + 1}: negative block dimension")
            if block["local_columns"] == 0:
                if any(block[name] != 0 for name in ("sparse_positions", "group_count",
                                                     "contribution_count")):
                    fail(f"block {block_index + 1}: empty rank must have zero local counts")
            elif not block["local_columns"] <= block["sparse_positions"] <= MAX_LOCAL_POSITION:
                fail(f"block {block_index + 1}: sparse positions out of range")
            if (block["group_count"] == 0) != (block["contribution_count"] == 0):
                fail(f"block {block_index + 1}: group and contribution zero state differs")
            if block["group_count"] > block["contribution_count"]:
                fail(f"block {block_index + 1}: group count exceeds contribution count")
            if header["order_kind"] != 1:
                if block["sparse_offset"] != expected_offset or block["block_end"] > header["footer_start"]:
                    fail(f"block {block_index + 1}: unexpected window block extent")
                try:
                    decoded = decode_windows(
                        stream, block, power=header["order_kind"] - 100, capacity=header["segment_capacity"],
                        channels=channels, rank=rank, ranks=rank_count,
                    )
                except ValueError as error:
                    fail(f"block {block_index + 1}: {error}")
                column_ends = np.asarray(decoded["column_ends"], dtype=np.int64)
                rows = np.asarray(decoded["rows"], dtype=np.int64)
                channel_offsets = np.asarray(decoded["channel_offsets"], dtype=np.int64)
                group_offsets = np.asarray(decoded["group_offsets"], dtype=np.int64)
                labels = np.asarray(decoded["labels"], dtype=np.int64)
                positions = np.asarray(decoded["positions"], dtype=np.int64)
                coefficients = np.asarray(decoded["coefficients"], dtype="<f8")
                del decoded
            else:
                # Archived global CSC baselines may still be compared offline.
                sparse_len = ((4 * (block["local_columns"] + 1 + block["sparse_positions"]) + 7) // 8) * 8
                directory_len = ((8 * (channels + 1) + 8 * (block["group_count"] + 1)
                                  + 4 * block["group_count"] + 7) // 8) * 8
                if block["sparse_offset"] != expected_offset:
                    fail(f"block {block_index + 1}: sparse offset is not contiguous")
                if block["data_offset"] != block["sparse_offset"] + sparse_len:
                    fail(f"block {block_index + 1}: data offset mismatch")
                count = block["contribution_count"]
                if count == 0:
                    data_len = 0
                else:
                    capacity = header["segment_capacity"]
                    full, remainder = divmod(count, capacity)
                    data_len = full * (((4 * capacity + 7) // 8) * 8 + 8 * capacity)
                    if remainder:
                        data_len += ((4 * remainder + 7) // 8) * 8 + 8 * remainder
                if block["directory_offset"] != block["data_offset"] + data_len:
                    fail(f"block {block_index + 1}: directory offset mismatch")
                if block["block_end"] != block["directory_offset"] + directory_len:
                    fail(f"block {block_index + 1}: block end mismatch")
                if block["block_end"] > header["footer_start"]:
                    fail(f"block {block_index + 1}: block extends beyond footer")

                ncol, npos = block["local_columns"], block["sparse_positions"]
                ngroups, ncoef = block["group_count"], block["contribution_count"]
                stream.seek(block["sparse_offset"])
                sparse_bytes = stream.read(sparse_len)
                if len(sparse_bytes) != sparse_len:
                    fail(f"block {block_index + 1}: truncated sparse region")
                logical_sparse = 4 * (ncol + 1 + npos)
                if any(sparse_bytes[logical_sparse:]):
                    fail(f"block {block_index + 1}: nonzero sparse padding")
                column_ends = np.frombuffer(sparse_bytes, dtype="<i4", count=ncol + 1, offset=0).astype(np.int64)
                rows = np.frombuffer(sparse_bytes, dtype="<i4", count=npos, offset=4 * (ncol + 1)).astype(np.int64)
                if column_ends[0] != 0 or column_ends[-1] != npos:
                    fail(f"block {block_index + 1}: invalid sparse column endpoints")
                if np.any(column_ends[1:] <= column_ends[:-1]):
                    fail(f"block {block_index + 1}: sparse column endpoints not increasing")
                if npos:
                    starts = column_ends[:-1]
                    start_mask = np.zeros(npos, dtype=bool)
                    start_mask[starts] = True
                    if np.any(~start_mask[1:] & (rows[1:] <= rows[:-1])):
                        fail(f"block {block_index + 1}: row indices not strictly increasing in column")
                    positions_index = np.arange(npos, dtype=np.int64)
                    local_columns = np.searchsorted(column_ends[1:], positions_index, side="right")
                    global_columns = rank + 1 + local_columns * rank_count
                    if np.any(rows < 1) or np.any(rows > global_columns):
                        fail(f"block {block_index + 1}: row index outside its column")
                    if np.any(rows[column_ends[1:] - 1] != (rank + 1 + np.arange(ncol, dtype=np.int64) * rank_count)):
                        fail(f"block {block_index + 1}: column does not end at its diagonal row")

                stream.seek(block["directory_offset"])
                directory_bytes = stream.read(directory_len)
                if len(directory_bytes) != directory_len:
                    fail(f"block {block_index + 1}: truncated directory region")
                logical_directory = 8 * (channels + 1) + 8 * (ngroups + 1) + 4 * ngroups
                if any(directory_bytes[logical_directory:]):
                    fail(f"block {block_index + 1}: nonzero directory padding")
                channel_offsets = np.frombuffer(directory_bytes, dtype="<i8", count=channels + 1, offset=0).astype(np.int64)
                group_offset_byte = 8 * (channels + 1)
                group_offsets = np.frombuffer(directory_bytes, dtype="<i8", count=ngroups + 1,
                                              offset=group_offset_byte).astype(np.int64)
                labels = np.frombuffer(directory_bytes, dtype="<i4", count=ngroups,
                                       offset=group_offset_byte + 8 * (ngroups + 1)).astype(np.int64)
                if channel_offsets[0] != 0 or channel_offsets[-1] != ngroups or np.any(np.diff(channel_offsets) < 0):
                    fail(f"block {block_index + 1}: invalid channel offsets")
                if group_offsets[0] != 0 or group_offsets[-1] != ncoef or np.any(np.diff(group_offsets) <= 0):
                    fail(f"block {block_index + 1}: invalid group offsets")
                if ngroups and np.any(labels <= 0):
                    fail(f"block {block_index + 1}: nonpositive integral label")
                for channel_slot in range(channels):
                    slice_labels = labels[channel_offsets[channel_slot]:channel_offsets[channel_slot + 1]]
                    if np.any(np.diff(slice_labels) <= 0):
                        fail(f"block {block_index + 1}: labels not strictly ascending within channel")

                if ncoef:
                    capacity = header["segment_capacity"]
                    positions = np.empty(ncoef, dtype=np.int64)
                    coefficients = np.empty(ncoef, dtype="<f8")
                    segment_offset = block["data_offset"]
                    q0 = 0
                    while q0 < ncoef:
                        m = min(capacity, ncoef - q0)
                        payload_len = ((4 * m + 7) // 8) * 8 + 8 * m
                        stream.seek(segment_offset)
                        payload = stream.read(payload_len)
                        if len(payload) != payload_len:
                            fail(f"block {block_index + 1}: truncated coefficient segment")
                        aligned = ((4 * m + 7) // 8) * 8
                        if any(payload[4 * m:aligned]):
                            fail(f"block {block_index + 1}: nonzero segment padding")
                        positions[q0:q0 + m] = np.frombuffer(payload, dtype="<i4", count=m, offset=0)
                        coefficients[q0:q0 + m] = np.frombuffer(payload, dtype="<f8", count=m, offset=aligned)
                        segment_offset += payload_len
                        q0 += m
                    if np.any((positions < 1) | (positions > npos)):
                        fail(f"block {block_index + 1}: contribution position outside sparse structure")
                    if not np.all(np.isfinite(coefficients)):
                        fail(f"block {block_index + 1}: non-finite coefficient")
                    if ncoef > 1:
                        boundary = np.zeros(ncoef - 1, dtype=bool)
                        boundaries = group_offsets[1:-1]
                        if boundaries.size:
                            boundary[boundaries - 1] = True
                        if np.any(~boundary & (np.diff(positions) < 0)):
                            fail(f"block {block_index + 1}: canonical order decreases within group")
                else:
                    positions = np.empty(0, dtype=np.int64)
                    coefficients = np.empty(0, dtype="<f8")

            blocks.append(SparseBlock(block["csf_count"], rank, rank_count,
                                      column_ends[1:].astype(np.int64), rows))
            payload_blocks["channel_offsets"].append(channel_offsets)
            payload_blocks["group_offsets"].append(group_offsets)
            payload_blocks["labels"].append(labels)
            payload_blocks["positions"].append(positions)
            payload_blocks["coefficients"].append(coefficients)
            ids.append(sparse_block_label(two_j, parity))
            ncfs.append(block["csf_count"])
            cutoffs.append(block["cutoff"])
            csf_sum += block["csf_count"]
            expected_offset = block["block_end"]
        if expected_offset != header["footer_start"] or csf_sum != header["csf_count"]:
            fail("block totals differ from header or footer")
    basis_id = header["basis_sha256"].decode("ascii")
    header_object = Header(
        header["block_count"], header["rank"], header["rank_count"], header["electron_count"],
        header["csf_count"], header["orbital_count"], bool(header["interaction_flags"] & 1),
        int(cutoffs[0]), bool(header["interaction_flags"] & 2), basis_id,
    )
    cutoff_bits = struct.unpack("<Q", struct.pack("<d", cutoff))[0]
    shard = SparseMasterShard(
        path, header_object, blocks,
        header["segment_capacity"], header["order_kind"], header["generation"],
        header["orbital_radix"], header["core_subshell_count"], kmax, tuple(ids),
        header["interaction_flags"], header["angular_convention"],
        cutoff_bits, tuple(cutoffs), payload_blocks["channel_offsets"],
        payload_blocks["group_offsets"], payload_blocks["labels"],
        payload_blocks["positions"], payload_blocks["coefficients"],
    )
    return shard


def sparse_master_shard_paths(directory: Path) -> list[Path]:
    paths = []
    for path in directory.glob("mpi_*.spin-angular"):
        if SPARSE_SHARD_NAME.fullmatch(path.name) and path.is_file():
            paths.append(path)
    return sorted(paths)


def serial_sparse_master_paths(directory: Path) -> list[Path]:
    paths = []
    for path in directory.glob("*.spin-angular"):
        if path.is_file() and not SPARSE_SHARD_NAME.fullmatch(path.name):
            paths.append(path)
    return sorted(paths)


def parse_rank_map(path: Path) -> dict[int, Path]:
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as error:
        raise SpinAngularError(f"{path}: invalid rank map: {error}") from error
    if not isinstance(raw, dict) or not raw:
        raise SpinAngularError(f"{path}: rank map must be a non-empty object of rank -> path")
    mapping: dict[int, Path] = {}
    for key, value in raw.items():
        try:
            rank = int(key)
        except (TypeError, ValueError) as error:
            raise SpinAngularError(f"{path}: invalid rank key {key!r}") from error
        if rank < 0 or not isinstance(value, str):
            raise SpinAngularError(f"{path}: invalid rank map entry {key!r}")
        target = Path(value)
        if not target.is_absolute():
            target = path.parent / target
        mapping[rank] = target
    if sorted(mapping) != list(range(len(mapping))):
        raise SpinAngularError(f"{path}: rank map must contain contiguous ranks from zero")
    return mapping


def sparse_master_groups(
    shard: SparseMasterShard, unit: int, keyorb: int
) -> Iterator[tuple[int, int, Array, Array]]:
    if keyorb != shard.radix:
        raise SpinAngularError(f"{shard.prefix}: orbital label radix is {shard.radix}; check --keyorb")
    if not 31 <= unit <= shard.kmax + 32:
        raise SpinAngularError(f"{shard.prefix}: channel {unit} outside available range")
    slot = unit - 31
    for block_index in range(1, shard.header.nblock + 1):
        sparse = shard.blocks[block_index - 1]
        channel_offsets = shard.channel_offsets[block_index - 1]
        group_offsets = shard.group_offsets[block_index - 1]
        labels = shard.labels[block_index - 1]
        positions = shard.positions[block_index - 1]
        coefficients = shard.coefficients[block_index - 1]
        channel_start, channel_end = int(channel_offsets[slot]), int(channel_offsets[slot + 1])
        for group in range(channel_start, channel_end):
            label = int(labels[group])
            if any(i < 1 or i > shard.header.nw for i in orbitals(label, unit, keyorb)):
                raise SpinAngularError(f"{shard.prefix}: group label outside orbital basis")
            start, stop = int(group_offsets[group]), int(group_offsets[group + 1])
            if stop <= start:
                raise SpinAngularError(f"{shard.prefix}: empty integral group")
            local_indices = positions[start:stop].astype(np.int64) - 1
            columns = sparse.columns(local_indices)
            pairs = columns * (sparse.ncf + 1) + sparse.rows[local_indices]
            yield block_index, label, pairs, np.asarray(coefficients[start:stop], dtype=np.float64)


def sparse_master_block_records(
    shard: SparseMasterShard, block: int, unit: int, keyorb: int
) -> Iterator[OrderedRecord]:
    if keyorb != shard.radix:
        raise SpinAngularError(f"{shard.prefix}: orbital label radix is {shard.radix}; check --keyorb")
    sparse = shard.blocks[block - 1]
    slot = unit - 31
    channel_offsets = shard.channel_offsets[block - 1]
    group_offsets = shard.group_offsets[block - 1]
    labels = shard.labels[block - 1]
    positions = shard.positions[block - 1]
    coefficients = shard.coefficients[block - 1]
    channel_start, channel_end = int(channel_offsets[slot]), int(channel_offsets[slot + 1])
    for group in range(channel_start, channel_end):
        label = int(labels[group])
        if any(i < 1 or i > shard.header.nw for i in orbitals(label, unit, keyorb)):
            raise SpinAngularError(f"{shard.prefix}: group label outside orbital basis")
        start, stop = int(group_offsets[group]), int(group_offsets[group + 1])
        local_indices = positions[start:stop].astype(np.int64) - 1
        columns = sparse.columns(local_indices)
        rows = sparse.rows[local_indices]
        values = np.asarray(coefficients[start:stop], dtype=np.float64)
        if not np.all(np.isfinite(values)):
            raise SpinAngularError(f"{shard.prefix}: non-finite angular coefficient")
        bits = np.ascontiguousarray(values).view(np.uint64)
        for offset in range(stop - start):
            yield OrderedRecord(
                block, unit, label, int(columns[offset]), int(rows[offset]),
                int(positions[start + offset]), offset + 1, int(bits[offset]),
            )


class Dataset:
    """One ANG-CSFS file or a complete set of MPI shards."""

    def __init__(self, source: Path, rank_paths: Mapping[int, Path] | None = None):
        self.source = source
        self.directory = source.parent if source.is_file() else source
        self.format = ""
        self.cutoffs: tuple[int, ...] | None = None
        if rank_paths is not None:
            self.load_rank_paths(rank_paths)
            return
        if source.is_file():
            self.load_file(source)
            return
        if not source.is_dir():
            raise SpinAngularError(f"{source}: no such spin-angular input")
        shards = sparse_master_shard_paths(source)
        serial = serial_sparse_master_paths(source)
        if shards and serial:
            raise SpinAngularError(f"{source}: mixed serial and MPI files")
        if shards:
            self.load_sparse_shard_entries([(None, path) for path in shards])
        elif len(serial) == 1:
            self.load_sparse_serial(serial[0])
        elif serial:
            raise SpinAngularError(f"{source}: multiple serial spin-angular files; specify one explicitly")
        else:
            raise SpinAngularError(f"{source}: no spin-angular structure files")

    def load_file(self, path: Path) -> None:
        if SPARSE_SHARD_NAME.fullmatch(path.name):
            raise SpinAngularError(f"{path}: MPI sparse shard requires a root directory or rank map")
        if path.suffix != ".spin-angular":
            raise SpinAngularError(f"{path}: unrecognized spin-angular input")
        self.load_sparse_serial(path)

    def load_rank_paths(self, rank_paths: Mapping[int, Path]) -> None:
        mapping = {int(rank): Path(path) for rank, path in rank_paths.items()}
        if not mapping or sorted(mapping) != list(range(len(mapping))):
            raise SpinAngularError("rank map must contain contiguous ranks from zero")
        for rank, path in mapping.items():
            if not path.is_file() or path.suffix != ".spin-angular":
                raise SpinAngularError(f"rank {rank}: missing or unsupported ANG-CSFS shard {path}")
        self.load_sparse_shard_entries(sorted(mapping.items()))

    def load_sparse_serial(self, path: Path) -> None:
        shard = read_sparse_master_shard(path)
        if shard.header.rank != 0 or shard.header.nprocs != 1:
            raise SpinAngularError(f"{path}: serial sparse master file must be rank 0 of 1")
        self.format = "sparse"
        self._install_sparse_shards([(0, path, shard)])

    def load_sparse_shard_entries(self, entries: list[tuple[int | None, Path]]) -> None:
        loaded: list[tuple[int, Path, SparseMasterShard]] = []
        for expected_rank, path in entries:
            shard = read_sparse_master_shard(path)
            if expected_rank is not None:
                if shard.header.rank != expected_rank:
                    raise SpinAngularError(f"{path}: mapped rank {expected_rank} does not match header")
                rank = expected_rank
            else:
                match = SPARSE_SHARD_NAME.fullmatch(path.name)
                if match is None or int(match.group(1)) != shard.header.rank:
                    raise SpinAngularError(f"{path}: filename rank does not match header")
                rank = shard.header.rank
            loaded.append((rank, path, shard))
        loaded.sort(key=lambda item: item[0])
        if not loaded or loaded[0][0] != 0:
            raise SpinAngularError(f"{self.directory}: missing sparse shard for rank 0")
        self.format = "sparse-mpi" if len(loaded) > 1 or loaded[0][2].header.nprocs > 1 else "sparse"
        self._install_sparse_shards(loaded)

    def _install_sparse_shards(self, loaded: list[tuple[int, Path, SparseMasterShard]]) -> None:
        first = loaded[0][2]
        self.header = first.header
        self.metadata = self._sparse_metadata(first)
        self.ncore, self.ncfs, self.ids, self.kmax = self.metadata[:4]
        self.cutoffs = first.cutoffs
        self.shards = []
        self.paths = []
        shared = (
            first.header.nblock, first.header.nprocs, first.header.nelec, first.header.ncf,
            first.header.nw, first.header.basis_id, first.header.diag, first.header.lfordr,
            first.segment_capacity, first.order_kind, first.generation, first.radix,
            first.interaction_flags, first.angular_convention, first.cutoff_bits, first.cutoffs,
        )
        for rank, path, shard in loaded:
            candidate = (
                shard.header.nblock, shard.header.nprocs, shard.header.nelec, shard.header.ncf,
                shard.header.nw, shard.header.basis_id, shard.header.diag, shard.header.lfordr,
                shard.segment_capacity, shard.order_kind, shard.generation, shard.radix,
                shard.interaction_flags, shard.angular_convention, shard.cutoff_bits, shard.cutoffs,
            )
            if candidate != shared or self._sparse_metadata(shard) != self.metadata:
                raise SpinAngularError(f"{path}: inconsistent sparse shard metadata")
            self.paths.append(path)
            self.shards.append(shard)
        self.shards.sort(key=lambda item: item.header.rank)
        if len(self.shards) != self.header.nprocs or any(
            shard.header.rank != index for index, shard in enumerate(self.shards)
        ):
            raise SpinAngularError(f"{self.directory}: missing or duplicate sparse ranks")

    @staticmethod
    def _sparse_metadata(shard: SparseMasterShard) -> tuple[Any, ...]:
        return (
            shard.core, tuple(block.ncf for block in shard.blocks), shard.ids,
            shard.kmax, shard.header.semantics(),
        )

    def summary(self) -> dict[str, Any]:
        result = {
            "directory": str(self.directory),
            "format": self.format,
            "ncore": self.ncore,
            "header": asdict(self.header),
            "kmax": self.kmax,
            "blocks": [
                {
                    "block": b + 1,
                    "id": ident,
                    "ncf": ncf,
                    "sparse_entries": sum(s.blocks[b].rows.size for s in self.shards),
                }
                for b, (ident, ncf) in enumerate(zip(self.ids, self.ncfs))
            ],
            "files": len(self.paths),
            "bytes": sum(p.stat().st_size for p in self.paths),
        }
        if self.cutoffs is not None:
            result["cutoffs"] = list(self.cutoffs)
        first = self.shards[0]
        if isinstance(first, SparseMasterShard):
            result.update({
                "order_kind": first.order_kind,
                "segment_capacity": first.segment_capacity,
                "generation": first.generation,
                "interaction_flags": first.interaction_flags,
                "angular_convention": first.angular_convention,
                "cutoff_bits": f"{first.cutoff_bits:016x}",
            })
        return result

    def structure(self, block: int) -> Array:
        pairs = np.concatenate([s.blocks[block - 1].pairs() for s in self.shards])
        pairs.sort()
        return pairs

    def groups(self, unit: int, keyorb: int) -> Iterator[tuple[int, int, Array, Array]]:
        """Yield (block, label, CSF pair keys, coefficients), one label at a time."""
        streams = [iter(sparse_master_groups(shard, unit, keyorb)) for shard in self.shards]
        heap: list[tuple[int, int, int, Array, Array]] = []
        for index, source in enumerate(streams):
            item = next(source, None)
            if item is not None:
                heapq.heappush(heap, (item[0], item[1], index, item[2], item[3]))
        while heap:
            block, label = heap[0][0], heap[0][1]
            pairs, values = [], []
            while heap and heap[0][0] == block and heap[0][1] == label:
                _, _, index, p, v = heapq.heappop(heap)
                pairs.append(p)
                values.append(v)
                item = next(streams[index], None)
                if item is not None:
                    heapq.heappush(heap, (item[0], item[1], index, item[2], item[3]))
            yield block, label, np.concatenate(pairs), np.concatenate(values)

    def _shard_events(self, shard: SparseMasterShard, keyorb: int) -> Iterator[tuple[str, Any]]:
        rank = shard.header.rank
        if keyorb != shard.radix:
            raise SpinAngularError(f"{shard.prefix}: orbital label radix is {shard.radix}; check --keyorb")
        channels = len(shard.channel_offsets[0]) - 1
        for block in range(1, self.header.nblock + 1):
            sparse = shard.blocks[block - 1]
            yield "block", {
                "kind": "block", "rank": rank, "block": block,
                "csf_count": sparse.ncf,
                "column_ends": [0] + [int(value) for value in sparse.ends],
                "rows": [int(value) for value in sparse.rows],
            }
            for slot in range(channels):
                unit = 31 + slot
                yield "channel", {"kind": "channel", "rank": rank,
                                  "block": block, "channel": unit}
                for record in sparse_master_block_records(shard, block, unit, keyorb):
                    yield "record", record

    def ordered_events(self, keyorb: int) -> Iterator[tuple[str, int, Any]]:
        """Yield block markers, channel markers and ordered contribution records per shard."""
        for shard in sorted(self.shards, key=lambda item: item.header.rank):
            rank = shard.header.rank
            for event, payload in self._shard_events(shard, keyorb):
                yield event, rank, payload

    def ordered_records(self, shard: SparseMasterShard, keyorb: int) -> Iterator[OrderedRecord]:
        for event, payload in self._shard_events(shard, keyorb):
            if event == "record":
                yield payload

    def ordered_records_all(self, keyorb: int) -> Iterator[tuple[int, OrderedRecord]]:
        for shard in sorted(self.shards, key=lambda item: item.header.rank):
            rank = shard.header.rank
            for record in self.ordered_records(shard, keyorb):
                yield rank, record

def orbitals(label: int, unit: int, keyorb: int) -> tuple[int, ...]:
    if unit == 31:
        b, a = divmod(label, keyorb)
        return a, b
    ac, bd = divmod(label, keyorb * keyorb)
    a, c = divmod(ac, keyorb)
    b, d = divmod(bd, keyorb)
    return a, b, c, d


def canonical(pairs: Array, values: Array, sum_duplicates: bool) -> tuple[Array, Array]:
    order = np.lexsort((values, pairs))
    pairs, values = pairs[order], values[order]
    first = (
        np.r_[0, np.flatnonzero(pairs[1:] != pairs[:-1]) + 1]
        if pairs.size
        else np.array([], dtype=np.int64)
    )
    keys = np.empty(
        first.size if sum_duplicates else pairs.size,
        dtype=[("pair", "i8"), ("occurrence", "i8")],
    )
    if sum_duplicates:
        keys["pair"] = pairs[first]
        keys["occurrence"] = 0
        with np.errstate(over="ignore", invalid="ignore"):
            values = np.add.reduceat(values, first) if first.size else values
        if not np.all(np.isfinite(values)):
            raise SpinAngularError("non-finite sum of duplicate coefficients")
    else:
        keys["pair"] = pairs
        keys["occurrence"] = np.arange(pairs.size) - np.repeat(
            first, np.diff(np.r_[first, pairs.size])
        )
    return keys, values


def location(
    unit: int, block: int, label: int, pair: int, ncf: int, keyorb: int
) -> dict[str, Any]:
    col, row = divmod(pair, ncf + 1)
    return {
        "unit": unit,
        "kind": "T" if unit == 31 else "V",
        "k": None if unit == 31 else unit - 32,
        "block": block,
        "label": label,
        "orbitals": orbitals(label, unit, keyorb),
        "column_csf": col,
        "row_csf": row,
    }


def record_summary(record: OrderedRecord) -> dict[str, Any]:
    return {
        "block": record.block,
        "channel": record.channel,
        "label": record.label,
        "column_csf": record.column_csf,
        "row_csf": record.row_csf,
        "local_position": record.local_position,
        "group_ordinal": record.group_ordinal,
        "coefficient_bits": f"{record.coefficient_bits:016x}",
    }


def compare_order(
    reference: Dataset,
    candidate: Dataset,
    *,
    keyorb: int = 215,
    max_diffs: int = 20,
) -> dict[str, Any]:
    """Compare stored contribution order shard by shard, separately from physical identity."""
    report: dict[str, Any] = {
        "status": "equal",
        "difference_count": 0,
        "differences": [],
        "shards": [],
    }
    reference_shards = {shard.header.rank: shard for shard in reference.shards}
    candidate_shards = {shard.header.rank: shard for shard in candidate.shards}
    if (reference.header.nprocs != candidate.header.nprocs
            or set(reference_shards) != set(candidate_shards)):
        report["status"] = "not_comparable"
        report["reason"] = "rank layouts differ"
        return report

    def add_difference(item: dict[str, Any]) -> None:
        report["status"] = "different"
        report["difference_count"] += 1
        if len(report["differences"]) < max_diffs:
            report["differences"].append(item)

    for rank in sorted(reference_shards):
        left = iter(reference.ordered_records(reference_shards[rank], keyorb))
        right = iter(candidate.ordered_records(candidate_shards[rank], keyorb))
        compared = different = 0
        while True:
            l = next(left, None)
            r = next(right, None)
            if l is None and r is None:
                break
            compared += 1
            if l is None or r is None or l.fields() != r.fields():
                different += 1
                add_difference({
                    "type": "ordered_record",
                    "rank": rank,
                    "record_index": compared,
                    "reference": None if l is None else record_summary(l),
                    "candidate": None if r is None else record_summary(r),
                })
        shard_status = "equal" if different == 0 else "different"
        report["shards"].append({
            "rank": rank,
            "status": shard_status,
            "compared": compared,
            "difference_count": different,
        })
    return report


def compare(
    reference: Dataset,
    candidate: Dataset,
    *,
    atol: float = 0.0,
    rtol: float = 0.0,
    keyorb: int = 215,
    sum_duplicates: bool = False,
    max_diffs: int = 20,
) -> dict[str, Any]:
    if not all(math.isfinite(v) and v >= 0 for v in (atol, rtol)) or max_diffs < 0:
        raise SpinAngularError("tolerances and max_diffs must be finite and nonnegative")
    if reference.header.basis_id != candidate.header.basis_id:
        raise SpinAngularError("spin-angular basis identifiers differ")
    order_report = compare_order(reference, candidate, keyorb=keyorb, max_diffs=max_diffs)
    report: dict[str, Any] = {
        "status": "equal",
        "physical_status": "equal",
        "order_status": order_report["status"],
        "order": order_report,
        "reference": reference.summary(),
        "candidate": candidate.summary(),
        "atol": atol,
        "rtol": rtol,
        "keyorb": keyorb,
        "sum_duplicates": sum_duplicates,
        "differences": [],
        "difference_count": 0,
        "channels": [],
    }

    def difference(item: dict[str, Any], count: int = 1) -> None:
        report["status"] = "different"
        report["difference_count"] += count
        if len(report["differences"]) < max_diffs:
            report["differences"].append(item)

    if (reference.cutoffs is not None and candidate.cutoffs is not None
            and reference.cutoffs != candidate.cutoffs):
        difference({"type": "interaction_cutoffs", "reference": reference.cutoffs,
                    "candidate": candidate.cutoffs})
    if reference.metadata != candidate.metadata:
        difference(
            {
                "type": "metadata",
                "reference": reference.metadata,
                "candidate": candidate.metadata,
            }
        )
        # Fully parse both sides even on a metadata mismatch: malformed files are errors.
        for dataset in (reference, candidate):
            inspect(dataset, keyorb)
        report["physical_status"] = report["status"]
        return report
    for block, ncf in enumerate(reference.ncfs, 1):
        left, right = reference.structure(block), candidate.structure(block)
        for side, a, b in (
            ("reference_only", left, right),
            ("candidate_only", right, left),
        ):
            missing = np.setdiff1d(a, b, assume_unique=True)
            if missing.size:
                difference(
                    {
                        "type": "sparse_structure",
                        "side": side,
                        "block": block,
                        "count": int(missing.size),
                        "first_pair": divmod(int(missing[0]), ncf + 1),
                    },
                    int(missing.size),
                )
    empty = np.array([], dtype=np.int64), np.array([], dtype=np.float64)
    for unit in range(31, reference.kmax + 33):
        stats: dict[str, Any] = {
            "unit": unit,
            "reference_contributions": 0,
            "candidate_contributions": 0,
            "compared": 0,
            "missing": 0,
            "mismatched": 0,
            "max_abs_error": 0.0,
            "max_rel_error": 0.0,
        }
        li, ri = (
            iter(reference.groups(unit, keyorb)),
            iter(candidate.groups(unit, keyorb)),
        )
        l, r = next(li, None), next(ri, None)
        while l is not None or r is not None:
            key = min(item[:2] for item in (l, r) if item is not None)
            lp, lv = l[2:] if l is not None and l[:2] == key else empty
            rp, rv = r[2:] if r is not None and r[:2] == key else empty
            stats["reference_contributions"] += len(lv)
            stats["candidate_contributions"] += len(rv)
            lk, lv = canonical(lp, lv, sum_duplicates)
            rk, rv = canonical(rp, rv, sum_duplicates)
            if np.array_equal(lk, rk):
                common, a, b = lk, lv, rv
            else:
                common, lix, rix = np.intersect1d(
                    lk, rk, assume_unique=True, return_indices=True
                )
                a, b = lv[lix], rv[rix]
                for side, keys, other in (
                    ("reference_only", lk, rk),
                    ("candidate_only", rk, lk),
                ):
                    missing = np.setdiff1d(keys, other, assume_unique=True)
                    if missing.size:
                        stats["missing"] += int(missing.size)
                        loc = location(
                            unit,
                            *key,
                            int(missing[0]["pair"]),
                            reference.ncfs[key[0] - 1],
                            keyorb,
                        )
                        difference(
                            {
                                "type": "contribution_missing",
                                "side": side,
                                "count": int(missing.size),
                                **loc,
                            },
                            int(missing.size),
                        )
            stats["compared"] += len(a)
            # longdouble has extra range on Linux. Use scaled arithmetic as a
            # fallback on platforms where it aliases float64 (notably Windows).
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                delta = np.abs(a.astype(np.longdouble) - b.astype(np.longdouble))
                scale = np.maximum(
                    np.abs(a.astype(np.longdouble)), np.abs(b.astype(np.longdouble))
                )
                relative = np.divide(
                    delta, scale, out=np.zeros_like(delta), where=scale != 0
                )
                overflow = ~np.isfinite(delta)
                relative[overflow] = (
                    np.abs(a[overflow]) / scale[overflow]
                    + np.abs(b[overflow]) / scale[overflow]
                )
                tolerance = np.longdouble(atol) + np.longdouble(rtol) * scale
                outside = delta > tolerance
                fallback = overflow | ~np.isfinite(tolerance)
                outside[fallback] = relative[fallback] > rtol + atol / scale[fallback]
            bad = np.flatnonzero(outside)
            if delta.size:
                stats["max_abs_error"] = max(stats["max_abs_error"], delta.max())
                stats["max_rel_error"] = max(
                    stats["max_rel_error"], float(relative.max())
                )
            if bad.size:
                stats["mismatched"] += int(bad.size)
                for i in bad[: max(1, max_diffs - len(report["differences"]))]:
                    loc = location(
                        unit,
                        *key,
                        int(common[i]["pair"]),
                        reference.ncfs[key[0] - 1],
                        keyorb,
                    )
                    difference(
                        {
                            "type": "coefficient",
                            **loc,
                            "occurrence": int(common[i]["occurrence"]) + 1,
                            "reference": float(a[i]),
                            "candidate": float(b[i]),
                            "abs_error": json_number(delta[i]),
                            "rel_error": float(relative[i]),
                        },
                        0,
                    )
                report["difference_count"] += int(bad.size)
            if l is not None and l[:2] == key:
                l = next(li, None)
            if r is not None and r[:2] == key:
                r = next(ri, None)
        stats["max_abs_error"] = json_number(stats["max_abs_error"])
        report["channels"].append(stats)
    report["physical_status"] = report["status"]
    return report


def json_number(value: Any) -> float | str:
    """Preserve out-of-float64-range errors without invalid JSON infinity."""
    return float(value) if abs(value) <= np.finfo(np.float64).max else str(value)


def inspect(dataset: Dataset, keyorb: int) -> dict[str, Any]:
    result = dataset.summary()
    result["status"] = "valid"
    result["channels"] = []
    for unit in range(31, dataset.kmax + 33):
        groups, count, max_abs = 0, 0, 0.0
        for _, _, _, values in dataset.groups(unit, keyorb):
            groups += 1
            count += len(values)
            max_abs = max(max_abs, float(np.max(np.abs(values))))
        result["channels"].append(
            {
                "unit": unit,
                "label_groups": groups,
                "contributions": count,
                "max_abs": max_abs,
            }
        )
    return result


def nonnegative(value: str) -> float:
    number = float(value)
    if not math.isfinite(number) or number < 0:
        raise argparse.ArgumentTypeError("must be finite and nonnegative")
    return number


def load_dataset(source: Path, rank_map: Path | None = None) -> Dataset:
    if rank_map is not None:
        return Dataset(source, parse_rank_map(rank_map))
    if source.is_file() and source.suffix == ".json":
        return Dataset(source, parse_rank_map(source))
    return Dataset(source)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    for command in ("inspect", "compare", "dump", "export"):
        p = sub.add_parser(command)
        p.add_argument(
            "reference", type=Path,
            help="ANG-CSFS directory, explicit master file, or JSON rank-path map",
        )
        p.add_argument(
            "--keyorb",
            type=int,
            default=215,
            help="label radix used by the producer (default: 215)",
        )
        p.add_argument(
            "--rank-map", type=Path,
            help="JSON map of global rank to shard path for MPI reference shards",
        )
        if command == "compare":
            p.add_argument("candidate", type=Path)
            p.add_argument(
                "--candidate-rank-map", type=Path,
                help="JSON map of global rank to shard path for MPI candidate shards",
            )
            p.add_argument("--atol", type=nonnegative, default=0.0)
            p.add_argument("--rtol", type=nonnegative, default=0.0)
            p.add_argument("--sum-duplicates", action="store_true")
            p.add_argument("--max-diffs", type=int, default=20)
        if command in ("dump", "export"):
            p.add_argument("--unit", type=int, required=command == "dump")
            p.add_argument("--block", type=int)
            p.add_argument("--label", type=int)
        if command == "dump":
            p.add_argument("--limit", type=int, default=100, help="maximum JSONL rows (0: all)")
        if command == "export":
            p.add_argument("--rank", type=int, help="emit only this global rank (0-based)")
            p.add_argument("--start", type=int, default=0,
                           help="first selected contribution ordinal to emit (0-based)")
            p.add_argument("--limit", type=int, default=0,
                           help="maximum selected contribution rows (0: all)")
            p.add_argument("--records-only", action="store_true",
                           help="omit block and channel marker rows")
        if command in ("inspect", "compare"):
            p.add_argument("--json", type=Path, help="also save the JSON report")
    args = parser.parse_args(argv)
    start = time.perf_counter()
    try:
        if args.keyorb < 2:
            raise SpinAngularError("--keyorb must be >= 2")
        if args.command == "compare" and args.max_diffs < 0:
            raise SpinAngularError("--max-diffs must be nonnegative")
        dataset = load_dataset(args.reference, args.rank_map)
        if dataset.header.nw >= args.keyorb:
            raise SpinAngularError("NW must be less than --keyorb")
        other: Dataset | None = None
        if args.command == "compare":
            other = load_dataset(args.candidate, args.candidate_rank_map)
            if other.header.nw >= args.keyorb:
                raise SpinAngularError("candidate NW must be less than --keyorb")
            identity = {"status": "basis_sha256_identical",
                        "sha256": dataset.header.basis_id}
            result = compare(
                dataset,
                other,
                atol=args.atol,
                rtol=args.rtol,
                keyorb=args.keyorb,
                sum_duplicates=args.sum_duplicates,
                max_diffs=args.max_diffs,
            )
            result["csf_identity"] = identity
        elif args.command == "inspect":
            result = inspect(dataset, args.keyorb)
        elif args.command == "export":
            if args.start < 0 or args.limit < 0:
                raise SpinAngularError("--start and --limit must be nonnegative")
            if args.rank is not None and args.rank < 0:
                raise SpinAngularError("--rank must be nonnegative")
            if args.unit is not None and not 31 <= args.unit <= dataset.kmax + 32:
                raise SpinAngularError("--unit outside available channels")
            if args.block is not None and not 1 <= args.block <= dataset.header.nblock:
                raise SpinAngularError("--block outside available blocks")
            selected = 0
            emitted = 0
            for event, rank, payload in dataset.ordered_events(args.keyorb):
                if args.rank is not None and rank != args.rank:
                    continue
                if event == "block":
                    if args.block is not None and payload["block"] != args.block:
                        continue
                    if not args.records_only:
                        print(json.dumps(payload, allow_nan=False))
                    continue
                if event == "channel":
                    if args.block is not None and payload["block"] != args.block:
                        continue
                    if args.unit is not None and payload["channel"] != args.unit:
                        continue
                    if not args.records_only:
                        print(json.dumps(payload, allow_nan=False))
                    continue
                record: OrderedRecord = payload
                if args.block is not None and record.block != args.block:
                    continue
                if args.unit is not None and record.channel != args.unit:
                    continue
                if args.label is not None and record.label != args.label:
                    continue
                if selected >= args.start and (args.limit == 0 or emitted < args.limit):
                    print(json.dumps(record.export(rank), allow_nan=False))
                    emitted += 1
                selected += 1
            return 0
        else:
            if args.unit is None or not 31 <= args.unit <= dataset.kmax + 32 or args.limit < 0:
                raise SpinAngularError("invalid --unit or --limit")
            if args.block is not None and not 1 <= args.block <= dataset.header.nblock:
                raise SpinAngularError("--block outside available blocks")
            emitted = 0
            # Consume the complete selected channel even after the output limit,
            # so truncation/invalid later blocks are not hidden by a preview.
            for block, label, pairs, values in dataset.groups(args.unit, args.keyorb):
                if args.block not in (None, block) or args.label not in (None, label):
                    continue
                remaining = (
                    len(values) if args.limit == 0 else max(0, args.limit - emitted)
                )
                for pair, value in zip(pairs[:remaining], values[:remaining]):
                    print(
                        json.dumps(
                            {
                                **location(
                                    args.unit,
                                    block,
                                    label,
                                    int(pair),
                                    dataset.ncfs[block - 1],
                                    args.keyorb,
                                ),
                                "coefficient": float(value),
                            }
                        )
                    )
                    emitted += 1
            return 0
        result["elapsed_seconds"] = time.perf_counter() - start
        emit_report(result, args.json)
        order_different = result.get("order", {}).get("status") == "different"
        return 1 if result["status"] == "different" or order_different else 0
    except (OSError, SpinAngularError) as exc:
        print(f"spin_angular_compare: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())

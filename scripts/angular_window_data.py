"""Decode a windowed block into canonical groups for offline comparisons of small shards."""
from __future__ import annotations

import math
import struct
from collections.abc import Mapping
from typing import BinaryIO

SLOT_LIMIT = (1 << 21) - 1


def decode_windows(
    stream: BinaryIO, block: Mapping[str, int], *, power: int, capacity: int,
    channels: int, rank: int, ranks: int,
) -> dict[str, list[int] | list[float]]:
    """Materialize one block in group order, preserving the order of equal-position records."""
    if not 1 <= power <= 23 or not 1 <= capacity <= 65536 or not 1 <= channels <= 69:
        raise ValueError("unsupported window layout")
    width = 1 << power
    start = block["sparse_offset"]
    payload = block["data_offset"]
    tail = block["directory_offset"]
    end = block["block_end"]
    columns = block["local_columns"]
    count = block["sparse_positions"]
    groups = block["group_count"]
    total = block["contribution_count"]
    if not (start <= payload <= tail <= end and end - tail == 8 * (channels + 1 + groups)):
        raise ValueError("invalid window block offsets")
    if payload - start != ((4 * (columns + 1) + 7) & ~7) or 11 * total + 4 * count > tail - payload:
        raise ValueError("window dimensions exceed block extent")

    def read(n: int, limit: int) -> bytes:
        if n < 0 or n > limit - stream.tell():
            raise ValueError("angular region exceeds its bounds")
        data = stream.read(n)
        if len(data) != n:
            raise ValueError("truncated angular region")
        return data

    def padded(n: int, limit: int) -> bytes:
        data = read((n + 7) & ~7, limit)
        if any(data[n:]):
            raise ValueError("nonzero window padding")
        return data[:n]

    stream.seek(start)
    ends = list(struct.unpack(f"<{columns + 1}i", padded(4 * (columns + 1), payload)))
    if ends[0] or ends[-1] != count or any(a >= b for a, b in zip(ends, ends[1:])):
        raise ValueError("invalid column boundaries")
    stream.seek(tail)
    offsets = list(struct.unpack(f"<{channels + 1}q", read(8 * (channels + 1), end)))
    if offsets[0] or offsets[-1] != groups or any(a > b for a, b in zip(offsets, offsets[1:])):
        raise ValueError("invalid channel boundaries")
    labels = list(struct.unpack(f"<{groups}i", read(4 * groups, end)))
    slots = struct.unpack(f"<{groups}i", read(4 * groups, end))
    index: dict[int, int] = {}
    for first, last in zip(offsets, offsets[1:]):
        previous = 0
        for i in range(first, last):
            if labels[i] <= previous or not 1 <= slots[i] <= groups or slots[i] in index:
                raise ValueError("invalid label order or dictionary slot")
            index[slots[i]] = i
            previous = labels[i]

    rows: list[int] = []
    by_group: list[list[tuple[int, float]]] = [[] for _ in range(groups)]
    stream.seek(payload)
    discovered = seen = 0
    for base in range(0, count, width):
        n, records, local, field = struct.unpack("<4i", read(16, tail))
        if n != min(width, count - base) or not 0 <= local <= min(records, groups):
            raise ValueError("invalid window dimensions")
        if not local <= abs(field) <= 2 * local or (field < 0 and -field != 2 * local):
            raise ValueError("invalid window directory length")
        if records > total - seen:
            raise ValueError("too many window contributions")
        rows.extend(struct.unpack(f"<{n}i", padded(4 * n, tail)))
        words = iter(struct.unpack(f"<{abs(field)}I", padded(4 * abs(field), tail)))
        previous = -1
        pending = 0
        group = -1
        ng = 0
        for j in range(0, records, capacity):
            size = min(capacity, records - j)
            pos = padded(3 * size, tail)
            values = struct.unpack(f"<{size}d", read(8 * size, tail))
            for k, value in enumerate(values):
                if not pending:
                    word = next(words, None)
                    if word is None:
                        raise ValueError("missing angular group")
                    slot = word if field < 0 else word & SLOT_LIMIT
                    if slot not in index or slot > discovered + 1 or index[slot] <= previous:
                        raise ValueError("invalid slot sequence or group order")
                    group = previous = index[slot]
                    discovered = max(slot, discovered)
                    pending = 0 if field < 0 else word >> 21
                    if not pending:
                        pending = next(words, 0)
                        if field >= 0 and pending <= 2047:
                            raise ValueError("invalid extended group length")
                    if not 1 <= pending <= records - j - k:
                        raise ValueError("invalid group length")
                    ng += 1
                p = int.from_bytes(pos[3 * k:3 * k + 3], "little")
                if p >= n or not math.isfinite(value):
                    raise ValueError("invalid local position or coefficient")
                position = base + p + 1
                sequence = by_group[group]
                if sequence and position < sequence[-1][0]:
                    raise ValueError("decreasing group position")
                sequence.append((position, value))
                pending -= 1
        if pending or ng != local or next(words, None) is not None:
            raise ValueError("inconsistent group totals")
        if (field < 0) != (discovered > SLOT_LIMIT and local > 0):
            raise ValueError("inconsistent directory encoding")
        seen += records
    if seen != total or discovered != groups or stream.tell() != tail:
        raise ValueError("inconsistent block totals")
    for i, (first, last) in enumerate(zip(ends, ends[1:])):
        if rows[last - 1] != rank + 1 + i * ranks or rows[first] <= 0:
            raise ValueError("invalid diagonal row")
        if any(rows[j - 1] >= rows[j] for j in range(first + 1, last)):
            raise ValueError("invalid row order")

    diagonals = set(ends)
    group_offsets = [0]
    positions: list[int] = []
    coefficients: list[float] = []
    for i, sequence in enumerate(by_group):
        for position, value in sequence:
            if i < offsets[1] and position in diagonals:
                raise ValueError("one-electron contribution on diagonal")
            positions.append(position)
            coefficients.append(value)
        group_offsets.append(len(positions))
    return {
        "column_ends": ends, "rows": rows, "channel_offsets": offsets, "group_offsets": group_offsets,
        "labels": labels, "positions": positions, "coefficients": coefficients,
    }

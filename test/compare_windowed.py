"""Independent little-endian window decoder for small reference shards."""
from __future__ import annotations

import struct
from pathlib import Path

from test_angular_sparse_storage import BLOCK, BLOCK_FIELDS, FOOTER, HEADER, HEADER_FIELDS, align8, parse_file

SLOT_LIMIT = (1 << 21) - 1


def aligned_end(data: bytes, start: int, length: int) -> int:
    end = start + align8(length)
    assert end <= len(data) and not any(data[start + length:end]), (start, length)
    return end


def without_generation(path: Path) -> bytes:
    """Check the repeated generation before excluding it from a small-file comparison."""
    data = path.read_bytes()
    header = dict(zip(HEADER_FIELDS, HEADER.unpack_from(data), strict=True))
    assert header["footer_start"] == len(data) - FOOTER.size
    assert FOOTER.unpack_from(data, header["footer_start"]) == (len(data), header["generation"], b"ANG-DONE")
    return data[:104] + data[112:-16] + data[-8:]


def compare_shard(reference: Path, candidate: Path, power: int) -> None:
    """Decode independently and reconstruct each reference group's exact contribution sequence."""
    original = parse_file(reference)
    data = candidate.read_bytes()
    header = dict(zip(HEADER_FIELDS, HEADER.unpack_from(data), strict=True))
    assert header["order_kind"] == 100 + power
    for key, value in original["header"].items():
        if key not in ("generation", "order_kind", "footer_start"):
            assert header[key] == value, key
    cursor = HEADER.size + header["block_count"] * BLOCK.size
    for number, ref in enumerate(original["blocks"]):
        entry = BLOCK.unpack_from(data, HEADER.size + number * BLOCK.size)
        block = dict(zip(BLOCK_FIELDS, entry, strict=True))
        for key in BLOCK_FIELDS[:8]:
            assert block[key] == ref[key], (number, key)
        assert cursor == block["sparse_offset"]
        columns = block["local_columns"] + 1
        assert list(struct.unpack_from(f"<{columns}i", data, cursor)) == ref["column_ends"]
        cursor = aligned_end(data, cursor, 4 * columns)
        assert cursor == block["data_offset"]
        tail = block["directory_offset"]
        channels = header["kmax"] + 3
        groups = block["group_count"]
        assert list(struct.unpack_from(f"<{channels}q", data, tail)) == ref["channel_offsets"]
        tail += 8 * channels
        assert list(struct.unpack_from(f"<{groups}i", data, tail)) == ref["labels"]
        slots = struct.unpack_from(f"<{groups}i", data, tail + 4 * groups)
        assert sorted(slots) == list(range(1, groups + 1))
        assert tail + 8 * groups == block["block_end"]
        indices = {slot: i for i, slot in enumerate(slots)}
        offsets = ref["group_offsets"][:-1]
        width = 1 << power
        discovered = 0
        for base in range(0, block["sparse_positions"], width):
            rows, records, local_groups, field = struct.unpack_from("<4i", data, cursor)
            words = abs(field)
            assert 0 <= local_groups <= min(records, groups)
            assert local_groups <= words <= 2 * local_groups
            assert field >= 0 or words == 2 * local_groups
            cursor += 16
            assert rows == min(width, block["sparse_positions"] - base)
            assert list(struct.unpack_from(f"<{rows}i", data, cursor)) == ref["rows"][base:base + rows]
            cursor = aligned_end(data, cursor, 4 * rows)
            directory = iter(struct.unpack_from(f"<{words}I", data, cursor))
            cursor = aligned_end(data, cursor, 4 * words)
            expected: list[int] = []
            previous = -1
            for _ in range(local_groups):
                word = next(directory)
                slot = word if field < 0 else word & SLOT_LIMIT
                if slot > discovered:
                    assert slot == discovered + 1
                    discovered = slot
                group = indices[slot]
                assert group > previous
                previous = group
                if field < 0:
                    length = next(directory)
                else:
                    length = word >> 21
                    if not length:
                        length = next(directory)
                        assert length > 2047
                assert 0 < length <= records - len(expected)
                first = offsets[group]
                offsets[group] += length
                assert offsets[group] <= ref["group_offsets"][group + 1]
                expected.extend(range(first, offsets[group]))
            assert next(directory, None) is None and len(expected) == records
            assert (field < 0) == (discovered > SLOT_LIMIT and local_groups > 0)
            for start in range(0, records, header["capacity"]):
                chunk = expected[start:start + header["capacity"]]
                values = aligned_end(data, cursor, 3 * len(chunk))
                for j, index in enumerate(chunk):
                    p = cursor + 3 * j
                    local = int.from_bytes(data[p:p + 3], "little")
                    assert local < rows and base + local + 1 == ref["positions"][index]
                    assert data[values + 8*j:values + 8*j + 8] == struct.pack("<d", ref["coefficients"][index])
                cursor = values + 8 * len(chunk)
        assert discovered == groups and offsets == ref["group_offsets"][1:]
        assert cursor == block["directory_offset"]
        cursor = block["block_end"]
    assert cursor == header["footer_start"] == len(data) - FOOTER.size
    assert struct.unpack_from("<qq8s", data, cursor) == (len(data), header["generation"], b"ANG-DONE")

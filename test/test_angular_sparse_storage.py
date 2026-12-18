"""Independent protocol parser, cross-language checks, and corruption tests for CSF--ANG v1."""
from __future__ import annotations

import math
import os
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

HEADER = struct.Struct("<8s10i6q32s2q d2i".replace(" ", ""))
BLOCK = struct.Struct("<2i2q4q4q")
FOOTER = struct.Struct("<2q8s")
MAGIC = b"CSF--ANG"
FOOTER_MAGIC = b"ANG-DONE"
HEADER_BYTES = 160
BLOCK_ENTRY_BYTES = 88
FOOTER_BYTES = 24
MAX_LOCAL_POSITION = 2_147_483_646
FNV_OFFSET = 0xCBF29CE484222325
FNV_PRIME = 0x100000001B3

HEADER_FIELDS = (
    "magic", "version", "endian", "header_size", "entry_size", "capacity", "order_kind",
    "rank", "rank_count", "radix", "kmax", "generation", "block_count", "csf_count",
    "orbital_count", "electron_count", "core_subshell_count", "basis", "table_start",
    "footer_start", "cutoff", "interaction_flags", "angular_convention",
)
HEADER_OFFSETS = {
    "version": 8, "endian": 12, "header_size": 16, "entry_size": 20, "capacity": 24,
    "order_kind": 28, "rank": 32, "rank_count": 36, "radix": 40, "kmax": 44,
    "generation": 48, "block_count": 56, "csf_count": 64, "orbital_count": 72,
    "electron_count": 80, "core_subshell_count": 88, "table_start": 128,
    "footer_start": 136, "cutoff": 144, "interaction_flags": 152,
    "angular_convention": 156,
}
BLOCK_FIELDS = (
    "two_j", "parity", "csf_count", "cutoff", "local_columns", "sparse_positions",
    "group_count", "contribution_count", "sparse_offset", "directory_offset",
    "data_offset", "block_end",
)
BLOCK_OFFSETS = {
    "two_j": 0, "parity": 4, "csf_count": 8, "cutoff": 16, "local_columns": 24,
    "sparse_positions": 32, "group_count": 40, "contribution_count": 48,
    "sparse_offset": 56, "directory_offset": 64, "data_offset": 72, "block_end": 80,
}
BLOCK_FIELD_SIZES = {
    "two_j": "i", "parity": "i", "csf_count": "q", "cutoff": "q", "local_columns": "q",
    "sparse_positions": "q", "group_count": "q", "contribution_count": "q",
    "sparse_offset": "q", "directory_offset": "q", "data_offset": "q", "block_end": "q",
}


def align8(value: int) -> int:
    return (value + 7) & ~7


def segment_length(count: int) -> int:
    return align8(4 * count) + 8 * count


def expected_size(
    header: dict, block: dict, *, data_override: int | None = None
) -> int:
    channels = header["kmax"] + 2
    sparse = align8(4 * (block["local_columns"] + 1 + block["sparse_positions"]))
    directory = align8(
        8 * (channels + 1) + 8 * (block["group_count"] + 1) + 4 * block["group_count"]
    )
    capacity = header["capacity"]
    count = block["contribution_count"]
    if data_override is not None:
        data = data_override
    elif count == 0:
        data = 0
    else:
        full, remainder = divmod(count, capacity)
        data = full * segment_length(capacity)
        if remainder:
            data += segment_length(remainder)
    return (
        HEADER_BYTES + BLOCK_ENTRY_BYTES * header["block_count"]
        + sparse + directory + data + FOOTER_BYTES
    )


def parse_file(path: Path) -> dict:
    data = path.read_bytes()
    if len(data) < HEADER_BYTES + BLOCK_ENTRY_BYTES + FOOTER_BYTES:
        raise ValueError("file too small")
    raw_header = HEADER.unpack_from(data, 0)
    header = dict(zip(HEADER_FIELDS, raw_header))
    if header["magic"] != MAGIC:
        raise ValueError("bad magic")
    if header["version"] != 1 or header["endian"] != 0x01020304:
        raise ValueError("bad version or endian")
    if header["header_size"] != HEADER_BYTES or header["entry_size"] != BLOCK_ENTRY_BYTES:
        raise ValueError("bad header sizes")
    if header["table_start"] != HEADER_BYTES:
        raise ValueError("bad table start")
    if not 1 <= header["capacity"] <= 65536:
        raise ValueError("bad capacity")
    if header["order_kind"] not in (0, 1):
        raise ValueError("bad order kind")
    if header["kmax"] < 0 or (header["kmax"] != 0 and header["kmax"] % 2 == 0):
        raise ValueError("bad kmax")
    if header["block_count"] < 1:
        raise ValueError("bad block count")
    if header["footer_start"] != len(data) - FOOTER_BYTES:
        raise ValueError("footer start mismatch")
    table_end = HEADER_BYTES + BLOCK_ENTRY_BYTES * header["block_count"]
    if table_end > header["footer_start"]:
        raise ValueError("table overruns footer")
    stored_length, footer_generation, footer_magic = FOOTER.unpack_from(data, len(data) - FOOTER_BYTES)
    if footer_magic != FOOTER_MAGIC:
        raise ValueError("bad footer magic")
    if stored_length != len(data) or footer_generation != header["generation"]:
        raise ValueError("footer length or generation mismatch")

    channels = header["kmax"] + 2
    blocks = []
    expected_offset = table_end
    csf_sum = 0
    for block_index in range(header["block_count"]):
        entry_offset = HEADER_BYTES + block_index * BLOCK_ENTRY_BYTES
        values = BLOCK.unpack_from(data, entry_offset)
        block = dict(zip(BLOCK_FIELDS, values))
        if any(block[name] < 0 for name in ("csf_count", "local_columns", "sparse_positions",
                                            "group_count", "contribution_count")):
            raise ValueError("negative block dimension")
        if block["local_columns"] == 0:
            expected_columns = 0
        else:
            expected_columns = 1 + (block["csf_count"] - 1 - header["rank"]) // header["rank_count"]
        if block["local_columns"] != expected_columns:
            raise ValueError("local column mismatch")
        sparse_len = align8(4 * (block["local_columns"] + 1 + block["sparse_positions"]))
        directory_len = align8(
            8 * (channels + 1) + 8 * (block["group_count"] + 1) + 4 * block["group_count"]
        )
        if block["sparse_offset"] != expected_offset:
            raise ValueError("sparse offset not contiguous")
        if block["directory_offset"] != block["sparse_offset"] + sparse_len:
            raise ValueError("directory offset mismatch")
        count = block["contribution_count"]
        if count == 0:
            data_len = 0
        else:
            full, remainder = divmod(count, header["capacity"])
            data_len = full * segment_length(header["capacity"])
            if remainder:
                data_len += segment_length(remainder)
        if block["data_offset"] != block["directory_offset"] + directory_len:
            raise ValueError("data offset mismatch")
        if block["block_end"] != block["data_offset"] + data_len:
            raise ValueError("block end mismatch")
        if block["block_end"] > header["footer_start"]:
            raise ValueError("block beyond footer")
        if block["local_columns"] == 0 and any(
            block[name] != 0 for name in ("sparse_positions", "group_count", "contribution_count")
        ):
            raise ValueError("empty rank has nonzero counts")
        if (block["group_count"] == 0) != (count == 0):
            raise ValueError("group/contribution zero mismatch")

        sparse_bytes = data[block["sparse_offset"]:block["sparse_offset"] + sparse_len]
        logical_sparse = 4 * (block["local_columns"] + 1 + block["sparse_positions"])
        if any(sparse_bytes[logical_sparse:]):
            raise ValueError("nonzero sparse padding")
        column_ends = list(struct.unpack_from(f"<{block['local_columns'] + 1}i", sparse_bytes, 0))
        rows = list(struct.unpack_from(
            f"<{block['sparse_positions']}i", sparse_bytes, 4 * (block["local_columns"] + 1)
        )) if block["sparse_positions"] else []
        if not column_ends or column_ends[0] != 0:
            raise ValueError("column_ends must start at zero")
        if column_ends[-1] != block["sparse_positions"]:
            raise ValueError("column_ends must end at sparse positions")
        previous_end = 0
        for column_index in range(1, block["local_columns"] + 1):
            end = column_ends[column_index]
            global_column = header["rank"] + 1 + (column_index - 1) * header["rank_count"]
            if end <= previous_end:
                raise ValueError("column_ends not increasing")
            previous_row = 0
            for position in range(previous_end + 1, end + 1):
                row = rows[position - 1]
                if position > previous_end + 1 and row <= previous_row:
                    raise ValueError("row indices not increasing")
                if not 1 <= row <= global_column:
                    raise ValueError("row outside column")
                previous_row = row
            if previous_row != global_column:
                raise ValueError("column does not end at diagonal")
            previous_end = end

        directory_bytes = data[block["directory_offset"]:block["directory_offset"] + directory_len]
        logical_directory = 8 * (channels + 1) + 8 * (block["group_count"] + 1) + 4 * block["group_count"]
        if any(directory_bytes[logical_directory:]):
            raise ValueError("nonzero directory padding")
        channel_offsets = list(struct.unpack_from(f"<{channels + 1}q", directory_bytes, 0))
        group_offsets_offset = 8 * (channels + 1)
        group_offsets = list(struct.unpack_from(
            f"<{block['group_count'] + 1}q", directory_bytes, group_offsets_offset
        ))
        labels_offset = group_offsets_offset + 8 * (block["group_count"] + 1)
        labels = list(struct.unpack_from(
            f"<{block['group_count']}i", directory_bytes, labels_offset
        )) if block["group_count"] else []
        if channel_offsets[0] != 0 or channel_offsets[-1] != block["group_count"]:
            raise ValueError("channel offsets bounds invalid")
        if any(b < a for a, b in zip(channel_offsets, channel_offsets[1:])):
            raise ValueError("channel offsets decrease")
        if group_offsets[0] != 0 or group_offsets[-1] != count:
            raise ValueError("group offsets bounds invalid")
        if any(b <= a for a, b in zip(group_offsets, group_offsets[1:])):
            raise ValueError("empty group")
        for index in range(block["group_count"]):
            if labels[index] <= 0:
                raise ValueError("nonpositive label")
        for channel in range(channels):
            group_slice = labels[channel_offsets[channel]:channel_offsets[channel + 1]]
            if any(b <= a for a, b in zip(group_slice, group_slice[1:])):
                raise ValueError("labels not strictly ascending")

        positions: list[int] = []
        coefficients: list[float] = []
        segments = []
        segment_offset = block["data_offset"]
        capacity = header["capacity"]
        remaining = count
        segment_index = 0
        while remaining > 0:
            segment_count = min(capacity, remaining)
            payload_len = segment_length(segment_count)
            payload = data[segment_offset:segment_offset + payload_len]
            aligned_positions = align8(4 * segment_count)
            if any(payload[4 * segment_count:aligned_positions]):
                raise ValueError("nonzero segment padding")
            segment_positions = list(struct.unpack_from(f"<{segment_count}i", payload, 0))
            coefficient_bytes = payload[aligned_positions:aligned_positions + 8 * segment_count]
            segment_coefficients = list(struct.unpack(f"<{segment_count}d", coefficient_bytes))
            segments.append({
                "segment_index": segment_index,
                "first_index": len(positions),
                "count": segment_count,
                "payload_offset": segment_offset,
                "position_offset": segment_offset,
                "coefficient_offset": segment_offset + aligned_positions,
                "coefficient_bytes": coefficient_bytes,
            })
            positions.extend(segment_positions)
            coefficients.extend(segment_coefficients)
            segment_offset += payload_len
            remaining -= segment_count
            segment_index += 1
        if segment_offset != block["block_end"]:
            raise ValueError("segment data length mismatch")
        if any(not 1 <= position <= block["sparse_positions"] for position in positions):
            raise ValueError("position outside sparse structure")
        if any(not math.isfinite(value) for value in coefficients):
            raise ValueError("nonfinite coefficient")
        if header["order_kind"] == 1:
            for group in range(block["group_count"]):
                start, end = group_offsets[group], group_offsets[group + 1]
                if any(positions[i] < positions[i - 1] for i in range(start + 1, end)):
                    raise ValueError("canonical order decreases within group")

        block.update({
            "column_ends": column_ends, "rows": rows,
            "channel_offsets": channel_offsets, "group_offsets": group_offsets,
            "labels": labels, "positions": positions, "coefficients": coefficients,
            "segments": segments,
            "sparse_off": block["sparse_offset"],
            "sparse_len": sparse_len,
            "rows_off": block["sparse_offset"] + 4 * (block["local_columns"] + 1),
            "dir_off": block["directory_offset"],
            "channel_offsets_off": block["directory_offset"],
            "group_offsets_off": block["directory_offset"] + group_offsets_offset,
            "labels_off": block["directory_offset"] + labels_offset,
            "data_off": block["data_offset"],
            "block_entry_offset": entry_offset,
            "index": block_index,
        })
        blocks.append(block)
        csf_sum += block["csf_count"]
        expected_offset = block["block_end"]

    if expected_offset != header["footer_start"]:
        raise ValueError("block end differs from footer start")
    if csf_sum != header["csf_count"]:
        raise ValueError("CSF sum mismatch")
    size_expected = expected_size(header, blocks[0]) if len(blocks) == 1 else None
    if size_expected is not None and size_expected != len(data):
        raise ValueError(f"size formula mismatch {size_expected} != {len(data)}")
    return {"header": header, "blocks": blocks, "data": data, "size": len(data)}


EXPECTED_STANDARD = {
    "empty_partition": {
        "size": 312, "kmax": 0, "rank": 1, "rank_count": 2, "csf_count": 1,
        "block": (0, 1, 1, 0, 0, 0, 0, 0), "ends": [0], "rows": [],
        "channels": [0, 0, 0], "groups": [0], "labels": [], "positions": [], "coeffs": [],
    },
    "single_diagonal_t_layout": {
        "size": 352, "kmax": 0, "rank": 0, "rank_count": 1, "csf_count": 1,
        "block": (0, 1, 1, 0, 1, 1, 1, 1), "ends": [0, 1], "rows": [1],
        "channels": [0, 1, 1], "groups": [0, 1], "labels": [217], "positions": [1],
        "coeffs": [1.0],
    },
    "rank_without_columns": {
        "size": 320, "kmax": 1, "rank": 1, "rank_count": 2, "csf_count": 1,
        "block": (2, -1, 1, 0, 0, 0, 0, 0), "ends": [0], "rows": [],
        "channels": [0, 0, 0, 0], "groups": [0], "labels": [], "positions": [], "coeffs": [],
    },
    "no_contributions": {
        "size": 328, "kmax": 1, "rank": 0, "rank_count": 1, "csf_count": 1,
        "block": (0, 1, 1, 0, 1, 1, 0, 0), "ends": [0, 1], "rows": [1],
        "channels": [0, 0, 0, 0], "groups": [0], "labels": [], "positions": [], "coeffs": [],
    },
    "off_diagonal_t": {
        "size": 368, "kmax": 1, "rank": 0, "rank_count": 1, "csf_count": 2,
        "block": (0, 1, 2, 0, 2, 3, 1, 1), "ends": [0, 1, 3], "rows": [1, 1, 2],
        "channels": [0, 1, 1, 1], "groups": [0, 1], "labels": [217], "positions": [2],
        "coeffs": [-1.5],
    },
    "canonical_segments": {
        "size": 440, "kmax": 1, "rank": 0, "rank_count": 1, "csf_count": 3,
        "block": (0, 1, 3, 0, 3, 6, 2, 5), "ends": [0, 1, 3, 6], "rows": [1, 1, 2, 1, 2, 3],
        "channels": [0, 2, 2, 2], "groups": [0, 3, 5], "labels": [217, 218],
        "positions": [2, 2, 4, 4, 4], "coeffs": [1.0, -0.0, -1.25, 2.5, -2.0],
    },
    "unsorted_original_order": {
        "size": 408, "kmax": 1, "rank": 0, "rank_count": 1, "csf_count": 3,
        "block": (0, 1, 3, 0, 3, 6, 1, 3), "ends": [0, 1, 3, 6], "rows": [1, 1, 2, 1, 2, 3],
        "channels": [0, 1, 1, 1], "groups": [0, 3], "labels": [217],
        "positions": [5, 2, 4], "coeffs": [0.5, -0.25, 0.125],
    },
    "mixed_channels": {
        "size": 384, "kmax": 1, "rank": 0, "rank_count": 1, "csf_count": 2,
        "block": (0, 1, 2, 0, 2, 3, 2, 2), "ends": [0, 1, 3], "rows": [1, 1, 2],
        "channels": [0, 0, 1, 2], "groups": [0, 1, 2], "labels": [10031043, 10031043],
        "positions": [2, 2], "coeffs": [0.5, -0.25],
    },
}


def bits_of(value: float) -> int:
    return struct.unpack("<Q", struct.pack("<d", value))[0]


def fnv1a(data: bytes) -> int:
    value = FNV_OFFSET
    for byte in data:
        value ^= byte
        value = (value * FNV_PRIME) & 0xFFFFFFFFFFFFFFFF
    return value


def run_probe(probe: Path, *args: str, expect_ok: bool = True) -> subprocess.CompletedProcess[str]:
    result = subprocess.run([str(probe), *args], text=True, capture_output=True)
    if expect_ok and result.returncode != 0:
        raise AssertionError(f"probe failed: {args}\n{result.stdout}\n{result.stderr}")
    if not expect_ok and result.returncode == 0:
        raise AssertionError(f"probe unexpectedly accepted: {args}\n{result.stdout}")
    return result


def run_c(cprobe: Path, path: Path, brief: bool = False, expect_ok: bool = True) -> str:
    command = [str(cprobe), str(path)] + (["--brief"] if brief else [])
    result = subprocess.run(command, text=True, capture_output=True)
    if expect_ok and result.returncode != 0:
        raise AssertionError(f"C checker failed: {path}\n{result.stderr}")
    if not expect_ok and result.returncode == 0:
        raise AssertionError(f"C checker unexpectedly accepted: {path}\n{result.stdout}")
    return result.stdout


def compare_c_output(cprobe: Path, parsed: dict, path: Path, brief: bool) -> None:
    output = run_c(cprobe, path, brief=brief)
    lines = output.strip().splitlines()
    header = parsed["header"]
    block = parsed["blocks"][0]
    header_tokens = lines[0].split()
    assert header_tokens[0] == "HEADER"
    values = header_tokens[1:]
    expected_header = [
        header["version"], header["endian"], header["header_size"], header["entry_size"],
        header["capacity"], header["order_kind"], header["rank"], header["rank_count"],
        header["radix"], header["kmax"], header["generation"], header["block_count"],
        header["csf_count"], header["orbital_count"], header["electron_count"],
        header["core_subshell_count"], bytes(v & 0xFF for v in header["basis"]).hex(),
        header["table_start"], header["footer_start"], f"{bits_of(header['cutoff']):016x}",
        header["interaction_flags"], header["angular_convention"],
    ]
    assert len(values) == len(expected_header), (len(values), len(expected_header))
    for token, expected in zip(values, expected_header):
        if isinstance(expected, str):
            assert token == expected, (token, expected)
        else:
            assert int(token) == expected, (token, expected)
    block_tokens = lines[1].split()
    assert block_tokens[0] == "BLOCK"
    assert int(block_tokens[1]) == 1
    expected_block = [
        block["two_j"], block["parity"], block["csf_count"], block["cutoff"],
        block["local_columns"], block["sparse_positions"], block["group_count"],
        block["contribution_count"], block["sparse_offset"], block["directory_offset"],
        block["data_offset"], block["block_end"],
    ]
    assert [int(token) for token in block_tokens[2:]] == expected_block
    if brief:
        assert lines[2].split()[0] == "SUMMARY"
        tokens = lines[2].split()
        position_bytes = struct.pack(f"<{len(block['positions'])}i", *block["positions"]) \
            if block["positions"] else b""
        coefficient_bytes = struct.pack(
            f"<{len(block['coefficients'])}d", *block["coefficients"]
        ) if block["coefficients"] else b""
        assert [int(token) for token in tokens[1:6]] == [
            1, block["local_columns"], block["sparse_positions"],
            block["group_count"], block["contribution_count"],
        ]
        assert int(tokens[6], 16) == fnv1a(position_bytes)
        assert int(tokens[7], 16) == fnv1a(coefficient_bytes)
        return
    tables = {}
    for line in lines[2:]:
        tokens = line.split()
        tables[tokens[0]] = tokens
    def check_ints(name: str, expected: list[int]) -> None:
        tokens = tables[name]
        assert int(tokens[1]) == 1
        assert int(tokens[2]) == len(expected)
        assert [int(token) for token in tokens[3:]] == expected
    check_ints("ENDS", block["column_ends"])
    check_ints("ROWS", block["rows"])
    check_ints("CHANNELS", block["channel_offsets"])
    check_ints("GROUPS", block["group_offsets"])
    check_ints("LABELS", block["labels"])
    check_ints("POSITIONS", block["positions"])
    coefficient_tokens = tables["COEFFICIENTS"]
    assert int(coefficient_tokens[1]) == 1
    assert int(coefficient_tokens[2]) == len(block["coefficients"])
    assert [int(token, 16) for token in coefficient_tokens[3:]] == [
        bits_of(value) for value in block["coefficients"]
    ]


def check_standard_fixtures(probe: Path, cprobe: Path, folder: Path) -> None:
    result = run_probe(probe, "--write-fixtures", str(folder))
    lines = result.stdout.strip().splitlines()
    assert len(lines) == len(EXPECTED_STANDARD)
    reported = dict(line.split() for line in lines)
    for name, expected in EXPECTED_STANDARD.items():
        path = folder / f"{name}.spin-angular"
        assert path.exists()
        parsed = parse_file(path)
        header = parsed["header"]
        block = parsed["blocks"][0]
        assert parsed["size"] == expected["size"], (name, parsed["size"])
        assert int(reported[name]) == expected["size"]
        assert header["kmax"] == expected["kmax"]
        assert header["rank"] == expected["rank"]
        assert header["rank_count"] == expected["rank_count"]
        assert header["csf_count"] == expected["csf_count"]
        assert (block["two_j"], block["parity"], block["csf_count"], block["cutoff"],
                block["local_columns"], block["sparse_positions"], block["group_count"],
                block["contribution_count"]) == expected["block"]
        assert block["column_ends"] == expected["ends"]
        assert block["rows"] == expected["rows"]
        assert block["channel_offsets"] == expected["channels"]
        assert block["group_offsets"] == expected["groups"]
        assert block["labels"] == expected["labels"]
        assert block["positions"] == expected["positions"]
        assert len(block["coefficients"]) == len(expected["coeffs"])
        assert all(
            bits_of(actual) == bits_of(wanted)
            for actual, wanted in zip(block["coefficients"], expected["coeffs"])
        )
        if name == "canonical_segments":
            assert math.copysign(1.0, block["coefficients"][1]) < 0.0
            assert header["order_kind"] == 1
            assert header["capacity"] == 2
            assert [segment["count"] for segment in block["segments"]] == [2, 2, 1]
        if name == "unsorted_original_order":
            assert header["order_kind"] == 0
        run_probe(probe, "--verify", str(path))
        stream = run_probe(probe, "--verify-stream", str(path))
        assert f"ok-stream {path} {len(block['positions'])}" == stream.stdout.strip()
        compare_c_output(cprobe, parsed, path, brief=False)
        if name in ("empty_partition", "single_diagonal_t_layout"):
            run_probe(probe, "--verify-strict", str(path), expect_ok=False)
        else:
            run_probe(probe, "--verify-strict", str(path))


def check_boundary_fixtures(probe: Path, cprobe: Path, folder: Path) -> None:
    run_probe(probe, "--write-boundary", str(folder))
    cases = [(1, [0, 1, 2, 3]), (3, [0, 2, 3, 4, 5, 6, 7]),
             (65536, [0, 65535, 65536, 65537, 131071, 131072, 131073])]
    total_segments = 0
    for capacity, counts in cases:
        for count in counts:
            path = folder / f"boundary-c{capacity}-n{count}.spin-angular"
            parsed = parse_file(path)
            header = parsed["header"]
            block = parsed["blocks"][0]
            assert header["capacity"] == capacity
            assert block["contribution_count"] == count
            expected_segments = 0 if count == 0 else count // capacity + (count % capacity != 0)
            assert len(block["segments"]) == expected_segments
            total_segments += expected_segments
            assert len(block["positions"]) == count
            assert all(position == 2 for position in block["positions"])
            if count >= 3:
                assert math.copysign(1.0, block["coefficients"][2]) < 0.0
            run_probe(probe, "--verify", str(path))
            if count <= 7 or count == 65537:
                run_probe(probe, "--verify-stream", str(path))
            compare_c_output(cprobe, parsed, path, brief=True)
    assert total_segments == 28


def set_field(buffer: bytearray, offset: int, fmt: str, value: float | int) -> None:
    struct.pack_into("<" + fmt, buffer, offset, value)


def write_mutation(folder: Path, name: str, data: bytes) -> Path:
    path = folder / f"mutated-{name}.spin-angular"
    path.write_bytes(data)
    return path


def check_reject(probe: Path, cprobe: Path, folder: Path, label: str, data: bytes,
                 check_c: bool = True) -> None:
    path = write_mutation(folder, label.replace(" ", "-"), data)
    run_probe(probe, "--verify", str(path), expect_ok=False)
    if check_c:
        run_c(cprobe, path, expect_ok=False)


def check_mutations(probe: Path, cprobe: Path, folder: Path) -> None:
    base_path = folder / "off_diagonal_t.spin-angular"
    original = bytearray(base_path.read_bytes())
    parsed = parse_file(base_path)
    block = parsed["blocks"][0]
    header = parsed["header"]
    channels = header["kmax"] + 2

    def mutate_header(name: str, field: str, value: int | float, fmt: str = "i") -> None:
        mutated = bytearray(original)
        set_field(mutated, HEADER_OFFSETS[field], fmt, value)
        check_reject(probe, cprobe, folder, f"header-{name}", bytes(mutated))

    mutated = bytearray(original)
    mutated[0] ^= 1
    check_reject(probe, cprobe, folder, "header-magic", bytes(mutated))
    mutate_header("version", "version", 2)
    mutate_header("endian", "endian", 0x01020305)
    mutate_header("header-size", "header_size", 168)
    mutate_header("entry-size", "entry_size", 96)
    mutate_header("table-start", "table_start", 0, "q")
    mutate_header("capacity-zero", "capacity", 0)
    mutate_header("capacity-large", "capacity", 65537)
    mutate_header("order-kind", "order_kind", 2)
    mutate_header("rank-negative", "rank", -1)
    mutate_header("rank-range", "rank", 1)
    mutate_header("rank-count", "rank_count", 0)
    mutate_header("radix", "radix", 1)
    mutate_header("orbital-range", "orbital_count", 215, "q")
    mutate_header("kmax-even", "kmax", 2)
    mutate_header("kmax-negative", "kmax", -1)
    mutate_header("generation", "generation", -1, "q")
    mutate_header("block-count", "block_count", 0, "q")
    mutate_header("csf-count", "csf_count", 0, "q")
    mutate_header("electron-count", "electron_count", -1, "q")
    mutate_header("core-count", "core_subshell_count", 2, "q")
    mutate_header("cutoff-nan", "cutoff", float("nan"), "d")
    mutate_header("cutoff-negative", "cutoff", -1.0, "d")
    mutate_header("flags-combined", "interaction_flags", 3)
    mutate_header("flags-unknown", "interaction_flags", 4)
    mutate_header("convention", "angular_convention", 2)
    mutate_header("footer-start", "footer_start", header["footer_start"] + 8, "q")

    def mutate_block(name: str, field: str, value: int) -> None:
        mutated = bytearray(original)
        set_field(mutated, HEADER_BYTES + BLOCK_OFFSETS[field], BLOCK_FIELD_SIZES[field], value)
        check_reject(probe, cprobe, folder, f"block-{name}", bytes(mutated))

    mutate_block("two-j-odd", "two_j", 1)
    mutate_block("two-j-negative", "two_j", -2)
    mutate_block("parity", "parity", 0)
    mutate_block("csf-zero", "csf_count", 0)
    mutate_block("csf-mismatch", "csf_count", 3)
    mutate_block("cutoff-large", "cutoff", 3)
    mutate_block("full-interaction-cutoff", "cutoff", 1)
    mutate_block("local-columns", "local_columns", 1)
    mutate_block("sparse-too-small", "sparse_positions", 1)
    mutate_block("sparse-over-limit", "sparse_positions", MAX_LOCAL_POSITION + 1)
    mutate_block("group-mismatch", "group_count", 2)
    mutate_block("group-no-contributions", "group_count", 0)
    mutate_block("offset-gap", "sparse_offset", block["sparse_offset"] + 4)
    mutate_block("directory-offset", "directory_offset", block["directory_offset"] + 8)
    mutate_block("data-offset", "data_offset", block["data_offset"] + 8)
    mutate_block("block-end", "block_end", block["block_end"] - 4)
    mutate_block("block-end-large", "block_end", block["block_end"] + 4)

    mutated = bytearray(original)
    mutated[-1] ^= 1
    check_reject(probe, cprobe, folder, "footer-magic", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, len(mutated) - FOOTER_BYTES, "q", len(mutated) - 8)
    check_reject(probe, cprobe, folder, "footer-length", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, len(mutated) - FOOTER_BYTES + 8, "q", 43)
    check_reject(probe, cprobe, folder, "footer-generation", bytes(mutated))
    check_reject(probe, cprobe, folder, "truncated", bytes(original[:-1]))
    check_reject(probe, cprobe, folder, "trailing-bytes", bytes(original + b"x"))

    # Sparse and directory region padding.
    no_contrib_path = folder / "no_contributions.spin-angular"
    no_contrib = bytearray(no_contrib_path.read_bytes())
    no_contrib_parsed = parse_file(no_contrib_path)
    no_contrib_block = no_contrib_parsed["blocks"][0]
    mutated = bytearray(no_contrib)
    padding_offset = no_contrib_block["sparse_off"] + 4 * (
        no_contrib_block["local_columns"] + 1 + no_contrib_block["sparse_positions"]
    )
    assert padding_offset < no_contrib_block["dir_off"]
    mutated[padding_offset] = 1
    check_reject(probe, cprobe, folder, "sparse-padding", bytes(mutated))
    mutated = bytearray(original)
    directory_padding = block["dir_off"] + 8 * (channels + 1) + 8 * (block["group_count"] + 1) + 4 * block["group_count"]
    mutated[directory_padding] = 1
    check_reject(probe, cprobe, folder, "directory-padding", bytes(mutated))

    # Sparse region corruptions.
    mutated = bytearray(original)
    set_field(mutated, block["sparse_off"], "i", 1)
    check_reject(probe, cprobe, folder, "column-ends-first", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["sparse_off"] + 4 * block["local_columns"], "i", 2)
    check_reject(probe, cprobe, folder, "column-ends-last", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["rows_off"], "i", 2)
    check_reject(probe, cprobe, folder, "row-outside-column", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["rows_off"] + 4, "i", 2)
    check_reject(probe, cprobe, folder, "row-not-increasing", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["rows_off"] + 8, "i", 1)
    check_reject(probe, cprobe, folder, "missing-diagonal", bytes(mutated))

    # Directory corruptions.
    mutated = bytearray(original)
    set_field(mutated, block["channel_offsets_off"], "q", 1)
    check_reject(probe, cprobe, folder, "channel-offsets-first", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["channel_offsets_off"] + 8 * channels, "q", 0)
    check_reject(probe, cprobe, folder, "channel-offsets-last", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["channel_offsets_off"] + 8, "q", 2)
    check_reject(probe, cprobe, folder, "channel-offsets-decrease", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["group_offsets_off"], "q", 1)
    check_reject(probe, cprobe, folder, "group-offsets-first", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["group_offsets_off"] + 8, "q", 0)
    check_reject(probe, cprobe, folder, "group-empty", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["labels_off"], "i", 0)
    check_reject(probe, cprobe, folder, "label-zero", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["labels_off"], "i", 216)
    check_reject(probe, cprobe, folder, "label-t-equal-orbitals", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["labels_off"], "i", 215 * 17 + 18)
    check_reject(probe, cprobe, folder, "label-t-out-of-range", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, block["labels_off"], "i", 999983)
    check_reject(probe, cprobe, folder, "label-t-invalid-decode", bytes(mutated))

    # Physical label ordering and V(0) direct monopole.
    canonical_base = folder / "canonical_segments.spin-angular"
    canonical_original = bytearray(canonical_base.read_bytes())
    canonical_parsed_base = parse_file(canonical_base)
    canonical_block_base = canonical_parsed_base["blocks"][0]
    mutated = bytearray(canonical_original)
    set_field(mutated, canonical_block_base["labels_off"] + 4, "i", 217)
    check_reject(probe, cprobe, folder, "labels-not-ascending", bytes(mutated))
    mixed_path = folder / "mixed_channels.spin-angular"
    mixed_original = bytearray(mixed_path.read_bytes())
    mixed_parsed = parse_file(mixed_path)
    mixed_block = mixed_parsed["blocks"][0]
    mutated = bytearray(mixed_original)
    set_field(mutated, mixed_block["labels_off"], "i", 9_985_032)
    check_reject(probe, cprobe, folder, "v0-direct-monopole", bytes(mutated))
    mutated = bytearray(mixed_original)
    set_field(mutated, mixed_block["labels_off"] + 4, "i", 9_985_032)
    monopole_v1 = write_mutation(folder, "v1-equal-pairs-allowed", bytes(mutated))
    parse_file(monopole_v1)
    run_probe(probe, "--verify", str(monopole_v1))
    run_c(cprobe, monopole_v1)
    mutated = bytearray(mixed_original)
    set_field(mutated, mixed_block["labels_off"], "i", 10_493_293)
    check_reject(probe, cprobe, folder, "v-label-invalid", bytes(mutated))

    # Segment payload corruptions.
    segment = block["segments"][0]
    mutated = bytearray(original)
    set_field(mutated, segment["position_offset"], "i", 0)
    check_reject(probe, cprobe, folder, "position-zero", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, segment["position_offset"], "i", block["sparse_positions"] + 1)
    check_reject(probe, cprobe, folder, "position-large", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, segment["position_offset"], "i", 1)
    check_reject(probe, cprobe, folder, "diagonal-t", bytes(mutated))
    mutated = bytearray(original)
    set_field(mutated, segment["position_offset"], "i", 3)
    check_reject(probe, cprobe, folder, "diagonal-t-last", bytes(mutated))
    for name, value in (("nan", float("nan")), ("inf", float("inf")), ("neg-inf", float("-inf"))):
        mutated = bytearray(original)
        set_field(mutated, segment["coefficient_offset"], "d", value)
        check_reject(probe, cprobe, folder, f"coefficient-{name}", bytes(mutated))
    # Single-segment canonical padding is only legal when 4*count is not aligned.
    canonical_path = folder / "canonical_segments.spin-angular"
    canonical = bytearray(canonical_path.read_bytes())
    canonical_parsed = parse_file(canonical_path)
    canonical_block = canonical_parsed["blocks"][0]
    for canonical_segment in canonical_block["segments"]:
        padded = align8(4 * canonical_segment["count"])
        if padded > 4 * canonical_segment["count"]:
            mutated = bytearray(canonical)
            mutated[canonical_segment["position_offset"] + 4 * canonical_segment["count"]] = 1
            check_reject(probe, cprobe, folder, "segment-padding", bytes(mutated))
            break
    # Cross-segment canonical order: segment 1 ends with position 4, segment 2 begins with 2.
    mutated = bytearray(canonical)
    set_field(mutated, canonical_block["segments"][0]["position_offset"] + 4, "i", 4)
    set_field(mutated, canonical_block["segments"][1]["position_offset"], "i", 2)
    cross_segment = write_mutation(folder, "cross-segment-decrease", bytes(mutated))
    run_probe(probe, "--verify", str(cross_segment), expect_ok=False)
    run_probe(probe, "--verify-stream", str(cross_segment), expect_ok=False)
    run_c(cprobe, cross_segment, expect_ok=False)
    # Decreasing positions in a different group are legal in canonical order.
    mutated = bytearray(canonical)
    set_field(mutated, canonical_block["segments"][1]["position_offset"] + 4, "i", 2)
    set_field(mutated, canonical_block["segments"][2]["position_offset"], "i", 2)
    different_group = write_mutation(folder, "different-group-decrease", bytes(mutated))
    parse_file(different_group)
    run_probe(probe, "--verify", str(different_group))
    run_probe(probe, "--verify-stream", str(different_group))
    run_c(cprobe, different_group)

    # A finite coefficient bit change is structurally legal but visible to logical comparison.
    mutated = bytearray(original)
    set_field(mutated, segment["coefficient_offset"], "d", -1.5000000000000002)
    changed_finite = write_mutation(folder, "changed-finite-coefficient", bytes(mutated))
    parsed_changed = parse_file(changed_finite)
    assert bits_of(parsed_changed["blocks"][0]["coefficients"][0]) != bits_of(-1.5)
    run_probe(probe, "--verify", str(changed_finite))
    run_c(cprobe, changed_finite)

    # Layout fixtures are rejected by the strict production entry.
    layout = folder / "single_diagonal_t_layout.spin-angular"
    run_probe(probe, "--verify-strict", str(layout), expect_ok=False)


def check_metadata_limits(probe: Path, folder: Path) -> None:
    original_path = folder / "off_diagonal_t.spin-angular"
    original = bytearray(original_path.read_bytes())
    parsed = parse_file(original_path)
    block = parsed["blocks"][0]

    # Oversized contribution count triggers checked int64 arithmetic before allocation.
    mutated = bytearray(original)
    set_field(mutated, HEADER_BYTES + BLOCK_OFFSETS["contribution_count"], "q", 1 << 62)
    overflow_path = write_mutation(folder, "int64-overflow", bytes(mutated))
    run_probe(probe, "--verify-metadata", str(overflow_path), expect_ok=False)

    # Sparse positions over the local position limit are rejected from metadata alone.
    mutated = bytearray(original)
    set_field(mutated, HEADER_BYTES + BLOCK_OFFSETS["sparse_positions"], "q", MAX_LOCAL_POSITION + 1)
    limit_path = write_mutation(folder, "position-limit", bytes(mutated))
    run_probe(probe, "--verify-metadata", str(limit_path), expect_ok=False)

    # Cross the signed and unsigned 32-bit boundaries without allocating the intervening payload.
    capacity = 65536
    channels = 3
    for contribution_count in (2**31 - 1, 2**31, 2**31 + 1, 2**32 + 1):
        local_columns, sparse_positions = 2, 3
        sparse_len = align8(4 * (local_columns + 1 + sparse_positions))
        directory_len = align8(8 * (channels + 1) + 8 * 2 + 4)
        data_off = HEADER_BYTES + BLOCK_ENTRY_BYTES + sparse_len + directory_len
        full, remainder = divmod(contribution_count, capacity)
        data_len = full * segment_length(capacity) + (segment_length(remainder) if remainder else 0)
        block_end = data_off + data_len
        footer_start = block_end
        file_size = footer_start + FOOTER_BYTES
        assert file_size > 2**31
        header_values = list(parsed["header"].values())
        header_values[HEADER_FIELDS.index("capacity")] = capacity
        header_values[HEADER_FIELDS.index("footer_start")] = footer_start
        header_bytes = HEADER.pack(*header_values)
        block_values = list(parsed["blocks"][0][name] for name in BLOCK_FIELDS)
        block_values[BLOCK_FIELDS.index("group_count")] = 1
        block_values[BLOCK_FIELDS.index("contribution_count")] = contribution_count
        block_values[BLOCK_FIELDS.index("sparse_offset")] = HEADER_BYTES + BLOCK_ENTRY_BYTES
        block_values[BLOCK_FIELDS.index("directory_offset")] = HEADER_BYTES + BLOCK_ENTRY_BYTES + sparse_len
        block_values[BLOCK_FIELDS.index("data_offset")] = data_off
        block_values[BLOCK_FIELDS.index("block_end")] = block_end
        block_bytes = BLOCK.pack(*block_values)
        directory = (
            struct.pack("<4q", 0, 1, 1, 1)
            + struct.pack("<2q", 0, contribution_count)
            + struct.pack("<i", 217)
            + b"\x00" * (directory_len - 8 * 4 - 8 * 2 - 4)
        )
        sparse = original[block["sparse_off"]:block["sparse_off"] + sparse_len]
        footer = FOOTER.pack(file_size, 42, FOOTER_MAGIC)
        huge_path = folder / "metadata-large.spin-angular"
        with huge_path.open("wb") as stream:
            stream.write(header_bytes)
            stream.write(block_bytes)
            stream.write(sparse)
            stream.write(directory)
            # Materialize just the last physical segment of the logical file.
            count = remainder or capacity
            stream.seek(footer_start - segment_length(count))
            stream.write(struct.pack("<i", 2) * count)
            stream.write(bytes(align8(4*count) - 4*count))
            stream.write(struct.pack("<d", -1.5) * count)
            stream.write(footer)
        assert huge_path.stat().st_size == file_size
        run_probe(probe, "--verify-metadata", str(huge_path))
        run_probe(probe, "--verify-last", str(huge_path))
        # A wrong length in the far-away footer is still detected.
        with huge_path.open("r+b") as stream:
            stream.seek(footer_start)
            stream.write(FOOTER.pack(file_size - 8, 42, FOOTER_MAGIC))
        run_probe(probe, "--verify-metadata", str(huge_path), expect_ok=False)
        huge_path.unlink()

    # A maximum-size local position count accepted as metadata without payload allocation.
    max_positions = MAX_LOCAL_POSITION
    sparse_len = align8(4 * (1 + max_positions))
    directory_len = align8(8 * 4 + 8 * 1)
    data_off = HEADER_BYTES + BLOCK_ENTRY_BYTES + sparse_len + directory_len
    footer_start = data_off
    file_size = footer_start + FOOTER_BYTES
    header_values = list(parsed["header"].values())
    header_values[HEADER_FIELDS.index("rank")] = 0
    header_values[HEADER_FIELDS.index("rank_count")] = 1
    header_values[HEADER_FIELDS.index("csf_count")] = 1
    header_values[HEADER_FIELDS.index("capacity")] = capacity
    header_values[HEADER_FIELDS.index("footer_start")] = footer_start
    header_values[HEADER_FIELDS.index("generation")] = 42
    header_bytes = HEADER.pack(*header_values)
    block_values = list(parsed["blocks"][0][name] for name in BLOCK_FIELDS)
    block_values[BLOCK_FIELDS.index("csf_count")] = 1
    block_values[BLOCK_FIELDS.index("local_columns")] = 1
    block_values[BLOCK_FIELDS.index("sparse_positions")] = max_positions
    block_values[BLOCK_FIELDS.index("group_count")] = 0
    block_values[BLOCK_FIELDS.index("contribution_count")] = 0
    block_values[BLOCK_FIELDS.index("sparse_offset")] = HEADER_BYTES + BLOCK_ENTRY_BYTES
    block_values[BLOCK_FIELDS.index("directory_offset")] = HEADER_BYTES + BLOCK_ENTRY_BYTES + sparse_len
    block_values[BLOCK_FIELDS.index("data_offset")] = data_off
    block_values[BLOCK_FIELDS.index("block_end")] = footer_start
    block_bytes = BLOCK.pack(*block_values)
    directory = struct.pack("<4q", 0, 0, 0, 0) + struct.pack("<q", 0)
    directory += b"\x00" * (directory_len - len(directory))
    max_path = folder / "metadata-max-position.spin-angular"
    with max_path.open("wb") as stream:
        stream.write(header_bytes)
        stream.write(block_bytes)
        stream.seek(0, os.SEEK_END)
        stream.seek(footer_start)
        stream.write(FOOTER.pack(file_size, 42, FOOTER_MAGIC))
    assert max_path.stat().st_size == file_size
    # Column ends need a valid final diagonal entry at position max_positions; write it sparsely.
    with max_path.open("r+b") as stream:
        stream.seek(HEADER_BYTES + BLOCK_ENTRY_BYTES)
        stream.write(struct.pack("<2i", 0, max_positions))
        stream.seek(HEADER_BYTES + BLOCK_ENTRY_BYTES + 4 * 2 + 4 * (max_positions - 1))
        stream.write(struct.pack("<i", 1))
    run_probe(probe, "--verify-metadata", str(max_path))
    max_path.unlink()


def main() -> int:
    if len(sys.argv) != 3:
        raise SystemExit("usage: test_angular_sparse_storage.py PROBE C_PROBE")
    probe = Path(sys.argv[1]).resolve()
    cprobe = Path(sys.argv[2]).resolve()
    temp_root = Path(os.environ.get("TMPDIR", tempfile.gettempdir()))
    temp_root.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="angular-sparse-", dir=temp_root) as directory:
        folder = Path(directory)
        standard_dir = folder / "standard"
        boundary_dir = folder / "boundary"
        standard_dir.mkdir()
        boundary_dir.mkdir()
        check_standard_fixtures(probe, cprobe, standard_dir)
        check_boundary_fixtures(probe, cprobe, boundary_dir)
        check_mutations(probe, cprobe, standard_dir)
        check_metadata_limits(probe, standard_dir)
    print("angular sparse storage independent checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

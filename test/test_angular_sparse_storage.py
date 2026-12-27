"""Independent protocol parser, cross-language checks, and corruption tests for ANG-CSFS."""
from __future__ import annotations

import math
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from angular_window_data import decode_windows

HEADER = struct.Struct("<8s64s8i6q2q d2i".replace(" ", ""))
BLOCK = struct.Struct("<2i2q4q4q")
FOOTER = struct.Struct("<2q8s")
MAGIC = b"ANG-CSFS"
FOOTER_MAGIC = b"ANG-DONE"
HEADER_BYTES = 184
BLOCK_ENTRY_BYTES = 88
FOOTER_BYTES = 24
MAX_LOCAL_POSITION = 2_147_483_646
HEADER_FIELDS = (
    "magic", "basis", "header_size", "entry_size", "capacity", "order_kind",
    "rank", "rank_count", "radix", "kmax", "generation", "block_count", "csf_count",
    "orbital_count", "electron_count", "core_subshell_count", "table_start",
    "footer_start", "cutoff", "interaction_flags", "angular_convention",
)
BLOCK_FIELDS = (
    "two_j", "parity", "csf_count", "cutoff", "local_columns", "sparse_positions",
    "group_count", "contribution_count", "sparse_offset", "data_offset",
    "directory_offset", "block_end",
)


def align8(value: int) -> int:
    return (value + 7) & ~7


def parse_file(path: Path) -> dict:
    data = path.read_bytes()
    if len(data) < HEADER_BYTES + BLOCK_ENTRY_BYTES + FOOTER_BYTES:
        raise ValueError("file too small")
    raw_header = HEADER.unpack_from(data, 0)
    header = dict(zip(HEADER_FIELDS, raw_header))
    if header["magic"] != MAGIC:
        raise ValueError("bad magic")
    if any(c not in b"0123456789abcdef" for c in header["basis"]):
        raise ValueError("bad basis")
    if header["header_size"] != HEADER_BYTES or header["entry_size"] != BLOCK_ENTRY_BYTES:
        raise ValueError("bad header sizes")
    if header["table_start"] != HEADER_BYTES:
        raise ValueError("bad table start")
    if not 1 <= header["capacity"] <= 65536:
        raise ValueError("bad capacity")
    if not 101 <= header["order_kind"] <= 123:
        raise ValueError("bad order kind")
    if not 1 <= header["kmax"] <= 67 or header["kmax"] % 2 == 0:
        raise ValueError("bad kmax")
    if not 0 <= header["rank"] < header["rank_count"]:
        raise ValueError("bad rank")
    if header["angular_convention"] != 1 or not 0 <= header["interaction_flags"] <= 2:
        raise ValueError("bad angular convention or interaction")
    if not math.isfinite(header["cutoff"]) or header["cutoff"] < 0:
        raise ValueError("bad cutoff")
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
        if block["csf_count"] <= 0 or block["parity"] not in (-1, 1):
            raise ValueError("invalid symmetry block")
        expected_columns = len(range(header["rank"], block["csf_count"], header["rank_count"]))
        if block["local_columns"] != expected_columns:
            raise ValueError("local column mismatch")
        if block["sparse_offset"] != expected_offset or block["block_end"] > header["footer_start"]:
            raise ValueError("bad block extent")
        if not expected_columns <= block["sparse_positions"] <= MAX_LOCAL_POSITION:
            raise ValueError("bad sparse position count")
        with path.open("rb") as stream:
            block.update(decode_windows(
                stream, block, power=header["order_kind"] - 100, capacity=header["capacity"],
                channels=channels, rank=header["rank"], ranks=header["rank_count"],
            ))
        blocks.append(block)
        csf_sum += block["csf_count"]
        expected_offset = block["block_end"]
    if expected_offset != header["footer_start"] or csf_sum != header["csf_count"]:
        raise ValueError("bad block totals")
    return {"header": header, "blocks": blocks, "data": data, "size": len(data)}


Group = tuple[int, int, list[tuple[int, float]]]
FixtureBlock = tuple[int, list[int], list[int], list[Group]]


def padded(data: bytes) -> bytes:
    return data + bytes(align8(len(data)) - len(data))


def make_shard(
    blocks: list[FixtureBlock], *, capacity: int = 1, power: int = 20,
    rank: int = 0, ranks: int = 1, orbitals: int = 3,
) -> bytes:
    """Independent window encoder for tiny fixtures, with canonical one-based positions."""
    entries, body = bytearray(), bytearray()
    base_offset = HEADER.size + BLOCK.size * len(blocks)
    width = 1 << power
    for number, (csfs, ends, rows, groups) in enumerate(blocks):
        sparse = base_offset + len(body)
        body.extend(padded(struct.pack(f"<{len(ends)}i", *ends)))
        start = base_offset + len(body)
        slots: dict[int, int] = {}
        total = 0
        for base in range(0, len(rows), width):
            local_rows = rows[base:base + width]
            directory: list[int] = []
            payload: list[tuple[int, float]] = []
            local_groups = 0
            for i, (_, _, records) in enumerate(groups):
                values = [(p - base - 1, value) for p, value in records if base < p <= base + width]
                if not values:
                    continue
                slot = slots.setdefault(i, len(slots) + 1)
                local_groups += 1
                if len(values) > 2047:
                    directory.extend((slot, len(values)))
                else:
                    directory.append(slot | (len(values) << 21))
                payload.extend(values)
            total += len(payload)
            body.extend(struct.pack("<4i", len(local_rows), len(payload), local_groups, len(directory)))
            body.extend(padded(struct.pack(f"<{len(local_rows)}i", *local_rows)))
            body.extend(padded(struct.pack(f"<{len(directory)}I", *directory)))
            for first in range(0, len(payload), capacity):
                segment = payload[first:first + capacity]
                body.extend(padded(b"".join(p.to_bytes(3, "little") for p, _ in segment)))
                body.extend(struct.pack(f"<{len(segment)}d", *(v for _, v in segment)))
        tail = base_offset + len(body)
        channels = [sum(channel < c for channel, _, _ in groups) for c in range(31, 35)]
        body.extend(struct.pack("<4q", *channels))
        body.extend(struct.pack(f"<{len(groups)}i", *(label for _, label, _ in groups)))
        body.extend(struct.pack(f"<{len(groups)}i", *(slots[i] for i in range(len(groups)))))
        entries.extend(BLOCK.pack(2 * number, 1, csfs, 0, len(ends) - 1, len(rows), len(groups), total,
                                  sparse, start, tail, base_offset + len(body)))
    end = base_offset + len(body)
    header = HEADER.pack(MAGIC, bytes(range(32)).hex().encode(), HEADER.size, BLOCK.size, capacity, 100 + power,
                         rank, ranks, 215, 1, 42, len(blocks), sum(b[0] for b in blocks), orbitals, 2, 0,
                         HEADER.size, end, 1e-10, 0, 1)
    return header + entries + body + FOOTER.pack(end + FOOTER.size, 42, FOOTER_MAGIC)


def records(parsed: dict) -> list[tuple[int, int, int, int]]:
    """Match both native readers in physical window order, including signed zero."""
    width = 1 << (parsed["header"]["order_kind"] - 100)
    result: list[tuple[int, int, int, int]] = []
    for number, block in enumerate(parsed["blocks"], 1):
        offsets = block["group_offsets"]
        items = []
        for group, (a, b) in enumerate(zip(offsets, offsets[1:]), 1):
            for i in range(a, b):
                p = block["positions"][i]
                bits, = struct.unpack("<q", struct.pack("<d", block["coefficients"][i]))
                items.append((number, group, p, bits))
        result.extend(sorted(items, key=lambda item: (item[2] - 1) // width))
    return result


def main(probe: Path, cprobe: Path) -> None:
    label = (215 + 1) * (215**2 + 1)
    sample: FixtureBlock = (3, [0, 1, 3, 6], [1, 1, 2, 1, 2, 3], [
        (31, 217, [(4, 0.25), (5, 0.75)]),
        (31, 218, [(2, 0.125), (2, -0.0), (4, 0.5)]),
        (33, label, [(1, -0.25), (3, 2.0), (6, 0.0)]),
    ])
    empty: FixtureBlock = (1, [0, 1], [1], [])
    with tempfile.TemporaryDirectory(prefix="window-storage-") as directory:
        path = Path(directory) / "sample.spin-angular"

        def check(data: bytes, *, invalid: bool = False) -> None:
            path.write_bytes(data)
            expected = [] if invalid else records(parse_file(path))
            for binary in (probe, cprobe):
                run = subprocess.run([binary, path], cwd=path.parent, text=True, capture_output=True, timeout=20)
                if invalid:
                    assert run.returncode > 0, (binary, run.stdout, run.stderr)
                else:
                    assert run.returncode == 0, (binary, run.stdout, run.stderr)
                    actual = [tuple(map(int, line.split())) for line in run.stdout.splitlines()]
                    assert actual == expected, (binary, actual[:4], expected[:4])

        check(make_shard([(1, [0], [], [])], rank=1, ranks=2))
        for power in (1, 2, 20, 23):
            for capacity in (1, 2, 3, 65536):
                check(make_shard([sample, empty], power=power, capacity=capacity))
        for count in (2047, 2048, 65537):
            check(make_shard([(1, [0, 1], [1], [(33, label, [(1, -0.5)] * count)])], capacity=65536))

        good = make_shard([sample], power=1, capacity=2)
        check(good[:-1], invalid=True)
        check(good + b"X", invalid=True)
        pos = HEADER.size
        _, _, _, _, _, _, _, _, sparse, start, tail, _ = BLOCK.unpack_from(good, pos)
        # First window contains two rows, two packed groups and three records.
        directory_start = start + 16 + 8
        payload = directory_start + 8
        for offset, fmt, value in (
            (0, "B", 0), (8, "B", 0), (72, "i", 0), (76, "i", 1), (80, "i", 0), (80, "i", 65537),
            (84, "i", 1), (84, "i", 100), (84, "i", 124), (88, "i", 1), (92, "i", 0),
            (96, "i", 0), (100, "i", 0), (100, "i", 2), (104, "q", -1), (112, "q", 2**62),
            (120, "q", 2), (128, "q", 215), (144, "q", 3), (152, "q", 0), (160, "q", 1),
            (168, "d", math.nan), (176, "i", 4), (180, "i", 2), (pos, "i", 1), (pos + 4, "i", 0),
            (pos + 16, "q", 1), (pos + 24, "q", 2), (pos + 32, "q", MAX_LOCAL_POSITION + 1),
            (pos + 40, "q", 0), (pos + 48, "q", 1), (pos + 56, "q", -1), (pos + 64, "q", tail),
            (pos + 72, "q", start), (pos + 80, "q", 0), (sparse, "i", 1), (sparse + 4, "i", 0),
            (start, "i", 3), (start + 4, "i", -1), (start + 8, "i", 4), (start + 12, "i", -(2**31)),
            (start + 16, "i", 0), (directory_start, "I", 0), (directory_start + 4, "I", (1 << 21) | 1),
            (payload, "B", 2), (payload + 6, "B", 1), (payload + 8, "d", math.inf),
            (tail, "q", 1), (tail + 32, "i", 216), (tail + 36, "i", 217), (tail + 44, "i", 0),
            (len(good) - 24, "q", 0), (len(good) - 16, "q", 0), (len(good) - 8, "B", 0),
        ):
            changed = bytearray(good)
            struct.pack_into("<" + fmt, changed, offset, value)
            check(bytes(changed), invalid=True)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve())

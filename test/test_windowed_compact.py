"""Freeze the compact probe's wire representation independently of both Fortran paths."""
from __future__ import annotations

import csv
import math
import os
import struct
import subprocess
import sys
import tempfile
from pathlib import Path


def compact_fixture() -> bytes:
    """The original k=1, 128-record segments and 215-radix writer at a341cc5b."""
    big = float(2**55)
    small = (215 + 1) * (215**2 + 1)
    start = 184 + 88
    columns = struct.pack("<6i", 0, 1, 2, 3, 4, 5)
    # All payload entries in these windows have zero-based local position zero.
    first = struct.pack("<7i4x8xd", 2, 1, 1, 1, 1, 2, (1 << 21) | 1, big)
    second = struct.pack("<9i4x", 2, 2050, 2, 3, 3, 4, 2, 2048, (2 << 21) | 1)
    second += (bytes(128 * 3) + struct.pack("<128d", *([1.0] * 128))) * 16
    second += struct.pack("<8x2d", -big, 1.0)
    empty = struct.pack("<5i4x", 1, 0, 0, 0, 5)
    dictionary = struct.pack("<4q4i", 0, 0, 0, 2, small, 2 * small, 2, 1)
    data = columns + first + second + empty + dictionary
    end = start + len(data)
    header = struct.pack(
        "<8s64s8i8qd2i", b"ANG-CSFS", b"a" * 64, 184, 88, 128, 101, 0, 1, 215, 1,
        1, 1, 5, 2, 2, 0, 184, end, 1e-10, 0, 1,
    )
    block = struct.pack("<2i10q", 0, 1, 5, 0, 5, 5, 2, 2051, start, start + len(columns), end - len(dictionary), end)
    return header + block + data + struct.pack("<2q8s", end + 24, 1, b"ANG-DONE")


def check_timing(path: Path, size: int) -> None:
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    total = [r for r in rows if r["stage"] == "window_sort_and_write"]
    if len(total) != 3:
        raise AssertionError("Missing window timings")
    components = [[float(r["wall_seconds"]) for r in rows if r["stage"] == "window_" + key]
                  for key in ("sort", "dictionary", "preflight", "pack", "append")]
    for row, *parts in zip(total, *components, strict=True):
        seconds = sum(parts)
        if not math.isclose(seconds, float(row["wall_seconds"]), abs_tol=1e-9):
            raise AssertionError("Window timing components do not add up")
    by_name = {r["stage"]: r for r in rows}
    if int(by_name["formal_write_bytes"]["records"]) < size:
        raise AssertionError("Missing formal stream bytes")
    for name in ("formal_write_calls", "formal_flush_calls"):
        if int(by_name[name]["records"]) < 1:
            raise AssertionError(f"Missing stream calls for {name}")
    for name in ("formal_publish", "formal_header_and_size", "formal_footer_and_seal"):
        if float(by_name[name]["wall_seconds"]) < 0:
            raise AssertionError(f"Invalid time for {name}")


def main() -> None:
    with tempfile.TemporaryDirectory(prefix="windowed-compact-") as folder:
        expected = compact_fixture()
        for policy in ("block", "direct"):
            work = Path(folder) / policy
            work.mkdir()
            subprocess.run(
                [Path(sys.argv[1]).resolve()], cwd=work, check=True, timeout=30,
                env=os.environ | {"RELATOM_ANGULAR_WINDOW_POWER": "1", "RELATOM_DENSITY_MODE": policy},
            )
            actual = (work / "probe.spin-angular").read_bytes()
            check_timing(work / "writer.csv", len(actual))
            if actual != expected:
                common = min(len(actual), len(expected))
                offset = next((i for i, (x, y) in enumerate(zip(actual, expected)) if x != y), common)
                raise AssertionError(f"Compact format changed at byte {offset}, sizes {len(actual)} and {len(expected)}")
            print(f"Compact bytes ({len(actual)}), AL contraction and EOL phases matched in {policy} mode")


if __name__ == "__main__":
    main()

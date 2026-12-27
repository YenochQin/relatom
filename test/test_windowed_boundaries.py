"""Inspect a mixed compact/wide file independently, then damage disposable copies."""

from __future__ import annotations

import filecmp
import os
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from test_angular_sparse_storage import BLOCK, BLOCK_FIELDS, HEADER, HEADER_FIELDS, align8

LIMIT = (1 << 21) - 1


def run(probe: Path, work: Path, mode: str, error: str | None = None) -> None:
    result = subprocess.run(
        [probe, mode], cwd=work, text=True, capture_output=True, timeout=90,
        env=os.environ | {"RELATOM_ANGULAR_WINDOW_POWER": "1", "RELATOM_DENSITY_MODE": "block"},
    )
    log = result.stdout + result.stderr
    if error is None:
        assert result.returncode == 0, (mode, log)
    else:
        assert result.returncode > 0 and error in log, (mode, error, log)
        assert "SIGSEGV" not in log and "SIGFPE" not in log, log
        print(f"Rejected {mode} input with {error}", flush=True)


def offsets(path: Path) -> tuple[int, int, int, int, int]:
    """Derive physical extents from fixture counts, independent of the stored lengths."""
    with path.open("rb") as stream:
        h = dict(zip(HEADER_FIELDS, HEADER.unpack(stream.read(HEADER.size)), strict=True))
        b = dict(zip(BLOCK_FIELDS, BLOCK.unpack(stream.read(BLOCK.size)), strict=True))
    assert (h["order_kind"], h["capacity"], h["block_count"]) == (101, 1024, 1)
    first = b["data_offset"]
    payload = first + 24 + align8(4 * LIMIT)
    second = payload + (LIMIT // 1024) * 11264 + align8(3 * 1023) + 8 * 1023
    third = second + 24 + 16 + 2 * 11264 + 8 + 16
    slots = b["directory_offset"] + 8 * (h["kmax"] + 3) + 4 * b["group_count"]
    return first, payload, second, third, slots


def inspect_child(path: Path) -> None:
    first, payload, second, third, slots = offsets(path)
    with path.open("rb") as stream:
        stream.seek(first)
        assert struct.unpack("<4i", stream.read(16)) == (2, LIMIT, LIMIT, LIMIT)
        stream.seek(payload - 8)
        assert struct.unpack("<2I", stream.read(8)) == (LIMIT | (1 << 21), 0)
        stream.seek(second)
        assert struct.unpack("<4i", stream.read(16)) == (2, 2050, 2, -4)
        stream.seek(second + 24)
        assert struct.unpack("<4i", stream.read(16)) == (1, 2, LIMIT + 1, 2048)
        stream.seek(third)
        assert struct.unpack("<4i", stream.read(16)) == (2, 3, 2, -4)
        stream.seek(third + 24)
        assert struct.unpack("<4i", stream.read(16)) == (LIMIT + 2, 1, LIMIT + 3, 2)
        stream.seek(third + 40 + align8(9) + 24)
        assert struct.unpack("<4i", stream.read(16)) == (1, 0, 0, 0)
        stream.seek(slots)
        assert struct.unpack("<2i", stream.read(8)) == (LIMIT + 2, 1)
        stream.seek(slots + 4 * (LIMIT + 1))
        assert struct.unpack("<2i", stream.read(8)) == (LIMIT + 1, LIMIT + 3)


def exercise(root: Path, probe: Path) -> None:
    run(probe, root, "write")
    run(probe, root, "reuse")
    child = root / "reused.bin"
    assert filecmp.cmp(root / "full.bin", child, shallow=False), "Reused prefix changed the child bytes"
    inspect_child(child)
    run(probe, root, "read")
    print("Mixed directories, duplicate positions, selection and full/reused bytes agree", flush=True)

    # Change one field at a time. Restore the fixture even when a check fails.
    first, payload, second, third, slots = offsets(child)
    cases = [
        (first + 12, "<i", -(1 << 31), "Invalid wide directory"),
        (first + 16, "<i", 0, "Unordered rows"),
        (first + 24, "<I", (1 << 21) | 2, "Invalid slot sequence"),
        (first + 24, "<Q", (1 << 32) | 1, "Bad long count"),
        (payload - 4, "<i", 1, "Invalid word padding"),
        (payload, "<B", 2, "Invalid local position or coefficient"),
        (payload + 3072, "<d", float("nan"), "Invalid local position or coefficient"),
        (second + 12, "<i", -3, "Invalid wide directory"),
        (second + 24, "<i", 0, "Invalid slot"),
        (second + 28, "<i", 0, "Invalid group length"),
        (second + 32, "<i", 1, "Unordered group"),
        (second + 36, "<i", 2049, "Invalid group length"),
        (second + 40, "<B", 1, "Decreasing group position"),
        (third + 40 + 9, "<B", 1, "Invalid position padding"),
        (slots, "<i", 1, "Duplicate slot or unordered label"),
        (child.stat().st_size - 16, "<q", 8, "footer length or generation mismatch"),
    ]
    for offset, fmt, value, error in cases:
        with child.open("r+b") as stream:
            stream.seek(offset)
            original = stream.read(struct.calcsize(fmt))
            stream.seek(offset)
            stream.write(struct.pack(fmt, value))
        try:
            run(probe, root, "read", error)
        finally:
            with child.open("r+b") as stream:
                stream.seek(offset)
                stream.write(original)

    # Verify failure after staging, both before index allocation and in a
    # copied segment. Neither may replace the previous published child.
    failure = root / "failure"
    failure.mkdir()
    parent = failure / "parent.bin"
    shutil.copyfile(root / "parent.bin", parent)
    published = failure / "reused.bin"
    published.write_bytes(b"previous generation")
    run(probe, failure, "budget", "Required bytes")
    assert published.read_bytes() == b"previous generation"
    assert not list(failure.glob("*.part"))
    second = offsets(parent)[2]
    with parent.open("r+b") as stream:
        stream.seek(second + 40)
        stream.write(b"\x02")
    run(probe, failure, "reuse", "Invalid local position or coefficient")
    assert published.read_bytes() == b"previous generation"
    assert not list(failure.glob("*.part"))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions are required")
    with tempfile.TemporaryDirectory(prefix="windowed-boundary-") as folder:
        exercise(Path(folder), Path(sys.argv[1]).resolve())

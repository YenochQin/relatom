"""Drive the independent Fortran temporary-channel I/O replay fixture (Plan 0023-1 A3)."""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import shutil
import stat
import subprocess
import tempfile
from contextlib import contextmanager
from pathlib import Path

ARGUMENTS: argparse.Namespace


def check_counters(*values: int | float) -> None:
    # The Fortran fixture reports -1 when procfs accounting is unavailable.
    if os.access("/proc/self/io", os.R_OK):
        assert all(value >= 0 for value in values), values
    else:
        assert all(value == -1 for value in values), values


def parse_metrics(text: str) -> dict[str, int | float]:
    metrics: dict[str, int | float] = {}
    for line in text.splitlines():
        if not line.strip():
            continue
        key, value = line.split(maxsplit=1)
        try:
            metrics[key] = int(value)
        except ValueError:
            try:
                number = float(value.replace("E", "e"))
            except ValueError:
                metrics[key] = value
            else:
                assert math.isfinite(number), (key, value)
                metrics[key] = number
    return metrics


def run(*arguments: str, expect_success: bool = True) -> dict[str, int | float]:
    result = subprocess.run(
        [str(ARGUMENTS.fixture), *arguments], text=True, capture_output=True, timeout=60
    )
    if expect_success:
        assert result.returncode == 0, result.stdout + result.stderr
    else:
        assert result.returncode != 0, result.stdout + result.stderr
    metrics = parse_metrics(result.stdout)
    if expect_success:
        assert metrics.get("status_ok") == 1, result.stdout + result.stderr
    return metrics


def sequential_file_size(payload: int, count: int, batch: int) -> int:
    """Header record plus batch records with 4-byte sequential markers."""
    size = 8 + (3 + 4)  # header payload is character(3) + default integer
    first = 0
    while first < count:
        length = min(batch, count - first)
        size += 8 + length * payload
        first += length
    return size


class AngularIoFixtureTests:
    def __init__(self) -> None:
        temporary = tempfile.TemporaryDirectory(prefix="angular-io-fixture-")
        self.addCleanup = temporary.cleanup
        self.root = Path(temporary.name)
        self._temporary = temporary

    def cleanup(self) -> None:
        self._temporary.cleanup()

    @contextmanager
    def subTest(self, **_: object):
        yield

    def test_construction_and_sorting(self) -> None:
        for payload in (12, 20):
            with self.subTest(payload=payload):
                first = run("construct", "--payload", str(payload), "--count", "4096", "--seed", "19")
                second = run("construct", "--payload", str(payload), "--count", "4096", "--seed", "19")
                other = run("construct", "--payload", str(payload), "--count", "4096", "--seed", "20")
                assert first["verified"] == 1 and first["records"] == 4096
                assert first["payload_bytes"] == 4096 * payload
                assert first["checksum"] == second["checksum"]
                assert first["checksum"] != other["checksum"]
                sorted_first = run("sort-only", "--payload", str(payload), "--count", "4096",
                                   "--seed", "19")
                sorted_second = run("sort-only", "--payload", str(payload), "--count", "4096",
                                    "--seed", "19")
                assert sorted_first["sort_order_valid"] == 1
                assert sorted_first["checksum"] == first["checksum"]
                assert sorted_first["sorted_checksum"] == sorted_second["sorted_checksum"]
                assert sorted_first["sorted_checksum"] != first["checksum"]
                assert sorted_first["sort_seconds"] >= 0

    def test_write_read_batches_tail_and_empty(self) -> None:
        for payload in (12, 20):
            for count, batch in ((0, 1), (1, 64), (257, 128), (1000, 1), (1000, 128)):
                with self.subTest(payload=payload, count=count, batch=batch):
                    path = self.root / f"wr-{payload}-{count}-{batch}.tmp"
                    metrics = run(
                        "write-read", "--payload", str(payload), "--count", str(count),
                        "--batch", str(batch), "--seed", "23", "--path", str(path),
                    )
                    assert metrics["verified"] == 1
                    assert metrics["records"] == count
                    assert metrics["file_bytes"] == sequential_file_size(payload, count, batch)
                    assert not path.exists()
                    assert metrics["write_seconds"] >= 0 and metrics["read_seconds"] >= 0
                    if count:
                        check_counters(metrics["write_wchar"], metrics["read_rchar"])
                    reference = run("construct", "--payload", str(payload), "--count", str(count),
                                    "--seed", "23")
                    assert metrics["checksum"] == reference["checksum"]

    def test_full_flow(self) -> None:
        for payload in (12, 20):
            with self.subTest(payload=payload):
                path = self.root / f"full-{payload}.tmp"
                full = run(
                    "full", "--payload", str(payload), "--count", "789", "--batch", "64",
                    "--seed", "29", "--path", str(path),
                )
                assert full["verified"] == 1 and full["sort_order_valid"] == 1
                assert full["records"] == 789 and full["batch"] == 64
                assert full["file_bytes"] == sequential_file_size(payload, 789, 64)
                assert not path.exists()
                assert all(float(full[name]) >= 0 for name in (
                    "construct_seconds", "write_seconds", "read_seconds", "sort_seconds",
                    "total_seconds",
                ))
                sorted_only = run("sort-only", "--payload", str(payload), "--count", "789",
                                  "--seed", "29")
                assert full["checksum"] == sorted_only["checksum"]
                assert full["sorted_checksum"] == sorted_only["sorted_checksum"]

    def test_interleaved_channels_empty_and_tail(self) -> None:
        # Historical Cd-like channel counts scaled down, including an empty tail channel.
        channels = {
            30: 2287, 31: 18, 32: 367, 33: 1054, 34: 1862, 35: 1982,
            36: 1250, 37: 539, 38: 140, 39: 31, 40: 1, 41: 0,
        }
        spec = ",".join(f"{channel}:{count}" for channel, count in channels.items())
        prefix = self.root / "channels"
        metrics = run(
            "interleaved", "--channels", spec, "--seed", "31", "--path", str(prefix)
        )
        assert metrics["verified"] == 1
        assert metrics["channels"] == len(channels)
        assert metrics["records"] == sum(channels.values())
        # Each channel header is 15 bytes; each record adds its payload and 8 marker bytes.
        expected_bytes = sum(15 + count * ((12 if channel == 30 else 20) + 8)
                             for channel, count in channels.items())
        assert metrics["file_bytes"] == expected_bytes
        assert not list(self.root.glob("channels.ch*"))
        # An explicit empty channel still writes the complete header and reads back cleanly.
        empty_prefix = self.root / "empty"
        empty = run("interleaved", "--channels", "30:0,35:0", "--seed", "31",
                    "--path", str(empty_prefix))
        assert empty["verified"] == 1 and empty["records"] == 0
        assert empty["file_bytes"] == 2 * 15
        assert empty["write_seconds"] >= 0 and empty["read_seconds"] >= 0

    def test_same_byte_file_marker_parsing_vs_size(self) -> None:
        for payload in (12, 20):
            with self.subTest(payload=payload):
                path = self.root / f"same-{payload}.dat"
                written = run("same-write", "--payload", str(payload), "--count", "321",
                              "--seed", "37", "--path", str(path))
                original = path.read_bytes()
                digest = hashlib.sha256(original).hexdigest()
                assert written["file_bytes"] == len(original)
                assert len(original) == sequential_file_size(payload, 321, 1)
                sequential = run("same-sequential", "--payload", str(payload), "--count", "321",
                                 "--seed", "37", "--path", str(path))
                stream = run("same-stream", "--payload", str(payload), "--count", "321",
                             "--seed", "37", "--path", str(path))
                assert path.read_bytes() == original and hashlib.sha256(path.read_bytes()).hexdigest() == digest
                assert sequential["verified"] == 1 and stream["verified"] == 1
                assert sequential["checksum"] == written["checksum"] == stream["checksum"]
                assert sequential["file_bytes"] == stream["file_bytes"] == len(original)
                assert stream["markers_checked"] == 2 * (321 + 1)
                check_counters(sequential["read_syscr"], stream["read_syscr"],
                               sequential["read_rchar"], stream["read_rchar"])
                assert sequential["read_seconds"] >= 0 and stream["read_seconds"] >= 0

    def test_short_read_and_close_failure(self) -> None:
        if os.name != "posix":
            return
        path = self.root / "short.dat"
        written = run("same-write", "--payload", "20", "--count", "200", "--seed", "41",
                      "--path", str(path))
        original = path.read_bytes()
        truncated = path.with_name("truncated-mid.dat")
        truncated.write_bytes(original[:-5])
        short = run("short-read", "--payload", "20", "--count", "200", "--seed", "41",
                    "--path", str(truncated))
        assert short["short_read_detected"] == 1
        assert short["records_read"] < 200
        assert short["read_iostat"] != 0
        missing_record = path.with_name("truncated-record.dat")
        missing_record.write_bytes(original[:-(20 + 8)])
        short = run("short-read", "--payload", "20", "--count", "200", "--seed", "41",
                    "--path", str(missing_record))
        assert short["short_read_detected"] == 1 and short["records_read"] == 199
        locked = self.root / "locked"
        locked.mkdir()
        protected = locked / "protected.dat"
        shutil.copyfile(path, protected)
        locked.chmod(stat.S_IRUSR | stat.S_IXUSR)
        try:
            failed_close = run("close-failure", "--path", str(protected))
            assert failed_close["close_failure_detected"] == 1
            assert failed_close["close_iostat"] != 0
            assert protected.exists() and protected.read_bytes() == original
        finally:
            locked.chmod(stat.S_IRWXU)
        del written


def main() -> int:
    tests = AngularIoFixtureTests()
    try:
        for name in sorted(dir(tests)):
            if name.startswith("test_"):
                print(f"Running {name}", flush=True)
                getattr(tests, name)()
    finally:
        tests.cleanup()
    print("Independent angular I/O fixture checks passed")
    return 0


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=Path, required=True)
    arguments = parser.parse_args()
    arguments.fixture = arguments.fixture.resolve()
    ARGUMENTS = arguments
    raise SystemExit(main())

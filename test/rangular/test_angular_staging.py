"""Capacity and corruption tests for private angular streams and sparse columns."""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path


def probe(binary: Path, capacity: int, count: int, mode: str = "valid") -> None:
    with tempfile.TemporaryDirectory() as directory:
        result = subprocess.run(
            [binary, mode], cwd=directory, input=f"{capacity} {count}\n",
            capture_output=True, text=True, timeout=20,
        )
        if mode in {"valid", "adaptive-callback", "canonical", "canonical-grow", "canonical-budget",
                    "canonical-large", "multi-growth", "canonical-window", "window", "canonical-k",
                    "canonical-k-disk", "canonical-k-tight", "canonical-k-four"}:
            assert result.returncode == 0 and "verified" in result.stdout, result
            assert not list(Path(directory).glob("*.batch.*"))
        else:
            assert result.returncode != 0 and "verified" not in result.stdout, result
            run_faults = {"header", "length", "sequence", "footer", "trailing", "short"}
            marker = "Angular runs" if mode in run_faults or mode.startswith(("canonical", "storage-", "window-")) else "channel="
            assert marker in result.stderr + result.stdout, result
            if mode == "canonical-k-short":
                assert "Insufficient minimum merge workspace" in result.stderr
            if mode == "canonical-k-corrupt":
                assert "Invalid frame metadata" in result.stderr
            if mode.startswith("window-"):
                failure = "Invalid frame metadata"
                if mode in {"window-label", "window-position", "window-frame"}:
                    failure = "Invalid frame payload"
                if mode == "window-short":
                    failure = "Read sorted window"
                assert failure in result.stderr + result.stdout, result


def merge_room(binary: Path, root: Path) -> None:
    """A renewed grant replaces 90 B and charges pending, I/O and minimum once."""
    proc = root / "room/proc/self"
    group = root / "room/group"
    proc.mkdir(parents=True)
    group.mkdir()
    (proc.parent / "meminfo").write_text("MemAvailable: 1024 kB\n")
    (proc / "limits").write_text("Max address space unlimited unlimited bytes\n")
    (proc / "cgroup").write_text("0::/\n")
    (proc / "mountinfo").write_text("1 0 0:1 / /group rw - cgroup2 cgroup2 rw\n")
    (group / "memory.max").write_text("1000\n")
    for free, expected in ((900, 200), (340, 120), (280, 90), (200, 50), (199, None), (-1, 90)):
        current = group / "memory.current"
        if free < 0:
            current.unlink()
        else:
            current.write_text(f"{1000 - free}\n")
        run = subprocess.run([binary, "room"], cwd=root, capture_output=True, text=True, timeout=10)
        if expected is None:
            assert run.returncode != 0 and "Insufficient workspace" in run.stderr, run
        else:
            assert run.returncode == 0, run
            assert run.stdout.split() == [str(expected), "previous_only" if free < 0 else "renewed"], run


if __name__ == "__main__":
    executable = Path(sys.argv[1]).resolve()
    probe(executable, 1, 2, "adaptive-callback")
    for budget in (64, 128):
        probe(executable, budget, 300000, "canonical-budget")
    # Real 8 MiB cap with a wide frame and a split tail.
    probe(executable, 128, 4 * 479349 + 425001, "canonical-budget")
    for batches in (1, 2, 3, 4, 5, 6, 8, 9, 16):
        for tail in (1, 3, 4, 10, 11):
            records = (batches - 1) * 11 + tail
            probe(executable, 11, records, "window")
            if batches > 1:
                probe(executable, 11, records, "canonical-window")
    for batches in (2, 3, 4, 5, 6, 8, 9, 16, 19, 63, 64, 65, 129):
        for mode in ("canonical-k", "canonical-k-disk", "canonical-k-four", "canonical-k-tight"):
            probe(executable, 11, 11 * (batches - 1) + 4, mode)
    for fault in ("canonical-k-short", "canonical-k-corrupt"):
        probe(executable, 11, 53, fault)
    for fault in ("label", "position", "frame", "groups", "length", "footer", "short"):
        probe(executable, 11, 27, f"window-{fault}")
    probe(executable, 128, 300000, "multi-growth")
    for grant in (64, 1024):
        probe(executable, grant, 3400000, "canonical-large")
    probe(executable, 0, 70000, "canonical-large")
    if sys.platform == "linux":
        probe(executable, 1, 1, "storage-shortfall")
        probe(executable, 1, 1, "storage-descriptors")
    for size in (1, 3, 256, 1024, 4096, 16384, 65536):
        for records in sorted({0, 1, size-1, size, size+1, 2*size-1, 2*size, 2*size+1}):
            probe(executable, size, records)
    for size in (1, 2, 3, 7, 4096):
        for records in (0, 1, size, size + 1, 2 * size, 9 * size + 1, 17 * size - 1):
            probe(executable, size, records, "canonical")
            probe(executable, size, records, "canonical-grow")
    for fault in ("canonical-header", "canonical-extra", "header", "length", "sequence", "footer", "trailing", "short",
                  "state", "count", "row", "diagonal", "prefix"):
        probe(executable, 3, 7, fault)
    if len(sys.argv) > 2:
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            binary = Path(sys.argv[2]).resolve()
            subprocess.run([binary, "profile"], cwd=root, check=True, timeout=30)
            with (root / "generation.rank000.csv").open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            assert any(row["stage"] == "sort_merge_final_inputs" and int(row["records"]) == 19 for row in rows)
            assert any(row["stage"] == "sort_merge_direct" and int(row["records"]) == 300000 for row in rows)
            assert any(row["stage"] == "sort_merge_bytes" and int(row["records"]) == 0 for row in rows)
            outputs = sorted(p for p in root.iterdir() if p.suffix not in {".lock", ".csv"})
            assert len(outputs) in (3, 4)
            assert [p.name for p in outputs] == [f"case{i}.spin-angular" for i in range(1, len(outputs) + 1)]
            reference = outputs[0].read_bytes()
            assert all(path.read_bytes() == reference for path in outputs[1:])
            merge_room(binary, root)
            subprocess.run([binary, "lbl"], cwd=root, check=True, timeout=30)
            assert (root / "full.spin-angular").read_bytes() == (root / "reused.spin-angular").read_bytes()

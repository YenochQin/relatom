"""Capacity and corruption tests for private angular streams and sparse columns."""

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
        if mode in {"valid", "adaptive-callback", "canonical", "canonical-grow", "canonical-budget", "canonical-large", "multi-growth"}:
            assert result.returncode == 0 and "verified" in result.stdout, result
            assert not list(Path(directory).glob("*.batch.*"))
        else:
            assert result.returncode != 0 and "verified" not in result.stdout, result
            run_faults = {"header", "length", "sequence", "footer", "trailing", "short"}
            marker = "Angular runs" if mode in run_faults or mode.startswith(("canonical", "storage-")) else "channel="
            assert marker in result.stderr + result.stdout, result


if __name__ == "__main__":
    executable = Path(sys.argv[1]).resolve()
    probe(executable, 1, 2, "adaptive-callback")
    for budget in (64, 128):
        probe(executable, budget, 300000, "canonical-budget")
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
            subprocess.run([Path(sys.argv[2]).resolve()], cwd=root, check=True, timeout=30)
            outputs = sorted(p for p in root.iterdir() if p.suffix != ".lock")
            assert len(outputs) in (3, 4)
            assert [p.name for p in outputs] == [f"case{i}.spin-angular" for i in range(1, len(outputs) + 1)]
            reference = outputs[0].read_bytes()
            assert all(path.read_bytes() == reference for path in outputs[1:])

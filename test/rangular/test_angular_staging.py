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
        if mode in {"valid", "canonical", "canonical-grow"}:
            assert result.returncode == 0 and "verified" in result.stdout, result
            assert not list(Path(directory).glob("*.batch.*"))
        else:
            assert result.returncode != 0 and "verified" not in result.stdout, result
            marker = "Angular runs" if mode.startswith("canonical") else "channel="
            assert marker in result.stderr + result.stdout, result


if __name__ == "__main__":
    executable = Path(sys.argv[1]).resolve()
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

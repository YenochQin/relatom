"""Run each directory failure in a fresh process and check diagnostic events."""

import csv
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def check(executable: Path, case: str, warning: str, sizes: list[int]) -> None:
    with tempfile.TemporaryDirectory(prefix="jj2lsj-index-") as directory:
        result = subprocess.run(
            [executable, case], cwd=directory, text=True, capture_output=True, timeout=60,
            env=dict(os.environ, JJ2LSJ_PROFILE="1", OPENBLAS_NUM_THREADS="1"),
        )
        assert result.returncode == 0, (case, result)
        assert result.stderr.splitlines() == ([warning] if warning else []), (case, result)
        with (Path(directory) / "index.csv").open() as stream:
            events = [(row["phase"], int(row["items"])) for row in csv.DictReader(stream)]
        expected = [(f"f{n}_index", size) for n, size in enumerate(sizes, 5)]
        assert events == [*expected, ("total", 0)], (case, events)
        if case.isdigit():
            assert result.stdout.splitlines() == [
                "f5 records 3799, missing keys 396",
                "f6 records 7313, missing keys 590",
                "f7 records 8003, missing keys 654",
            ], result
        else:
            assert result.stdout.strip() == "Index probe passed", result
        print(case, expected, warning)


def main() -> None:
    probe = Path(sys.argv[1]).resolve()
    for case, reason in (
        ("empty", "empty coefficient table"),
        ("split", "noncontiguous coefficient prefix"),
        ("duplicate", "duplicate coefficient key"),
    ):
        check(probe, case, f"Warning [jj2lsj] f5: {reason}. Using linear lookup.", [0, 28])
    check(probe, "unsorted", "", [56, 28])

    if len(sys.argv) == 2:
        print("Allocation injection unavailable on this toolchain")
        return
    for n in (5, 6, 7):
        sizes = [5544, 8260, 9156]
        sizes[n - 5] = 0
        warning = f"Warning [jj2lsj] f{n}: cannot allocate coefficient index. Using linear lookup."
        check(Path(sys.argv[2]).resolve(), str(n), warning, sizes)


if __name__ == "__main__":
    main()

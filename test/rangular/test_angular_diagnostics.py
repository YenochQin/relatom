"""Check shared Fortran diagnostics without launching a generator or solver."""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path


def check_probe(binary: Path) -> None:
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        records = root / "records.csv"
        timings = root / "timings.csv"
        subprocess.run([binary, records, timings], cwd=root, check=True)
        with timings.open(newline="") as stream:
            totals = {row["stage"]: int(row["records"]) for row in csv.DictReader(stream)}
        assert totals["pair_loop_staging"] == 1
        assert totals["pair_loop_reuse_cache"] == 0
        with records.open(newline="") as stream:
            rows = list(csv.DictReader(line for line in stream if not line.startswith("#")))
        assert [int(row["intra_pair_ordinal"]) for row in rows] == [1, 2, 1] * 2
        assert [row["coefficient_bits"] for row in rows[1::3]] == ["8000000000000000"] * 2


if __name__ == "__main__":
    check_probe(Path(sys.argv[1]).resolve())

"""Check orbital continuation and large per-rank counters without a launcher."""
import subprocess
import sys
from pathlib import Path

from reuse_output import pair_counts


def main(probe: Path) -> None:
    output = subprocess.check_output([probe], text=True)
    lines = output.splitlines()
    assert all(len(line) <= 80 for line in lines), output
    labels = [f"{n}p-" for n in range(7, 25)]
    assert lines[:4] == [
        " ".join(labels[:16]), " ".join(labels[16:]),
        " ".join(labels[:3] + labels[4:17]), labels[17],
    ], output
    assert len(lines) == 8 and lines[4].index("=") == lines[5].index("="), output
    assert pair_counts(output, "LBL") == [(2**63 - 1, 0)]
    assert pair_counts(output, "RCI") == [(0, 2**63 - 1)]
    mixed = "\n".join([lines[6], lines[6].replace("rank 1", "rank 0"),
                       lines[7].replace("rank 1", "rank 0"), lines[7]])
    assert pair_counts(mixed, "RCI") == [(0, 2**63 - 1)] * 2


if __name__ == "__main__":
    main(Path(sys.argv[1]))

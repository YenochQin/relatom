"""Check that inspecting nonconverged Ritz values leaves the result unchanged."""
from pathlib import Path
import subprocess
import sys


def run(executable: Path, observed: bool) -> str:
    result = subprocess.run(
        [executable, "limit"], stdin=subprocess.DEVNULL, text=True, capture_output=True,
        timeout=20, check=True,
    )
    assert "PASS Davidson iteration limit" in result.stdout, result
    for label in ("Davidson initial iter=", "Davidson final iter="):
        assert (label in result.stdout) == observed, result
    (bits,) = [line for line in result.stdout.splitlines() if line.startswith("Limit bits ")]
    return bits


if __name__ == "__main__":
    assert run(Path(sys.argv[1]), False) == run(Path(sys.argv[2]), True)

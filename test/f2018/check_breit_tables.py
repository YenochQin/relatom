"""Run synthetic table probes and verify startup rejects unsafe counts without rewriting records."""

import struct
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory


def main() -> None:
    command = sys.argv[1:]
    with TemporaryDirectory(dir=Path.cwd()) as directory:
        root = Path(directory)
        subprocess.run(command, check=True, cwd=root, timeout=30)
        signature = struct.pack("=i10si", 10, b"ci-restart", 10)
        for mode, diagnostic in (
            ("fresh", "Breit group 1 offset overflow: entries=2861591051"),
            ("restart", "Breit group 1 offset overflow: entries=2861591051"),
            ("too_many", "CI orbital count 128 outside"),
            ("high_l", "Invalid CI orbital l"),
            ("high_j", "Invalid CI orbital 2j"),
        ):
            marker = signature + b"previous run"
            paths = [root / f"matrix.{rank}" for rank in range(2)]
            for path in paths:
                path.write_bytes(marker)
            result = subprocess.run(
                [*command, mode], cwd=root, text=True, capture_output=True, check=False, timeout=15
            )
            output = result.stdout + result.stderr
            assert result.returncode != 0 and diagnostic in output, output
            assert all(path.read_bytes() == marker for path in paths), output


if __name__ == "__main__":
    main()

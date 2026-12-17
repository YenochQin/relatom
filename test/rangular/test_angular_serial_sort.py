"""Compare MC2 block bytes across old and new scratch policies."""

import subprocess
import sys
import tempfile
from pathlib import Path


def check(binary: Path) -> None:
    with tempfile.TemporaryDirectory() as directory:
        outputs = []
        for mode in ("legacy", "memory", "resident", "spill"):
            root = Path(directory) / mode
            root.mkdir()
            subprocess.run([binary, mode], cwd=root, check=True)
            outputs.append([(root / f"case.{channel}").read_bytes() for channel in (30, 31)])
            assert not list(root.glob("*.batch.*"))
        assert all(outputs[0]) and all(data == outputs[0] for data in outputs)


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())

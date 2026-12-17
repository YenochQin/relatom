"""Compare the two GMCPIDX1 writers, ignoring only their generation numbers."""

import os
import subprocess
import sys
import tempfile
from pathlib import Path


def normalized(path: Path) -> bytes:
    data = bytearray(path.read_bytes())
    assert data[:8] == b"GMCPIDX1" and data[-32:-24] == b"MCPDONE1"
    assert data[112:120] == data[-24:-16]
    data[112:120] = data[-24:-16] = bytes(8)
    return bytes(data)


def check(launcher: str, flag: str, probe: str) -> None:
    with tempfile.TemporaryDirectory() as directory:
        outputs = []
        for mode in ("roundtrip", "direct", "legacy-sort", "batch-sort", "memory-sort"):
            root = Path(directory) / mode
            root.mkdir()
            subprocess.run(
                [launcher, flag, "2", probe, mode], cwd=root, check=True, timeout=35,
                env=os.environ | {"MPI_TMP": str(root), "OMPI_MCA_rmaps_base_oversubscribe": "1"},
            )
            outputs.append([normalized(root / f"probe-{rank}.spin-angular-index") for rank in range(2)])
        assert outputs[0] == outputs[1]
        assert outputs[2] == outputs[3] == outputs[4]


if __name__ == "__main__":
    check(*sys.argv[1:])

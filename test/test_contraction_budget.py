"""Two independent two-CSF blocks, one T group each, no atomic solvers."""
import os
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

from test_angular_sparse_storage import BLOCK, FOOTER, HEADER, parse_file


def fixture() -> bytes:
    sparse = struct.pack("<6i", 0, 1, 3, 1, 1, 2)
    directory = struct.pack("<6qi4x", 0, 1, 1, 1, 0, 3, 217)
    offset = HEADER.size + 2 * BLOCK.size
    entries, records = bytearray(), bytearray()
    for index in range(2):
        payload = b"".join(struct.pack("<i4xd", 2, x) for x in (0.125, -0.25, 0.5))
        data = offset + len(sparse) + len(payload)
        entries += BLOCK.pack(2 * index, 1, 2, 0, 2, 3, 1, 3, offset, offset + len(sparse), data, data + len(directory))
        records += sparse + payload + directory
        offset = data + len(directory)
    header = HEADER.pack(b"ANG-CSFS", bytes(range(32)).hex().encode(), HEADER.size, 88, 1, 1, 0, 1, 215, 1,
                         42, 2, 4, 3, 2, 0, HEADER.size, offset, 1e-10, 0, 1)
    return header + entries + records + FOOTER.pack(offset + FOOTER.size, 42, b"ANG-DONE")


def main(binary: Path) -> None:
    with tempfile.TemporaryDirectory() as directory:
        root = Path(directory)
        path = root / "case.spin-angular"
        path.write_bytes(fixture())
        parse_file(path)
        env = {k: v for k, v in os.environ.items() if not k.startswith("RELATOM_")}
        env.update(RELATOM_MEMORY_POLICY="auto", RELATOM_MEMORY_REPORT="detail")
        for mode in ("block", "direct"):
            env["RELATOM_DENSITY_MODE"] = mode
            result = subprocess.run([binary, "fixture"], cwd=root, env=env, text=True, capture_output=True, timeout=30)
            assert result.returncode == 0, result.stderr + result.stdout
            assert "mode=direct mapped=T" in result.stderr and "mode=direct mapped=F" in result.stderr
            assert ("mode=block" in result.stderr) == (mode == "block")
            assert "real EOL bits verified" in result.stdout
            assert "67200108" in result.stdout.split()
            if "map fault injected" in result.stdout:
                assert "column map allocation failed, using lookup" in result.stderr
            print(mode, result.stdout.strip(), result.stderr, sep="\n")
        env.update(RELATOM_DENSITY_MODE="block", RELATOM_CONTRACTION_MIB="0")
        subprocess.run([binary, "zero"], cwd=root, env=env, check=True, timeout=30)
        env["RELATOM_CONTRACTION_MIB"] = "64"
        subprocess.run([binary], cwd=root, env=env, check=True, timeout=30)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())

"""Independent sparse writer for a shared T integral and controlled reader failures."""
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from test_angular_sparse_storage import BLOCK, FOOTER, HEADER, parse_file


def fixture(empty: bool) -> bytes:
    groups = int(not empty)
    sparse = struct.pack("<6i", 0, 1, 3, 1, 1, 2)
    directory = struct.pack("<5q", 0, groups, groups, groups, 0)
    if groups:
        directory += struct.pack("<qi4x", 1, 217)
    payload = struct.pack("<i4xd", 2, 0.125) if groups else b""
    start = HEADER.size + BLOCK.size
    end = start + len(sparse) + len(directory) + len(payload)
    header = HEADER.pack(b"CSF--ANG", 1, 0x01020304, 160, 88, 1, 1, 0, 1, 215, 1,
                         42, 1, 2, 2, 2, 0, bytes(range(32)), 160, end, 1e-10, 0, 1)
    block = BLOCK.pack(0, 1, 2, 0, 2, 3, groups, groups, start, start + len(sparse), end - len(payload), end)
    return header + block + sparse + directory + payload + FOOTER.pack(end + 24, 42, b"ANG-DONE")


def main(binary: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="angular-io-") as temporary:
        root = Path(temporary)
        path = root / "case.spin-angular"
        for case in ("missing", "valid", "empty", "bad-magic", "rank", "flags", "position", "truncated"):
            data = bytearray(fixture(case == "empty"))
            if case == "truncated":
                data.pop()
            elif case in ("bad-magic", "rank", "flags", "position"):
                data[{"bad-magic": 0, "rank": 32, "flags": 152, "position": -40}[case]] ^= 8
            if case != "missing":
                path.write_bytes(data)
            valid = case in ("valid", "empty")
            if valid:
                parse_file(path)
            if case == "valid":
                env = os.environ | {"RELATOM_MEMORY_POLICY": "auto", "RELATOM_DENSITY_MODE": "block",
                                    "RELATOM_MEMORY_REPORT": "detail"}
                env.pop("RELATOM_CONTRACTION_MIB", None)
                paths = subprocess.run([binary, "paths"], cwd=root, capture_output=True, text=True, timeout=15, env=env)
                assert paths.returncode == 0, paths.stderr + paths.stdout
                assert "mode=direct mapped=T" in paths.stderr and "mode=direct mapped=F" in paths.stderr
            for budget in ("64", "0") if valid else ("64",):
                result = subprocess.run([binary, case], cwd=root, capture_output=True, text=True, timeout=15,
                                        env=os.environ | {"RELATOM_CONTRACTION_MIB": budget, "RELATOM_MEMORY_POLICY": "auto"})
                log = result.stdout + result.stderr
                if valid:
                    assert result.returncode == 0 and "PASS sparse reader" in log, log
                    assert ("group table to on-demand" in log) == (budget == "0")
                else:
                    assert result.returncode > 0 and "PASS" not in log and "SIGSEGV" not in log, (case, log)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())

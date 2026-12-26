"""Independent sparse writer for a shared T integral and controlled reader failures."""
from itertools import combinations_with_replacement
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
    header = HEADER.pack(b"ANG-CSFS", bytes(range(32)).hex().encode(), HEADER.size, 88, 1, 1, 0, 1, 215, 1,
                         42, 1, 2, 2, 2, 0, HEADER.size, end, 1e-10, 0, 1)
    block = BLOCK.pack(0, 1, 2, 0, 2, 3, groups, groups, start, start + len(sparse), end - len(directory), end)
    return header + block + sparse + payload + directory + FOOTER.pack(end + 24, 42, b"ANG-DONE")


def quartet_fixture(slots: tuple[int, ...]) -> bytes:
    # One off-diagonal contribution per block, k=1. The density double
    # supplies 1 and the two symmetric positions cancel the factor 1/(2q).
    a, b, c, d = slots
    label = ((a * 215 + c) * 215 + b) * 215 + d
    sparse = struct.pack("<6i", 0, 1, 3, 1, 1, 2)
    directory = struct.pack("<6qi4x", 0, 0, 0, 1, 0, 1, label)
    start = HEADER.size + 2 * BLOCK.size
    blocks = bytearray()
    data = bytearray()
    for two_j, weight in ((0, 0.5), (2, -0.125)):
        payload = struct.pack("<i4xd", 2, weight)
        end = start + len(sparse) + len(directory) + len(payload)
        blocks.extend(BLOCK.pack(two_j, 1, 2, 0, 2, 3, 1, 1, start, start + len(sparse), end - len(directory), end))
        data.extend(sparse + payload + directory)
        start = end
    header = HEADER.pack(b"ANG-CSFS", bytes(range(32)).hex().encode(), HEADER.size, 88, 1, 1, 0, 1, 215, 1,
                         42, 2, 4, 3, 2, 0, HEADER.size, start, 1e-10, 0, 1)
    return header + blocks + data + FOOTER.pack(start + 24, 42, b"ANG-DONE")


def check_quartets(binary: Path, path: Path) -> None:
    # Differentiate (a,c)(b,d) independently of the replay case split.
    # The file requires a <= c, b <= d and (a,c) <= (b,d). Cover all
    # legal placements, including the middle target in (1,2,2,3).
    pairs = combinations_with_replacement(range(1, 4), 2)
    for (a, c), (b, d) in combinations_with_replacement(pairs, 2):
        slots = (a, b, c, d)
        path.write_bytes(quartet_fixture(slots))
        parse_file(path)
        expected: dict[tuple[str, int, int, int, int], float] = {}
        for pair, other in (((a, c), (b, d)), ((b, d), (a, c))):
            for target, source in (pair, pair[::-1]):
                key = ("Y" if source == target else "X", target, source, *other)
                expected[key] = expected.get(key, 0.0) + 0.375
        for budget in ("64", "0"):
            env = os.environ | {"RELATOM_CONTRACTION_MIB": budget, "RELATOM_MEMORY_POLICY": "auto"}
            result = subprocess.run([binary, "quartet"], cwd=path.parent, capture_output=True, text=True,
                                    timeout=15, env=env)
            assert result.returncode == 0, (slots, result.stderr, result.stdout)
            assert ("group table to on-demand" in result.stderr) == (budget == "0")
            actual = {}
            for line in result.stdout.splitlines():
                if not line.startswith(("X ", "Y ")):
                    continue
                kind, orbital, packed, value = line.split()
                target = int(orbital)
                rest, rank = divmod(int(packed), 215)
                rest, first = divmod(rest, 215)
                source, second = divmod(rest, 215)
                key = (kind, target, source if kind == "X" else target, min(first, second), max(first, second))
                assert rank == 1 and key not in actual, (slots, line)
                actual[key] = float(value)
            assert actual == expected, (slots, budget, actual, expected)


def main(binary: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="angular-io-") as temporary:
        root = Path(temporary)
        path = root / "case.spin-angular"
        for case in ("missing", "valid", "empty", "bad-magic", "rank", "flags", "position", "truncated"):
            data = bytearray(fixture(case == "empty"))
            if case == "truncated":
                data.pop()
            elif case in ("bad-magic", "rank", "flags", "position"):
                data[{"bad-magic": 0, "rank": 88, "flags": 176, "position": -96}[case]] ^= 8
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
        check_quartets(binary, path)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())

"""Independent sparse writer for a shared T integral and controlled reader failures."""
from itertools import combinations_with_replacement
import os
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from test_angular_sparse_storage import make_shard, parse_file


def fixture(empty: bool) -> bytes:
    groups = [] if empty else [(31, 217, [(2, 0.125)])]
    return make_shard([(2, [0, 1, 3], [1, 1, 2], groups)], orbitals=2)


def quartet_fixture(slots: tuple[int, ...]) -> bytes:
    # One off-diagonal contribution per block, k=1. The density double
    # supplies 1 and the two symmetric positions cancel the factor 1/(2q).
    a, b, c, d = slots
    label = ((a * 215 + c) * 215 + b) * 215 + d
    return make_shard([(2, [0, 1, 3], [1, 1, 2], [(33, label, [(2, weight)])]) for weight in (0.5, -0.125)])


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
        for case in ("missing", "valid", "empty", "bad-magic", "rank", "flags", "position", "old-cutoff", "old-convention", "truncated"):
            data = bytearray(fixture(case == "empty"))
            if case == "truncated":
                data.pop()
            elif case == "old-convention":
                struct.pack_into("<i", data, 180, 1)
            elif case == "old-cutoff":
                struct.pack_into("<d", data, 168, 1.0e-10)
            elif case in ("bad-magic", "rank", "flags", "position"):
                data[{"bad-magic": 0, "rank": 88, "flags": 176, "position": -80}[case]] ^= 8
            if case != "missing":
                path.write_bytes(data)
            valid = case in ("valid", "empty")
            if valid:
                parse_file(path)
            if case == "valid":
                env = os.environ | {"RELATOM_MEMORY_POLICY": "auto",
                                    "RELATOM_MEMORY_REPORT": "detail"}
                env.pop("RELATOM_CONTRACTION_MIB", None)
                paths = subprocess.run([binary, "paths"], cwd=root, capture_output=True, text=True, timeout=15, env=env)
                assert paths.returncode == 0, paths.stderr + paths.stdout
                assert "group table to on-demand replay" in paths.stderr
            for budget in ("64", "0") if valid else ("64",):
                result = subprocess.run([binary, case], cwd=root, capture_output=True, text=True, timeout=15,
                                        env=os.environ | {"RELATOM_CONTRACTION_MIB": budget, "RELATOM_MEMORY_POLICY": "auto"})
                log = result.stdout + result.stderr
                if case == "old-convention":
                    assert "unsupported angular_convention" in log, log
                if case == "old-cutoff":
                    assert "Incompatible rank, dimensions, radix or cutoff" in log, log
                if valid:
                    assert result.returncode == 0 and "PASS sparse reader" in log, log
                    assert ("group table to on-demand" in log) == (budget == "0")
                else:
                    assert result.returncode > 0 and "PASS" not in log and "SIGSEGV" not in log, (case, log)
        check_quartets(binary, path)


if __name__ == "__main__":
    main(Path(sys.argv[1]).resolve())

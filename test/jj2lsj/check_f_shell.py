"""Check the complete f6/f8 transformation and the two distinct seniority-six 3I terms."""

from __future__ import annotations

import csv
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import NamedTuple

from check import input_text, run, vectors, write_nucleus
from relatom_config import write_config
from mixing_stream import Block, write_stream

# Complete J=0..12 block dimensions and signed anchors from Evidence 0148.
DIMENSIONS = (14, 19, 37, 37, 46, 37, 38, 24, 20, 11, 8, 2, 2)
# J -> (one-based row of 3I4, f6 coefficients of 3I3 and 3I4 for the same jj column).
ANCHORS = {
    5: (31, 0.007534017546952226, -0.007249611764687053),
    6: (23, 0.35842498560396846, -0.06897892064091297),
    7: (10, -0.027650345040670134, -0.27777245425205466),
}
TOL = 2e-12


class Matrix(NamedTuple):
    jj: list[tuple[int, ...]]
    ls: list[tuple[int, ...]]
    columns: list[list[float]]


def mixing_block(j: int, columns: list[list[float]]) -> Block:
    n = len(columns[0])
    roots = list(range(1, len(columns) + 1))
    data = b"".join(struct.pack(f"<{n}d", *column) for column in columns)
    return Block(
        2 * j, 1, n, roots, [-10.0 + i * 0.01 for i in range(len(roots))], data
    )


def generate(work: Path, config: str, active: str, j_min: int, j_max: int) -> None:
    work.mkdir()
    cli = os.environ.get("RCSFS_TEST_CLI") or shutil.which("rcsfs")
    assert cli, "Set RCSFS_TEST_CLI to a V3 rcsfs executable"
    (work / "in.toml").write_text(
        '[csfsgenerate]\ninactive_core=0\noutput="test_desc.parquet"\n'
        f'reference_configuration=["{config}"]\nactive_space="{active}"\n'
        f"j_min={j_min}\nj_max={j_max}\nexcitations=0\n"
    )
    subprocess.run(
        [str(Path(cli).resolve()), "csfsgenerate", "-c", "in.toml", "--threads", "1"],
        cwd=work,
        check=True,
        timeout=90,
    )
    write_nucleus(work)


def prepare(work: Path, occupation: int) -> None:
    generate(work, f"4f({occupation},i)", "4f", 0, 24)
    identity = [
        mixing_block(j, [[float(i == k) for i in range(n)] for k in range(n)])
        for j, n in enumerate(DIMENSIONS)
    ]
    write_stream(work / "test.mix", occupation, 2, identity, work / "test_desc.parquet")


def matrices(driver: Path, work: Path, occupation: int) -> list[Matrix]:
    prepare(work, occupation)
    write_config(work, input_text("full"))
    result = subprocess.run(
        [driver, "--shell-keys"],
        stdin=subprocess.DEVNULL,
        cwd=work,
        env=dict(os.environ, OMP_NUM_THREADS="1"),
        text=True,
        capture_output=True,
        timeout=60,
        check=True,
    )
    assert "Coefficient dump complete" in result.stdout, result.stderr
    raw = (work / "coefficients.raw").read_bytes()
    run(driver, work, "full", 4)
    assert (work / "coefficients.raw").read_bytes() == raw, occupation
    keys = iter((work / "shell.keys").read_text().splitlines())
    blocks = []
    for j, (n, columns) in enumerate(zip(DIMENSIONS, vectors(raw), strict=True)):
        assert len(columns) == n and all(len(column) == n for column in columns)
        jj, ls = [], []
        for entries, width in ((jj, 6), (ls, 5)):
            for i in range(n):
                block, index, *key = map(int, next(keys).split())
                assert (block, index, len(key)) == (j + 1, i + 1, width)
                entries.append(tuple(key))
        assert len(set(jj)) == n and all(k[0] + k[3] == occupation for k in jj)
        assert all(k[0] == 2 * j for k in ls)
        for side, matrix in (("columns", columns), ("rows", list(zip(*columns)))):
            for i, left in enumerate(matrix):
                for k, right in enumerate(matrix[: i + 1]):
                    dot = math.fsum(x * y for x, y in zip(left, right, strict=True))
                    assert abs(dot - float(i == k)) < TOL, (
                        occupation,
                        j,
                        side,
                        i + 1,
                        k + 1,
                        dot,
                    )
        assert len(set(ls)) == n, (occupation, j, "duplicate LS term")
        if j in ANCHORS:
            row, a, b = ANCHORS[j]
            assert ls[row - 2 : row] == [(2 * j, w, 6, 12, 2) for w in (3, 4)]
            if occupation == 6:
                anchor = columns[jj.index((1, 1, 5, 5, 3, 9))]
                assert abs(anchor[row - 2] - a) < TOL and abs(anchor[row - 1] - b) < TOL
        blocks.append(Matrix(jj, ls, columns))
    assert next(keys, None) is None
    return blocks


def check_phase(j: int, six: Matrix, eight: Matrix) -> None:
    assert six.ls == eight.ls, j
    positions = {key: i for i, key in enumerate(eight.jj)}
    for key, column in zip(six.jj, six.columns, strict=True):
        n, v, jm, m, u, jp = key
        partner = eight.columns[positions[6 - n, v, jm, 8 - m, u, jp]]
        # Independently add a scalar pair in either partner, without complementing columns.
        raised = []
        for count, seniority, capacity, dest in (
            (n, v, 6, (n + 2, v, jm, m, u, jp)),
            (m, u, 8, (n, v, jm, m + 2, u, jp)),
        ):
            if count + 2 <= capacity - seniority:
                factor = (
                    math.sqrt((capacity - seniority - count) * (count - seniority + 2))
                    / 2
                )
                raised.append((factor, eight.columns[positions[dest]]))
        for i, (_, _, nu, _, _) in enumerate(six.ls):
            assert (nu - v - u) % 2 == 0
            phase = (-1) ** ((nu - v - u) // 2)
            assert partner[i] == phase * column[i], (
                j,
                key,
                i + 1,
                "particle-hole phase",
            )
            lhs = math.fsum(factor * target[i] for factor, target in raised)
            assert abs(lhs - (8 - nu) * column[i] / 2) < TOL, (
                j,
                key,
                i + 1,
                "pair creation",
            )


def check_labels(
    executable: Path, work: Path, occupation: int, matrices: list[Matrix]
) -> None:
    # Two identity columns of the J=1 block give only 38 pairs. Stay linear.
    output = run(executable, work, "selected", 1, profile=True)
    assert "Using linear lookup" not in output
    with (work / "test.mcdhf.lsj.profile.csv").open() as profile:
        assert not any(r["phase"].endswith("_index") for r in csv.DictReader(profile))

    # In one process, J=0 stays linear (14² pairs), then J=1 builds (19²).
    output = run(executable, work, "full", 1, profile=True)
    assert "Using linear lookup" not in output
    with (work / "test.mcdhf.lsj.profile.csv").open() as profile:
        events = [(row["phase"], int(row["block"])) for row in csv.DictReader(profile)
                  if row["phase"] == "ls_basis" or row["phase"].endswith("_index")]
    assert events == [("ls_basis", 1), ("f6_index", 0)] + [
        ("ls_basis", block) for block in range(2, len(matrices) + 1)
    ], events

    theta = math.pi / 4 + 1e-7
    u, v = math.cos(theta), math.sin(theta)
    blocks = []
    for j, matrix in enumerate(matrices):
        if j in ANCHORS:
            row = ANCHORS[j][0]
            a, b = list(zip(*matrix.columns))[row - 2 : row]
            columns = [
                [x * c + y * s for x, y in zip(a, b)] for c, s in ((u, -v), (v, u))
            ]
        else:
            columns = [[1.0] + [0.0] * (DIMENSIONS[j] - 1)]
        blocks.append(mixing_block(j, columns))
    write_stream(work / "test.mix", occupation, 2, blocks, work / "test_desc.parquet")
    reference = None
    for threads in (1, 4):
        output = run(executable, work, "full", threads, unique=True, profile=True)
        assert "Using linear lookup" not in output
        reports = [(work / f"test.mcdhf.lsj.{suffix}").read_bytes() for suffix in
                   ("labels", "csf-list", "expansion", "unique-labels", "unique-labels.summary")]
        if reference is None:
            reference = reports
        assert reports == reference, (occupation, threads)
        # Particle and hole inputs share the same effective table across all J blocks.
        with (work / "test.mcdhf.lsj.profile.csv").open() as profile:
            indexes = [(r["phase"], int(r["items"])) for r in csv.DictReader(profile)
                       if r["phase"].endswith("_index")]
        assert indexes == [("f6_index", 295 * 7 * 4)], (occupation, threads, indexes)
        for suffix in ("labels", "unique-labels"):
            lines = (work / f"test.mcdhf.lsj.{suffix}").read_text().splitlines()
            for j in ANCHORS:
                for root, terms in ((1, ((4, -v), (3, u))), (2, ((3, v), (4, u)))):
                    header = next(
                        i
                        for i, line in enumerate(lines)
                        if line.split()[:3] == [str(root), str(j), "+"]
                    )
                    for i, (w, expected) in enumerate(terms, 1):
                        amplitude, weight, label = lines[header + i].split()
                        assert label == f"4f({occupation})_3I{w}", (
                            j,
                            root,
                            suffix,
                            label,
                        )
                        assert (
                            amplitude == f"{expected:.8f}"
                            and weight == f"{expected**2:.8f}"
                        )


def check_first_shell(driver: Path, work: Path, occupation: int) -> None:
    # J=4 has 602 LS rows but only 94 first-shell terms, including repeated
    # terms with distinct w. Keep all columns in both the full and early runs.
    generate(work, f"4f({occupation},i)5p(2,i)", "5f", 8, 8)
    n = 602
    unit = 1 / math.sqrt(n)
    block = mixing_block(4, [[unit] * n, [(-1)**i * unit for i in range(n)]])
    write_stream(work / "test.mix", occupation + 2, 4, [block], work / "test_desc.parquet")

    for early in (False, True):
        settings = input_text("default", all_levels=False, levels_by_block=["1"],
                              max_omitted_percent=75) if early else input_text("full")
        write_config(work, settings)
        for threads, option in (
            (1, "--direct-first"), (1, "--small-budget"), (1, "--direct-nine-j"), (1, ""), (4, "")
        ):
            result = subprocess.run(
                [driver, *([option] if option else [])], cwd=work, capture_output=True,
                env=dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE"),
                text=True, timeout=60, check=True,
            )
            assert "Coefficient dump complete" in result.stdout
            terms = int(result.stdout.split("Prepared first-shell terms: ")[1].split()[0])
            stop = int(re.findall(r"LS rows processed in block 1: (\d+)/602", result.stdout)[0])
            raw = (work / "coefficients.raw").read_bytes()
            if option == "--direct-first":
                reference = stop, raw
            assert (stop, raw) == reference, (occupation, early, threads, option)
            if option in ("--direct-first", "--small-budget"):
                assert terms == 0
            elif early:
                assert 0 < stop < n and 0 < terms < 94
            else:
                assert stop == n and terms == 94


def main() -> None:
    executable, driver = (Path(arg).resolve() for arg in sys.argv[1:])
    with tempfile.TemporaryDirectory(prefix="jj2lsj-f-shell-") as tmp:
        root = Path(tmp)
        six = matrices(driver, root / "f6", 6)
        eight = matrices(driver, root / "f8", 8)
        for j, (left, right) in enumerate(zip(six, eight, strict=True)):
            check_phase(j, left, right)
        check_labels(executable, root / "f6", 6, six)
        check_labels(executable, root / "f8", 8, eight)
        for occupation in (6, 8):
            check_first_shell(driver, root / f"f{occupation}p2", occupation)
    print(
        "f6/f8: 26 orthogonal blocks, particle-hole and pair-creation relations, 3I3/3I4 labels passed"
    )


if __name__ == "__main__":
    main()

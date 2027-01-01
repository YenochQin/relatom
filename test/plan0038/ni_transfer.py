"""Prepare the Ni I J=4+ screening case or audit its angular records without launching solvers."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import struct
import sys
from bisect import bisect_left
from decimal import Decimal, localcontext
from pathlib import Path

from angular_reference import six_j

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from native_fixture import descriptors
from relatom_config import angular
from test_angular_sparse_storage import parse_file
from test_csf_descriptors import Record, Shell, text_record

CORE = ("1s", "2s", "2p-", "2p", "3s", "3p-", "3p", "3d-")
PEEL = ("4f", "5d-", "5d", "5f", "5g-", "5g", "6f")
SPECTATORS = (3, 5, 7, 7, 9)
OCCUPATIONS = {
    1: 2,
    2: 2,
    3: 2,
    4: 4,
    5: 2,
    6: 2,
    7: 4,
    8: 4,
    10: 1,
    11: 1,
    12: 1,
    13: 1,
    14: 1,
}
Pair = tuple[int, int]


def chains() -> list[tuple[int, ...]]:
    # Each line gives n of the moving f7/2 orbital, then the four
    # intermediate 2K values between the first shell and the total 2J=8.
    result = [
        tuple(map(int, line.split()))
        for line in (HERE / "ni_transfer_chains.txt").read_text().splitlines()
    ]
    if len(result) != 53 or len(set(result)) != 53:
        raise ValueError("incomplete or duplicate coupling chains")
    return result


def fixture() -> str:
    def labels(names: tuple[str, ...]) -> str:
        return "".join(
            f"{q.rstrip('-'):>4}" + ("-" if q.endswith("-") else " ") for q in names
        )

    body = ["Core subshells:", labels(CORE), "Peel subshells:", labels(PEEL), "CSF(s):"]
    for n, *k in chains():
        if n not in (4, 6) or len(k) != 4:
            raise ValueError("invalid chain")
        orbitals = PEEL[:-1] if n == 4 else PEEL[1:]
        j = (7, *SPECTATORS) if n == 4 else (*SPECTATORS, 7)
        shells = tuple(
            Shell(q, 1, two_j, 1, two_k)
            for q, two_j, two_k in zip(orbitals, j, (None, *k, None), strict=True)
        )
        body.append(text_record(Record(shells, 8)).rstrip("\n"))
    return "\n".join(body) + "\n"


def transfer(a: tuple[int, ...], b: tuple[int, ...]) -> Decimal:
    """Move 4f across five singly occupied spectators using successive Racah transforms."""
    left = (7, *a[1:], 8)
    right = (0, 3, *b[1:])
    # Odd electron permutation, then swap the final coupling order.
    t = Decimal(-1 if ((7 + right[-1] - 8) // 2) % 2 == 0 else 1)
    for k, s in enumerate(SPECTATORS):
        x, y = left[k : k + 2]
        u, v = right[k : k + 2]
        if ((7 + u + s + y) // 2) % 2:
            t = -t
        t *= Decimal((x + 1) * (v + 1)).sqrt() * six_j(7, u, x, s, y, v)
    return t


def reference() -> dict[Pair, Decimal]:
    rows = chains()
    result = {}
    for i, a in enumerate(rows, 1):
        for j, b in enumerate(rows[: i - 1], 1):
            if a[0] == b[0]:
                continue
            t = transfer(a, b) if a[0] == 4 else transfer(b, a)
            if t:
                result[i, j] = t
    return result


def audit(path: Path, raw: Path | None) -> dict[str, object]:
    if (path.parent / "test.c").read_text() != fixture():
        raise ValueError("wrong CSF order")
    data = parse_file(path)
    (block,) = data["blocks"]
    h = data["header"]
    if (h["rank_count"], block["csf_count"], block["two_j"], block["parity"]) != (
        1,
        53,
        8,
        1,
    ):
        raise ValueError("expected a serial 53-row J=4+ shard")
    with (path.parent / "test_desc.parquet").open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if digest.encode() != h["basis"]:
        raise ValueError("angular shard and descriptor digest differ")
    if any(
        {label % h["radix"], label // h["radix"]} != {9, 15}
        for label in block["labels"][: block["channel_offsets"][1]]
    ):
        raise ValueError("wrong scalar orbital pair")
    t = reference()
    n = block["group_offsets"][block["channel_offsets"][1]]
    actual = {}
    for p, x in zip(block["positions"][:n], block["coefficients"][:n], strict=True):
        key = (bisect_left(block["column_ends"], p), block["rows"][p - 1])
        if key in actual:
            raise ValueError("duplicate scalar transfer")
        actual[key] = x
    if set(actual) != {
        k for k, val in t.items() if abs(val) > Decimal.from_float(h["cutoff"])
    }:
        raise ValueError("unexpected T coverage")
    report: dict[str, object] = {
        "cutoff": h["cutoff"],
        "T": n,
        "V": block["contribution_count"] - n,
        "positions": block["sparse_positions"],
        "bytes": data["size"],
        "T_21": actual.get((2, 1)),
        "reference_21": str(t[2, 1]),
        "max_T_error": float(
            max(abs(Decimal.from_float(x) - t[k]) for k, x in actual.items())
        ),
    }
    if raw is None:
        return report
    # Plan 0038 serial diagnostic stream before integral lookup:
    # channel, bra, ket, four ordered orbital indices, rank, Breit type, coefficient.
    direct = {}
    scalar = {}
    for channel, i, j, a, b, c, d, rank, _, x in struct.iter_unpack(
        "<9id", raw.read_bytes()
    ):
        if channel not in (1, 2, 3, 4) or not 1 <= j <= i <= 53 or not math.isfinite(x):
            raise ValueError("invalid coefficient record")
        if channel == 2:
            if {a, b} != {9, 15} or (i, j) in scalar:
                raise ValueError("unexpected CI transfer")
            scalar[i, j] = x
        # The unchanged electron can occupy either slot. Do not transpose
        # the two ket labels: the same-kappa 5f exchange also has rank zero.
        if channel == 3 and rank == 0 and i != j and b == d and {a, c} == {9, 15}:
            a, b, c, d = b, a, d, c
        if channel == 3 and rank == 0 and i != j and a == c and {b, d} == {9, 15}:
            if (i, j, a) in direct:
                raise ValueError("duplicate direct monopole")
            direct[i, j, a] = x
    if (
        not direct
        or not scalar
        or any(actual[key] != scalar.get(key) for key in actual)
    ):
        raise ValueError("empty trace or inconsistent angular and CI scalar values")
    if scalar.keys() != t.keys():
        raise ValueError("different nonzero CI transfers")
    expected = {
        (i, j, k): value * occ
        for (i, j), value in t.items()
        for k, occ in OCCUPATIONS.items()
    }
    if direct.keys() - expected.keys():
        raise ValueError("unknown direct monopoles")
    missing = expected.keys() - direct.keys()
    report.update(
        ci_T=len(scalar),
        max_ci_T_error=float(
            max(abs(Decimal.from_float(x) - t[k]) for k, x in scalar.items())
        ),
        expected_direct=len(expected),
        missing_core=sum(k <= 8 for _, _, k in missing),
        missing_open=sum(k > 8 for _, _, k in missing),
        missing_pairs=len({(i, j) for i, j, k in missing}),
        missing_21=sorted(k for i, j, k in missing if (i, j) == (2, 1)),
        min_expected=float(min(abs(x) for x in expected.values())),
        max_missing=float(max((abs(expected[k]) for k in missing), default=Decimal(0))),
        max_retained_error=float(
            max(abs(Decimal.from_float(x) - expected[k]) for k, x in direct.items())
        ),
    )
    return report


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    tasks = parser.add_subparsers(dest="command", required=True)
    tasks.add_parser("prepare").add_argument("directory", type=Path)
    check = tasks.add_parser("audit")
    check.add_argument("shard", type=Path)
    check.add_argument("--raw", type=Path)
    args = parser.parse_args()
    if args.command == "prepare":
        dest = args.directory
        dest.mkdir()
        text = dest / "test.c"
        text.write_text(fixture())
        descriptors(text)
        (dest / "relatom.toml").write_text(angular("test"))
    else:
        with localcontext() as ctx:
            ctx.prec = 80
            print(json.dumps(audit(args.shard, args.raw), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()

"""Read-only A1 small-fixture audit. Never use legacy trace evidence to permit a restart."""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import struct
import sys
from collections import Counter
from collections.abc import Iterator
from contextlib import ExitStack
from pathlib import Path
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
from ci_capacity import (
    CHANNELS,
    ENVELOPE,
    T_BYTES,
    TWO_BYTES,
    accumulate,
    candidates,
    checked,
    measure,
    row_metrics,
    size,
)
from compare_rci_runs import Mix, shards
from spin_angular_compare import ANGULAR_CUTOFF, Dataset

RAW = struct.Struct("<9id")
Key = tuple[int, int, int, int, int, bytes]


def emissions(path: Path, n: int, orbitals: int) -> Iterator[tuple[int, ...]]:
    prev = (0, 0)
    with path.open("rb") as stream:
        while buf := stream.read(RAW.size * 4096):
            for op, i, j, a, b, c, d, k, t, x in RAW.iter_unpack(buf):
                if not (
                    1 <= j <= i <= n
                    and (i, j) >= prev
                    and op in (1, 2, 3, 4)
                    and math.isfinite(x)
                    and abs(x) > ANGULAR_CUTOFF
                    and 1 <= min(a, b) <= max(a, b) <= orbitals
                    and (op < 3 or 1 <= min(c, d) <= max(c, d) <= orbitals)
                    and (1 <= abs(t) <= 6 if op == 4 else t == 0)
                ):
                    raise ValueError(f"invalid raw term in {path}")
                prev = (i, j)
                yield (
                    op,
                    i,
                    j,
                    a,
                    b,
                    c,
                    d,
                    k,
                    t,
                    struct.unpack("<Q", struct.pack("<d", x))[0],
                )


def inventory(dataset: Dataset) -> Counter[Key]:
    counts: Counter[Key] = Counter()
    radix = dataset.shards[0].radix
    for unit in range(31, 33 + dataset.kmax):
        for block, label, pairs, weights in dataset.groups(unit, radix):
            stride = dataset.ncfs[block - 1] + 1
            for pair, weight in zip(pairs, weights, strict=True):
                i, j = divmod(int(pair), stride)
                counts[block, i, j, unit, label, struct.pack("<d", weight)] += 1
    return counts


def take(counts: Counter[Key], key: Key) -> bool:
    if not counts[key]:
        return False
    counts[key] -= 1
    return True


def recovery(summary: dict[str, int]) -> dict[str, dict[str, float | None]]:
    """No proof for a plain V. Indexed matches are an upper bound, never a hit counter."""
    needs = {c: summary[c] for c in ("T", "V", "SMS")}
    needs["Breit"] = size(*(summary[c] for c in CHANNELS[3:]))
    needs["all"] = summary["terms"]
    result = {}
    for mode in ("historical", "plain", "indexed"):
        covered = {c: summary.get(mode + "_" + c, 0) for c in needs}
        covered["all"] = size(covered["T"], covered["V"], covered["Breit"])
        result[mode] = {c: covered[c] / n if n else None for c, n in needs.items()}
    return result


def audit(run: Path, trace: Path) -> dict[str, Any]:
    """Project an ideal direction/ordinal index by matching exact occurrences."""
    mix_path = run / "test.cimix"
    restart = run / "test.rci.restart"
    result = measure(mix_path, [restart])
    with ExitStack() as stack:
        mix = Mix(mix_path, stack)
        current = shards([restart], mix, stack)[0]
        legacy = shards([trace / restart.name], mix, stack, legacy=True)[0]
        if (
            current.mpi
            or legacy.mpi
            or current.cutoff != legacy.cutoff
            or current.settings != legacy.settings
            or current.cutoffs != tuple(b.rows for b in mix.blocks)
            or mix_path.read_bytes() != (trace / mix_path.name).read_bytes()
        ):
            raise ValueError("need matching full serial Final cold fixtures")
        # Same ordered basis, physical header and complete matrix. Rules for the
        # old raw stream still require separate provenance from N2.5.
        data = Dataset(run)
        if (
            data.header.basis_id != mix.basis.sha256
            or data.header.nprocs != 1
            or data.ncfs != current.cutoffs
            or data.shards[0].interaction_flags
            or data.cutoffs is None
            or any(data.cutoffs)
        ):
            raise ValueError("incompatible angular dataset")
        for folder in (run, trace):
            if (
                hashlib.sha256((folder / "test_desc.parquet").read_bytes()).hexdigest()
                != mix.basis.sha256
            ):
                raise ValueError("wrong descriptor")
        # Read the active SMS and first-order flags, not just the requested TOML.
        if current.first_order or not current.sms or not current.breit:
            raise ValueError("fixtures require full interaction, Breit and active SMS")
        pool = inventory(data)
        radix = data.shards[0].radix
        total: dict[str, int] = {}
        detail = []
        reference = (run / "test.cisum").read_text()
        for block, info in enumerate(mix.blocks, 1):
            n = info.rows
            current.begin(block - 1, n)
            legacy.begin(block - 1, n)
            raw = emissions(trace / f"raw{block}", n, mix.basis.orbitals)
            term = next(raw, None)
            summary: dict[str, int] = {}
            for i in range(1, n + 1):
                cols, values, shift = current.read_matrix_row(i)
                old, previous, bias = legacy.read_matrix_row(i)
                if (
                    cols.tobytes() != old.tobytes()
                    or values.tobytes() != previous.tobytes()
                    or struct.pack("<d", shift) != struct.pack("<d", bias)
                ):
                    raise ValueError(f"changed matrix at {block}/{i}")
                stored = set(map(int, cols))
                terms = [0] * 15
                dep_terms = [0] * 15
                nt = ns = both = dep = u = outside = dep_out = longest = 0
                available = {
                    "plain_T": 0,
                    "indexed_T": 0,
                    "indexed_V": 0,
                    "indexed_SMS": 0,
                    "diagonal_monopole": 0,
                }
                for j in range(1, i + 1):
                    pair = [0] * 15
                    while term and term[1:3] == (i, j):
                        op, _, _, a, b, c, d, k, t, bits = term
                        term = next(raw, None)
                        if op == 4:
                            pair[2 + abs(t) + (6 if t < 0 else 0)] += 1
                            continue
                        if op < 3:
                            pair[0] += 1
                            if op == 1:
                                continue
                            label = min(a, b) * radix + max(a, b)
                            unit = 31
                        else:
                            pair[1] += 1
                            pair[2] += int(k == 1)
                            if k == 0 and a == c and b == d:
                                available["diagonal_monopole"] += 1
                                continue
                            x = min(a, c) * radix + max(a, c)
                            y = min(b, d) * radix + max(b, d)
                            label = min(x, y) * radix**2 + max(x, y)
                            unit = 32 + k
                        key = (block, i, j, unit, label, struct.pack("<Q", bits))
                        if take(pool, key):
                            if op == 2:
                                available["indexed_T"] += 1
                                if (
                                    i != j
                                    and a != b
                                    and pair[0] == 1
                                    and (
                                        term is None
                                        or term[1:3] != (i, j)
                                        or term[0] > 2
                                    )
                                ):
                                    available["plain_T"] += 1
                            else:
                                available["indexed_V"] += 1
                                available["indexed_SMS"] += int(k == 1)
                    t_hit, sms = pair[0] > 0, pair[2] > 0
                    need = i == j or t_hit or sms or any(pair[9:])
                    length = checked(sum(pair) - pair[2])
                    longest = max(longest, length)
                    nt += t_hit
                    ns += sms
                    both += t_hit and sms
                    dep += need
                    u += not need and j in stored
                    if j not in stored and length:
                        outside += 1
                        dep_out += need
                    for index, v in enumerate(pair):
                        terms[index] += v
                        if need:
                            dep_terms[index] += v
                fields = [
                    nt,
                    ns,
                    both,
                    dep,
                    u,
                    outside,
                    0,
                    dep_out,
                    longest,
                    *terms,
                    *dep_terms,
                ]
                m = row_metrics(i, len(cols), fields)
                # Traces do not contain the unrounded discarded matrix value.
                del m["nonzero_outside"]
                accumulate(
                    summary, dict(m, rows=1, entries=len(cols), pairs=i, **available)
                )
            if term is not None:
                raise ValueError("extra raw contribution")
            for label, value in (
                ("One-electron angular", summary["T"]),
                ("Two-electron angular", summary["V"]),
                ("Breit", sum(summary[k] for k in CHANNELS[3:])),
                ("Closed-shell Breit", sum(summary[k] for k in CHANNELS[9:])),
            ):
                found = re.findall(
                    "^" + label + r" coefficients above the cutoff: +([0-9]+)",
                    reference,
                    re.MULTILINE,
                )
                if len(found) != len(mix.blocks) or int(found[block - 1]) != value:
                    raise ValueError(f"incomplete {label} trace at block {block}")
            detail.append(summary)
            accumulate(total, summary)
        if current.stream.read(1) or legacy.stream.read(1):
            raise ValueError("unexpected matrix trailer")
    inc = candidates(total, len(detail))
    inc["plain_missing"] = inc["raw"] - T_BYTES * total["plain_T"]
    # One 64-bit ordinal/orientation word per angular record plus header and block offsets.
    inc["order"] = size(
        ENVELOPE,
        8 * (len(detail) + 1),
        8 * sum(len(a) for a in data.shards[0].coefficients),
    )
    inc["indexed_missing_and_order"] = size(
        checked(
            inc["raw"] - T_BYTES * total["indexed_T"] - TWO_BYTES * total["indexed_V"]
        ),
        inc["order"],
    )
    result.update(
        source="offline N2.5 trace vs N3 serial",
        angular_B=sum(p.stat().st_size for p in data.paths),
        unmatched_angular=sum(pool.values()),
        recovery_by_block=[recovery(row) for row in detail],
        recovery=recovery(total),
        trace_blocks=detail,
        trace_total=total,
        increment_B=inc,
    )
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("trace", type=Path)
    args = parser.parse_args()
    print(json.dumps(audit(args.run, args.trace), indent=2, allow_nan=False))

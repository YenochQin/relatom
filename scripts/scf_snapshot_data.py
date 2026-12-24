"""Read RELATOM-EOL-1 controls and update events without starting an atomic program."""

from __future__ import annotations

import hashlib
import itertools
import math
import re
from dataclasses import dataclass
from pathlib import Path

from compare_scf_stopping import Root, Sweep, flag, number


def check(ok: bool, why: str) -> None:
    if not ok:
        raise ValueError(why)


def sha(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


@dataclass(frozen=True)
class Layout:
    basis: str
    parallel: bool
    shards: tuple[str, ...]
    blocks: int
    policy: tuple[str, ...]
    tolerance: float
    grid: tuple[float, ...]
    orbitals: tuple[tuple[int, int], ...]
    order: tuple[int, ...]
    spectroscopic: tuple[int, ...]
    roots: tuple[Root, ...]
    controls: str


@dataclass
class Snapshot:
    layout: Layout
    digest: str
    methods: dict[int, int]
    occupations: dict[int, float]
    weights: tuple[float, ...]
    energies: dict[Root, float]


def read_context(stem: Path, k: int, expected: Layout | None = None) -> Snapshot:
    path = stem.with_suffix(".context")
    digest = sha(path)
    check(
        stem.name == f"sweep-{k}"
        and stem.with_suffix(".ready").read_bytes() == (digest + "\n").encode(),
        f"{stem}: wrong snapshot marker",
    )
    lines = path.read_text().splitlines()
    check(
        lines[:3]
        == [
            f"RELATOM-EOL-1 {k}",
            sha(stem.with_suffix(".wfn")),
            sha(stem.with_suffix(".mix")),
        ],
        f"{stem}: mismatched streams",
    )
    basis, parallel, *dims = lines[3].split()
    ranks, n, levels, points, blocks = map(int, dims)
    check(
        ranks >= 0
        and min(n, levels, points, blocks) > 0
        and (not flag(parallel) or ranks > 0),
        "invalid dimensions",
    )
    shards = tuple(lines[4 : 4 + ranks])
    offset = 4 + ranks
    policy = tuple(lines[offset].split())
    check(
        (len(policy) == 6 or (len(policy) == 7 and policy[6] == "overlap"))
        and policy[3] == "fixed",
        "expected fixed EOL controls",
    )
    tol = number(lines[offset + 1].split()[2])
    offset += 3
    grid = tuple(number(line.split()[0]) for line in lines[offset : offset + points])
    check(
        tol > 0
        and len(grid) == points
        and all(b > a for a, b in itertools.pairwise(grid)),
        "grid or tolerance",
    )
    offset += points
    orbitals = []
    order = []
    varied = set()
    spectroscopic = []
    for i, line in enumerate(lines[offset : offset + n], 1):
        principal, kappa, position, fixed, corr = line.split()
        orbitals.append((int(principal), int(kappa)))
        order.append(int(position))
        if not flag(fixed):
            varied.add(i)
            if not flag(corr):
                spectroscopic.append(i)
    check(
        len(set(orbitals)) == n
        and sorted(order) == list(range(1, n + 1))
        and bool(varied),
        "orbital layout",
    )
    offset += n
    roots = tuple(
        (int(b), int(j))
        for b, j, _ in (line.split() for line in lines[offset : offset + levels])
    )
    check(
        len(set(roots)) == levels and all(1 <= b <= blocks and j > 0 for b, j in roots),
        "root labels",
    )
    offset += levels
    pairs = int(lines[offset])
    check(
        pairs >= 0 and len(lines) == offset + 1 + pairs + n + 3,
        "snapshot pair count or trailing records",
    )
    offset += 1 + pairs
    controls = hashlib.sha256("\n".join(lines[3:offset]).encode()).hexdigest()
    layout = Layout(
        basis,
        flag(parallel),
        shards,
        blocks,
        policy,
        tol,
        grid,
        tuple(orbitals),
        tuple(i for i in order if i in varied),
        tuple(spectroscopic),
        roots,
        controls,
    )
    if expected is not None:
        check(layout == expected, f"{stem}: changed controls, pair list or shards")
    methods = {}
    occupations = {}
    for i, line in enumerate(lines[offset : offset + n], 1):
        m, q = line.split()
        methods[i] = int(m)
        check(methods[i] in range(1, 5), "radial method")
        occupations[i] = number(q)
    weights = tuple(map(number, lines[-3].split()))
    means, shifted = (
        [number(a, signed=True) for a in line.split()] for line in lines[-2:]
    )
    check(
        len(weights) == len(shifted) == levels
        and len(means) == blocks
        and min(weights) > 0
        and math.isclose(sum(weights), 1.0, rel_tol=1e-12),
        "root dimensions or weights",
    )
    energies = {
        key: means[key[0] - 1] + shift
        for key, shift in zip(roots, shifted, strict=True)
    }
    return Snapshot(layout, digest, methods, occupations, weights, energies)


@dataclass
class Update:
    k: int
    ordinal: int
    index: int
    extra: bool
    attempts: int = 0
    failures: int = 0
    attempt_path: str = ""
    method: int = 0
    weight: float | None = None
    applied: bool | None = None
    normalized: float | None = None
    projected: float | None = None
    damped: float | None = None
    orthogonalized: float | None = None


def read_updates(
    log: Path, sweeps: list[Sweep], order: tuple[int, ...]
) -> dict[int, list[Update]]:
    """Keep every occurrence, including repeated extra improvements and radial retries."""
    result: dict[int, list[Update]] = {k: [] for k in range(1, len(sweeps))}
    event = None
    with log.open() as src:
        for line in src:
            if not line.startswith(
                (
                    "SCF update ",
                    "SCF raw ",
                    "SCF failed ",
                    "SCF trial ",
                    "SCF mix ",
                    "SCF stage ",
                    "SCF damping ",
                )
            ):
                continue
            kind = line.split()[1]
            r = dict(re.findall(r"(\w+)=\s*(\S+)", line))
            if kind == "update":
                k = int(r["iter"])
                event = Update(k, int(r["update"]), int(r["index"]), flag(r["extra"]))
                result[k].append(event)
                continue
            if event is None:
                raise ValueError("missing update")
            check(
                int(r["index"]) == event.index
                and int(r.get("iter", event.k)) == event.k
                and int(r.get("update", event.ordinal)) == event.ordinal,
                "event order",
            )
            if kind in ("failed", "raw"):
                event.attempts += 1
                event.failures += int(kind == "failed")
                event.attempt_path += (" " if event.attempt_path else "") + (
                    "failed" if kind == "failed" else r["method"]
                )
                check(int(r["attempt"]) == event.attempts, "attempt order")
            elif kind == "damping":
                check(event.weight is None, "duplicate damping")
                event.weight = number(r["weight"])
            elif kind == "trial":
                check(
                    event.method == 0 and number(r["damping"]) == event.weight,
                    "trial mismatch",
                )
                event.method = int(r["method"])
                event.normalized = number(r["normalized_l2"])
                event.projected = number(r["projected_l2"], signed=True)
            elif kind == "mix":
                event.applied = flag(r["applied"])
                check(
                    event.weight is not None
                    and event.applied == (event.weight > number(r["threshold"])),
                    "actual mixing",
                )
            elif kind == "stage" and r["stage"] in ("damped", "orthogonalized"):
                setattr(event, r["stage"], number(r["l2"]))
    for k, events in result.items():
        s = sweeps[k]
        check(
            tuple(x.index for x in events if not x.extra) == order
            and all(
                x.index in order and x.extra == (j > len(order))
                for j, x in enumerate(events, 1)
            ),
            f"incomplete sweep {k}",
        )
        check(
            [(x.index, x.extra) for x in events] == s.updates
            and [x.applied for x in events] == s.mixed
            and all(
                x.applied is not None and x.method in range(1, 5) and x.attempts > 0
                for x in events
            ),
            f"incomplete events {k}",
        )
    return result

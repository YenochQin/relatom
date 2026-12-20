"""Replay SUM1 traces from make_sum_probe.py in serial and cyclic column order."""

from __future__ import annotations

import argparse
import heapq
import json
import struct
from collections.abc import Iterator
from contextlib import ExitStack
from itertools import combinations, zip_longest
from pathlib import Path
from typing import BinaryIO

import numpy as np
from numpy.typing import NDArray

Values = NDArray[np.float64]
FIELDS = (
    "leading_sms",
    "total_sms",
    "density",
    "total_nms",
    "r",
    "r2",
    "inverse_r",
    "inverse_r2",
    "leading_nms",
)


def read(stream: BinaryIO, count: int) -> bytes:
    data = stream.read(count)
    if len(data) != count:
        raise ValueError(f"{stream.name}: truncated at byte {stream.tell()}")
    return data


def doubles(stream: BinaryIO, count: int) -> Values:
    values = np.frombuffer(read(stream, 8 * count), dtype="<f8")
    if not np.isfinite(values).all():
        raise ValueError(f"{stream.name}: nonfinite value before byte {stream.tell()}")
    return values


def differences(left: Values, right: Values) -> int:
    return int(np.count_nonzero(left.view("<u8") != right.view("<u8")))


class Trace:
    def __init__(self, stream: BinaryIO, rank: int, ranks: int):
        self.stream = stream
        self.rank = rank
        self.ranks = ranks
        magic, owner, size, levels, points = struct.unpack("<4s4i", read(stream, 20))
        if (magic, owner, size) != (b"SUM1", rank, ranks) or levels < 1 or points < 0:
            raise ValueError(f"bad header: {stream.name}")
        self.levels = levels
        self.points = points
        self.identity = np.frombuffer(read(stream, 12 * levels), dtype="<i4").reshape(
            3, levels
        )
        self.local = np.zeros((len(FIELDS) + points, levels))
        self.updates = 0
        self.empty_updates = 0

    def field(self, index: int) -> str:
        return (
            FIELDS[index]
            if index < len(FIELDS)
            else f"profile[{index - len(FIELDS) + 1}]"
        )

    def events(self) -> Iterator[tuple[tuple[int, ...], Values]]:
        """Validate every local update before omitting zero-only updates for alignment."""
        stream = self.stream
        previous = (0, 0, 0)
        while True:
            (kind,) = struct.unpack("<i", read(stream, 4))
            if kind == 0:
                break
            col, row, level = struct.unpack("<3i", read(stream, 12))
            if (
                kind not in (1, 2)
                or not 1 <= col <= row
                or not 1 <= level <= self.levels
            ):
                raise ValueError(
                    f"{stream.name}: invalid update {kind, col, row, level}"
                )
            if (kind, col, row) < previous or (col - 1) % self.ranks != self.rank:
                raise ValueError(
                    f"{stream.name}: invalid column ownership or order at {col, row}"
                )
            previous = (kind, col, row)
            key = (kind, col, row, level)
            if kind == 2:
                key += struct.unpack("<4iQ", read(stream, 24))
                target = self.local[:2, level - 1]
            else:
                target = self.local[2:, level - 1]
            count = len(target) - int(kind == 1 and self.points > 0)
            value, partial = doubles(stream, 2 * count).reshape(2, count)
            # Profile point 1 never participates in the Fortran update.
            if count < len(target):
                value = np.insert(value, 7, 0.0)
                partial = np.insert(partial, 7, 0.0)
            target += value
            self.updates += 1
            if differences(target, partial):
                raise ValueError(
                    f"{stream.name}: local sum differs at update {self.updates}, {key}"
                )
            if value.any():
                yield key, value
            else:
                self.empty_updates += 1
        if doubles(stream, self.local.size).tobytes() != self.local.tobytes():
            raise ValueError(f"{stream.name}: pre-reduction snapshot differs")
        if self.rank == 0:
            self.reduced = doubles(stream, self.local.size).reshape(self.local.shape)
            self.fit = doubles(stream, 12 * self.levels if self.points else 0)
        if stream.read(1):
            raise ValueError(f"{stream.name}: unexpected trailing data")


def rank_order(values: list[Values]) -> Values:
    result = values[0].copy()
    for value in values[1:]:
        result += value
    return result


class MergeOrder:
    """Reconstruct a binary order from the surviving triples at one message size."""

    def __init__(self, ranks: int, length: int, triples: set[tuple[int, ...]]):
        observed = {(a, b, c) for n, a, b, c in triples if n == length}
        groups = {i: {i} for i in range(ranks)}
        names = {i: str(i) for i in groups}
        self.steps: list[tuple[int, int]] = []
        while len(groups) > 1:
            # Siblings combine before every other surviving representative.
            for i, j in combinations(groups, 2):
                if all((i, j, k) in observed for k in groups if k not in (i, j)):
                    break
            else:
                raise ValueError(f"no consistent binary merge for {length} values")
            self.steps.append((i, j))
            names[i] = f"({names[i]}+{names.pop(j)})"
            groups[i].update(groups.pop(j))
        self.expression = names[0]
        # Check even the triples that were not needed to select siblings.
        for a, b, c in combinations(range(ranks), 3):
            members = {i: i for i in (a, b, c)}
            for i, j in self.steps:
                if i in members and j in members:
                    left, right = sorted((members[i], members[j]))
                    other = next(v for k, v in members.items() if k not in (i, j))
                    if (left, right, other) not in observed:
                        raise ValueError(
                            f"inconsistent reduction triples for {length} values"
                        )
                    observed.remove((left, right, other))
                    break
                if j in members:
                    members[i] = members.pop(j)
        if observed:
            raise ValueError(f"unexpected reduction triples for {length} values")

    def merge(self, values: Values) -> Values:
        parts = list(values)
        for i, j in self.steps:
            parts[i] = parts[i] + parts[j]
        return parts[0]


def compare(serial: Path, parallel: Path, probe: Path | None = None) -> dict:
    paths = list(parallel.glob("sums-*.bin"))
    if not paths or len(list(serial.glob("sums-*.bin"))) != 1:
        raise ValueError("expected a serial reference and a complete rank set")
    with ExitStack() as stack:
        ref = Trace(stack.enter_context((serial / "sums-0.bin").open("rb")), 0, 1)
        ranks = [
            Trace(
                stack.enter_context((parallel / f"sums-{i}.bin").open("rb")),
                i,
                len(paths),
            )
            for i in range(len(paths))
        ]
        for trace in ranks:
            if trace.points != ref.points or not np.array_equal(
                trace.identity, ref.identity
            ):
                raise ValueError(
                    f"{trace.stream.name}: mismatched levels or profile length"
                )

        if len(ranks) > 2 and probe is None:
            raise ValueError(
                "supply --probe from test.isotope_sum_order for more than two ranks"
            )
        triples = set()
        if probe is not None:
            triples = {
                tuple(map(int, line.split()))
                for line in probe.read_text().splitlines()
                if line.strip()
            }
        scalar = MergeOrder(len(ranks), ref.levels, triples)
        profile = (
            MergeOrder(len(ranks), ref.points * ref.levels, triples)
            if ref.points
            else None
        )

        def merge(values: Values, start: int) -> Values:
            if profile is None or values.shape[1] <= len(FIELDS) - start:
                return scalar.merge(values)
            split = len(FIELDS) - start
            return np.concatenate(
                (scalar.merge(values[:, :split]), profile.merge(values[:, split:]))
            )

        # One rank owns each column. Preserve intra-column order, including duplicates.
        merged = heapq.merge(
            *(t.events() for t in ranks), key=lambda event: event[0][:2]
        )
        first = {}
        first_tree = {}
        replay = np.zeros((len(ranks), *ref.local.shape))
        active = 0
        for expected, observed in zip_longest(ref.events(), merged):
            if expected is None or observed is None or expected[0] != observed[0]:
                raise ValueError(
                    f"event {active + 1}: {expected and expected[0]} vs {observed and observed[0]}"
                )
            key, value = expected
            kind, col, row, level = key[:4]
            if differences(value, observed[1]):
                raise ValueError(f"individual contribution differs at {key}")
            active += 1
            owner = (col - 1) % len(ranks)
            begin, end = (0, 2) if kind == 2 else (2, len(ref.local))
            replay[owner, begin:end, level - 1] += value
            # The merge iterator can read ahead. Only replayed prefixes are comparable here.
            parts = replay[:, begin:end, level - 1]
            serial_sum = ref.local[begin:end, level - 1]
            merged_sum = merge(parts, begin)
            for baseline, log in (
                (serial_sum, first),
                (rank_order(list(parts)), first_tree),
            ):
                for i in np.flatnonzero(baseline.view("<u8") != merged_sum.view("<u8")):
                    field = ref.field(begin + int(i))
                    if field in log:
                        continue
                    x, y = float(baseline[i]), float(merged_sum[i])
                    log[field] = {
                        "event": active,
                        "column": col,
                        "row": row,
                        "level": level,
                        "owner": owner,
                        "root_jcode_parity": ref.identity[:, level - 1].tolist(),
                        "sms_labels": list(key[4:8]),
                        "contribution": float(value[i]).hex(),
                        "partials": [float(v).hex() for v in parts[:, i]],
                        "baseline": x.hex(),
                        "replay": y.hex(),
                        "absolute": abs(x - y),
                        "relative": abs((x - y) / x) if x else None,
                    }
        if differences(ref.local, ref.reduced):
            raise ValueError("serial final snapshot differs")
        for trace, local in zip(ranks, replay, strict=True):
            if differences(trace.local, local):
                raise ValueError(f"cyclic replay differs on rank {trace.rank}")
        final = ranks[0].reduced
        ordered = rank_order(list(replay))
        actual = merge(replay, 0)
        if differences(actual, final):
            raise ValueError("probed merge does not reproduce the measured MPI result")
        return {
            "ranks": len(ranks),
            "active": active,
            "serial_updates": ref.updates,
            "rank_updates": [t.updates for t in ranks],
            "rank_zero_updates": [t.empty_updates for t in ranks],
            "values": final.size,
            "serial_vs_rank_order": differences(ref.reduced, ordered),
            "rank_order_vs_mpi": differences(ordered, final),
            "scalar_order": scalar.expression,
            "profile_order": profile.expression if profile else None,
            "serial_vs_mpi": differences(ref.reduced, final),
            "fit_values": ref.fit.size,
            "fit_differences": differences(ref.fit, ranks[0].fit),
            "first_serial_difference": first,
            "first_tree_difference": first_tree,
        }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("serial", type=Path)
    parser.add_argument("parallel", type=Path)
    parser.add_argument(
        "--probe",
        type=Path,
        help="test.isotope_sum_order output for this rank count and lengths",
    )
    args = parser.parse_args()
    print(json.dumps(compare(args.serial, args.parallel, args.probe), indent=2))


if __name__ == "__main__":
    main()

"""Read-only Plan 0038 audit of Final CI streams and optional diagnostic row counts."""

from __future__ import annotations

import argparse
import json
import math
import struct
from collections.abc import Iterator
from contextlib import ExitStack
from fractions import Fraction
from pathlib import Path
from typing import Any

from compare_rci_runs import Mix, Shard, shards
from verify_rci_restart_matrix import CI_IDENTITY_TEXT

LIMIT = (1 << 63) - 1
CHANNELS = ("T", "V", "SMS", *(f"B{sign}{i}" for sign in "+-" for i in range(1, 7)))
FIELDS = (
    "with_T",
    "with_SMS",
    "both",
    "dependent",
    "invariant_stored",
    "outside",
    "nonzero_outside",
    "dependent_outside",
    "longest_pair",
)
COUNTS = (*FIELDS, *CHANNELS, *("dependent_" + key for key in CHANNELS))
# Candidate layouts, not a production format. A row already fixes the bra.
ENVELOPE = struct.calcsize("<8s64s48s2i32s")
T_BYTES = struct.calcsize("<i2hd")
TWO_BYTES = struct.calcsize("<i6hd")


def checked(n: int) -> int:
    if type(n) is not int or not 0 <= n <= LIMIT:
        raise ValueError(f"invalid or overflowing int64 count: {n}")
    return n


def size(*parts: int) -> int:
    return checked(sum(checked(part) for part in parts))


def restart_bytes(rows: int, entries: int) -> int:
    return size(16, 12 * checked(rows), 12 * checked(entries))


def break_even(first: float, cold: float, replay: float) -> int | None:
    if any(not math.isfinite(x) or x < 0 for x in (first, cold, replay)):
        raise ValueError("invalid timing")
    if cold <= replay:
        return None
    # Strict inequality. Avoid rounding down a threshold near an integer.
    return checked(2 + Fraction(first) // (Fraction(cold) - Fraction(replay)))


def resources(samples: dict[str, Any]) -> dict[str, Any]:
    """Evaluate simultaneous allocations. Supplied snapshots must not double-count files."""
    peaks: dict[str, int] = {}
    devices: dict[str, dict[str, Any]] = {}
    for sample in samples["memory"]:
        rank = str(checked(sample["rank"]))
        window = checked(20 * size(sample["A"], sample["S"]))
        live = size(
            window,
            *(sample[k] for k in ("map_B", "contract_B", "long_row_B", "index_B")),
        )
        peaks[rank] = max(peaks.get(rank, 0), live)
    for snapshot in samples["storage"]:
        live = size(
            *(
                snapshot[k]
                for k in ("old_B", "read_only_B", "target_B", "stage_B", "sort_B")
            )
        )
        name = snapshot["mount"]
        if not isinstance(name, str) or not name:
            raise ValueError("missing mount name")
        entry = devices.setdefault(name, {"peak_B": 0, "fits": True})
        entry["peak_B"] = max(entry["peak_B"], live)
        entry["fits"] &= live <= checked(snapshot["budget_B"])
    io = []
    for sample in samples["io"]:
        rate = sample["effective_Bps"]
        if not math.isfinite(rate) or rate <= 0:
            raise ValueError("invalid effective bandwidth")
        device = sample.get("device_B")
        logical = checked(sample["logical_B"])
        estimate = logical / rate
        if not math.isfinite(estimate) or sample["direction"] not in ("read", "write"):
            raise ValueError("invalid transfer")
        io.append(
            {
                "direction": sample["direction"],
                "logical_B": logical,
                "device_B": None if device is None else checked(device),
                "seconds": estimate,
            }
        )
    return {
        "rank_peak_B": peaks,
        "largest_rank_B": max(peaks.values(), default=None),
        "mounts": devices,
        "io": io,
    }


def row_metrics(row: int, entries: int, values: list[int]) -> dict[str, int]:
    if len(values) != len(COUNTS):
        raise ValueError("invalid CI row field count")
    m = dict(zip(COUNTS, map(checked, values), strict=True))
    union = size(m["with_T"], m["with_SMS"]) - m["both"]
    if not (
        1 <= entries <= row
        and m["both"] <= min(m["with_T"], m["with_SMS"])
        and max(1, union) <= m["dependent"] <= row
        and m["with_T"] <= m["T"]
        and m["with_SMS"] <= m["SMS"] <= m["V"]
        and m["nonzero_outside"] <= m["outside"] <= row - entries
        and m["dependent_outside"] <= m["outside"]
        and m["invariant_stored"] <= min(entries - 1, row - m["dependent"])
        and entries - m["invariant_stored"] + m["dependent_outside"] <= m["dependent"]
        and m["dependent_T"] == m["T"]
        and m["dependent_SMS"] == m["SMS"]
        and m["dependent_SMS"] <= m["dependent_V"]
        and all(m["dependent_" + k] <= m[k] for k in CHANNELS)
    ):
        raise ValueError(f"inconsistent pair classification at row {row}")
    m["union"] = union
    m["independent"] = row - m["dependent"]
    m["terms"] = size(*(m[k] for k in CHANNELS if k != "SMS"))
    if m["longest_pair"] > m["terms"]:
        raise ValueError("invalid longest pair")
    m["longest_row"] = m["terms"]
    return m


def diagnostic_rows(path: Path) -> Iterator[list[str]]:
    with path.open(encoding="utf-8") as stream:
        for line in stream:
            if "CI_ROW_V1" in line or "CI_BLOCK_V1" in line:
                if not line.startswith(("CI_ROW_V1 ", "CI_BLOCK_V1 ")):
                    raise ValueError("use unprefixed, rank-local CI logs")
                yield line.split()


def block_footer(
    record: list[str], shard: Shard, block: int, basis: str, m: dict[str, int]
) -> dict[str, int]:
    expected = [
        "CI_BLOCK_V1",
        str(block),
        str(shard.rank),
        str(shard.ranks),
        basis,
        CI_IDENTITY_TEXT,
        str(int(shard.sms)),
        str(int(shard.breit)),
    ]
    if record[:8] != expected or len(record) != 30:
        raise ValueError("missing or incompatible CI block footer")
    counts = [checked(int(x)) for x in record[8:]]
    core = size(*(m[k] for k in CHANNELS[9:]))
    breit = size(core, *(m[k] for k in CHANNELS[3:9]))
    if (
        counts[0] != m["entries"]
        or counts[3:7] != [m["T"], m["V"], breit, core]
        or ((not shard.breit and breit) or (not shard.sms and m["SMS"]))
    ):
        raise ValueError("row totals differ from the CI block counters")
    names = (
        "one_body",
        "slater",
        "vp",
        "kinetic",
        "vinti",
        *(f"breit_{i}" for i in range(1, 7)),
    )
    radial = dict(zip(names, counts[1:3] + counts[7:16], strict=True))
    for index, table in enumerate(("slater", "breit1", "breit2")):
        n, offsets = counts[16 + 2 * index : 18 + 2 * index]
        if not shard.breit and index and (n or offsets):
            raise ValueError("unexpected Breit precomputation")
        radial[table + "_entries"] = n
        radial[table + "_offsets"] = offsets
    return radial


def radial_storage(ranks: list[dict[str, Any]]) -> dict[str, int]:
    """Model one shared pretabulation per run, without summing replicated copies."""
    snapshots = [b["radial_snapshot"] for rank in ranks for b in rank["blocks"]]
    result = {}
    for table in ("slater", "breit1", "breit2"):
        lengths = {(s[table + "_entries"], s[table + "_offsets"]) for s in snapshots}
        if len(lengths) != 1:
            raise ValueError("inconsistent replicated radial table sizes")
        entries, offsets = lengths.pop()
        if table == "slater":
            for i in range(len(ranks[0]["blocks"])):
                if (
                    size(*(r["blocks"][i]["radial_snapshot"]["slater"] for r in ranks))
                    != entries
                ):
                    raise ValueError("Slater partition count mismatch")
        if offsets:
            result[table] = size(ENVELOPE, 12 * entries, 4 * offsets)
    return result


def accumulate(target: dict[str, int], source: dict[str, int]) -> None:
    for key, value in source.items():
        op = max if key.startswith("longest_") else size
        target[key] = op(target.get(key, 0), checked(value))


def candidates(
    m: dict[str, int], blocks: int, envelope: int = ENVELOPE
) -> dict[str, int]:
    # Each block: 16-byte descriptor, int64 end offsets with zero sentinel.
    directory = size(envelope, 16 * blocks, 8 * size(m["rows"], blocks))
    two = size(m["V"], *(m[k] for k in CHANNELS[3:]))
    raw = size(T_BYTES * m["T"], TWO_BYTES * two)
    # Sparse invariant values, explicit exception columns, row end offsets for both.
    pairs = size(
        directory,
        8 * size(m["rows"], blocks),
        4 * m["dependent"],
        12 * m["invariant_stored"],
    )
    return {
        "no_share": 0,
        "pairs_reassemble": pairs,
        "raw": size(directory, raw),
        "angular_payload": raw,
        "directory": directory,
    }


def measure(
    mix_path: Path, paths: list[Path], logs: list[Path] | None = None
) -> dict[str, Any]:
    if not paths or (logs is not None and len(logs) != len(paths)):
        raise ValueError("supply one restart and optionally one log per rank")
    totals: dict[str, int] = {}
    ranks: list[dict[str, Any]] = []
    increments: dict[str, dict[str, int]] = {}
    devices: dict[str, dict[str, int]] = {}
    with ExitStack() as stack:
        mix = Mix(mix_path, stack)
        sources = shards(paths, mix, stack)
        if len({(s.mpi, s.settings, s.cutoff) for s in sources}) != 1:
            raise ValueError("rank physics or layout mismatch")
        for s in sources:
            rows = diagnostic_rows(logs[s.rank]) if logs else None
            if logs and (
                s.first_order or s.cutoffs != tuple(b.rows for b in mix.blocks)
            ):
                raise ValueError("row counts require full interaction")
            header = checked(s.stream.tell())
            blocks = []
            rank: dict[str, int] = {"header_B": header, "restart_B": header}
            for i, block in enumerate(mix.blocks):
                start = s.begin(i, block.rows)
                metrics: dict[str, int] = {"rows": 0, "entries": 0, "pairs": 0}
                for row in range(s.rank + 1, block.rows + 1, len(paths)):
                    columns, _, _ = s.read_matrix_row(row)
                    current = {
                        "rows": 1,
                        "entries": len(columns),
                        "pairs": row,
                        "longest_stored": len(columns),
                    }
                    if rows is not None:
                        raw = next(rows, [])
                        if raw[:1] != ["CI_ROW_V1"]:
                            raise ValueError("incomplete CI row stream")
                        record = [checked(int(x)) for x in raw[1:]]
                        if record[:5] != [i + 1, s.rank, len(paths), row, len(columns)]:
                            raise ValueError(
                                f"missing or mismatched row {i + 1}/{s.rank}/{row}"
                            )
                        current.update(row_metrics(row, len(columns), record[5:]))
                    accumulate(metrics, current)
                metrics["restart_B"] = restart_bytes(
                    metrics["rows"], metrics["entries"]
                )
                if s.stream.tell() - start + 16 != metrics["restart_B"]:
                    raise ValueError("block byte mismatch")
                radial = (
                    block_footer(next(rows, []), s, i + 1, mix.basis.sha256, metrics)
                    if rows is not None
                    else None
                )
                accumulate(rank, metrics)
                blocks.append(
                    {
                        "block": i + 1,
                        "counts": metrics,
                        "radial_snapshot": radial,
                        "increment_B": candidates(metrics, 1, 0) if logs else None,
                    }
                )
            stat = s.path.stat()
            if s.stream.read(1) or stat.st_size != rank["restart_B"]:
                raise ValueError("restart size mismatch")
            if rows is not None and next(rows, None) is not None:
                raise ValueError("extra diagnostic rows")
            rank["allocated_B"] = checked(stat.st_blocks * 512)
            accumulate(totals, rank)
            accumulate(devices.setdefault(str(stat.st_dev), {}), rank)
            rank_inc = candidates(rank, len(blocks)) if logs else None
            if rank_inc is not None:
                accumulate(increments.setdefault(str(stat.st_dev), {}), rank_inc)
            ranks.append(
                {
                    "rank": s.rank,
                    "device": stat.st_dev,
                    "counts": rank,
                    "blocks": blocks,
                    "increment_B": rank_inc,
                }
            )
    return {
        "identity": CI_IDENTITY_TEXT,
        "basis": mix.basis.sha256,
        "ranks": ranks,
        "shared_radial_B": radial_storage(ranks) if logs else None,
        "total": totals,
        "devices": devices,
        "device_increment_B": increments if logs else None,
        "max_rank_entries_by_block": [
            max(r["blocks"][i]["counts"]["entries"] for r in ranks)
            for i in range(len(mix.blocks))
        ],
        "increment_B": candidates(
            totals, len(paths) * len(mix.blocks), ENVELOPE * len(paths)
        )
        if logs
        else None,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mix", type=Path, required=True)
    parser.add_argument("--restart", type=Path, nargs="+", required=True)
    parser.add_argument(
        "--rows",
        type=Path,
        nargs="+",
        help="one unprefixed diagnostic log per rank in rank order",
    )
    parser.add_argument(
        "--resources",
        type=Path,
        help="optional JSON containing memory, storage and io snapshots",
    )
    parser.add_argument(
        "--timing", type=float, nargs=3, metavar=("FIRST_EXTRA", "COLD", "REPLAY")
    )
    args = parser.parse_args()
    try:
        result = measure(args.mix, args.restart, args.rows)
        if args.resources:
            result["resources"] = resources(json.loads(args.resources.read_text()))
        if args.timing:
            result["minimum_isotopes"] = break_even(*args.timing)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (
        ValueError,
        OSError,
        struct.error,
        KeyError,
        TypeError,
        OverflowError,
    ) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

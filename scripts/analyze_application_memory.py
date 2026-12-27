"""Summarize one CI, isotope or biorthtransform detail log without running an application."""

from __future__ import annotations

import argparse
import json
import math
import re
from collections import defaultdict
from pathlib import Path
from typing import Any

PREFIX = re.compile(
    r"(?<!\w)(CI (?:storage|candidate|interval|restart|disk product)|"
    r"isotope (?:path|layout|groups|traversal|interval)|biorth (?:budget|group|block)|"
    r"memory stage=ci_(?:sparse|direct|packed|disk)) "
)
Row = dict[str, Any]


def fields(record: str) -> Row:
    row: Row = {}
    for token in record.split():
        key, sep, value = token.partition("=")
        if not sep or not value or key in row:
            raise ValueError("malformed or repeated field")
        if value in ("invalid", "unknown", "unlimited", "read_failed") and key.endswith(("_B", "_threshold")):
            row[key] = None
        elif value in ("T", "F"):
            row[key] = value == "T"
        elif key.endswith("_s"):
            number = float(value)
            if not math.isfinite(number) or number < 0:
                raise ValueError("invalid duration or clock rate")
            row[key] = number
        elif value.lstrip("-").isdigit():
            row[key] = int(value)
        elif re.fullmatch(r"[A-Za-z0-9_-]+", value):
            row[key] = value
        else:
            raise ValueError("invalid diagnostic label")
    return row


def report(path: Path) -> Row:
    # Keep repetitions (e.g. prerun) separate, matching the ordinal within
    # each rank and block. Never sum per-stage maxima into a wall time.
    visits: dict[tuple[int, int], int] = defaultdict(int)
    blocks: dict[tuple[int, int], dict[int, Row]] = defaultdict(dict)
    intervals: dict[tuple[str, int, str], dict[int, float]] = defaultdict(lambda: defaultdict(float))
    events: dict[str, list[Row]] = defaultdict(list)
    with path.open(encoding="utf-8", errors="replace") as stream:
        for line_no, line in enumerate(stream, 1):
            match = PREFIX.search(line)
            if match is None:
                continue
            tag = match[1]
            try:
                row = fields(line[match.end() :])
                block = row.get("block", 0)
                if tag.endswith(" interval"):
                    if row["ticks_per_s"] <= 0 or row["ticks"] < 0:
                        raise ValueError("bad clock")
                    intervals[tag.split()[0], block, row["phase"]][row["rank"]] += (
                        row["ticks"] / row["ticks_per_s"]
                    )
                elif tag == "CI restart" or tag.startswith(("biorth ", "isotope ")):
                    events[tag].append(row)
                else:
                    rank = row["rank"]
                    if tag == "CI storage":
                        visits[block, rank] += 1
                        blocks[block, visits[block, rank]][rank] = dict(
                            row, candidates={}, batches=0, vectors=0, logical_read_B=0, available_B=None
                        )
                        continue
                    visit = visits[block, rank]
                    if not visit and tag.startswith("memory stage="):
                        continue  # summary-only logging has no candidate table
                    if not visit and tag == "CI disk product" and block == 0:
                        events[tag].append(row)  # standalone operator probe
                        continue
                    item = blocks[block, visit][rank]
                    if tag == "CI candidate":
                        if row["mode"] in item["candidates"]:
                            raise ValueError("duplicate candidate")
                        item["candidates"][row["mode"]] = row
                    elif tag == "CI disk product":
                        if row["logical_read_B"] != item["restart_B"] or item["mode"] != "disk":
                            raise ValueError("disk batch differs from stored block")
                        item["batches"] += 1
                        item["vectors"] += row["vectors"]
                        item["logical_read_B"] += row["logical_read_B"]
                        for key in ("position_header_s", "read_check_s", "local_work_s", "reduction_s"):
                            item[key] = item.get(key, 0.0) + row[key]
                    else:
                        mode = tag.removeprefix("memory stage=ci_")
                        mode = "dense" if mode == "packed" else mode
                        if (
                            mode != item["mode"]
                            or row["private_peak_B"] != item["candidates"][mode]["peak_B"]
                        ):
                            raise ValueError("selected candidate and preflight disagree")
                        item["available_B"] = row["available_B"]
            except (KeyError, ValueError, TypeError) as exc:
                raise ValueError(f"{path.name}:{line_no}: {tag}: {exc}") from exc

    ci = []
    for (block, visit), ranks in sorted(blocks.items()):
        first = next(iter(ranks.values()))
        complete = set(ranks) == set(range(first["ranks"]))
        for item in ranks.values():
            if any(item[k] != first[k] for k in ("order", "mode", "ranks")):
                raise ValueError(f"block {block} visit {visit}: inconsistent CI ranks")
            selected = [name for name, c in item["candidates"].items() if c["selected"]]
            if selected != [item["mode"]] or set(item["candidates"]) != set(first["candidates"]):
                complete = False
            for candidate in item["candidates"].values():
                peak, available = candidate["peak_B"], item["available_B"]
                candidate["fits_recorded_share"] = (
                    None if peak is None or available is None else peak <= available
                )
        ci.append(
            {
                "block": block,
                "visit": visit,
                "mode": first["mode"],
                "complete": complete,
                "max_rank_peak_B": max(
                    (
                        c["peak_B"]
                        for item in ranks.values()
                        for c in item["candidates"].values()
                        if c["selected"] and c["peak_B"] is not None
                    ),
                    default=None,
                ),
                "disk_read_B": sum(item["logical_read_B"] for item in ranks.values()),
                "ranks": [ranks[r] for r in sorted(ranks)],
            }
        )
    timings = []
    for (app, block, phase), values in sorted(intervals.items()):
        slowest = max(sorted(values), key=values.__getitem__)
        timings.append(
            {
                "program": app,
                "block": block,
                "phase": phase,
                "rank_totals_s": dict(values),
                "slowest_rank": slowest,
                "slowest_s": values[slowest],
            }
        )
    if not (ci or timings or events):
        raise ValueError(f"{path.name}: no Plan 0024 application records")
    return {"ci": ci, "intervals": timings, "observations": dict(events)}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("log", type=Path)
    parser.add_argument("--json", type=Path, help="Create a new file instead of writing to stdout")
    args = parser.parse_args()
    try:
        payload = json.dumps(report(args.log), indent=2, allow_nan=False)
        if args.json:
            with args.json.open("x", encoding="utf-8") as stream:
                print(payload, file=stream)
        else:
            print(payload)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

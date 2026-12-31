"""Summarize a single MCDHF-only Cd AS6 comparison with job 177."""
from __future__ import annotations

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from check_windowed_as6 import REFERENCE

IO = ("sparse_B", "directory_B", "payload_B", "reads")
COUNTS = (
    "groups", "examined", "selected", "da_queries", "ya_queries", "xa_queries",
    "da_hits", "ya_hits", "xa_hits", "da_appends", "ya_appends", "xa_appends", "linear_comparisons",
    "da_linear_equivalent", "ya_linear_equivalent", "xa_linear_equivalent", *IO,
)
FINE = ("lookup_setup_s", "selection_s", "normalization_s", "da_search_s", "ya_search_s", "xa_search_s")
TIMES = ("index_build_s", "group_s", *FINE)
PHASES = ("potential_coefficients", "contraction_scan")


def read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if rows:
        with path.open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)


@dataclass
class Totals:
    counts: Counter[str] = field(default_factory=Counter)
    seconds: dict[str, float] = field(default_factory=lambda: defaultdict(float))

    def add(self, counts: Counter[str], times: dict[str, float]) -> None:
        self.counts.update(counts)
        for key, value in times.items():
            self.seconds[key] += value

    def trace(self, phase: str, seconds: float) -> None:
        self.seconds[phase + "_s"] += seconds
        self.counts[phase + "_calls"] += 1

    def measurements(self, divisor: int, *, include_scan: bool = True) -> dict[str, Any]:
        names = [*TIMES, "residual_timed_s", "potential_coefficients_s"]
        if include_scan:
            names.append("contraction_scan_s")
        return {
            **{name: self.counts[name] for name in ("requests", "timed", *COUNTS)},
            **{name: self.seconds[name] / divisor for name in names},
            "fraction_examined": self.counts["examined"] / max(1, self.counts["groups"]),
        }


def read_request(row: dict[str, str], profile: str, epoch: int, first: bool) -> tuple[Counter[str], dict[str, float]]:
    counts = Counter({name: int(row[name]) for name in COUNTS})
    counts["requests"] = 1
    counts["timed"] = int(row["timed"])
    if counts["timed"] != int(profile == "timing" or (profile == "first" and epoch == 1)):
        raise ValueError("Missing or unexpected timing detail")
    times = {name: float(row[name]) for name in TIMES}
    if any(v < 0 for v in counts.values()) or any(v < 0 or not math.isfinite(v) for v in times.values()):
        raise ValueError("Invalid count or time")
    if not counts["timed"] and any(times[k] for k in FINE):
        raise ValueError("Unexpected fine-grained timing")
    if counts["timed"]:
        times["residual_timed_s"] = times["group_s"] - sum(times[k] for k in FINE)
        if times["residual_timed_s"] < -1e-9:
            raise ValueError("Overlapping group timing components")
    if not first and times["index_build_s"] != 0:
        raise ValueError("Unexpected index rebuild")
    if counts["selected"] > counts["examined"] or counts["examined"] > counts["groups"]:
        raise ValueError("Invalid group coverage")
    if counts["examined"] != counts["selected" if int(row["bitmap_B"]) else "groups"]:
        raise ValueError("Unexpected scan or bitmap coverage")
    if any(counts[k] for k in IO):
        raise ValueError("Table replay unexpectedly read the angular file")
    equivalent = sum(counts[f"{key}_linear_equivalent"] for key in ("da", "ya", "xa"))
    if counts["linear_comparisons"] != (0 if int(row["lookup_B"]) else equivalent):
        raise ValueError("Incorrect coefficient lookup counter")
    if any(counts[f"{key}_hits"] > counts[f"{key}_queries"] for key in ("da", "ya", "xa")):
        raise ValueError("Invalid hit counters")
    updates = sum(counts[f"{key}_hits"] + counts[f"{key}_appends"] for key in ("da", "ya", "xa"))
    if not counts["selected"] <= updates <= 2 * counts["selected"]:
        raise ValueError("Unexpected number of coefficient updates")
    return counts, times


def summarize(work: Path) -> dict[str, Any]:
    ref = json.loads(REFERENCE.read_bytes())
    old = ref["saved_run"]
    ranks, epochs = ref["files"]["ranks"], ref["iterations"]
    order = old["request_order"]
    expected_order = [(e, i) for e in range(1, epochs + 1) for i in order]
    prefix = ref["files"]["state"] + ".spin-angular"
    run = json.loads((work / "scf.json").read_bytes())
    mode = run["potential_index"] if "potential_index" in run else run["settings"]["RELATOM_POTENTIAL_INDEX"]
    profile = run["settings"]["RELATOM_POTENTIAL_PROFILE"]
    issues: list[str] = []
    by_epoch: dict[int, Totals] = defaultdict(Totals)
    by_orbital: dict[int, Totals] = defaultdict(Totals)
    by_rank: dict[int, Totals] = defaultdict(Totals)
    by_task: dict[str, Totals] = defaultdict(Totals)
    totals = Totals()
    observed: Counter[str] = Counter()
    peak_lookup = peak_bitmap = 0
    for rank in range(ranks):
        folder = work / f"{rank:03d}"
        path = folder / f"{prefix}.potential.csv"
        trace = folder / f"{prefix}.io.csv"
        if not path.is_file() or not trace.is_file():
            issues.append(f"Missing potential profile or MCDHF I/O trace for rank {rank}")
            continue
        requests = read_csv(path)
        io: list[dict[str, str]] = []
        built: Counter[int] = Counter()
        for row in read_csv(trace):
            if row["phase"] in PHASES:
                io.append(row)
            elif row["phase"] == "channel" and row["source"] == "contraction":
                built[int(row["epoch"])] += int(row["groups_read"])
        actual_order = [(int(r["epoch"]), int(r["orbital"])) for r in requests]
        phases = [(int(r["epoch"]), int(r["orbital"])) for r in io if r["phase"] == "potential_coefficients"]
        scans = [int(r["epoch"]) for r in io if r["phase"] == "contraction_scan"]
        if actual_order != expected_order or phases != expected_order or scans != list(range(1, epochs + 1)):
            issues.append(f"Rank {rank} table usage, build sequence or orbital order differs from job 177")
        stored: dict[int, int] = {}
        ordinal: Counter[int] = Counter()
        for row in requests:
            epoch, orbital = int(row["epoch"]), int(row["orbital"])
            if int(row["rank"]) != rank or row["requested"] != mode or not 1 <= epoch <= epochs:
                raise ValueError(f"Inconsistent profile metadata in {path}")
            lookup, bitmap = int(row["lookup_B"]), int(row["bitmap_B"])
            peak_lookup, peak_bitmap = max(peak_lookup, lookup), max(peak_bitmap, bitmap)
            actual = "both" if lookup and bitmap else "lookup" if lookup else "bitmap" if bitmap else "scan"
            observed[actual] += 1
            try:
                counts, times = read_request(row, profile, epoch, ordinal[epoch] == 0)
            except ValueError as exc:
                raise ValueError(f"{path} epoch {epoch} orbital {orbital}   {exc}") from exc
            if counts["groups"] != stored.setdefault(epoch, counts["groups"]):
                raise ValueError(f"Stored group count changed within epoch {epoch} in {path}")
            if counts["groups"] != built[epoch]:
                raise ValueError(f"Replay group count differs from the contraction trace in {path}")
            n = old["orbital_count"]
            if lookup and lookup != 4 * (n + n**2 + n**3):
                raise ValueError(f"Incorrect lookup allocation in {path}")
            if bitmap and bitmap != 8 * ((counts["groups"] + 63) // 64) * len(set(order)):
                raise ValueError(f"Incorrect bitmap allocation in {path}")
            task = "constraints" if ordinal[epoch] < old["constraints_per_epoch"] else "orbitals"
            ordinal[epoch] += 1
            for data in (totals, by_epoch[epoch], by_rank[rank], by_orbital[orbital], by_task[task]):
                data.add(counts, times)
        ordinal.clear()
        for row in io:
            phase, epoch = row["phase"], int(row["epoch"])
            elapsed = float(row["wall_seconds"])
            if (int(row["rank"]) != rank or not 1 <= epoch <= epochs
                    or not math.isfinite(elapsed) or elapsed < 0):
                raise ValueError(f"Invalid rank, epoch or time in {trace}")
            for data in (totals, by_epoch[epoch], by_rank[rank]):
                data.trace(phase, elapsed)
            if phase == "potential_coefficients":
                task = "constraints" if ordinal[epoch] < old["constraints_per_epoch"] else "orbitals"
                ordinal[epoch] += 1
                by_orbital[int(row["orbital"])].trace(phase, elapsed)
                by_task[task].trace(phase, elapsed)
    missing = {name: count for name, count in observed.items() if name != mode}
    if missing:
        issues.append(f"Requested {mode} was not active for all requests. Fallback counts {missing}")
    epoch_rows: list[dict[str, Any]] = []
    for e in range(1, epochs + 1):
        counts = by_epoch[e].counts
        if (counts["groups"] != old["stored_groups_per_epoch"] * len(order)
                or counts["potential_coefficients_calls"] != ranks * len(order)
                or counts["contraction_scan_calls"] != ranks):
            issues.append(f"Epoch {e} has incomplete group, potential or table-build counts")
        epoch_rows.append({"epoch": e, **by_epoch[e].measurements(ranks)})
    write_csv(work / "potential_epochs.csv", epoch_rows)
    write_csv(work / "potential_ranks.csv", [
        {"rank": i, **by_rank[i].measurements(epochs)} for i in range(ranks)])
    orbitals: list[dict[str, Any]] = []
    for key, baseline in old["orbital_baseline"].items():
        data = by_orbital[int(key)].measurements(ranks * epochs, include_scan=False)
        orbitals.append({"orbital": int(key), "name": baseline["name"], **data,
                         "old_group_s": baseline["group_s"], "group_delta_s": data["group_s"] - baseline["group_s"],
                         "old_potential_s": baseline["potential_s"],
                         "potential_delta_s": data["potential_coefficients_s"] - baseline["potential_s"]})
    write_csv(work / "potential_orbitals.csv", orbitals)
    elapsed = float(run["seconds"])
    per_epoch = totals.seconds["group_s"] / (ranks * epochs)
    build_cost = totals.seconds["index_build_s"] / (ranks * epochs)
    expected = ranks * epochs * len(order)
    if totals.counts["requests"] != expected:
        issues.append(f"Expected {expected} table requests, found {totals.counts['requests']}")
    later = sum(by_epoch[e].seconds["group_s"] for e in range(2, epochs + 1)) / (ranks * (epochs - 1))
    means = totals.measurements(ranks * epochs)
    summary = {
        "mode": mode, "profile": profile, "issues": issues, "observed_modes": dict(observed),
        "same_layout": run["same_layout"], "fallback": missing,
        "peak_lookup_B_per_rank": peak_lookup, "peak_bitmap_B_per_rank": peak_bitmap,
        "counts_scope": "Counts sum all contributing requests. Times in totals are summed over epochs, averaged over ranks.",
        "totals": totals.measurements(ranks),
        "tasks_per_epoch": {task: data.measurements(ranks * epochs, include_scan=False)
                            for task, data in by_task.items()},
        "group_s_per_epoch": per_epoch, "group_s_per_epoch_after_first": later,
        "index_build_s_per_epoch": build_cost,
        "group_plus_index_s_per_epoch": per_epoch + build_cost,
        "baseline_group_s_per_epoch": old["group_seconds_per_epoch"],
        "group_plus_index_delta_s_per_epoch": per_epoch + build_cost - old["group_seconds_per_epoch"],
        "contraction_scan_including_index_s_per_epoch": means["contraction_scan_s"],
        "potential_s_per_epoch": means["potential_coefficients_s"],
        "baseline_potential_s_per_epoch": old["potential_seconds_per_epoch"],
        "scf_s": elapsed, "baseline_scf_s": old["scf_seconds"],
        "scf_delta_s": elapsed - old["scf_seconds"],
        "fraction_examined": means["fraction_examined"],
    }
    (work / "potential.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(f"Group loop {per_epoch:.4f} s/epoch + index build {build_cost:.4f} s/epoch. "
          f"Job 177 group loop {old['group_seconds_per_epoch']:.4f} s/epoch.", flush=True)
    print(f"Examined {means['fraction_examined']:.2%} of table groups, observed modes {dict(observed)}", flush=True)
    return summary


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    result = summarize(args.run)
    if result["issues"]:
        parser.exit(1, "\n".join(result["issues"]) + "\n")

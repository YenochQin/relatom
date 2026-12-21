"""Join verified MPI screens and saved-state probes, then score causal safeguards offline."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from compare_scf_history import BUDGETS, R5, History, causal, intervals, load, score
from compare_scf_replay import Record, save
from compare_scf_stopping import flag, number, rows, unique
from scf_snapshot_data import check, read_context, sha
from scf_stop_screen import block


def evaluate(
    history: History, peaks: list[float], tolerance: float, available: set[int]
) -> tuple[list[Record], list[Record], list[Record]]:
    """Select the first consecutive pair before reading future drift or probe coverage."""
    check(
        len(peaks) == len(history.observations)
        and all(math.isfinite(v) and v >= 0 for v in peaks),
        "bad peaks",
    )
    risk, _ = causal(history)
    risk["both"] = np.maximum(risk["W20"], risk["all5"])
    decisions = []
    trace = []
    for budget in BUDGETS:
        for rule in ("joint2", "full", "R5", "W20", "all5", "both"):
            streak = 0
            first = None
            for x, peak in zip(history.observations, peaks, strict=True):
                if rule == "joint2":
                    reason = "" if x.energy and x.orbital else "energy_or_orbital"
                elif not x.energy or peak > tolerance:
                    reason = "energy_or_peak"
                elif rule == "full":
                    reason = ""
                else:
                    reason = block(x, R5, budget)
                    if not reason and risk[rule][x.k] > budget:
                        reason = (
                            "history"
                            if np.isfinite(risk[rule][x.k])
                            else "insufficient_history"
                        )
                streak = 0 if reason else streak + 1
                trace.append(
                    {
                        "state": history.state,
                        "k": x.k,
                        "budget": budget,
                        "rule": rule,
                        "peak": peak,
                        "reason": reason,
                        "streak": streak,
                        "risk_cm": risk[rule][x.k] if rule in risk else None,
                    }
                )
                if streak == 2:
                    first = x.k
                    break
            for horizon in (20, None):
                result = score(history, first, budget, horizon) if first else {}
                decisions.append(
                    {
                        "state": history.state,
                        "rule": rule,
                        "budget": budget,
                        "first": first,
                        "window": horizon or "all",
                        "status": result.get("status", "no_pair"),
                        "observed": result.get("observed", 0),
                        "root_cm": result.get("root"),
                        "gap_cm": result.get("gap"),
                        "excess_at": first + result["first_excess"]
                        if result.get("first_excess")
                        else None,
                        "missing": ",".join(
                            str(k) for k in (first - 1, first) if k not in available
                        )
                        if first
                        else None,
                    }
                )
    edges = []
    for name in ("R5", "W20", "all5", "both"):
        masked = risk[name].copy()
        masked[1:] = np.where(np.asarray(peaks) <= tolerance, masked[1:], np.inf)
        edges.extend(intervals(history, name, masked))
    return decisions, trace, edges


def join(
    history: History, folder: Path, screen: Path, replay: Path
) -> tuple[list[float], float, list[Record], set[int]]:
    """Bind probes to the actual capture and compare k with the production trial at k+1."""
    state = history.state
    snaps = folder / "snapshots"
    layout = read_context(snaps / "sweep-0", 0).layout
    check(layout.parallel and len(layout.shards) > 1, "MPI required")
    n = len(history.observations)
    updates = {}
    for r in rows(screen / "updates.csv"):
        unique(updates, (int(r["k"]), int(r["index"])), r)
    check(
        set(updates) == {(k, i) for k in range(1, n + 1) for i in layout.order},
        "update coverage",
    )
    peaks = []
    available = set()
    detail = []
    probes = {}
    for r in rows(replay / "orbital_eta.csv"):
        if r["state"] == state:
            unique(probes, (int(r["iteration"]), int(r["index"])), r)
    commands = {}
    for line in (replay / "commands.jsonl").read_text().splitlines():
        cmd = json.loads(line)
        if cmd["state"] == state and cmd["order"] == "forward":
            unique(commands, cmd["iteration"], cmd)
    check(
        set(probes) == {(k, i) for k in commands for i in layout.order}
        and set(commands) <= set(range(1, n + 1)),
        "probe coverage",
    )
    sweeps = rows(screen / "sweeps.csv")
    check(len(sweeps) == n, "length")
    for x, s in zip(history.observations, sweeps, strict=True):
        k = x.k
        stem = snaps / f"sweep-{k}"
        snap = read_context(stem, k, layout)
        check(
            [f"{b}.{j}" for b, j in layout.roots] == history.labels
            and np.array_equal(list(snap.energies.values()), history.energy[k]),
            "wrong saved roots",
        )
        check(
            int(s["k"]) == k
            and flag(s["energy"]) == x.energy
            and flag(s["orbital"]) == x.orbital,
            "wrong decision",
        )
        group = [updates[k, i] for i in layout.order]
        check(
            all(float(r["threshold"]) == layout.tolerance for r in group)
            and max(float(r["accepted_l2"]) for r in group) == x.accepted,
            "wrong accepted step",
        )
        peaks.append(number(s["full"]))
        check(peaks[-1] == max(number(r["full"]) for r in group), "full peak")
        if k not in commands:
            continue
        cmd = commands[k]
        check(
            cmd["context"] == snap.digest
            and cmd["code"] == 0
            and sha(replay / state / f"{k:03d}-forward.log.gz") == cmd["sha256"],
            "replay provenance",
        )
        available.add(k)
        for i in layout.order:
            p = probes[k, i]
            u = updates[k, i]
            v = updates.get((k + 1, i))
            check(
                number(p["S"]) == number(u["raw"])
                and number(p["occupation"]) == snap.occupations[i],
                "probe state",
            )
            if v:
                check(
                    number(p["next_A"]) == number(v["accepted_l2"]), "wrong successor"
                )
            detail.append(
                dict(
                    state=state,
                    k=k,
                    index=i,
                    orbital=u["orbital"],
                    raw=u["raw"],
                    peak=u["full"],
                    next_peak=v["full"] if v else None,
                    next_A=v["accepted_l2"] if v else None,
                    **{
                        key: p[key]
                        for key in (
                            "eta_full",
                            "eta_interior",
                            "eta_tail",
                            "eta_cut",
                            "normalized_l2",
                            "removed_l2",
                            "frozen_l2",
                            "stored_discrete",
                            "estimated_discrete",
                            "stored_derivative",
                            "estimated_derivative",
                            "next_projected",
                            "next_weight",
                        )
                    },
                )
            )
    return peaks, layout.tolerance, detail, available


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("production", "joined", "replay", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument(
        "--case", action="append", nargs=2, required=True, metavar=("STATE", "SCREEN")
    )
    args = parser.parse_args()
    histories = {h.state: h for h in load(args.joined)}
    check(
        (args.replay / "COMPLETE").is_file() and not (args.replay / "REVIEW").exists(),
        "unverified replay",
    )
    decisions = []
    detail = []
    trace = []
    edges = []
    for name, path in args.case:
        check(name in histories, "unknown or duplicate state")
        h = histories.pop(name)
        peaks, tol, anchors, coverage = join(
            h, args.production / name, Path(path), args.replay
        )
        d, t, e = evaluate(h, peaks, tol, coverage)
        decisions.extend(d)
        trace.extend(t)
        detail.extend(anchors)
        edges.extend(e)
    args.out.mkdir(parents=True)
    for name, records in [
        ("decisions", decisions),
        ("trace", trace),
        ("same_state", detail),
        ("edges", edges),
    ]:
        save(args.out / (name + ".csv"), records)


if __name__ == "__main__":
    main()

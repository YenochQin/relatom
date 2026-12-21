"""Offline, past-only MPI LBL drift forecasts. Future values enter only the scoring pass."""

from __future__ import annotations

import argparse
import math
from collections import defaultdict
from pathlib import Path

import numpy as np
from compare_scf_history import BUDGETS, R5, C, History, causal, intervals, load, score
from compare_scf_replay import read_radial_stream, save
from compare_scf_stopping import flag, number, rows, unique
from scf_orbital_metrics import weighted_columns
from scf_snapshot_data import check, read_context
from scf_stop_screen import block

SPANS = (3, 5, 10)
MODELS = ("trial", "probe", "step", "straight")
BASELINES = ("joint2", "full", "R5", "W20", "all5")


def forecast(
    path: np.ndarray,
    energy: np.ndarray,
    response: np.ndarray,
    damping: np.ndarray,
    mode: str,
) -> dict:
    """path ends at k, with 2L steps. response and damping are known at k."""
    check(
        mode in MODELS and len(path) >= 3 and len(path) % 2 == 1, "forecast alignment"
    )
    span = len(path) // 2
    check(
        mode == "step" or (np.all(np.isfinite(response)) and np.all(response >= 0)),
        "response",
    )
    check(
        np.all(np.isfinite(energy))
        and np.all(np.isfinite(path))
        and np.all((damping >= 0) & (damping < 1)),
        "invalid history",
    )
    steps = np.linalg.norm(np.diff(path, axis=0), axis=1)
    earlier, recent = steps[:span].sum(0), steps[span:].sum(0)
    distance = np.linalg.norm(path[-1] - path[span], axis=0)
    p = np.divide(distance, recent, out=np.zeros_like(distance), where=recent > 0).clip(
        0, 1
    )
    r = np.divide(
        recent, earlier, out=np.full_like(recent, np.nan), where=earlier > 0
    ) ** (1 / span)
    ok = (recent > 0) & (r < 1)
    if mode == "step":
        b = steps[-1] * r
    else:
        b = response * (1 - damping)
        if mode != "probe":
            b = b * r
    factor = np.ones_like(p) if mode == "straight" else p
    remaining = b * (
        1 + np.divide(factor * r, 1 - r, out=np.full_like(r, np.nan), where=ok)
    )
    complete = bool(ok.all())
    result = {
        "rate": r,
        "persistence": p,
        "step": b,
        "remaining": remaining,
        "length": recent,
        "scale": None,
        "valid": complete,
        "radial": None,
        "root": None,
        "gap": None,
    }
    if complete:
        scale = remaining.max() / recent.max()
        de = energy * scale * C
        result.update(
            scale=scale, radial=remaining.max(), root=np.abs(de).max(), gap=np.ptp(de)
        )
    return result


def inputs(h: History, prod: Path, screen: Path, events: dict, anchors: dict) -> tuple:
    path = []
    trials = []
    damp = []
    probes = []
    peaks = []
    layout = read_context(prod / "snapshots/sweep-0", 0).layout
    check(layout.parallel and len(layout.shards) > 1, "MPI only")
    order = layout.order
    check(
        len({layout.orbitals[i - 1][1] for i in order}) == len(order),
        "multiple varied orbitals per kappa",
    )
    entries = {}
    for row in rows(screen / "updates.csv"):
        unique(entries, (int(row["k"]), int(row["index"])), row)
    check(len(entries) == len(h.observations) * len(order), "screen coverage")
    for k, energies in enumerate(h.energy):
        stem = prod / "snapshots" / f"sweep-{k}"
        snap = read_context(stem, k, layout)
        check(
            h.labels == [f"{b}.{j}" for b, j in layout.roots]
            and np.array_equal(list(snap.energies.values()), energies),
            "input energies",
        )
        wf = read_radial_stream(stem.with_suffix(".wfn"))
        check(tuple(wf) == layout.orbitals, "orbital order")
        z = np.zeros((len(order), 2, len(layout.grid)))
        for j, i in enumerate(order):
            v = wf[layout.orbitals[i - 1]]
            check(v.r == layout.grid[: len(v.r)], "grid mismatch")
            z[j, :, : len(v.p)] = [v.p, v.q]
        x = weighted_columns(z, np.asarray(layout.grid))
        if k:
            signs = np.sign((path[-1] * x).sum(0))
            check(signs.all(), "indeterminate phase")
            x *= signs
        path.append(x)
        if not k:
            continue
        trial = []
        alpha = []
        eta = []
        full = []
        for i in order:
            row = entries[k, i]
            u = events[h.state, k, i]
            check(
                not flag(u["extra"])
                and flag(row["applied"]) == flag(u["applied"])
                and float(row["threshold"]) == layout.tolerance,
                "update controls",
            )
            check(
                float(u["projected"]) >= 0
                and math.isclose(
                    number(row["projected_l2"]),
                    float(u["projected"]),
                    abs_tol=5e-14,
                    rel_tol=1e-10,
                ),
                "trial mismatch",
            )
            check(
                math.isclose(
                    np.linalg.norm(x[:, len(trial)] - path[-2][:, len(trial)]),
                    number(row["accepted_l2"]),
                    rel_tol=1e-9,
                    abs_tol=1e-14,
                ),
                "accepted step",
            )
            trial.append(number(row["projected_l2"]))
            alpha.append(number(u["weight"]) if flag(u["applied"]) else 0.0)
            check(alpha[-1] < 1, "damping")
            full.append(number(row["full"]))
            anchor = anchors.get((h.state, k, i))
            if anchor:
                check(
                    number(anchor["peak"]) == full[-1]
                    and number(anchor["raw"]) == number(row["raw"]),
                    "probe binding",
                )
                eta.append(number(anchor["eta_full"]))
        check(len(eta) in (0, len(order)), "incomplete probe")
        trials.append(np.array(trial))
        damp.append(np.array(alpha))
        peaks.append(max(full))
        probes.append(np.array(eta) if eta else None)
    return (
        np.asarray(path),
        trials,
        damp,
        probes,
        peaks,
        layout.tolerance,
        [entries[1, i]["orbital"] for i in order],
    )


def predict(
    h: History, path: np.ndarray, trials: list, damp: list, probes: list, labels: list
) -> tuple[dict, list]:
    models = {}
    detail = []
    valid = 0
    for x in h.observations:
        k = x.k
        valid = valid + 1 if x.valid else 0
        for span in SPANS:
            if valid < 2 * span:
                continue
            for mode in MODELS:
                response = (probes if mode == "probe" else trials)[k - 1]
                if response is None:
                    continue
                pred = forecast(
                    path[k - 2 * span : k + 1],
                    h.energy[k] - h.energy[k - span],
                    response,
                    damp[k - 1],
                    mode,
                )
                models[k, span, mode] = pred
                if span == 5 and mode in ("trial", "probe"):
                    for i, label in enumerate(labels):
                        detail.append(
                            {
                                "state": h.state,
                                "k": k,
                                "mode": mode,
                                "orbital": label,
                                "column": i,
                                "actual_step": None,
                                "actual_remaining": None,
                                "response": response[i],
                                "alpha": damp[k - 1][i],
                                "rate": pred["rate"][i],
                                "persistence": pred["persistence"][i],
                                "step": pred["step"][i],
                                "remaining": pred["remaining"][i],
                            }
                        )
    return models, detail


def boundaries(h: History, models: dict, peaks: list, tol: float) -> list:
    """Continuous budget check of dense forecasts. No interpolation across sparse probes."""
    out = []
    for rule in ("trial", "step", "straight"):
        risk = np.full(len(h.energy), np.inf)
        for x, peak in zip(h.observations, peaks, strict=True):
            v = models.get((x.k, 5, rule))
            if v and v["valid"] and peak <= tol:
                risk[x.k] = max(v["root"], v["gap"])
        out.extend(intervals(h, rule, risk))
    return out


def gates(h: History, models: dict, peaks: list, tol: float) -> list:
    risks, _ = causal(h)
    out = []
    for span, rule in [(5, v) for v in BASELINES] + [
        (n, v) for n in SPANS for v in MODELS
    ]:
        for budget in BUDGETS:
            prev = "fail"
            for x in h.observations:
                k = x.k
                why = ""
                if rule == "joint2":
                    why = "" if x.energy and x.orbital else "joint"
                elif not x.energy or peaks[k - 1] > tol:
                    why = "energy_or_peak"
                elif rule != "full":
                    why = block(x, R5, budget)
                    if not why and rule in risks:
                        if risks[rule][k] > budget:
                            why = "history"
                    elif not why:
                        pred = models.get((k, span, rule))
                        if pred is None:
                            why = (
                                "missing"
                                if rule == "probe" and (k, span, "trial") in models
                                else "history"
                            )
                        elif not pred["valid"]:
                            why = "nondecay"
                        elif max(pred["root"], pred["gap"]) > budget:
                            why = "drift"
                now = "pass" if not why else ("unknown" if why == "missing" else "fail")
                pair = (
                    "fail"
                    if "fail" in (prev, now)
                    else ("pass" if prev == now == "pass" else "unknown")
                )
                out.append(
                    {
                        "state": h.state,
                        "span": span,
                        "rule": rule,
                        "budget": budget,
                        "k": k,
                        "reason": why,
                        "pair": pair,
                    }
                )
                prev = now
    return out


def assess(h: History, path: np.ndarray, models: dict, trace: list, tab: dict) -> None:
    """Retrospective scores; never used to construct a forecast or a gate."""
    n = len(h.observations)
    actual = {}
    for k in range(1, n):
        future = path[k + 1 :]
        signs = np.sign(np.einsum("tij,ij->tj", future, path[k]))
        check(signs.all(), "undefined future alignment")
        diff = future * signs[:, None, :] - path[k]
        d = np.sqrt(np.einsum("tij,tij->tj", diff, diff))
        actual[k] = d
    for (k, span, mode), p in models.items():
        if span == 5 and mode in ("trial", "probe") and p["valid"]:
            de = (h.energy[k] - h.energy[k - span]) * C * p["scale"]
            for i, label in enumerate(h.labels):
                tab["root_forecasts"].append(
                    {
                        "state": h.state,
                        "k": k,
                        "mode": mode,
                        "label": label,
                        "signed_cm": de[i],
                    }
                )
        for horizon in (20, None):
            result = score(h, k, 1.0, horizon)
            observed = result["observed"]
            tab["forecasts"].append(
                {
                    "state": h.state,
                    "k": k,
                    "span": span,
                    "mode": mode,
                    "valid": p["valid"],
                    "window": horizon or "all",
                    "observed": observed,
                    "future_valid": observed > 0 and result["status"] != "invalid",
                    "radial": p["radial"],
                    "root_cm": p["root"],
                    "gap_cm": p["gap"],
                    "actual_radial": actual[k][:observed].max() if observed else None,
                    "actual_root_cm": result.get("root"),
                    "actual_gap_cm": result.get("gap"),
                }
            )
    for row in tab["orbitals"]:
        if row["state"] == h.state and row["k"] < n:
            k = row["k"]
            i = row["column"]
            row["actual_step"] = actual[k][0, i]
            row["actual_remaining"] = actual[k][:, i].max()
    grouped = defaultdict(list)
    for row in trace:
        grouped[row["span"], row["rule"], row["budget"]].append(row)
    for (span, rule, budget), group in grouped.items():
        first = next((x["k"] for x in group if x["pair"] == "pass"), None)
        unknown = next(
            (
                x["k"]
                for x in group
                if x["pair"] == "unknown" and (not first or x["k"] < first)
            ),
            None,
        )
        for horizon in (20, None):
            r = score(h, first, budget, horizon) if first else {}
            tab["decisions"].append(
                {
                    "state": h.state,
                    "span": span,
                    "rule": rule,
                    "budget": budget,
                    "window": horizon or "all",
                    "first_observed": first,
                    "earlier_missing": unknown,
                    "first": first if not unknown else None,
                    "status": r.get("status", "missing" if unknown else "no_pair"),
                    "observed": r.get("observed", 0),
                    "root_cm": r.get("root"),
                    "gap_cm": r.get("gap"),
                    "actual_radial": actual[first][: r["observed"]].max()
                    if r.get("observed")
                    else None,
                }
            )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("production", "joined", "merged", "out"):
        parser.add_argument(key, type=Path)
    parser.add_argument(
        "--case", action="append", nargs=2, required=True, metavar=("STATE", "SCREEN")
    )
    args = parser.parse_args()
    histories = {h.state: h for h in load(args.joined)}
    events = {}
    anchors = {}
    tab = defaultdict(list)
    for data, folder in [(events, args.joined / "updates.csv"), (anchors, args.merged)]:
        for row in rows(folder):
            unique(data, (row["state"], int(row["k"]), int(row["index"])), row)
    for name, folder in args.case:
        h = histories.pop(name)
        path, trials, damping, probes, peaks, tol, labels = inputs(
            h, args.production / name, Path(folder), events, anchors
        )
        models, detail = predict(h, path, trials, damping, probes, labels)
        trace = gates(h, models, peaks, tol)
        tab["trace"].extend(trace)
        tab["orbitals"].extend(detail)
        tab["edges"].extend(boundaries(h, models, peaks, tol))
        assess(h, path, models, trace, tab)
    args.out.mkdir(parents=True)
    for name, records in tab.items():
        save(args.out / (name + ".csv"), records)


if __name__ == "__main__":
    main()

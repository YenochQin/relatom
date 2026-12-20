"""Offline history and remaining-drift diagnostics on compare_scf_replay tables."""

from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import combinations
from pathlib import Path
from typing import Any

import numpy as np
from compare_scf_stopping import CM_PER_EH as C
from compare_scf_stopping import flag, number, rows, unique
from scf_snapshot_data import check
from scf_stop_screen import A_REF, Observation, Screen, block, budget_edges

BUDGETS = (1e-3, 1e-4, 1e-5, 1e-6)
WINDOWS = (2, 5, 10, 20)
SEGMENTS = (3, 5, 10)
HORIZONS = (10, 20, 50, None)
R5 = Screen("A_gap_root", A_REF, gap_factor=1, root_step=True)
Record = dict[str, Any]


@dataclass
class History:
    state: str
    labels: list[str]
    # Row zero is the initial energy. Each subsequent row is a completed sweep.
    energy: np.ndarray
    observations: list[Observation]


def load(folder: Path) -> list[History]:
    check(
        (folder / "COMPLETE").is_file() and not (folder / "REVIEW").exists(),
        "incomplete input",
    )
    roots: dict[tuple[str, int], dict[tuple[int, int], tuple[float, float, bool]]] = (
        defaultdict(dict)
    )
    for r in rows(folder / "roots.csv"):
        key = (int(r["block"]), int(r["root"]))
        unique(
            roots[r["state"], int(r["k"])],
            key,
            (
                number(r["energy"], signed=True),
                number(r["delta"], signed=True),
                flag(r["matched"]),
            ),
        )
    data: dict[str, dict[int, Observation]] = defaultdict(dict)
    for r in rows(folder / "observations.csv"):
        k = int(r["k"])
        obs = Observation(
            k,
            flag(r["energy"]),
            flag(r["orbital"]),
            flag(r["valid"]),
            flag(r["mixed"]),
            number(r["residual"]),
            number(r["accepted"]),
            number(r["gap_cm"]),
            number(r["root_eh"]),
            None,
            None,
        )
        check(
            not obs.valid
            or (flag(r["identity"]) and flag(r["node_ok"]) and not flag(r["failed"])),
            "invalid sweep",
        )
        unique(data[r["state"]], k, obs)
    result = []
    for g, by_k in sorted(data.items()):
        n = len(by_k)
        check(set(by_k) == set(range(1, n + 1)), f"{g}: discontinuous history")
        keys = sorted(roots[g, 1])
        check(len(keys) >= 2, f"{g}: need at least two roots")
        energy = np.empty((n + 1, len(keys)))
        for k in range(1, n + 1):
            record = roots.pop((g, k), {})
            check(sorted(record) == keys, f"{g}/{k}: inconsistent roots")
            obs = by_k[k]
            energy[k] = [record[t][0] for t in keys]
            delta = np.array([record[t][1] for t in keys])
            if k == 1:
                energy[0] = energy[1] - delta
            check(
                np.array_equal(energy[k] - energy[k - 1], delta)
                and np.ptp(delta) * C == obs.gap_cm
                and np.max(np.abs(delta)) == obs.root_eh,
                f"{g}/{k}: inconsistent energies",
            )
            check(
                not obs.valid or all(record[t][2] for t in keys),
                f"{g}/{k}: root identity",
            )
        result.append(
            History(
                g,
                [f"{b}.{j}" for b, j in keys],
                energy,
                [by_k[i] for i in range(1, n + 1)],
            )
        )
    check(bool(result) and not roots, "unpaired observations and roots")
    return result


def coordinates(delta: np.ndarray) -> np.ndarray:
    """Signed root changes, then signed gaps, differenced before conversion."""
    a, b = np.triu_indices(delta.shape[-1], 1)
    return np.concatenate((delta, delta[..., a] - delta[..., b]), axis=-1) * C


def names(labels: list[str]) -> list[str]:
    return labels + [f"{a}/{b}" for a, b in combinations(labels, 2)]


def extrapolate(
    old: np.ndarray, recent: np.ndarray, length: int
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Same-sign contraction of two disjoint, equally long segments."""
    use = (
        (np.sign(old) == np.sign(recent))
        & (np.abs(recent) > 0)
        & (np.abs(recent) < np.abs(old))
    )
    ratio = np.divide(
        recent, old, out=np.full_like(recent, np.nan, dtype=float), where=use
    )
    tail = np.abs(recent) * ratio / (1 - ratio)
    return ratio, tail, tail * (1 - ratio ** (20 / length))


def leaders(v: np.ndarray, n: int) -> tuple[int, int]:
    return int(np.argmax(abs(v[:n]))), n + int(np.argmax(abs(v[n:])))


def median_tail(x: np.ndarray) -> float | None:
    if len(x) != 6 or not np.all(x * x[-1] > 0) or not np.all(np.diff(abs(x)) < 0):
        return None
    rate = float(np.median(x[1:] / x[:-1]))
    return float(abs(x[-1]) * rate / (1 - rate))


def causal(history: History) -> tuple[dict[str, np.ndarray], list[Record]]:
    """Reset lookbacks at invalid sweeps. No future rows enter the estimates."""
    e = history.energy
    n = e.shape[1]
    labels = names(history.labels)
    windows = sorted(set(WINDOWS + SEGMENTS))
    risk = {
        key: np.full(len(e), np.inf)
        for key in [
            "R5",
            "median6",
            *(f"W{w}" for w in windows),
            *(f"{m}{span}" for span in SEGMENTS for m in ("lead", "all", "hold")),
        ]
    }
    records = []
    run = 0
    max_history = max(max(windows), 2 * max(SEGMENTS), 6)
    for x in history.observations:
        k = x.k
        run = run + 1 if x.valid else 0
        if not run:
            continue
        length = min(run, max_history)
        recent = coordinates(np.diff(e[k - length : k + 1], axis=0))
        past = coordinates(e[k] - e[k - length : k][::-1])
        base = max(x.gap_cm, x.root_eh * C)
        risk["R5"][k] = base
        for w in windows:
            if length >= w:
                risk[f"W{w}"][k] = max(base, np.max(abs(past[:w])))
        # The original six-step control selects the pair by the last step.
        largest = leaders(recent[-1], n)
        estimates = [median_tail(recent[-6:, i]) for i in largest]
        risk["median6"][k] = max(base, *(z or 0 for z in estimates))
        for span in SEGMENTS:
            if length < 2 * span:
                continue
            old = coordinates(e[k - span] - e[k - 2 * span])
            last = past[span - 1]
            q, tail, tail20 = extrapolate(old, last, span)
            # Select by net motion, then use the same signed labels for both segments.
            lead = leaders(last, n)
            known = np.isfinite(tail)
            window = risk[f"W{span}"][k]
            # Missing fits retain the window gate. Only hold requires both lead fits.
            risk[f"all{span}"][k] = max(window, np.max(tail[known], initial=0))
            risk[f"lead{span}"][k] = max(
                window, *(tail[i] if known[i] else 0 for i in lead)
            )
            if known[list(lead)].all():
                risk[f"hold{span}"][k] = risk[f"lead{span}"][k]
            for kind, part, i, j in (
                ("root", slice(0, n), lead[0], largest[0]),
                ("gap", slice(n, None), lead[1], largest[1]),
            ):
                series = recent[-2 * span :, i]
                best = int(np.argmax(np.where(known[part], tail[part], -1))) + (
                    0 if kind == "root" else n
                )
                records.append(
                    {
                        "state": history.state,
                        "k": k,
                        "L": span,
                        "kind": kind,
                        "label": labels[i],
                        "index": i,
                        "step_label": labels[j],
                        "step": recent[-1, i],
                        "old": old[i],
                        "recent": last[i],
                        "opposite": int(np.sum(series * last[i] < 0)),
                        "zeros": int(np.sum(series == 0)),
                        "ratio": q[i] if known[i] else None,
                        "rate": q[i] ** (1 / span) if known[i] else None,
                        "predicted": tail[i] if known[i] else None,
                        "predicted20": tail20[i] if known[i] else None,
                        "valid_count": int(known[part].sum()),
                        "count": len(tail[part]),
                        "worst_label": labels[best] if known[best] else None,
                        "worst_prediction": tail[best] if known[best] else None,
                        "window": window,
                        "median6": median_tail(recent[-6:, i]),
                    }
                )
    return risk, records


def confirm(obs: list[Observation], risk: np.ndarray, budget: float) -> int | None:
    previous = 0
    for x in obs:
        if not block(x, R5, budget) and risk[x.k] <= budget:
            if previous == x.k - 1 and previous:
                return x.k
            previous = x.k
        else:
            previous = 0
    return None


def score(history: History, k: int, budget: float, h: int | None) -> Record:
    count = len(history.observations) - k
    length = count if h is None else min(h, count)
    if not length:
        return {"status": "short", "observed": 0}
    change = history.energy[k + 1 : k + length + 1] - history.energy[k]
    root = np.max(abs(change), axis=1) * C
    gap = np.ptp(change, axis=1) * C
    ratios = np.maximum(root, gap) / budget
    excess = np.flatnonzero(ratios > 1)
    status = "within"
    if not all(x.valid for x in history.observations[k : k + length]):
        status = "invalid"
    elif len(excess):
        status = "exceeded"
    elif h is not None and length < h:
        status = "short"
    return {
        "status": status,
        "observed": length,
        "root": max(root),
        "gap": max(gap),
        "ratio": max(ratios),
        "first_excess": int(excess[0]) + 1 if len(excess) else None,
    }


def intervals(history: History, rule: str, risk: np.ndarray) -> list[Record]:
    """First-confirmation intervals, annotated with observed drift only afterwards."""
    obs = [replace(x, gap_cm=max(x.gap_cm, risk[x.k])) for x in history.observations]
    segments = budget_edges(obs, R5, 2, min(BUDGETS), max(BUDGETS))
    data = []
    for k, lo, hi in segments:
        for horizon in (20, None):
            measured = score(history, k, lo, horizon)
            peak = (
                max(measured["root"], measured["gap"]) if measured["observed"] else None
            )
            data.append(
                {
                    "state": history.state,
                    "rule": rule,
                    "first": k,
                    "lower": lo,
                    "upper": hi,
                    "horizon": horizon or "rest",
                    "observed": measured["observed"],
                    "at_lower": measured["status"],
                    "observed_peak": peak,
                    "unsafe_until": min(hi, peak)
                    if measured["status"] == "exceeded"
                    else None,
                }
            )
    return data


def evaluate(
    history: History,
) -> tuple[list[Record], list[Record], list[Record], list[Record]]:
    risks, trends = causal(history)
    labels = names(history.labels)
    decisions = []
    for budget in BUDGETS:
        first = {
            rule: confirm(history.observations, risk, budget)
            for rule, risk in risks.items()
        }
        ref = first["R5"]
        for rule, k in first.items():
            for horizon in HORIZONS:
                metrics = (
                    score(history, k, budget, horizon)
                    if k
                    else {"status": "none", "observed": 0}
                )
                decisions.append(
                    dict(
                        state=history.state,
                        B=budget,
                        rule=rule,
                        horizon=horizon or "rest",
                        first=k,
                        delay=k - ref if k and ref else None,
                        remaining=len(history.observations) - k if k else None,
                        risk=risks[rule][k] if k else None,
                        **metrics,
                    )
                )
    n = len(history.labels)
    # Decisions have been made. Now compare to the fixed label and the worst
    # label over all future offsets, keeping these two questions separate.
    for row in trends:
        k = int(row["k"])
        i = int(row.pop("index"))
        for span in [20, None]:
            future = history.observations[k : k + span if span else None]
            if (
                not future
                or (span and len(future) < span)
                or not all(x.valid for x in future)
            ):
                continue
            delta = coordinates(
                history.energy[k + 1 : k + len(future) + 1] - history.energy[k]
            )
            part = delta[:, :n] if i < n else delta[:, n:]
            worst = int(np.argmax(np.max(abs(part), axis=0))) + (0 if i < n else n)
            suffix = "20" if span else "_rest"
            row["fixed" + suffix] = np.max(abs(delta[:, i]))
            row["end" + suffix] = delta[-1, i]
            row["worst" + suffix] = np.max(abs(part))
            row["actual_label" + suffix] = labels[worst]
    trace = [
        dict(
            state=history.state,
            k=x.k,
            **{r: v[x.k] if np.isfinite(v[x.k]) else None for r, v in risks.items()},
        )
        for x in history.observations
    ]
    edges = [
        row for name, risk in risks.items() for row in intervals(history, name, risk)
    ]
    return decisions, trends, trace, edges


def write(path: Path, records: list[Record]) -> None:
    with path.open("x", newline="") as f:
        out = csv.DictWriter(
            f, fieldnames=list(dict.fromkeys(key for row in records for key in row))
        )
        out.writeheader()
        out.writerows(records)


def compare(source: Path, out: Path) -> None:
    histories = load(source)
    out.mkdir()
    tables: list[list[Record]] = [[], [], [], []]
    for history in histories:
        for target, data in zip(tables, evaluate(history), strict=True):
            target.extend(data)
    for name, data in zip(
        ("decisions", "trends", "risk", "intervals"), tables, strict=True
    ):
        write(out / f"{name}.csv", data)
    (out / "COMPLETE").touch()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    compare(args.source, args.output)

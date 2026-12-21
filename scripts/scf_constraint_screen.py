"""Offline common-support peak diagnostics for archived MPI fixed EOL sweeps."""

from __future__ import annotations

import argparse
import itertools
import math
import re
from collections.abc import Iterator
from pathlib import Path

import numpy as np
from compare_scf_replay import Record, read_radial_stream, read_stream, save
from compare_scf_stopping import CM_PER_EH, read_log
from scf_orbital_metrics import weighted_columns
from scf_snapshot_data import check, read_context, read_updates, sha

CHANNELS = ("raw", "normalized", "paired", "projected", "full")


def constrained(
    old: np.ndarray, trial: np.ndarray, frozen: list[np.ndarray], grid: np.ndarray
) -> tuple[np.ndarray, float, list[float]]:
    """Mirror projected_change on zero-extended P,Q. Project both sides before normalizing."""
    dr = np.diff(grid)
    w = (np.r_[dr, 0.0] + np.r_[0.0, dr]) / 2

    def inner(x: np.ndarray, y: np.ndarray) -> float:
        return float(w @ np.sum(x * y, axis=1))

    def unit(x: np.ndarray) -> np.ndarray:
        norm2 = inner(x, x)
        check(norm2 > np.finfo(float).eps, "degenerate projection")
        return x / math.sqrt(norm2)

    x, y = old.copy(), trial.copy()
    basis = []
    coefficients = []
    for col in frozen:
        v = col.copy()
        for _ in range(2):
            for u in basis:
                v -= inner(v, u) * u
        v = unit(v)
        basis.append(v)
        a, b = inner(x, v), inner(y, v)
        x -= a * v
        y -= b * v
        coefficients.append(b - a)
    x, y = unit(x), unit(y)
    overlap = inner(x, y)
    check(abs(overlap) > np.finfo(float).eps, "undefined phase")
    delta = math.copysign(1.0, overlap) * y - x
    return delta, math.sqrt(inner(delta, delta)), coefficients


def records(log: Path) -> Iterator[tuple[Record, Record, np.ndarray]]:
    """Stream the final trial of each update. Never combine retries."""
    samples = []
    raw = None
    key = None
    with log.open() as src:
        for line in src:
            if not line.startswith(("SCF sample ", "SCF raw ", "SCF trial ")):
                continue
            r = dict(re.findall(r"(\w+)=\s*(\S+)", line))
            if line.startswith("SCF trial "):
                check(
                    raw is not None
                    and all(raw[k] == r[k] for k in ("iter", "index"))
                    and len(samples) == int(r["last"]),
                    "unpaired trial",
                )
                yield raw, r, np.asarray(samples)
                samples = []
                key = None
                raw = None
                continue
            current = tuple(int(r[k]) for k in ("iter", "update", "attempt", "index"))
            if line.startswith("SCF sample "):
                if int(r["point"]) == 1:
                    check(
                        key is None or (current[:2] == key[:2] and current[2] > key[2]),
                        "unexpected restart",
                    )
                    key = current
                    samples = []
                    raw = None
                check(
                    key == current and int(r["point"]) == len(samples) + 1,
                    "sample sequence",
                )
                samples.append(
                    [float(r[k]) for k in ("old_p", "old_q", "raw_p", "raw_q")]
                )
            else:
                check(
                    key == current and raw is None, "missing or duplicate raw samples"
                )
                raw = r
    check(not samples, "truncated trial")


def first_pair(flags: list[bool]) -> int | None:
    return next(
        (i for i, (a, b) in enumerate(itertools.pairwise(flags), 2) if a and b), None
    )


def compare_roots(
    ref: list[np.ndarray], current: list[np.ndarray]
) -> tuple[float, float]:
    """Check each selected root in both directions. Excluded roots remain unknown."""
    margin = math.inf
    max_delta = 0.0
    for x, y in zip(ref, current, strict=True):
        check(x.shape == y.shape, "CI dimensions")
        ov = x @ y.T
        for i, z in enumerate(ov.diagonal()):
            other = max(
                np.delete(abs(ov[i, :]), i).max(initial=0.0),
                np.delete(abs(ov[:, i]), i).max(initial=0.0),
            )
            margin = min(margin, abs(z) - max(math.sqrt(0.5), other))
            max_delta = max(
                max_delta, float(np.max(abs(x[i] - math.copysign(1, z) * y[i])))
            )
    return float(margin), max_delta


def followup(
    k: int, energies: np.ndarray, ci: list, orb: list, roots: tuple, steps: int
) -> Record:
    end = min(k + steps, len(energies) - 1)
    check(end > k, "empty follow-up")
    changes = (energies[k + 1 : end + 1] - energies[k]) * CM_PER_EH
    spans = np.ptp(changes, axis=1)
    t = int(np.argmax(spans))
    pair = (roots[int(np.argmax(changes[t]))], roots[int(np.argmin(changes[t]))])
    margin = math.inf
    peak_ci = peak_pq = 0.0
    for j in range(k + 1, end + 1):
        for r in (k, j - 1):
            gap, difference = compare_roots(ci[r], ci[j])
            margin = min(margin, gap)
            if r == k:
                peak_ci = max(peak_ci, difference)
        sign = np.sign(np.sum(orb[k] * orb[j], axis=0))
        check(sign.all(), "undefined orbital alignment")
        peak_pq = max(
            peak_pq, float(np.max(np.linalg.norm(orb[j] * sign - orb[k], axis=0)))
        )
    return {
        "observed": end - k,
        "root_cm": float(np.max(abs(changes))),
        "gap_cm": float(spans[t]),
        "gap_at": k + 1 + t,
        "gap_pair": str(pair),
        "margin": margin,
        "tracked": margin > 0,
        "ci_peak": peak_ci,
        "pq_l2": peak_pq,
    }


def audit(folder: Path) -> tuple[list[Record], ...]:
    log = folder / "stdout.log"
    stems = folder / "snapshots"
    last = len(list(stems.glob("sweep-*.ready"))) - 1
    check(last >= 2, "need complete fixed sweeps")
    first = read_context(stems / "sweep-0", 0)
    layout = first.layout
    check(layout.parallel and len(layout.shards) > 1, "MPI LBL history required")
    (descriptor,) = folder.glob("*_desc.parquet")
    check(sha(descriptor) == layout.basis, "basis mismatch")
    kappas = [layout.orbitals[i - 1][1] for i in layout.order]
    check(
        len(set(kappas)) == len(kappas),
        "joint rotation required for repeated varied kappa",
    )
    sweeps = read_log(log, last)
    updates = read_updates(log, sweeps, layout.order)
    grid = np.array(layout.grid)
    stream = records(log)
    detail = []
    partners = []
    summary = []
    labels = []
    ci = []
    orb = []
    scores = []

    def load(k: int) -> list:
        p = stems / f"sweep-{k}"
        snap = read_context(p, k, layout)
        check(
            snap.energies == sweeps[k].levels and snap.weights == first.weights,
            "wrong root history",
        )
        mix = read_stream(p.with_suffix(".mix"), descriptor)
        check(
            tuple((b, j) for b, v in enumerate(mix, 1) for j in v.roots) == layout.roots
            and tuple(e for v in mix for e in v.energies)
            == tuple(snap.energies.values()),
            "MIX mismatch",
        )
        wf = read_radial_stream(p.with_suffix(".wfn"))
        columns = [
            np.frombuffer(v.coefficients, dtype="<f8").reshape(
                len(v.roots), v.csf_count
            )
            for v in mix
        ]
        check(
            all(
                np.isfinite(x).all()
                and np.allclose(np.linalg.norm(x, axis=1), 1, rtol=1e-10, atol=0)
                for x in columns
            ),
            "CI norm",
        )
        ci.append(columns)
        spinors = list(wf.values())
        check(
            tuple(wf) == layout.orbitals
            and all(np.array_equal(v.r, grid[: len(v.r)]) for v in spinors),
            "grid",
        )
        orb.append(
            weighted_columns(
                np.stack([spin(spinors[i - 1]).T for i in layout.order]), grid
            )
        )
        return spinors

    def spin(v) -> np.ndarray:
        z = np.zeros((len(grid), 2))
        z[: len(v.p)] = np.column_stack([v.p, v.q])
        return z

    prev = load(0)
    for n, kappa in layout.orbitals:
        labels.append(
            str(n)
            + "spdfghiklmno"[kappa if kappa > 0 else -kappa - 1]
            + ("-" if kappa > 0 else "")
        )
    for k in range(1, last + 1):
        current = load(k)
        check(
            all(
                x == current[j - 1]
                for j, x in enumerate(prev, 1)
                if j not in layout.order
            ),
            "changed frozen orbital",
        )
        final = {}
        for ev in updates[k]:
            event = next(stream, None)
            if event is None:
                raise ValueError("missing update samples")
            raw, trial, samples = event
            i = ev.index
            check(
                tuple(int(raw[c]) for c in ("iter", "update", "index", "attempt"))
                == (k, ev.ordinal, i, ev.attempts),
                "wrong update",
            )
            v = prev[i - 1]
            old = spin(v)
            n = len(samples)
            common = int(raw["common_last"])
            check(
                0 < common <= n <= len(grid) and np.isfinite(samples).all(),
                "invalid samples",
            )
            check(not ev.extra, "requires one update per varied orbital")
            check(
                common == min(n, len(v.p)) and np.array_equal(old[:n], samples[:, :2]),
                "old spinor mismatch",
            )
            t = np.zeros_like(old)
            t[:n] = samples[:, 2:]
            q = float(raw["q"])
            norm = float(raw["norm"])
            check(
                math.isfinite(q)
                and math.isfinite(norm)
                and q > 0
                and norm > 0
                and norm == float(trial["raw_norm"])
                and q == float(trial["occupation"]),
                "norm or occupation",
            )

            def peak(d: np.ndarray, end: int = common, occupation: float = q) -> float:
                return math.sqrt(occupation) * float(
                    np.max(np.sum(abs(d[:end]), axis=1))
                )

            point = int(raw["point"]) - 1
            check(
                peak(t - old) == float(raw["error"]) == float(trial["sc_error"])
                and point == np.argmax(np.sum(abs(t - old)[:common], axis=1)),
                "SC_error mismatch",
            )
            phase = int(trial["phase"])
            check(phase in (-1, 1), "invalid phase")
            t = phase * (t / norm)
            paired, _, _ = constrained(old, t, [], grid)
            idx = [j for j, u in enumerate(prev, 1) if u.kappa == v.kappa and j != i]
            d, l2, coef = constrained(old, t, [spin(prev[j - 1]) for j in idx], grid)
            check(
                math.isclose(
                    l2, float(trial["projected_l2"]), abs_tol=5e-14, rel_tol=1e-10
                ),
                "projected L2 mismatch",
            )
            for j, a in zip(idx, coef, strict=True):
                leave_out, _, _ = constrained(
                    old, t, [spin(prev[l - 1]) for l in idx if l != j], grid
                )
                partners.append(
                    {
                        "k": k,
                        "index": i,
                        "update": ev.ordinal,
                        "partner": labels[j - 1],
                        "basis_coefficient": a,
                        "without_partner": peak(leave_out),
                    }
                )
            row = {
                "k": k,
                "index": i,
                "orbital": labels[i - 1],
                "update": ev.ordinal,
                "extra": ev.extra,
                "applied": ev.applied,
                "phase": trial["phase"],
                "q": q,
                "common": common,
                "point": point + 1,
                "raw": peak(samples[:, 2:] - samples[:, :2]),
                "normalized": peak(t - old),
                "paired": peak(paired),
                "projected": peak(d),
                "full": peak(d, len(grid)),
                "projected_l2": l2,
                "scale_at_raw": math.sqrt(q)
                * (abs(float(raw["scale_p"])) + abs(float(raw["scale_q"]))),
                "shape_at_raw": math.sqrt(q)
                * (abs(float(raw["shape_p"])) + abs(float(raw["shape_q"]))),
                "accepted_l2": sweeps[k].accepted[i][0],
                "threshold": layout.tolerance,
            }
            detail.append(row)
            final[i] = row
        dec = sweeps[k].decision
        row = {
            "k": k,
            "energy": dec["energy"] == "passed",
            "orbital": dec["orbital"] == "T",
            "streak": int(dec["streak"]),
        }
        for field in CHANNELS:
            leader = max(final.values(), key=lambda z: z[field])
            row[field] = leader[field]
            row[field + "_worst"] = leader["orbital"]
        check(
            (row["raw"] <= layout.tolerance) == row["orbital"],
            "orbital decision mismatch",
        )
        summary.append(row)
        prev = current
    check(next(stream, None) is None, "trailing update")
    energies = np.array([[v.levels[r] for r in layout.roots] for v in sweeps])
    for field in CHANNELS:
        k = first_pair([v["energy"] and v[field] <= layout.tolerance for v in summary])
        if field == "raw":
            check(
                k == next((r["k"] for r in summary if r["streak"] == 2), None),
                "joint2 timing mismatch",
            )
        for window in (20, None):
            row = {
                "rule": field,
                "first": k,
                "window": "all" if window is None else "20",
            }
            post = {
                "observed": 0,
                "root_cm": None,
                "gap_cm": None,
                "gap_at": None,
                "gap_pair": None,
                "margin": None,
                "tracked": None,
                "ci_peak": None,
                "pq_l2": None,
            }
            if k and k < last:
                post = followup(k, energies, ci, orb, layout.roots, window or last)
            scores.append(dict(**row, **post))
            if window is None:
                print(
                    field,
                    "first pair",
                    k,
                    "remaining",
                    post["observed"],
                    "max interval drift (cm^-1)",
                    post["gap_cm"],
                )
    return detail, partners, summary, scores


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    result = audit(args.run)
    args.out.mkdir(parents=True, exist_ok=False)
    for name, rows in zip(
        ("updates", "partners", "sweeps", "scores"), result, strict=True
    ):
        save(args.out / (name + ".csv"), rows)


if __name__ == "__main__":
    main()

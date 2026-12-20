"""Read fixed EOL snapshots, optionally join same-state replay, then score offline."""

from __future__ import annotations

import argparse
import csv
import json
import math
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
from compare_scf_stopping import CM_PER_EH, Sweep, flag, number, read_log, rows, unique
from scf_orbital_metrics import future_distances, group_change, nodes, weighted_columns
from scf_snapshot_data import Layout, Snapshot, check, read_context, read_updates, sha
from scf_stop_screen import (
    Observation,
    Screen,
    block,
    budget_edges,
    probe_block,
    replay,
    screens,
)

TEST = Path(__file__).resolve().parents[1] / "test"
sys.path[:0] = [str(TEST), str(TEST / "rmcdhf")]
from compare_rwfn import read_radial_stream
from mixing_stream import read_stream

BUDGETS = (1e-3, 1e-4, 1e-5, 1e-6)
Record = dict[str, Any]
Index = dict[tuple[int, ...], dict[str, str]]


@dataclass
class Trajectory:
    layout: Layout
    symmetries: list[tuple[int, int, int]] = field(default_factory=list)
    trace: Index = field(default_factory=dict)
    history: list[Observation] = field(default_factory=list)
    audit: list[Record] = field(default_factory=list)
    roots: list[Record] = field(default_factory=list)
    spinors: list[np.ndarray] = field(default_factory=list)
    vectors: list[list[np.ndarray]] = field(default_factory=list)
    energies: list[np.ndarray] = field(default_factory=list)
    costs: dict[int, float] = field(default_factory=dict)
    updates: list[Record] = field(default_factory=list)
    groups: list[Record] = field(default_factory=list)
    orbital_rows: list[Record] = field(default_factory=list)


def save(path: Path, records: list[Record]) -> None:
    if records:
        with path.open("x", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=list(records[0]))
            writer.writeheader()
            writer.writerows(records)


def indexed(path: Path, g: str, keys: tuple[str, ...]) -> Index:
    result: Index = {}
    for r in rows(path):
        if r["state"] == g:
            unique(result, tuple(int(r[x]) for x in keys), r)
    return result


@dataclass
class Probes:
    orbital: Index = field(default_factory=dict)
    roots: Index = field(default_factory=dict)
    trace: Index = field(default_factory=dict)
    calls: dict[int, Record] = field(default_factory=dict)

    @classmethod
    def load(
        cls, eta: Path | None, g: str, log: Path, last: int, layout: Layout
    ) -> Probes:
        if eta is None:
            return cls()
        source = (
            json.loads((eta / "source111.json").read_text())
            if (eta / "source111.json").exists()
            else json.loads((eta / "source.json").read_text())
        )
        check(sha(log) == source["stdout"][g], f"{g}: replay provenance")
        p = cls(
            indexed(eta / "orbital_eta.csv", g, ("iteration", "index")),
            indexed(eta / "root_checks.csv", g, ("iteration", "block", "root")),
            indexed(eta / "sweep_eta.csv", g, ("iteration",)),
        )
        for line in (eta / "commands.jsonl").read_text().splitlines():
            c = json.loads(line)
            if c["state"] == g and c["order"] == "forward":
                check(
                    c["code"] == 0 and 1 <= c["iteration"] <= last,
                    "failed or out-of-range probe",
                )
                unique(p.calls, c["iteration"], c)
        check(
            set(p.trace) == {(k,) for k in p.calls}
            and set(p.orbital) == {(k, i) for k in p.calls for i in layout.order}
            and set(p.roots) == {(k, b, j) for k in p.calls for b, j in layout.roots},
            "incomplete replay",
        )
        return p

    def distances(
        self,
        k: int,
        snap: Snapshot,
        lengths: list[int],
        accepted: dict[int, tuple[float, float]],
    ) -> dict[str, float]:
        if k not in self.calls:
            return {}
        check(self.calls[k]["context"] == snap.digest, "wrong replay context")
        result: dict[str, float] = {}
        for i in snap.layout.order:
            d = self.orbital[k, i]
            check(
                (number(d["A"]), number(d["S"])) == accepted[i]
                and int(d["method"]) == snap.methods[i]
                and number(d["occupation"]) == snap.occupations[i]
                and int(d["saved_last"]) == lengths[i - 1],
                "trial identity",
            )
            values = {
                m: number(d["eta_" + m]) for m in ("full", "cut", "interior", "tail")
            }
            check(
                math.isclose(
                    values["full"],
                    math.hypot(values["interior"], values["tail"]),
                    rel_tol=1e-12,
                ),
                "partition",
            )
            for m, v in values.items():
                result[m] = max(result.get(m, 0.0), v)
        return result


def load_ci(
    case: Trajectory, stem: Path, descriptor: Path, snap: Snapshot, k: int
) -> None:
    blocks = read_stream(stem.with_suffix(".mix"), descriptor)
    keys = tuple((b, j) for b, x in enumerate(blocks, 1) for j in x.roots)
    check(keys == case.layout.roots and len(blocks) == case.layout.blocks, "CI roots")
    energies = np.array([e for x in blocks for e in x.energies])
    check(np.array_equal(energies, list(snap.energies.values())), "wrong energy shifts")
    ci = [
        np.frombuffer(b.coefficients, dtype="<f8").reshape(len(b.roots), b.csf_count)
        for b in blocks
    ]
    signature = [(b.two_j, b.parity, b.csf_count) for b in blocks]
    if k == 0:
        case.symmetries = signature
    check(
        case.symmetries == signature and all(np.isfinite(v).all() for v in ci),
        "CI block identity",
    )
    case.vectors.append(ci)
    case.energies.append(energies)


def match_roots(
    case: Trajectory, g: str, k: int, sweep: Sweep, probes: Probes, snap: Snapshot
) -> bool:
    matches = []
    for i, (v, old) in enumerate(
        zip(case.vectors[k], case.vectors[k - 1], strict=True), 1
    ):
        overlap = abs(v @ old.T)
        for j, key in enumerate(key for key in case.layout.roots if key[0] == i):
            residual, norm = sweep.residuals[key]
            mu = None
            if k in probes.calls:
                a = probes.roots[k, *key]
                check(
                    (
                        number(a["energy"], signed=True),
                        number(a["norm"]),
                        number(a["residual"]),
                    )
                    == (sweep.levels[key], norm, residual),
                    "replay root mismatch",
                )
                mu = number(a["delta_mu"], signed=True)
            other = max(
                np.delete(overlap[j, :], j).max(initial=0.0),
                np.delete(overlap[:, j], j).max(initial=0.0),
            )
            dominant = int(np.argmax(abs(v[j])))
            matched = overlap[j, j] > other and dominant == int(np.argmax(abs(old[j])))
            matches.append(matched)
            case.roots.append(
                {
                    "state": g,
                    "k": k,
                    "block": i,
                    "root": key[1],
                    "two_j": case.symmetries[i - 1][0],
                    "parity": case.symmetries[i - 1][1],
                    "weight": snap.weights[case.layout.roots.index(key)],
                    "energy": sweep.levels[key],
                    "delta": sweep.levels[key]
                    - case.energies[k - 1][case.layout.roots.index(key)],
                    "residual": residual / norm,
                    "delta_mu": mu,
                    "overlap": overlap[j, j],
                    "competitor": other,
                    "dominant_csf": dominant + 1,
                    "matched": matched,
                }
            )
    return all(matches)


def read_case(
    prod: Path, eta: Path | None, g: str, node_cutoff: float | None = None
) -> Trajectory:
    work = prod / g
    log = work / "stdout.log"
    folder = work / "snapshots"
    first = read_context(folder / "sweep-0", 0)
    layout = first.layout
    last = len(list(folder.glob("sweep-*.ready"))) - 1
    check(last >= 2, "need a continuous fixed trajectory")
    sweeps = read_log(log, last)
    events = read_updates(log, sweeps, layout.order)
    (descriptor,) = work.glob("*_desc.parquet")
    check(sha(descriptor) == layout.basis, "basis")
    shard_file = (
        work / "shards.json"
        if (work / "shards.json").is_file()
        else prod / "shards.json"
    )
    if layout.parallel or shard_file.is_file():
        check(
            tuple(json.loads(shard_file.read_text())["raw"]) == layout.shards,
            "angular identity",
        )
    probes = Probes.load(eta, g, log, last, layout)
    case = Trajectory(layout)
    case.costs = {k: number(c["seconds"]) for k, c in probes.calls.items()}
    grid = np.array(layout.grid)
    varied = set(layout.order)
    kappas = {layout.orbitals[i - 1][1] for i in varied}
    groups = {
        ka: [i - 1 for i in sorted(varied) if layout.orbitals[i - 1][1] == ka]
        for ka in sorted(kappas)
    }
    gram_keys = {
        (i, j)
        for i, (_, ki) in enumerate(layout.orbitals, 1)
        for j, (_, kj) in enumerate(layout.orbitals, 1)
        if j <= i and ki == kj and ki in kappas
    }
    for k, s in enumerate(sweeps):
        tag = f"{g}/{k}"
        stem = folder / f"sweep-{k}"
        snap = first if not k else read_context(stem, k, layout)
        check(
            snap.weights == first.weights
            and snap.energies == s.levels
            and s.levels.keys() == s.residuals.keys(),
            tag + " energies",
        )
        wf = read_radial_stream(stem.with_suffix(".wfn"))
        check(tuple(wf) == layout.orbitals, tag + " orbital order")
        pq = np.zeros((len(wf), 2, len(grid)))
        lengths = []
        node_ok = True
        for i, ((n, ka), w) in enumerate(wf.items(), 1):
            check(np.array_equal(w.r, grid[: len(w.r)]), tag + " radius")
            pq[i - 1, :, : len(w.r)] = (w.p, w.q)
            lengths.append(len(w.p))
            if i not in varied:
                continue
            spectral = i in layout.spectroscopic
            count = sign = None
            expected = n + ka if ka < 0 else n - ka - 1
            if spectral and node_cutoff is not None:
                count, sign = nodes(np.array(w.p), node_cutoff)
            passed = not spectral or (count == expected and sign == 1)
            node_ok = node_ok and passed
            case.orbital_rows.append(
                {
                    "state": g,
                    "k": k,
                    "index": i,
                    "n": n,
                    "kappa": ka,
                    "spectral": spectral,
                    "method": snap.methods[i],
                    "occupation": snap.occupations[i],
                    "last": len(w.p),
                    "S": s.accepted[i][1] if k else None,
                    "A": s.accepted[i][0] if k else None,
                    "eta_cut": probes.orbital.get((k, i), {}).get("eta_cut"),
                    "eta_full": probes.orbital.get((k, i), {}).get("eta_full"),
                    "nodes": count,
                    "first_sign": sign,
                    "node_ok": passed,
                }
            )
        check(bool(np.isfinite(pq).all()), tag + " nonfinite spinor")
        if k:
            for i in set(range(1, len(wf) + 1)) - varied:
                check(
                    bool(
                        np.array_equal(pq[i - 1], case.spinors[0][i - 1])
                        or np.array_equal(-pq[i - 1], case.spinors[0][i - 1])
                    ),
                    tag + " changed frozen spinor",
                )
        case.spinors.append(pq)
        load_ci(case, stem, descriptor, snap, k)
        if not k:
            continue
        for ka, idx in groups.items():
            if len(idx) < 2:
                continue
            sub, rot = group_change(
                weighted_columns(case.spinors[k - 1][idx], grid),
                weighted_columns(pq[idx], grid),
            )
            case.groups.append(
                {
                    "state": g,
                    "k": k,
                    "kappa": ka,
                    "indices": " ".join(str(i + 1) for i in idx),
                    "subspace": sub,
                    "rotation": rot,
                }
            )
        check(
            set(s.accepted) == varied and gram_keys <= s.gram.keys(),
            tag + " missing accepted or Gram",
        )
        gram = max(s.gram.values())
        ci_gram = max(
            np.max(abs(v @ v.T - np.eye(len(v)))) for v in case.vectors[k] if len(v)
        )
        identity = match_roots(case, g, k, s, probes, snap)
        valid = (
            not s.failed
            and max(gram, ci_gram) <= layout.tolerance
            and identity
            and node_ok
        )
        distances = probes.distances(k, snap, lengths, s.accepted)
        delta = case.energies[k] - case.energies[k - 1]
        x = Observation(
            k,
            s.decision["energy"] == "passed",
            flag(s.decision["orbital"]),
            bool(valid),
            any(s.mixed),
            max(a / b for a, b in s.residuals.values()),
            max(a for a, _ in s.accepted.values()),
            float(np.ptp(delta) * CM_PER_EH),
            float(max(abs(delta))),
            distances.get("full"),
            distances.get("cut"),
        )
        check(
            x.orbital == (max(z[1] for z in s.accepted.values()) <= layout.tolerance),
            tag + " orbital status",
        )
        t = probes.trace.get((k,), {})
        if t:
            check(
                (x.gap_cm, x.accepted, x.full, x.cut)
                == tuple(
                    number(t[f]) for f in ["step_gap_cm", "A", "eta_full", "eta_cut"]
                ),
                tag + " summary",
            )
        case.history.append(x)
        for ev in events[k]:
            n, ka = layout.orbitals[ev.index - 1]
            case.updates.append(dict(state=g, n=n, kappa=ka, **asdict(ev)))
        case.audit.append(
            dict(
                state=g,
                **asdict(x),
                gram=gram,
                ci_gram=ci_gram,
                identity=identity,
                node_ok=node_ok,
                failed=s.failed,
                weight=max(ev.weight for ev in events[k] if ev.weight is not None),
                mix_count=s.mixed.count(True),
                interior_max=distances.get("interior"),
                tail_max=distances.get("tail"),
                endpoint_changes=t.get("cut_endpoint_changes"),
                probe_seconds=case.costs.get(k),
            )
        )
    # The kappa metrics are diagnostics; neither their extrema nor any later
    # snapshot can affect the causal Observation.
    for ka, idx in groups.items():
        if len(idx) < 2:
            continue
        columns = [weighted_columns(pq[idx], grid) for pq in case.spinors]
        for row in case.groups:
            if row["kappa"] != ka:
                continue
            start = row["k"]
            excursions = [
                group_change(columns[start], next_group)
                for next_group in columns[start + 1 :]
            ]
            row["future_subspace"] = max((a for a, _ in excursions), default=None)
            row["future_rotation"] = max((b for _, b in excursions), default=None)
    case.trace = probes.trace
    return case


def outcomes(case: Trajectory) -> dict[int, Record]:
    """Compute future labels and endpoint comparisons without exposing them to replay."""
    energies, spinors, vectors, grid, trace = (
        np.array(case.energies),
        case.spinors,
        case.vectors,
        np.array(case.layout.grid),
        case.trace,
    )
    last = len(case.history)
    keys = case.layout.roots
    varied = np.array(case.layout.order) - 1
    radial_max = future_distances(
        np.stack([weighted_columns(pq[varied], grid) for pq in spinors])
    )
    mix_max = np.maximum.reduce(
        [
            future_distances(np.stack([v[b].T for v in vectors]))
            for b in range(case.layout.blocks)
            if len(vectors[0][b])
        ]
    )
    for row in case.roots:
        index = keys.index((row["block"], row["root"]))
        k = row["k"]
        if k == last:
            continue
        shifts = energies[k + 1 :, index] - energies[k, index]
        row["future_abs_Eh"] = float(max(abs(shifts)))
        row["future_peak_at"] = k + 1 + int(np.argmax(abs(shifts)))
        row["end_delta_Eh"] = float(shifts[-1])
        block = row["block"] - 1
        j = sum(b == block + 1 for b, _ in keys[:index])
        v, w = vectors[k][block][j], vectors[-1][block][j]
        row["end_mix"] = float(np.linalg.norm(v - np.sign(v @ w) * w))
    result = {}
    for k in range(1, last):
        changes = energies[k + 1 :] - energies[k]
        gaps = np.ptp(changes, axis=1) * CM_PER_EH
        i = int(np.argmax(gaps))
        j, root_index = np.unravel_index(np.argmax(abs(changes)), changes.shape)
        peak = abs(changes[j, root_index])
        if (k,) in trace:
            check(
                (peak, gaps[i])
                == tuple(number(trace[k,][f]) for f in ["future_Eh", "future_gap_cm"]),
                "future labels",
            )
        x, y = spinors[k], spinors[-1]
        signs = np.sign(np.trapezoid((x * y).sum(axis=1), grid))
        check(all(signs), "undefined radial phase")
        diff = x - signs[:, None, None] * y
        radial = np.sqrt(np.trapezoid((diff**2).sum(axis=1), grid))
        mix = 0.0
        for v, w in zip(vectors[k], vectors[-1], strict=True):
            if not len(v):
                continue
            phase = np.sign((v * w).sum(axis=1))
            check(all(phase), "undefined CI phase")
            mix = max(mix, np.linalg.norm(v - phase[:, None] * w, axis=1).max())
        result[k] = {
            "future_gap_cm": gaps[i],
            "future_radial": radial_max[k],
            "future_subspace": max(
                (r["future_subspace"] for r in case.groups if r["k"] == k), default=None
            ),
            "future_rotation": max(
                (r["future_rotation"] for r in case.groups if r["k"] == k), default=None
            ),
            "future_mix": mix_max[k],
            "future_identity": all(x["identity"] for x in case.audit[k:]),
            "future_valid": all(x.valid for x in case.history[k:]),
            "gap_at": k + 1 + i,
            "gap_high": keys[np.argmax(changes[i])],
            "gap_low": keys[np.argmin(changes[i])],
            "future_Eh": peak,
            "root_at": k + 1 + j,
            "root_key": keys[root_index],
            "end_gap_cm": gaps[-1],
            "end_Eh": max(abs(changes[-1])),
            "end_mix": mix,
            "end_radial": max(radial),
            "end_P": abs(diff[:, 0]).max(),
            "end_Q": abs(diff[:, 1]).max(),
        }
    if (last,) in trace:
        check(
            not trace[last,]["future_gap_cm"] and not trace[last,]["future_Eh"],
            "uncensored last sweep",
        )
    return result


def score(
    history: list[Observation],
    future: dict[int, Record],
    costs: dict[int, float],
    rule: Screen,
    budget: float,
) -> Record:
    last = len(history)
    decision = replay(history, rule, budget)
    k = decision.first
    eligible = [
        i
        for i, v in future.items()
        if i >= 3
        and history[i - 1].valid
        and v["future_valid"]
        and v["future_gap_cm"] <= budget
        and v["future_Eh"] <= budget / CM_PER_EH
    ]
    oracle = min(eligible, default=None)
    record = future.get(k)
    gap_ok = root_ok = later = None
    if record is not None:
        gap_ok = record["future_gap_cm"] <= budget
        root_ok = record["future_Eh"] <= budget / CM_PER_EH
        # A per-sweep diagnostic after the hypothetical stop, never charged as a probe.
        later = sum(
            bool(block(x, rule, budget) or probe_block(x, rule)) for x in history[k:]
        )
    status = (
        "no_confirmation"
        if k is None
        else "censored"
        if not record
        else "within"
        if gap_ok and root_ok
        else "exceeded"
    )
    if (
        k is not None
        and record
        and (not history[k - 1].valid or not record["future_valid"])
    ):
        status = "unverified_future"
        gap_ok = root_ok = None
    if k is None and any("missing_eta" in s for s in decision.trace):
        status = "missing_eta"
    return dict(
        budget_cm=budget,
        **asdict(rule),
        first=k,
        status=status,
        gap_ok=gap_ok,
        root_ok=root_ok,
        earliest_observed=oracle,
        offset=k - oracle if k and oracle else None,
        remaining=last - k if k else None,
        later_blocks=later,
        probe_requests=len(decision.probes),
        probe_count=sum(i in costs for i in decision.probes),
        probe_sweeps=" ".join(map(str, decision.probes)),
        probe_seconds=sum(costs[i] for i in decision.probes)
        if all(i in costs for i in decision.probes)
        else None,
        rejected_pairs=decision.rejected_pairs,
        trace=" ".join(decision.trace),
        **(record if record else dict.fromkeys(future[1])),
    )


def compare(
    prod: Path,
    eta: Path | None,
    out: Path,
    selected: list[str] | None = None,
    legacy: bool = False,
) -> None:
    if eta is not None:
        check(
            (eta / "COMPLETE").is_file()
            and not (eta / "REVIEW").exists()
            and not json.loads((eta / "summary.json").read_text())["errors"],
            "invalid replay",
        )
        if (prod / "shards.json").exists():
            check(
                sha(prod / "shards.json") == sha(eta / "shards.json"), "shard mismatch"
            )
    if not selected:
        check(
            (prod / "COMPLETE").is_file() and not (prod / "REVIEW").exists(),
            "use --case for individual completed cases",
        )
    available = {
        w.name
        for w in prod.iterdir()
        if w.is_dir() and not w.is_symlink() and (w / "snapshots").is_dir()
    }
    names = selected or sorted(
        available,
        key=lambda name: (
            (name != "m3", name != "p4", name) if legacy else (False, False, name)
        ),
    )
    if not selected and (prod / "layout.json").exists():
        declared = json.loads((prod / "layout.json").read_text())["cases"]
        check(
            available == {item["name"] for item in declared},
            "missing declared trajectory",
        )
    check(
        bool(names) and len(set(names)) == len(names) and set(names) <= available,
        "missing/duplicate case",
    )
    out.mkdir(parents=True, exist_ok=False)
    edges = []
    reports = []
    detail = []
    rootrows = []
    updates = []
    groups = []
    orbitals = []
    for g in names:
        spec = prod / g / "case.json"
        config = json.loads(spec.read_text()) if spec.exists() else {}
        if spec.exists():
            check((prod / g / "COMPLETE").is_file(), f"{g}: incomplete case")
        case = read_case(prod, eta, g, config.get("node_cutoff"))
        if spec.exists() and "model" in config:
            model = config["model"]
            check(isinstance(model, str) and model.isidentifier(), "bad angular model")
            shard_root = prod / "angular" / model / "shards"
            check(
                tuple(
                    sha(shard_root / f"mpi_{i:03d}.spin-angular")
                    for i in range(len(case.layout.shards))
                )
                == case.layout.shards,
                "changed returned shards",
            )
        if case.layout.spectroscopic and config.get("node_cutoff") is None:
            raise ValueError(f"{g}: provide the archived node_cutoff in case.json")
        if spec.exists():
            check(
                len(case.history) == config["sweeps"]
                and case.layout.policy[1] == config["damping"],
                g + " budget or damping",
            )
        future = outcomes(case)
        for row in case.audit:
            row.update(future.get(row["k"], dict.fromkeys(future[1])))
        detail.extend(case.audit)
        rootrows.extend(case.roots)
        updates.extend(case.updates)
        groups.extend(case.groups)
        orbitals.extend(case.orbital_rows)
        # Post-hoc sensitivity analysis, separate from the registered four budgets.
        for rule in screens(legacy=legacy):
            if rule.name not in ("A_root", "A_gap", "A_gap_root"):
                continue
            spans = (
                (2, 1) if rule.name == "A_gap_root" and rule.gap_factor == 1 else (2,)
            )
            for span in spans:
                for k, lo, hi in budget_edges(
                    case.history, rule, span, min(BUDGETS), max(BUDGETS)
                ):
                    if k not in future or not future[k]["future_valid"]:
                        continue
                    needed = max(
                        future[k]["future_gap_cm"], future[k]["future_Eh"] * CM_PER_EH
                    )
                    edges.append(
                        {
                            "state": g,
                            "rule": rule.name,
                            "gap_factor": rule.gap_factor,
                            "span": span,
                            "first": k,
                            "lower_cm": lo,
                            "upper_cm": hi,
                            "needed_cm": needed,
                            "unsafe_until_cm": min(hi, needed) if needed > lo else None,
                        }
                    )
        for budget in BUDGETS:
            for rule in screens(legacy=legacy):
                reports.append(
                    dict(
                        state=g, **score(case.history, future, case.costs, rule, budget)
                    )
                )
    save(out / "decisions.csv", reports)
    save(out / "observations.csv", detail)
    save(out / "roots.csv", rootrows)
    save(out / "budget_edges.csv", edges)
    save(out / "updates.csv", updates)
    save(out / "kappa.csv", groups)
    save(out / "orbitals.csv", orbitals)
    (out / "COMPLETE").touch()
    print(
        f"{len(reports)} offline decisions, {len(detail)} sweeps, {len(rootrows)} roots. Development only."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("production", type=Path)
    parser.add_argument("replay", type=Path, nargs="?")
    parser.add_argument("output", type=Path)
    parser.add_argument("--case", action="append")
    parser.add_argument(
        "--p1", action="store_true", help="reproduce historical A+gap two-stage screens"
    )
    args = parser.parse_args()
    compare(args.production, args.replay, args.output, args.case, args.p1)

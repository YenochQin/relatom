"""Offline stopping comparisons for continuous SCF-D fixed trajectories (Plan 0019)."""

from __future__ import annotations

import argparse
import csv
import math
import re
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import TypeVar, cast

K = TypeVar("K")
V = TypeVar("V")
Row = dict[str, str]
Record = dict[str, object]
Root = tuple[int, int]
RULES = ("joint2", "accepted", "guarded", "eta")
ENDPOINT = ("max_mix_l2", "max_radial_l2", "max_p", "max_q")
FUTURE = ("future_energy_Eh", "future_gap_cm")
CM_PER_EH = 219474.63137016  # SCF-D archive convention


def number(value: str, *, signed: bool = False) -> float:
    x = float(value)
    if not math.isfinite(x) or (not signed and x < 0):
        raise ValueError(f"invalid measurement: {value}")
    return x


def flag(value: str) -> bool:
    return {"T": True, "F": False, "True": True, "False": False}[value]


def rows(path: Path) -> list[Row]:
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream, strict=True))


def unique(table: dict[K, V], key: K, value: V) -> None:
    if key in table:
        raise ValueError(f"duplicate record: {key}")
    table[key] = value


def root(row: Row) -> Root:
    return int(row["block"]), int(row["root"])


@dataclass
class Sweep:
    updates: list[tuple[int, bool]] = field(default_factory=list)
    mixed: list[bool | None] = field(default_factory=list)
    accepted: dict[int, tuple[float, float]] = field(default_factory=dict)
    levels: dict[Root, float] = field(default_factory=dict)
    residuals: dict[Root, tuple[float, float]] = field(default_factory=dict)
    gram: dict[tuple[int, int], float] = field(default_factory=dict)
    decision: Row = field(default_factory=dict)
    failed: bool = False


def read_log(path: Path, last: int) -> list[Sweep]:
    """SCF mix has no sweep or update ID; bind it to the preceding update."""
    sweeps = [Sweep() for _ in range(last + 1)]
    prefixes = tuple(
        f"SCF {key} "
        for key in (
            "update",
            "mix",
            "accepted",
            "residual",
            "level",
            "decision",
            "failed",
            "gram",
            "stop",
        )
    )
    current = 0
    complete = False
    with path.open(encoding="utf-8") as stream:
        for line_no, line in enumerate(stream, 1):
            if not line.startswith(prefixes):
                continue
            kind = line.split(maxsplit=2)[1]
            if kind == "gram" and "stage=orthogonalized " not in line:
                continue
            r = dict(re.findall(r"(\w+)=\s*(\S+)", line))
            if kind == "mix":
                k = current + 1
            elif kind == "stop":
                k = current
            else:
                k = int(r["iter"])
            if complete or not 0 <= k <= last:
                raise ValueError(f"unexpected sweep at {path}:{line_no}")
            s = sweeps[k]
            if kind == "update":
                if k != current + 1 or int(r["update"]) != len(s.updates) + 1:
                    raise ValueError(f"out-of-order update at {path}:{line_no}")
                s.updates.append((int(r["index"]), flag(r["extra"])))
                s.mixed.append(None)
            elif kind == "mix":
                if (
                    not s.updates
                    or s.updates[-1][0] != int(r["index"])
                    or s.mixed[-1] is not None
                ):
                    raise ValueError(f"unmatched mix at {path}:{line_no}")
                s.mixed[-1] = flag(r["applied"])
            elif kind == "gram":
                i, j = int(r["i"]), int(r["j"])
                # Later updates in the same kappa group supersede earlier ones.
                s.gram[i, j] = abs(number(r["production"], signed=True) - int(i == j))
            elif kind == "failed":
                s.failed = True
            elif kind == "accepted":
                unique(
                    s.accepted,
                    int(r["index"]),
                    (number(r["l2"]), number(r["sc_error"])),
                )
            elif kind == "level":
                unique(s.levels, root(r), number(r["energy"], signed=True))
            elif kind == "residual":
                norm = number(r["norm"])
                if norm == 0:
                    raise ValueError(f"zero root norm at {path}:{line_no}")
                unique(s.residuals, root(r), (number(r["residual"]), norm))
            elif kind == "decision":
                if (
                    k != current + 1
                    or r["mode"] != "fixed"
                    or int(r["action"]) != (3 if k == last else 0)
                ):
                    raise ValueError(
                        f"expected continuous fixed run at {path}:{line_no}"
                    )
                s.decision = r
                current = k
            elif kind == "stop":
                complete = (
                    r["reason"] == "fixed" and int(r["iteration"]) == current == last
                )
                if not complete:
                    raise ValueError(f"unexpected stop at {path}:{line_no}")
    if not complete:
        raise ValueError(f"missing final fixed stop in {path}")
    return sweeps


@dataclass
class Assessment:
    eta: dict[int, float] = field(default_factory=dict)
    roots: dict[Root, Row] = field(default_factory=dict)


def assessments(path: Path, last: int) -> dict[int, Assessment]:
    forward: dict[int, Assessment] = defaultdict(Assessment)
    for r in rows(path):
        if r["order"] == "reverse":
            continue
        k = int(r["sweep"])
        if r["order"] != "forward" or not 0 <= k <= last:
            raise ValueError(f"unexpected assessment at {path}: {k}")
        if r["record"] == "fixed_point":
            unique(forward[k].eta, int(r["index"]), number(r["eta"]))
        elif r["record"] == "root":
            if int(r["iter"]) != k:
                raise ValueError(f"assessment sweep mismatch at {path}: {k}")
            unique(forward[k].roots, root(r), r)
    return forward


def root_report(case: str, k: int, s: Sweep, q: Assessment | None) -> list[Record]:
    """Selected neighbours only: separations are sensitivity scales, never bounds."""
    result: list[Record] = []
    for key, energy in s.levels.items():
        residual, norm = s.residuals[key]
        gap = min(
            (
                abs(energy - e)
                for other, e in s.levels.items()
                if other[0] == key[0] and other != key
            ),
            default=None,
        )
        d = delta = None
        if q is not None:
            r = q.roots[key]
            if (
                number(r["energy"], signed=True),
                number(r["residual"]),
                number(r["norm"]),
            ) != (energy, residual, norm):
                raise ValueError(f"{case} sweep {k}: inconsistent root {key}")
            d = number(r["rayleigh_residual"]) / norm
            delta = number(r["delta_mu"], signed=True)
        result.append(
            {
                "case": case,
                "iter": k,
                "block": key[0],
                "root": key[1],
                "energy_Eh": energy,
                "residual_Eh": residual / norm,
                "norm": norm,
                "delta_mu_Eh": delta,
                "rayleigh_residual_Eh": d,
                "selected_gap_Eh": gap,
                "d_over_gap": d / gap if gap and d is not None else None,
                "d2_over_gap_Eh": d * d / gap if gap and d is not None else None,
            }
        )
    return result


@dataclass(frozen=True)
class Limits:
    accepted: float
    eta: float
    residual: float | None = None


def decisions(
    s: Sweep, t: Row, limits: Limits, eta: float | None, residual: float
) -> dict[str, str]:
    """A nonempty reason prevents confirmation. Preserve the production decision."""
    energy = t["energy"] == "passed"
    base = []
    if not energy:
        base.append("energy")
    if not flag(t["roots_ok"]):
        base.append("identity")
    if s.failed:
        base.append("failed_update")
    if limits.residual is not None and residual > limits.residual:
        base.append("residual")
    accepted = base.copy()
    if number(t["accepted_l2"]) > limits.accepted:
        accepted.append("step")
    guard = accepted.copy()
    if None in s.mixed:
        guard.append("missing_mix")
    if any(s.mixed):
        guard.append("mixed")
    probe = base.copy()
    if eta is None:
        probe.append("missing_eta")
    elif eta > limits.eta:
        probe.append("eta")
    joint = [] if energy else ["energy"]
    if number(t["sc_error"]) > number(t["tolerance"]):
        joint.append("orbital")
    return {
        rule: "+".join(reasons) or "pass"
        for rule, reasons in zip(RULES, (joint, accepted, guard, probe), strict=True)
    }


def summarize(data: list[Record], rule: str, common: bool) -> Record:
    def observed(r: Record) -> bool:
        return "missing_" not in str(r[rule]) and (not common or bool(r["common"]))

    # data starts at sweep 1 (initial energy); the first possible pair is 2,3.
    eligible = [observed(r) for r in data]
    eligible[0] = False
    pairs = [i for i in range(1, len(data)) if eligible[i - 1] and eligible[i]]
    first = next(
        (i for i in pairs if data[i - 1][rule] == data[i][rule] == "pass"), None
    )
    result: Record = dict(
        rule=rule,
        sample="common" if common else "available",
        observed_sweeps=sum(eligible),
        adjacent_pairs=len(pairs),
        first_pair=None,
        later_failures=None,
        later_missing=None,
        pair_residual_Eh=None,
        future_sweeps=None,
        **dict.fromkeys(FUTURE + ENDPOINT),
    )
    if first is not None:
        row = data[first]
        later = range(first + 1, len(data))
        result.update(
            first_pair=row["iter"],
            later_missing=sum(not eligible[i] for i in later),
            later_failures=sum(eligible[i] and data[i][rule] != "pass" for i in later),
            pair_residual_Eh=max(
                cast(float, r["max_residual_Eh"]) for r in data[first - 1 : first + 1]
            ),
            future_sweeps=len(later),
        )
        if later:
            result.update({key: row[key] for key in FUTURE + ENDPOINT})
    return result


def check_drift(sweeps: list[Sweep], trajectory: list[Row]) -> None:
    """Cross-check archived worst excursions against every later production sweep."""
    for k in range(1, len(sweeps) - 1):
        levels = sweeps[k].levels
        peak = gap = 0.0
        for later in sweeps[k + 1 :]:
            changes = [later.levels[key] - e for key, e in levels.items()]
            lo, hi = min(changes), max(changes)
            peak = max(peak, -lo, hi)
            gap = max(gap, hi - lo)
        if (
            number(trajectory[k]["future_energy_Eh"]) != peak
            or number(trajectory[k]["future_gap_cm"]) != gap * CM_PER_EH
        ):
            raise ValueError(f"sweep {k}: inconsistent future energy or interval drift")


def compare(
    folder: Path, log: Path, limits: Limits
) -> tuple[list[Record], list[Record], list[Record]]:
    case = folder.name
    trajectory = rows(folder / "trajectory.csv")
    last = len(trajectory) - 1
    if last < 2 or any(int(t["iter"]) != k for k, t in enumerate(trajectory)):
        raise ValueError(f"{case}: expected a continuous trajectory from sweep 0")
    sweeps = read_log(log, last)
    forward = assessments(folder / "quality.csv", last)
    roots: dict[int, dict[Root, Row]] = defaultdict(dict)
    for r in rows(folder / "roots.csv"):
        unique(roots[int(r["iter"])], root(r), r)
    if set(roots) != set(range(last + 1)):
        raise ValueError(f"{case}: inconsistent root trajectory")
    report: list[Record] = []
    details: list[Record] = []
    streak = 0
    for k, (s, t) in enumerate(zip(sweeps, trajectory, strict=True)):
        where = f"{case} sweep {k}"
        if (
            not s.levels
            or s.levels.keys() != sweeps[0].levels.keys()
            or s.levels.keys() != s.residuals.keys()
            or s.levels.keys() != roots[k].keys()
            or any(
                number(r["energy"], signed=True) != s.levels[key]
                for key, r in roots[k].items()
            )
        ):
            raise ValueError(f"{where}: inconsistent root set or energy")
        if not k:
            continue
        stable = all(
            flag(r["stable"]) and flag(r["adjacent"]) for r in roots[k].values()
        )
        if stable != flag(t["roots_ok"]):
            raise ValueError(f"{where}: root tracking mismatch")
        primary = [i for i, extra in s.updates if not extra]
        if (
            not primary
            or sorted(primary) != sorted(s.accepted)
            or s.accepted.keys() != sweeps[1].accepted.keys()
            or any(i not in s.accepted for i, _ in s.updates)
        ):
            raise ValueError(f"{where}: incomplete orbital updates")
        a = number(t["accepted_l2"])
        error = number(t["sc_error"])
        if (
            a != max(x for x, _ in s.accepted.values())
            or error != max(x for _, x in s.accepted.values())
            or (error <= number(t["tolerance"])) != flag(t["orbital"])
            or any(
                t[key] != s.decision[key]
                for key in ("energy", "orbital", "joint", "streak")
            )
        ):
            raise ValueError(f"{where}: inconsistent production diagnostics")
        eta = None
        q = None
        if t["quality_complete"] == "True":
            q = forward[k]
            if q.roots.keys() != s.levels.keys() or q.eta.keys() != s.accepted.keys():
                raise ValueError(f"{where}: incomplete assessment")
            eta = max(q.eta.values())
            if eta != number(t["fixed_point"]):
                raise ValueError(f"{where}: inconsistent eta")
        elif t["quality_complete"] not in ("False", "unavailable") or t["fixed_point"]:
            raise ValueError(f"{where}: inconsistent assessment status")
        details.extend(root_report(case, k, s, q))
        residual = max(x / norm for x, norm in s.residuals.values())
        status = decisions(s, t, limits, eta, residual)
        streak = streak + 1 if status["joint2"] == "pass" else 0
        if streak != int(t["streak"]) or bool(streak) != flag(t["joint"]):
            raise ValueError(f"{where}: joint2 replay mismatch")
        report.append(
            dict(
                case=case,
                iter=k,
                common=q is not None and None not in s.mixed,
                energy=t["energy"],
                roots_ok=stable,
                sc_error=error,
                accepted_l2=a,
                fixed_point=eta,
                max_residual_Eh=residual,
                updates=len(s.updates),
                mixed=s.mixed.count(True),
                missing_mix=s.mixed.count(None),
                max_gram_defect=max(s.gram.values(), default=None),
                **status,
                **{
                    key: number(t[key]) if k < last else None
                    for key in FUTURE + ENDPOINT
                },
            )
        )
    check_drift(sweeps, trajectory)
    summaries: list[Record] = []
    for common in (False, True):
        for rule in RULES:
            summaries.append(
                dict(
                    case=case,
                    accepted_limit=limits.accepted,
                    eta_limit=limits.eta,
                    residual_limit_Eh=limits.residual,
                    **summarize(report, rule, common),
                )
            )
    return summaries, report, details


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--case",
        action="append",
        nargs=2,
        required=True,
        type=Path,
        metavar=("ANALYSIS_DIR", "FIXED_LOG"),
    )
    parser.add_argument("--accepted-l2", required=True, type=number)
    parser.add_argument("--eta", required=True, type=number)
    parser.add_argument(
        "--residual-eh", type=number, help="optional max ||Hc-Ec||/||c||"
    )
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    if len({folder.name for folder, _ in args.case}) != len(args.case):
        parser.error("case directory names must be distinct")
    limits = Limits(args.accepted_l2, args.eta, args.residual_eh)
    try:
        cases = [compare(folder, log, limits) for folder, log in args.case]
        args.output_dir.mkdir(parents=True, exist_ok=False)
        for name, groups in zip(
            ("summary", "sweeps", "roots"), zip(*cases), strict=True
        ):
            with (args.output_dir / f"{name}.csv").open(
                "x", newline="", encoding="utf-8"
            ) as stream:
                writer = csv.DictWriter(stream, fieldnames=list(groups[0][0]))
                writer.writeheader()
                for group in groups:
                    writer.writerows(group)
            print(f"{name}.csv: {sum(map(len, groups))} rows")
    except (OSError, ValueError, KeyError, IndexError, TypeError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

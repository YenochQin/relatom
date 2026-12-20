"""Causal two-sweep screens for offline SCF replay. No future data in Observation."""

from __future__ import annotations

from dataclasses import dataclass
from math import isfinite

from compare_scf_stopping import CM_PER_EH

A_REF = 5.691399765198155e-7
FULL_REF = 2.7364751028832344e-7
DECADES = tuple(10.0**-i for i in range(6, 13))


@dataclass(frozen=True)
class Observation:
    k: int
    energy: bool
    orbital: bool
    valid: bool
    mixed: bool | None
    residual: float
    accepted: float
    gap_cm: float
    root_eh: float
    full: float | None
    cut: float | None


@dataclass(frozen=True)
class Screen:
    name: str
    accepted: float | None = None
    guard: bool = False
    gap_factor: float | None = None
    root_step: bool = False
    eta: float | None = None
    # "each" evaluates each eligible sweep. "last" and "both" wait for
    # two cheap passes, checking the older snapshot only if needed.
    probe: str = "none"


def screens(*, legacy: bool = False) -> list[Screen]:
    result = [
        Screen("joint2"),
        Screen("A", A_REF),
        Screen("guard", A_REF, guard=True),
        Screen("full_ref", eta=FULL_REF, probe="each"),
        Screen("A_root", A_REF, root_step=True),
        Screen("gap", gap_factor=1),
    ]
    for factor in (0.5, 1.0, 2.0):
        for root in (False, True):
            result.append(
                Screen(
                    "A_gap_root" if root else "A_gap",
                    A_REF,
                    gap_factor=factor,
                    root_step=root,
                )
            )
    for limit in DECADES:
        result.extend(
            [
                Screen("A_scan", limit),
                Screen("cut", eta=limit, probe="each"),
                Screen("full_scan", eta=limit, probe="each"),
            ]
        )
        for mode in ("last", "both"):
            result.append(
                Screen(
                    ("A_gap_" if legacy else "A_gap_root_") + mode,
                    A_REF,
                    gap_factor=1.0,
                    root_step=not legacy,
                    eta=limit,
                    probe=mode,
                )
            )
    return result


def block(x: Observation, rule: Screen, budget: float) -> str:
    if x.k < 2 or not x.energy:
        return "energy"
    if rule.name == "joint2":
        return "" if x.orbital else "orbital"
    if not x.valid:
        return "invalid_update"
    if not 0 <= x.residual <= budget / (2 * CM_PER_EH):
        return "residual"
    if rule.accepted is not None and not 0 <= x.accepted <= rule.accepted:
        return "step"
    if rule.guard and x.mixed is not False:
        return "missing_mix" if x.mixed is None else "mixed"
    if rule.gap_factor is not None and not 0 <= x.gap_cm <= budget * rule.gap_factor:
        return "gap"
    if rule.root_step and not 0 <= x.root_eh <= budget / CM_PER_EH:
        return "root"
    return ""


def probe_block(x: Observation, rule: Screen) -> str:
    if rule.eta is None:
        return ""
    v = x.full if rule.name in ("full_ref", "full_scan") else x.cut
    if v is None:
        return "missing_eta"
    if not isfinite(v) or v < 0:
        return "invalid_eta"
    return "eta" if v > rule.eta else ""


@dataclass(frozen=True)
class Decision:
    first: int | None
    probes: tuple[int, ...]
    rejected_pairs: int
    trace: tuple[str, ...]


def replay(data: list[Observation], rule: Screen, budget: float) -> Decision:
    """Stop on first confirmation. No reuse of either sweep after a rejected pair."""
    if not isfinite(budget) or budget <= 0:
        raise ValueError("invalid budget")
    previous = None
    calls: list[int] = []
    reasons: list[str] = []
    rejected = 0
    for x in data:
        if previous is not None and x.k != previous.k + 1:
            previous = None
        reason = block(x, rule, budget)
        if not reason and rule.probe == "each":
            calls.append(x.k)
            reason = probe_block(x, rule)
        if reason:
            previous = None
            reasons.append(reason)
            continue
        if previous is None:
            previous = x
            reasons.append("first_pass")
            continue
        if rule.probe in ("last", "both"):
            calls.append(x.k)
            reason = probe_block(x, rule)
            if not reason and rule.probe == "both":
                calls.append(previous.k)
                reason = probe_block(previous, rule)
                if reason:
                    reason = "previous_" + reason
            if reason:
                reasons.append(reason)
                previous = None
                rejected += 1
                continue
        reasons.append("confirmed")
        return Decision(x.k, tuple(calls), rejected, tuple(reasons))
    return Decision(None, tuple(calls), rejected, tuple(reasons))


def budget_edges(
    data: list[Observation], rule: Screen, span: int, lower: float, upper: float
) -> list[tuple[int, float, float]]:
    """First passing sweep vs continuous budget, for ungated-by-probe energy screens.

    A pair needs the larger of its step requirements. Only a new running minimum
    can become the first passing pair. Intervals are [lo,hi) with upper included
    for the first segment. Nothing here uses later drift.
    """
    if rule.probe != "none" or span not in (1, 2) or not 0 < lower < upper:
        raise ValueError(
            "expected a probe-free screen, one/two sweeps and ordered budgets"
        )
    result = []
    ceiling = upper
    for n, x in enumerate(data, 1):
        pair = data[n - span : n]
        if (
            n < span
            or pair[0].k != x.k - span + 1
            or any(block(item, rule, upper) for item in pair)
        ):
            continue
        need = max(
            lower,
            max(
                max(
                    2 * CM_PER_EH * item.residual,
                    item.gap_cm / rule.gap_factor if rule.gap_factor else 0.0,
                    item.root_eh * CM_PER_EH if rule.root_step else 0.0,
                )
                for item in pair
            ),
        )
        if need < ceiling or (not result and need == upper):
            result.append((x.k, need, ceiling))
            ceiling = need
        if ceiling == lower:
            break
    return result

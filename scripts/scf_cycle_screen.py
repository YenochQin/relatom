"""Screen detailed SCF logs for repeated orbital errors and signed EOL changes."""

import argparse
import json
import math
import re
from dataclasses import dataclass, field
from pathlib import Path


@dataclass
class Sweep:
    errors: dict[str, float] = field(default_factory=dict)
    delta: float | None = None
    floor: float = 0
    tolerance: float | None = None
    complete: bool = False
    excluded: bool = False


def read_log(path: Path) -> tuple[dict[int, Sweep], dict[str, int]]:
    sweeps: dict[int, Sweep] = {}
    history: dict[str, tuple[float, int]] = {}
    warnings: dict[str, int] = {}
    with path.open(encoding="utf-8", errors="replace") as stream:
        for line in stream:
            if not line.startswith(
                (
                    "SCF energy ",
                    "SCF accepted ",
                    "SCF maxima ",
                    "SCF decision ",
                    "SCF failed ",
                    "SCF rebound iter=",
                    "SCF trial ",
                )
            ):
                continue
            kind = line.split(maxsplit=2)[1]
            row = dict(re.findall(r"(\w+)=\s*(\S+)", line))
            i = int(row["iter"])
            if i == 0:
                continue
            sweep = sweeps.setdefault(i, Sweep())
            if kind == "trial":
                index = row["index"]
                norm = float(row["raw_norm"])
                if not math.isfinite(norm) or norm < 0:
                    raise ValueError(f"invalid trial norm at sweep {i}")
                previous, rises = history.get(index, (0, 0))
                rises = rises + 1 if norm > previous >= 10 else 0
                history[index] = norm, rises
                if rises >= 2:
                    warnings.setdefault(index, i)
            elif kind == "energy":
                if sweep.delta is not None:
                    raise ValueError(f"duplicate energy at sweep {i}")
                sweep.delta = float(row["delta"])
                energy = float(row["eol"])
                if not math.isfinite(energy):
                    raise ValueError(f"invalid EOL energy at sweep {i}")
                sweep.floor = 8 * math.ulp(energy)
            elif kind == "accepted":
                label = row["orbital"]
                if label in sweep.errors:
                    raise ValueError(f"duplicate {label} at sweep {i}")
                sweep.errors[label] = float(row["sc_error"])
            elif kind == "maxima":
                sweep.tolerance = float(row["tolerance"])
            elif kind == "decision":
                sweep.complete = True
            else:
                sweep.excluded = True
    if not any(
        s.complete and s.errors and s.delta is not None for s in sweeps.values()
    ):
        raise ValueError("no complete detailed EOL sweeps")
    return sweeps, warnings


def repeating(values: list[float], period: int, floor: float, fraction: float) -> bool:
    """Require three nonflat cycles with matching phases and no sustained decay."""
    cycles = [values[k : k + period] for k in range(0, 3 * period, period)]
    spans = [max(c) - min(c) for c in cycles]
    if min(spans) <= floor or spans[0] > spans[1] > spans[2]:
        return False
    limit = fraction * min(spans)
    return all(max(phase) - min(phase) <= limit for phase in zip(*cycles, strict=True))


def screen(path: Path, fraction: float = 0.05) -> dict[str, object]:
    if not 0 < fraction < 1:
        raise ValueError("phase fraction must lie between zero and one")
    sweeps, warnings = read_log(path)
    run: list[Sweep] = []
    previous = 0
    complete = 0
    first = None
    for i, s in sorted(sweeps.items()):
        if i != previous + 1 or (
            run
            and (
                s.errors.keys() != run[-1].errors.keys()
                or s.tolerance != run[-1].tolerance
            )
        ):
            run.clear()
        previous = i
        if not s.complete or not s.errors or s.delta is None or s.tolerance is None:
            run.clear()
            continue
        if (
            not all(
                map(math.isfinite, [s.delta, s.floor, s.tolerance, *s.errors.values()])
            )
            or s.tolerance <= 0
        ):
            raise ValueError(f"invalid measurements at sweep {i}")
        complete += 1
        if s.excluded:
            run.clear()
            continue
        if first is not None:
            continue
        run.append(s)
        run = run[-96:]
        for period in range(2, min(32, len(run) // 3) + 1):
            window = run[-3 * period :]
            changes = [w.delta for w in window if w.delta is not None]
            if not repeating(changes, period, max(w.floor for w in window), fraction):
                continue
            labels = [
                label
                for label in s.errors
                if repeating(
                    [w.errors[label] for w in window],
                    period,
                    10 * s.tolerance,
                    fraction,
                )
            ]
            if labels:
                first = {"iteration": i, "period": period, "orbitals": labels}
                break
    if not complete:
        raise ValueError("missing SCF maxima or tolerance")
    return {
        "path": str(path),
        "complete": complete,
        "phase_fraction": fraction,
        "first_growth_by_index": warnings,
        "first_cycle": first,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("logs", type=Path, nargs="+")
    parser.add_argument("--phase-fraction", type=float, default=0.05)
    args = parser.parse_args()
    for path in args.logs:
        try:
            print(json.dumps(screen(path, args.phase_fraction)))
        except (ValueError, KeyError, OSError) as exc:
            parser.error(f"{path}: {exc}")


if __name__ == "__main__":
    main()

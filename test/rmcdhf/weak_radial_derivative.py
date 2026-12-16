"""Offline control for the derivative part of the one-electron radial integral.

Integrate nodal interpolants on short panels in the transformed coordinate.
The Jacobian cancels against d/dr. Report both reciprocity and dependence on
interpolation degree. A small reciprocity gap cannot certify radial accuracy.
"""
from __future__ import annotations

import argparse
import csv
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import fsum, isfinite, pi, sin
from pathlib import Path
import sys

from compare_rwfn import read_radial_stream


@cache
def panel(degree: int) -> tuple[tuple[float, ...], ...]:
    """Integrate L_i dL_j with exact rational polynomial coefficients."""
    if not 1 <= degree <= 8:
        raise ValueError("Panel degree must be in [1,8]")
    basis: list[list[Fraction]] = []
    for i in range(degree + 1):
        coefficients = [Fraction(1)]
        for j in range(degree + 1):
            if i != j:
                product = [Fraction(0)] * (len(coefficients) + 1)
                for k, value in enumerate(coefficients):
                    product[k] -= j * value / (i - j)
                    product[k + 1] += value / (i - j)
                coefficients = product
        basis.append(coefficients)
    rows = []
    for i, left in enumerate(basis):
        row = []
        for j, right in enumerate(basis):
            integral = sum(
                x * y * b * degree ** (a + b) / (a + b)
                for a, x in enumerate(left) for b, y in enumerate(right) if b
            )
            # Remove the two endpoint fluxes. Interior fluxes telescope
            # when assembling panels that share the same endpoint values.
            if i == j:
                integral += Fraction(int(i == 0) - int(i == degree), 2)
            row.append(float(integral))
        rows.append(tuple(row))
    assert all(x == -rows[j][i] for i, row in enumerate(rows) for j, x in enumerate(row))
    return tuple(rows)


def form(left: tuple[float, ...], right: tuple[float, ...], degree: int) -> float:
    if len(left) != len(right) or len(left) < 2 or not 1 <= degree <= 8:
        raise ValueError("Invalid radial panel or mismatched columns")
    total = []
    for start in range(0, len(left) - 1, degree):
        end = min(start + degree, len(left) - 1)
        weights = panel(end - start)
        total.append(fsum(
            left[start + i] * weight * right[start + j]
            for i, row in enumerate(weights) for j, weight in enumerate(row)
        ))
    return fsum(total)


def analytic_control() -> None:
    # Integral of sin(2t) * d sin(t) over [0,pi].
    for degree in (2, 4, 6, 8):
        errors = []
        for n in (24, 48, 96):
            x = tuple(sin(pi * j / n) for j in range(n + 1))
            y = tuple(sin(2 * pi * j / n) for j in range(n + 1))
            direct = form(y, x, degree)
            reverse = form(x, y, degree)
            errors.append(abs(direct - 4 / 3))
            if abs(direct + reverse) > 64 * sys.float_info.epsilon:
                raise AssertionError((degree, n, direct, reverse))
        if not errors[-1] < errors[0]:
            raise AssertionError((degree, errors))


def inspect(path: Path, speed: float) -> None:
    if not isfinite(speed) or speed <= 0:
        raise ValueError("Invalid speed of light")
    output = csv.writer(sys.stdout)
    output.writerow(["n1", "n2", "kappa", "degree", "K12_derivative", "K21_derivative", "gap"])
    for a, b in combinations(read_radial_stream(path).values(), 2):
        if a.kappa != b.kappa:
            continue
        # Close truncated supports by zero extension through a common panel.
        end = max(len(a.r), len(b.r)) + 1
        def pad(values: tuple[float, ...]) -> tuple[float, ...]:
            if not all(map(isfinite, values)):
                raise ValueError("Nonfinite spinor")
            return values + (0.0,) * (end - len(values))
        p, q, u, v = map(pad, (a.p, a.q, b.p, b.q))
        for degree in (2, 4, 6, 8):
            direct = speed * (form(q, u, degree) - form(p, v, degree))
            reverse = speed * (form(v, p, degree) - form(u, q, degree))
            output.writerow([a.n, b.n, a.kappa, degree, direct, reverse, direct - reverse])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("wavefunction", nargs="?", type=Path)
    parser.add_argument("--speed-of-light", type=float, default=137.035999139)
    args = parser.parse_args()
    analytic_control()
    if args.wavefunction:
        inspect(args.wavefunction, args.speed_of_light)

"""Check a text stream of doubled angular momenta against 80-digit reference values."""

from __future__ import annotations

import sys
from collections import defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from math import factorial, prod


def sqrt_fraction(x: Fraction) -> Decimal:
    return (Decimal(x.numerator) / Decimal(x.denominator)).sqrt()


def six_j(a: int, b: int, c: int, d: int, e: int, f: int = 8) -> Decimal:
    """Evaluate {a b c / d e f} in doubled units, with exact alternating sum."""
    triangles = [(a, b, c), (a, e, f), (d, b, f), (d, e, c)]
    if any(sum(t) % 2 or 2 * max(t) > sum(t) for t in triangles):
        return Decimal(0)
    x = [sum(t) // 2 for t in triangles]
    y = [(a + b + d + e) // 2, (a + c + d + f) // 2, (b + c + e + f) // 2]
    scale = Fraction(1)
    for i, t in zip(x, triangles, strict=True):
        scale *= Fraction(prod(factorial(i - v) for v in t), factorial(i + 1))
    total = Fraction(0)
    for z in range(max(x), min(y) + 1):
        denominator = prod(factorial(z - i) for i in x) * prod(
            factorial(i - z) for i in y
        )
        total += Fraction((-1 if z % 2 else 1) * factorial(z + 1), denominator)
    return Decimal(total.numerator) / Decimal(total.denominator) * sqrt_fraction(scale)


def main() -> None:
    samples: dict[tuple[str, bool], list[tuple[Decimal, Decimal]]] = defaultdict(list)
    with localcontext() as context:
        context.prec = 80
        for line in sys.stdin:
            kind, *labels, value = line.split()
            a, b, c, d, e = map(int, labels)
            if kind == "cg" and e == b + c and abs(c) == 1 and abs(a - d) == 1:
                if d == a + 1:
                    ref = sqrt_fraction(Fraction(a + 2 + c * b, 2 * (a + 1)))
                else:
                    ref = -c * sqrt_fraction(Fraction(a - c * b, 2 * (a + 1)))
            elif kind == "6j":
                ref = six_j(a, b, c, d, e)
            else:
                raise ValueError(line)
            error = abs(Decimal.from_float(float(value)) - ref)
            if not error.is_finite():
                raise ValueError(line)
            samples[kind, ref == 0].append((error, abs(ref)))
    expected = {
        ("cg", False): 288,
        ("cg", True): 22,
        ("6j", False): 12498,
        ("6j", True): 52,
    }
    if {key: len(rows) for key, rows in samples.items()} != expected:
        raise ValueError("incomplete reference sample")
    for key, rows in samples.items():
        print(
            key,
            len(rows),
            "max_abs_error",
            max(rows)[0],
            "min_abs_ref",
            min(x[1] for x in rows),
        )


if __name__ == "__main__":
    main()

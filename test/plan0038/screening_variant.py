"""Emit an isolated Plan 0038 screening module. Production always uses Final."""

from __future__ import annotations

import argparse
from pathlib import Path

GROUPS = ("N1", "NF", "N10", "N12", "N14", "Final", "NoSkip", "MatrixProbe")


def variant(group: str) -> str:
    if group not in GROUPS:
        raise ValueError(f"unknown screening group: {group}")
    source = (
        Path(__file__).resolve().parents[2]
        / "src/lib/relatom_base/angular_screening.f90"
    )
    text = source.read_text()
    substitutions: dict[str, str] = {}
    if group not in ("Final", "MatrixProbe"):
        # Experimental kernels must not produce shards marked as production Final.
        substitutions["angular_convention = 2"] = f"angular_convention = {100 + GROUPS.index(group)}"
    if group == "NoSkip":
        substitutions["angular_policy = 15_int64"] = "angular_policy = 14_int64"
    if group in ("N1", "NF", "N10", "N12", "N14"):
        power = {"N1": 8, "NF": 8, "N10": 10, "N12": 12, "N14": 14}[group]
        substitutions["intermediate_cutoff = 0.0_real64"] = (
            f"intermediate_cutoff = 1.0e-{power}_real64"
        )
    if group in ("N1", "NF"):
        substitutions["abs(value) <= intermediate_cutoff"] = (
            "abs(value) < intermediate_cutoff"
        )
    if group == "N1":
        substitutions.update(
            {
                "emission_cutoff = 1.0e-12_real64": "emission_cutoff = 1.0e-8_real64",
                "angular_file_cutoff = emission_cutoff": "angular_file_cutoff = 1.0e-10_real64",
                "ci_angular_cutoff = emission_cutoff": "ci_angular_cutoff = 1.0e-12_real64",
                "closed_shell_cutoff = emission_cutoff": "closed_shell_cutoff = 1.0e-10_real64",
                "abs(value) <= closed_shell_cutoff": "abs(value) < closed_shell_cutoff",
            }
        )
    elif group == "NoSkip":
        substitutions["abs(value) <= intermediate_cutoff"] = ".false."
        substitutions["abs(value) > intermediate_cutoff"] = ".true."
    elif group == "MatrixProbe":
        # Deliberately separate the dimensional cutoff from the angular ones.
        substitutions["hamiltonian_element_cutoff = 1.0e-12_real64"] = (
            "hamiltonian_element_cutoff = 1.0e-6_real64"
        )
    for old, new in substitutions.items():
        if text.count(old) != 1:
            raise ValueError(
                f"review changed screening rule before generating {group}: {old}"
            )
        text = text.replace(old, new)
    return text


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group", choices=GROUPS)
    print(variant(parser.parse_args().group), end="")

"""Inputs for angular-file consumers in the two-block helium-like regression."""

from __future__ import annotations

import json
from pathlib import Path


def angular_case(
    state: str = "case",
    *,
    varied: str = "1s",
    previous: str | None = None,
    iterations: int = 2,
) -> str:
    """Use equal weights for one root per block and update in input order."""
    seed = ""
    if previous:
        seed = f'previous_wfn={json.dumps(previous)}\nprevious_orb="1s"\n'
    return (
        f"conf={json.dumps(state)}\nmpi_tmp=\".\"\n"
        "[spin-angular]\n"
        '[wfn-estimator]\nnew_add_method="thomas-fermi"\n'
        f"{seed}"
        '[mcdhf]\nlevels_by_block=["1","1"]\nlevel_weighting="equal"\n'
        f"varied_orbitals={json.dumps(varied)}\n"
        f"spectroscopic_orbitals={json.dumps(varied.split(','))}\n"
        f"max_iterations={iterations}\n"
    )


def estimate_command(
    binaries: Path, work: Path, state: str = "case", *, previous: str | None = None
) -> list[str]:
    """Share one explicit layer configuration with the solver and estimator."""
    path = work / f"{state}-estimate.toml"
    path.write_text(angular_case(state, previous=previous), encoding="utf-8")
    return [str(binaries / "wfn-estimator"), "-c", str(path)]

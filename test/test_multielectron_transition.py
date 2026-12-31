"""Two-electron E1 between independently optimized even and odd MCDHF states."""

from __future__ import annotations

import argparse
import json
import math
import shutil
import tempfile
from dataclasses import replace
from pathlib import Path

import numpy as np
from mixing_stream import Block, read_stream, write_stream
from native_fixture import descriptors, write_radial_stream
from relatom_config import angular, config, estimate
from rmcdhf.compare_rwfn import Orbital, read_radial_stream
from test_csf_descriptors import Record, Shell, text_record
from test_descriptor_pipeline import execute
from test_radiative_transitions import KAYSERS, Level, Line, close_line, read_report

EVEN = [Record((Shell("1s", 2),), 0)]
ODD = [Record((Shell(s, 1, 1, 1), Shell("2p-", 1, 1, 1)), 2, -1) for s in ("1s", "2s")]
ISODATA = Path(__file__).resolve().parents[1] / "data/nucleus.nml"
INPUTS = (".mix", ".wfn", "_desc.parquet", "_header.toml")


def basis(folder: Path, name: str, shells: str, blocks: list[list[Record]]) -> None:
    path = folder / f"{name}.c"
    path.write_text(
        f"Core subshells:\n\nPeel subshells:\n{shells}\nCSF(s):\n"
        + " *\n".join("".join(map(text_record, rows)) for rows in blocks)
    )
    descriptors(path)


def optimize(inputs: Path, binaries: Path) -> None:
    inputs.mkdir()
    shutil.copyfile(ISODATA, inputs / "nucleus.nml")
    for name, shells, csfs, vary in (
        ("even", "1s", EVEN, "1s"),
        ("odd", "1s 2s 2p-", ODD, "1s,2p-"),
    ):
        work = inputs / name
        work.mkdir()
        shutil.copyfile(ISODATA, work / "nucleus.nml")
        basis(work, name, shells, [csfs])
        for program, plan in (
            ("wfn-estimator", estimate(name)),
            ("spin-angular", angular(name)),
            ("mcdhf", config(name, "mcdhf", levels_by_block=["1"], varied_orbitals=vary,
                             spectroscopic_orbitals=vary.split(","), max_iterations=100)),
        ):
            execute(binaries / program, work, plan, [], native=True)
        assert (
            "Self-consistent field did not converge within maximum_scf_iterations"
            not in (work / "mcdhf.stderr").read_text()
        )
        initial = read_radial_stream(work / f"{name}.initial.wfn")
        optimized = read_radial_stream(work / f"{name}.wfn")
        varied_keys = [(1, -1)] if name == "even" else [(1, -1), (2, 1)]
        for key in varied_keys:
            assert optimized[key].p != initial[key].p
        for ending in INPUTS:
            shutil.copyfile(work / (name + ending), inputs / (name + ending))


def radial_rows(orbitals: list[Orbital], grid: tuple[float, ...]) -> np.ndarray:
    # Store P, Q, then their origin metadata. Only P and Q enter the norm.
    rows = np.zeros((len(orbitals), 2 * len(grid) + 1))
    for row, orbital in zip(rows, orbitals, strict=True):
        n = len(orbital.r)
        assert grid[:n] == orbital.r
        row[:n] = orbital.p
        row[len(grid) : len(grid) + n] = orbital.q
        row[-1] = orbital.origin
    return rows


def state_products(
    rows: np.ndarray, ce: np.ndarray, co: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    # For fixed jj coupling, equality of these radial products also preserves
    # their exchanged partners in the antisymmetric two-electron CSFs.
    g, a, b, p = rows
    return ce[0] * np.outer(g, g), np.outer(co[0] * a + co[1] * b, p)


def common_basis(
    work: Path,
    grid: tuple[float, ...],
    weight: np.ndarray,
    rows: np.ndarray,
    blocks: list[Block],
    orbitals: list[Orbital],
) -> None:
    # Resolve the original odd spectator v into a normalized ground-state
    # orbital and its orthogonal remainder. This uses only the SCF inputs.
    g, a, b, p = rows
    ce, co = (np.frombuffer(block.coefficients, "<f8") for block in blocks)
    v = co[0] * a + co[1] * b
    norm_g, norm_p = (np.linalg.norm(x * weight) for x in (g, p))
    u = g / norm_g
    alpha = np.dot(u * weight, v * weight)
    remainder = v - alpha * u
    beta = np.linalg.norm(remainder * weight)
    assert beta > 1e-5
    common = np.array([u, remainder / beta, p / norm_p])
    s = common[:2] * weight
    np.testing.assert_allclose(s @ s.T, np.eye(2), rtol=0, atol=1e-12)
    basis(work, "common", "1s 2s 2p-", [EVEN, ODD])
    wave = []
    for row, orbital in zip(
        common, (orbitals[0], orbitals[2], orbitals[3]), strict=True
    ):
        wave.append(
            (
                orbital.n,
                orbital.kappa,
                orbital.energy,
                row[-1],
                row[: len(grid)],
                row[len(grid) : -1],
            )
        )
    write_radial_stream(work / "common.wfn", grid, wave)
    coeffs = ([ce[0] * norm_g**2], [alpha * norm_p, beta * norm_p])
    common_blocks = [
        Block(
            block.two_j,
            block.parity,
            block.csf_count,
            block.roots,
            block.energies,
            np.asarray(vector, dtype="<f8").tobytes(),
        )
        for block, vector in zip(blocks, coeffs, strict=True)
    ]
    write_stream(work / "common.mix", 2, 3, common_blocks, work / "common_desc.parquet")


def check_states(work: Path) -> dict:
    pair = work / "biorth/even/odd/mcdhf"
    stems = [
        (work / "even", work / "odd"),
        (pair / "initial.biorth", pair / "final.biorth"),
    ]
    waves, mixes = [], []
    for even, odd in stems:
        orbitals, blocks = [], []
        for stem, state, keys, symmetry in (
            (even, "even", [(1, -1)], (0, 1, 1)),
            (odd, "odd", [(1, -1), (2, -1), (2, 1)], (2, -1, 2)),
        ):
            radial = read_radial_stream(Path(f"{stem}.wfn"))
            assert set(radial) == set(keys)
            orbitals.extend(radial[k] for k in keys)
            (block,) = read_stream(Path(f"{stem}.mix"), work / f"{state}_desc.parquet")
            assert (
                block.two_j,
                block.parity,
                block.csf_count,
            ) == symmetry and block.roots == [1]
            blocks.append(block)
        waves.append(orbitals)
        mixes.append(blocks)
    grid = max((orbital.r for group in waves for orbital in group), key=len)
    h, rnt = 0.05, 2e-6 / 28
    np.testing.assert_allclose(
        grid, rnt * np.expm1(h * np.arange(len(grid))), rtol=1e-12
    )
    weight = np.r_[np.tile(np.sqrt(h * (np.asarray(grid) + rnt)), 2), 0.0]
    rows = [radial_rows(group, grid) for group in waves]
    weighted = [r * weight for r in rows]
    coeff = [[np.frombuffer(b.coefficients, "<f8") for b in blocks] for blocks in mixes]
    energies = [b.energies[0] for b in mixes[0]]
    assert energies == [b.energies[0] for b in mixes[1]] and energies[1] > energies[0]
    cross = [w[1:3] @ w[0] for w in weighted]
    assert abs(cross[0][1]) > 1e-3
    np.testing.assert_allclose(cross[1], [1, 0], atol=1e-10, rtol=0)

    original = state_products(weighted[0], *coeff[0])

    def errors(vectors: list[np.ndarray]) -> list[float]:
        transformed = state_products(weighted[1], *vectors)
        return [
            float(np.linalg.norm(x - y))
            for x, y in zip(original, transformed, strict=True)
        ]

    compensated = errors(coeff[1])
    uncompensated = errors(coeff[0])
    assert max(compensated) < 1e-10 and min(uncompensated) > 1e-6, (
        compensated,
        uncompensated,
    )
    common_basis(work, grid, weight, rows[0], mixes[0], waves[0])
    return {
        "energies": energies,
        "overlaps": [x.tolist() for x in cross],
        "coefficients": [[c.tolist() for c in side] for side in coeff],
        "compensated_errors": compensated,
        "uncompensated_errors": uncompensated,
    }


def transition(
    binary: Path, work: Path, launcher: list[str], first: str, last: str
) -> dict[str, Line]:
    common = first == last
    plan = config(first, "transition", source="mcdhf", final_state=last, multipoles=["E1"])
    execute(binary, work, plan, launcher, native=True)
    signed = binary.name == "transition_phase"
    report = work / (f"{first}.{last}.mcdhf.transition" + (".phase.csv" if signed else ".csv"))
    result = {}
    for (upper, lower, multipole, gauge), line in read_report(report, signed).items():
        upper_file, lower_file = ("f1", "f2") if last == "even" else ("f2", "f1")
        assert upper == Level("f" if common else upper_file, 1, "1", "-")
        assert lower == Level("f" if common else lower_file, 1, "0", "+")
        assert multipole == "E1"
        result[gauge] = line
    assert set(result) == {"C", "B"}
    return result


def regression(work: Path, inputs: Path, binaries: Path, launcher: list[str]) -> None:
    shutil.copyfile(inputs / "nucleus.nml", work / "nucleus.nml")
    for state in ("even", "odd"):
        for ending in INPUTS:
            shutil.copyfile(inputs / (state + ending), work / (state + ending))
    suffix = "_mpi" if launcher else ""
    execute(
        binaries / ("biorthtransform" + suffix),
        work,
        config("even", "biorthtransform", source="mcdhf", final_state="odd"),
        launcher,
        native=True,
    )
    metrics = check_states(work)
    ordinary = transition(
        binaries / ("transition" + suffix), work, launcher, "even", "odd"
    )
    phase = transition(binaries / "transition_phase", work, [], "even", "odd")
    reference = transition(binaries / "transition_phase", work, [], "common", "common")
    gap = metrics["energies"][1] - metrics["energies"][0]
    for gauge in reference:
        line = reference[gauge]
        close_line(phase[gauge], line)
        assert phase[gauge][:-1] == ordinary[gauge][:-1]
        # Pin both magnitudes while allowing an eigensolver to reverse a root phase.
        expected = {"C": 0.0373454, "B": 0.0372871}[gauge]
        assert math.isclose(abs(line.element), expected, rel_tol=1.5e-5)
        assert math.isclose(line.strength, line.element**2, rel_tol=1.5e-5)
        assert abs(line.energy - gap * KAYSERS) < 0.0051
    if launcher:
        # MPI distributes bra CSFs by row. Put the contributing 1s 2p- row
        # on rank 1 and use the odd state as bra to exercise worker contributions.
        basis(work, "odd2", "1s 2s 2p-", [ODD[::-1]])
        shutil.copyfile(work / "odd.wfn", work / "odd2.wfn")
        (odd,) = read_stream(work / "odd.mix", work / "odd_desc.parquet")
        reordered = np.frombuffer(odd.coefficients, "<f8")[::-1].tobytes()
        write_stream(
            work / "odd2.mix",
            2,
            3,
            [replace(odd, coefficients=reordered)],
            work / "odd2_desc.parquet",
        )
        execute(
            binaries / "biorthtransform_mpi",
            work,
            config("odd2", "biorthtransform", source="mcdhf", final_state="even"),
            launcher,
            native=True,
        )
        reversed_mpi = transition(binaries / "transition_mpi", work, launcher, "odd2", "even")
        reversed_phase = transition(binaries / "transition_phase", work, [], "odd2", "even")
        for gauge in reference:
            close_line(reversed_mpi[gauge], ordinary[gauge])
            close_line(reversed_phase[gauge], reference[gauge])
    metrics["lines"] = {g: line._asdict() for g, line in phase.items()}
    (work / "comparison.json").write_text(json.dumps(metrics, indent=2) + "\n")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bin", required=True, type=Path)
    parser.add_argument("--mpiexec")
    parser.add_argument(
        "--inputs", type=Path, help="reuse a frozen pair of SCF solutions"
    )
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    bins = args.bin.resolve()
    with tempfile.TemporaryDirectory(prefix="me-") as tmp:
        work = args.output.resolve() if args.output else Path(tmp)
        if args.output:
            work.mkdir()
        inputs = args.inputs.resolve() if args.inputs else work / "inputs"
        if not args.inputs:
            optimize(inputs, bins)
        regression(
            work, inputs, bins, [args.mpiexec, "-n", "2"] if args.mpiexec else []
        )


if __name__ == "__main__":
    main()

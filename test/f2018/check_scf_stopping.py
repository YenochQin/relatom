"""Check SCF exit reasons and replay one- and two-root EOL solutions."""

from __future__ import annotations

import argparse
import math
import re
import shutil
import struct
import subprocess
import tempfile
from pathlib import Path

from compare_first_sweep import NUCLEUS, check_diagnostics, prepare_inputs, read_radial_stream, read_stream
from native_fixture import descriptors


def run(command: list[str], answers: str, work: Path) -> str:
    result = subprocess.run(command, cwd=work, input=answers, text=True, capture_output=True, timeout=60)
    log = result.stdout + result.stderr
    if result.returncode or "Calculation Completed :" not in log:
        raise RuntimeError(f"{command} failed ({result.returncode})\n{log}")
    check_diagnostics(log)
    return log


def prepare(root: Path, binaries: Path, launcher: list[str], *, two_roots: bool) -> tuple[Path, Path, list[str]]:
    root.mkdir()
    state = root / "state"
    if two_roots:
        state.mkdir()
        (state / "nucleus.nml").write_text(NUCLEUS)
        source = state / "sweep.c"
        source.write_text(
            "Core subshells:\n\nPeel subshells:\n  1s   2s\nCSF(s):\n"
            "  1s ( 2)\n\n         0+\n  2s ( 2)\n\n         0+\n"
        )
        descriptors(source)
    else:
        prepare_inputs(state)
    run([str(binaries / "wfn-estimator")], "sweep\ny\n2\n*\n", state)
    launch = root if launcher else state
    suffix = "_mpi" if launcher else ""
    if launcher:
        paths = [state, root / "rank0", root / "rank1"]
        (launch / "disks").write_text("".join(f"'{path}'\n" for path in paths))
    run([*launcher, str(binaries / f"spin-angular{suffix}")], "sweep\nn\nn\n" if launcher else "sweep\ny\n", launch)

    return state, launch, [*launcher, str(binaries / f"mcdhf{suffix}")]


def exercise(root: Path, binaries: Path, launcher: list[str]) -> None:
    state, launch, solver = prepare(root, binaries, launcher, two_roots=False)

    def solve(limit: int, *, frozen: bool = False) -> tuple[str, float]:
        varied = "" if frozen else "1s"
        for name in ("sweep.wfn", "sweep.mix"):
            (state / name).unlink(missing_ok=True)
        log = run(solver, f"sweep\ny\n1\n{varied}\n\n{limit}\n", launch)
        block, = read_stream(state / "sweep.mix", state / "sweep_desc.parquet")
        assert (block.csf_count, block.roots, block.two_j, block.parity) == (1, [1], 0, 1)
        assert abs(struct.unpack("<d", block.coefficients)[0]) == 1
        energy, = block.energies
        assert math.isfinite(energy)
        orbital = read_radial_stream(state / "sweep.wfn")[1, -1]
        assert all(map(math.isfinite, (*orbital.p, *orbital.q, *orbital.r)))
        return log, energy

    # Check the first sweep independently of the final stopping iteration.
    limited = "Self-consistent field did not converge within maximum_scf_iterations"
    log, _ = solve(1)
    assert limited in log and "Converged after" not in log
    assert "SCF multiplier (" not in log
    assert log.count("SCF policy multiplier=smooth damping=relative\nSCF extra_updates=scaled") == 1
    assert "SCF stop reason=limit" in log and "energy=first" in log
    assert re.findall(r"Iteration number\s+(\d+)", log) == ["1"]

    log, final_energy = solve(24)
    iterations = list(map(int, re.findall(r"Iteration number\s+(\d+)", log)))
    count = len(iterations)
    assert iterations == list(range(1, count + 1)) and 1 < count <= 24
    assert limited not in log and f"Converged after {count} iterations" in log
    assert "SCF stop reason=energy " in log and "energy=passed" in log
    summary = (state / "sweep.rmcdhf.summary").read_text()
    step, = re.findall(r"^\s*transformed_grid_step\s*=\s*(\S+)", summary, re.M)
    tolerance = float(step) ** 6
    updates = [line.split() for line in log.splitlines() if line.startswith("1s ")]
    assert len(updates) == count
    error = float(updates[-1][4])
    assert error > tolerance, "Fixture no longer isolates the energy-only exit"
    saved = root / "final.wfn"
    shutil.copyfile(state / "sweep.wfn", saved)

    # Recover the preceding energy at file precision, without subtracting rounded log values.
    log, previous_energy = solve(count - 1)
    assert limited in log and "Converged after" not in log
    change = abs((final_energy - previous_energy) / final_energy)
    assert change < 0.001 * tolerance
    print(f"Energy-only exit at {count}, relative change {change}, SC_error {error}, tolerance {tolerance}")

    # With one CSF, the frozen solve recomputes the sole Hamiltonian element on the saved orbital.
    shutil.copyfile(saved, state / "sweep.initial.wfn")
    log, replay_energy = solve(1, frozen=True)
    assert re.search(r"Converged after 1 iterations?\b", log) and limited not in log
    assert "SCF stop reason=frozen " in log
    assert not any(line.startswith("1s ") for line in log.splitlines())
    # File input reorthonormalizes the spinor. Allow roundoff from normalization and the recomputed integral.
    assert abs(replay_energy - final_energy) <= 8 * math.ulp(final_energy), (replay_energy, final_energy)
    print(f"Frozen replay dE {replay_energy - final_energy} Eh")

    # Restart from the same file with 1s varied. Compare against the reloaded,
    # renormalized spinor rather than treating the printed SC_error as a defect.
    initial = read_radial_stream(state / "sweep.wfn")[1, -1]
    log, next_energy = solve(1)
    update, = [line.split() for line in log.splitlines() if line.startswith("1s ")]
    assert float(update[6]) == 0.0
    trial = read_radial_stream(state / "sweep.wfn")[1, -1]
    common = min(len(initial.r), len(trial.r))
    assert initial.r[:common] == trial.r[:common]
    change = math.sqrt(2) * max(
        abs(initial.p[i] - trial.p[i]) + abs(initial.q[i] - trial.q[i]) for i in range(common)
    )
    assert math.isfinite(change)
    print(f"One undamped update from the saved state, weighted change {change}, dE {next_energy - final_energy} Eh")


def replay_two_roots(root: Path, binaries: Path, launcher: list[str]) -> None:
    state, launch, solver = prepare(root, binaries, launcher, two_roots=True)
    initial = (state / "sweep.initial.wfn").read_bytes()
    selection = "sweep\ny\n1 2\n9\n2 1\n"
    reference: list[tuple[float, tuple[float, ...]]] = []
    for frozen in (False, True):
        if frozen:
            (state / "sweep.wfn").replace(state / "sweep.initial.wfn")
            (state / "sweep.mix").unlink()
        log = run(solver, selection + ("\n\n1\n" if frozen else "1s 2s\n\n3\n"), launch)
        reason = "frozen iteration=1" if frozen else "limit iteration=3"
        assert f"SCF stop reason={reason} " in log
        weights = re.findall(r"Weight =\s*(\S+)", log)
        assert list(map(float, weights)) == [0.666667, 0.333333] * (2 if frozen else 4)
        block, = read_stream(state / "sweep.mix", state / "sweep_desc.parquet")
        assert (block.csf_count, block.roots, block.two_j, block.parity) == (2, [1, 2], 0, 1)
        assert set(read_radial_stream(state / "sweep.wfn")) == {(1, -1), (2, -1)}
        vectors = list(struct.iter_unpack("<2d", block.coefficients))
        assert len(vectors) == 2
        assert abs(math.sumprod(*vectors)) < 1e-12
        for index, (energy, vector) in enumerate(zip(block.energies, vectors, strict=True)):
            assert math.isfinite(energy) and abs(math.hypot(*vector) - 1) < 1e-12
            if frozen:
                # The reader renormalizes the orbitals. Compare each isolated
                # root at the printed precision and allow an overall sign.
                old_energy, old_vector = reference[index]
                assert f"{energy:.12e}" == f"{old_energy:.12e}"
                assert abs(abs(math.sumprod(old_vector, vector)) - 1) < 1e-12
            else:
                reference.append((energy, vector))


    # Use the same initial spinors on both sides of the legacy contrast cutoff.
    (state / "sweep.initial.wfn").write_bytes(initial)
    # Leave both orbitals in method 3. Fixed half damping makes the first
    # continuous 1s trial almost cancel the input spinor before normalization.
    for damping in ("relative", "fixed=0.5"):
        # Empty answers keep the multiplier and extra-update defaults.
        invalid = "fixed=1\n" if damping == "fixed=0.5" else ""
        answers = f"sweep\np\n\n{invalid}{damping}\n\nguarded\ny\n1 2\n9\n4 1\n1s 2s\n\n24\n"
        log = run(solver, answers, launch)
        assert log.count("SCF correlation radial guard enabled") == 1
        assert log.count("Orbital damping (") == 1 + bool(invalid)
        assert log.count("SCF multiplier (") == 1
        recorded = (launch / "sweep.rmcdhf.log").read_text().splitlines()
        assert [line.split("!")[0].strip() for line in recorded[:7]] == [
            "sweep", "p", "smooth", damping, "scaled", "guarded", "y",
        ]
        assert "SCF radial guard accepted method 4 orbital=1" in log, log
        assert "SCF stop reason=energy " in log
        if damping == "fixed=0.5":
            assert "SCF radial guard aligned orbital=1" in log
        block, = read_stream(state / "sweep.mix", state / "sweep_desc.parquet")
        assert block.roots == [1, 2]
        assert abs(block.energies[0] - (-93.97899354)) < 1e-5
        assert all(math.isfinite(x) for x in block.energies)

    gaps: dict[str, float] = {}
    for multiplier in ("hybrid", "smooth", "sum"):
        energies = []
        for weight in ("1.1111133193969729", "1.1111133241653444"):
            answers = f"sweep\np\n{multiplier}\nfixed=0\n0\nstandard\ny\n1 2\n9\n{weight} 1\n1s 2s\n\n1\n"
            log = run(solver, answers, launch)
            assert f"SCF policy multiplier={multiplier} damping=fixed=0\nSCF extra_updates=0" in log
            assert "SCF stop reason=limit" in log
            block, = read_stream(state / "sweep.mix", state / "sweep_desc.parquet")
            energies.append(block.energies)
        gaps[multiplier] = max(abs(a - b) for a, b in zip(*energies, strict=True))
    print("Root energy changes across the occupation cutoff", gaps)
    assert gaps["hybrid"] > 1e-3
    assert gaps["smooth"] < 1e-8 and gaps["sum"] < 1e-8


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("launcher", nargs=argparse.REMAINDER)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="scf-stop-", dir=Path.cwd()) as directory:
        exercise(Path(directory) / "single", args.binaries.resolve(), args.launcher)
        replay_two_roots(Path(directory) / "double", args.binaries.resolve(), args.launcher)

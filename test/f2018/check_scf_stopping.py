"""Check SCF exit reasons and replay one- and two-root EOL solutions."""

from __future__ import annotations

import argparse
import hashlib
import math
import os
import re
import shutil
import struct
import subprocess
import tempfile
from pathlib import Path

from compare_first_sweep import (
    NUCLEUS,
    check_diagnostics,
    prepare_inputs,
    read_radial_stream,
    read_stream,
    solver_inputs,
)
from native_fixture import descriptors
from relatom_config import angular, check_report, config, diagnostic, estimate, report_values, write_config


def scf(limit: int, *, varied: str = "1s", mode: str | None = None,
        weights: tuple[float, float] | None = None, **settings: object) -> str:
    if mode is not None:
        settings.update(detailed_scf=True, stopping_mode=mode)
    if weights is not None:
        settings.update(level_weighting="user", level_weights=weights)
    return config("sweep", "mcdhf", levels_by_block=["1 2" if weights else "1"],
                  varied_orbitals=varied, max_iterations=limit, **settings)


def run(command: list[str], plan: str, work: Path) -> str:
    write_config(work, plan)
    result = subprocess.run(command, cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=60, check=False)
    log = result.stdout + result.stderr
    if result.returncode or "Calculation Completed :" not in log:
        raise RuntimeError(f"{command} failed ({result.returncode})\n{log}")
    check_diagnostics(log)
    if Path(command[-1]).name.removesuffix("_diag") in ("mcdhf", "mcdhf_mpi"):
        check_report(result.stdout, plan, "mcdhf")
    return log


def prepare(
    root: Path, binaries: Path, launcher: list[str], *, two_roots: bool, nucleus: str = NUCLEUS
) -> tuple[Path, Path, list[str]]:
    root.mkdir()
    state = root / "state"
    if two_roots:
        state.mkdir()
        (state / "nucleus.nml").write_text(nucleus)
        source = state / "sweep.c"
        source.write_text(
            "Core subshells:\n\nPeel subshells:\n  1s   2s\nCSF(s):\n"
            "  1s ( 2)\n\n         0+\n  2s ( 2)\n\n         0+\n"
        )
        descriptors(source)
    else:
        prepare_inputs(state)
    run([str(binaries / "wfn-estimator")], estimate("sweep"), state)
    launch = root if launcher else state
    suffix = "_mpi" if launcher else ""
    if launcher:
        paths = [state, *(root / f"rank{i}" for i in range(4))]
        (launch / "disks").write_text("".join(f"'{path}'\n" for path in paths))
    run([*launcher, str(binaries / f"spin-angular{suffix}")], angular("sweep"), launch)

    return state, launch, [*launcher, str(diagnostic(binaries / f"mcdhf{suffix}"))]


def exercise(root: Path, binaries: Path, launcher: list[str]) -> None:
    state, launch, solver = prepare(root, binaries, launcher, two_roots=False)

    def solve(limit: int, *, frozen: bool = False, mode: str | None = None) -> tuple[str, float]:
        varied = "" if frozen else "1s"
        for name in ("sweep.wfn", "sweep.mix"):
            (state / name).unlink(missing_ok=True)
        log = run(solver, scf(limit, varied=varied, mode=mode), launch)
        status, = (row for row in log.splitlines() if row.startswith("  Status "))
        assert status[:20] == "  Status".ljust(20) and status[20].isalpha(), status
        if mode is None:
            assert not {"stopping_mode", "correlation_phase"} & report_values(log).keys()
            assert "SCF decision iter=" not in log and "SCF residual iter=" not in log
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
    assert list(report_values(log)) == ["toml_file","conf","default_settings","levels_by_block",
                                       "varied_orbitals","spectroscopic_orbitals","max_iterations"]
    assert "SCF stop reason=limit" in log and "energy=first" in log
    assert re.findall(r"Iteration number\s+(\d+)", log) == ["1"]

    # Reproduce the historical single-criterion exit by explicit selection.
    log, final_energy = solve(24, mode="legacy")
    iterations = list(map(int, re.findall(r"Iteration number\s+(\d+)", log)))
    count = len(iterations)
    assert iterations == list(range(1, count + 1)) and 1 < count <= 24
    assert limited not in log and f"Converged after {count} iterations" in log
    assert "SCF stop reason=energy " in log and "energy=passed" in log
    summary = (state / "sweep.rmcdhf.summary").read_text()
    step, = re.findall(r"^\s*transformed_grid_step\s*=\s*(\S+)", summary, re.MULTILINE)
    tolerance = float(step) ** 6
    updates = [line.split() for line in log.splitlines() if line.startswith("  1s ")]
    assert len(updates) == count
    error = float(updates[-1][4])
    assert error > tolerance, "Fixture no longer isolates the energy-only exit"
    saved = root / "final.wfn"
    shutil.copyfile(state / "sweep.wfn", saved)

    # Identical initial files must follow the same prefix across all policies.
    baseline = [(state / f"sweep.{ext}").read_bytes() for ext in ("wfn", "mix")]
    log, _ = solve(count)
    assert f"SCF stop reason=limit iteration={count} energy=passed" in log
    assert [(state / f"sweep.{ext}").read_bytes() for ext in ("wfn", "mix")] == baseline
    for mode in ("legacy", "joint", "joint2", "fixed"):
        expected = {"legacy": "energy", "fixed": "fixed"}.get(mode, "limit")
        log = run(solver, scf(count, mode=mode), launch)
        assert f"SCF stop reason={expected} iteration={count} energy=passed" in log, log
        assert log.count("SCF decision iter=") == count
        assert log.count("SCF accepted iter=") == log.count("SCF trial iter=") == count
        assert log.count(" applied_weight=") == count
        assert log.count("SCF support iter=") == count
        assert "SCF inward stage=homogeneous_inward" in log and "SCF inward stage=sourced_inward" in log
        assert log.count("SCF gram_error index=") == log.count("SCF stage iter=")
        assert log.count(" old_origin=") == log.count("SCF stage iter=") >= count
        assert log.count("SCF residual iter=") == log.count("SCF level iter=") == count + 1
        assert "projected_l2=" in log and "accepted_l2=" in log
        assert "orbital=F joint=F streak=0" in log
        assert ("Converged after" in log) == (mode == "legacy")
        assert [(state / f"sweep.{ext}").read_bytes() for ext in ("wfn", "mix")] == baseline
    # The final grid sets the implicit tolerance unless explicitly overridden.
    for override, expected in ((None, 0.04**6), (1e-12, 1e-12)):
        log = run(solver, solver_inputs(2, step=0.04, tolerance=override,
                                        detailed_scf=True, stopping_mode="fixed"), launch)
        tolerances = re.findall(r"^SCF maxima .*? tolerance=\s*(\S+)", log, re.MULTILINE)
        assert len(tolerances) == 2 and all(math.isclose(float(x), expected, rel_tol=1e-14) for x in tolerances)

    # This fixture uses an explicit tolerance above the spinor error plateau.
    production = [*solver[:-1], str(binaries / ("mcdhf_mpi" if launcher else "mcdhf"))]
    plain = run(production, solver_inputs(24, tolerance=1e-5), launch)
    assert "stopping_mode" not in report_values(plain) and "SCF decision iter=" not in plain
    default_files = [(state / f"sweep.{ext}").read_bytes() for ext in ("wfn", "mix")]
    detailed = run(solver, solver_inputs(24, tolerance=1e-5, detailed_scf=True), launch)
    assert report_values(detailed)["stopping_mode"] == "joint"
    assert [(state / f"sweep.{ext}").read_bytes() for ext in ("wfn", "mix")] == default_files
    decisions = [line for line in detailed.splitlines() if line.startswith("SCF decision iter=")]
    assert len(decisions) >= 2 and all("mode=joint " in line for line in decisions)
    assert all("joint=F streak=0" in line for line in decisions[:-1]), decisions
    assert "joint=T streak=1" in decisions[-1], decisions
    stop = f"SCF stop reason=both iteration={len(decisions)} energy=passed"
    assert stop in plain and stop in detailed
    explicit = run(solver, solver_inputs(24, tolerance=1e-5, detailed_scf=True, stopping_mode="joint"), launch)
    assert stop in explicit and report_values(explicit)["stopping_mode"] == "joint"
    assert [(state / f"sweep.{ext}").read_bytes() for ext in ("wfn", "mix")] == default_files
    twice = run(solver, solver_inputs(24, tolerance=1e-5, detailed_scf=True, stopping_mode="joint2"), launch)
    checks = [line for line in twice.splitlines() if line.startswith("SCF decision iter=")]
    assert len(checks) == len(decisions) + 1 and all("mode=joint2 " in line for line in checks)
    assert "joint=T streak=1" in checks[-2] and "joint=T streak=2" in checks[-1], checks
    assert f"SCF stop reason=both iteration={len(checks)} energy=passed" in twice
    print(f"Default joint exit at {len(decisions)}, explicit joint2 at {len(checks)} with fixture tolerance")
    log = run(solver, scf(2, varied="", mode="joint2"), launch)
    assert "SCF stop reason=frozen iteration=1" in log and "SCF trial iter=" not in log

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
    assert not any(line.startswith("  1s ") for line in log.splitlines())
    assert "    Orbital updates" not in log and "Max orbital error" not in log
    # File input reorthonormalizes the spinor. Allow roundoff from normalization and the recomputed integral.
    assert abs(replay_energy - final_energy) <= 8 * math.ulp(final_energy), (replay_energy, final_energy)
    print(f"Frozen replay dE {replay_energy - final_energy} Eh")

    # Restart from the same file with 1s varied. Compare against the reloaded,
    # renormalized spinor rather than treating the printed SC_error as a defect.
    initial = read_radial_stream(state / "sweep.wfn")[1, -1]
    log, next_energy = solve(1)
    update, = [line.split() for line in log.splitlines() if line.startswith("  1s ")]
    assert float(update[6]) == 0.0
    trial = read_radial_stream(state / "sweep.wfn")[1, -1]
    common = min(len(initial.r), len(trial.r))
    assert initial.r[:common] == trial.r[:common]
    change = math.sqrt(2) * max(
        abs(initial.p[i] - trial.p[i]) + abs(initial.q[i] - trial.q[i]) for i in range(common)
    )
    assert math.isfinite(change)
    print(f"One undamped update from the saved state, weighted change {change}, dE {next_energy - final_energy} Eh")

    if not launcher:
        # Cross the two-digit boundary, then check that a failed run cannot claim old products.
        log, _ = solve(101, mode="fixed")
        assert list(map(int, re.findall(r"Iteration number\s+(\d+)", log))) == list(range(1, 102))
        assert log.count("SCF stop reason=fixed iteration=101 ") == 1
        outputs = [state / "sweep.mix", state / "sweep.wfn"]
        saved_files = [path.read_bytes() for path in outputs]
        for key, invalid in (
            ("working_tolerance", solver_inputs(24, tolerance=0.0)),
            ("stopping_mode", scf(1, mode="invalid")),
            ("orbital_damping", scf(1, orbital_damping="fixed=1")),
        ):
            write_config(launch, invalid)
            failed = subprocess.run(solver, stdin=subprocess.DEVNULL, cwd=launch, capture_output=True,
                                    text=True, timeout=30, check=False)
            assert failed.returncode != 0 and f"mcdhf.{key}" in failed.stderr, failed
            assert "[Output]" not in failed.stdout and "Calculation Completed" not in failed.stdout
            assert [path.read_bytes() for path in outputs] == saved_files


def check_snapshots(state: Path, launch: Path, solver: list[str], plan: str, baseline: str) -> None:
    write_config(launch, plan)
    directory = state.parent / "snapshots"
    directory.mkdir()
    outputs = [state / "sweep.wfn", state / "sweep.mix", state / "sweep.rmcdhf.summary"]
    original = [path.read_bytes() for path in outputs[:2]]

    def execute(*, reject: bool = False, **settings: str) -> str:
        process = subprocess.run(
            solver, cwd=launch, stdin=subprocess.DEVNULL, text=True, capture_output=True,
            env={**os.environ, **settings}, timeout=60, check=False,
        )
        log = process.stdout + process.stderr
        if reject:
            assert process.returncode and "SCF field index=" not in log, log[-1500:]
        elif process.returncode:
            raise RuntimeError(log[-2400:])
        else:
            check_diagnostics(log)
        return log

    capture = execute(RELATOM_SCF_CAPTURE=str(directory))
    listed = capture.split("[Output]\n")[1].replace("\n" + " " * 20, "")
    for suffix in ("wfn", "mix", "context", "ready"):
        assert f"{directory}/sweep-<iteration>.{suffix}" in listed, listed
    assert "Capture directory" not in baseline
    assert [path.read_bytes() for path in outputs[:2]] == original
    assert [line for line in capture.splitlines() if line.startswith("SCF decision ")] == [
        line for line in baseline.splitlines() if line.startswith("SCF decision ")
    ]
    assert len(list(directory.glob("*.ready"))) == 4
    assert [(directory / f"sweep-3.{ext}").read_bytes() for ext in ("wfn", "mix")] == original
    raw = [line for line in capture.splitlines() if line.startswith("SCF raw ")]
    assert "SCF gram " in capture and "SCF sample " in capture and "SCF sample " not in baseline
    assert len(raw) >= 6 and "SCF projection " in capture and "SCF trim " in capture
    for line in raw:
        values = {key: float(value) for key, value in re.findall(r"(\w+)=\s*(\S+)", line)}
        assert math.sqrt(values["q"]) * (abs(values["dp"]) + abs(values["dq"])) == values["error"]
        for component in ("p", "q"):
            assert math.isclose(values[f"d{component}"], values[f"scale_{component}"] + values[f"shape_{component}"],
                                abs_tol=1e-14)

    def fields(log: str) -> list[str]:
        return sorted(line for line in log.splitlines() if line.startswith(("SCF field ", "SCF multiplier pair=", "SCF density ")))

    expected = fields(capture)
    assert len(expected) > 2 and any("pair=" in line for line in expected)
    files = {path: path.read_bytes() for path in [*outputs, *directory.iterdir()]}
    for iteration, order in ((3, "forward"), (0, "forward"), (3, "reverse")):
        log = execute(RELATOM_SCF_REPLAY=str(directory / f"sweep-{iteration}"), RELATOM_SCF_ORDER=order)
        assert "[Output]" not in log
        assert "Iteration number" not in log and "SCF trial " not in log
        if iteration == 3:
            assert fields(log) == expected
        else:
            assert fields(log) and fields(log) != expected
    assert all(path.read_bytes() == content for path, content in files.items())
    def records(report: str, prefix: str) -> list[dict[str, str]]:
        return [dict(re.findall(r"(\w+)=\s*(\S+)", line)) for line in report.splitlines() if line.startswith(prefix)]

    stem = directory / "sweep-3"
    forward = execute(RELATOM_SCF_ASSESS=str(stem))
    reverse = execute(RELATOM_SCF_ASSESS=str(stem), RELATOM_SCF_ORDER="reverse")
    for report in (forward, reverse):
        assert "SCF assessment complete" in report and "Quality unavailable" not in report
        assert "Iteration number" not in report and "SCF trial " not in report
        assert fields(report) == expected
    assert sorted(x for x in forward.splitlines() if x.startswith("Quality ")) == sorted(
        x for x in reverse.splitlines() if x.startswith("Quality ")
    )
    roots = records(forward, "Quality root ")
    production = records(capture, "SCF residual iter=3 ")
    assert len(roots) == len(production) == 2
    block, = read_stream(stem.with_suffix(".mix"), state / "sweep_desc.parquet")
    metadata, = records(forward, "Quality block ")
    # Both eigenvectors of the 2 by 2 symmetric block are present.
    assert math.isclose(float(metadata["frobenius"]), math.hypot(*block.energies), rel_tol=1e-13)
    assert math.isclose(float(metadata["weighted_energy"]), (2*block.energies[0]+block.energies[1])/3, rel_tol=1e-14)
    assert math.isclose(float(metadata["weighted_mu"]), float(metadata["weighted_energy"]), rel_tol=1e-14)
    for i, (root, saved) in enumerate(zip(roots, production, strict=True)):
        assert root["root"] == saved["root"] and root["residual"] == saved["residual"]
        assert float(root["energy"]) == block.energies[i]
        assert 0 <= float(root["relative"]) < 1e-13
    defects = records(forward, "Quality defect ")
    assert {(x["index"], x["source"], x["kind"]) for x in defects} == {
        (i, source, kind) for i in ("1", "2") for source in ("stored", "estimated") for kind in ("discrete", "derivative")
    }
    for row in defects:
        assert math.isclose(float(row["relative"]), float(row["magnitude"])/float(row["scale"]))
        assert int(row["first"]) <= int(row["peak_p"]) <= int(row["last"])
        assert int(row["first"]) <= int(row["peak_q"]) <= int(row["last"])
    assert all(int(x["first"]) == 6 for x in defects if x["kind"] == "discrete")
    origins = records(forward, "Quality origin ")
    assert len(origins) == 4
    assert all(math.isfinite(float(x[f"d{c}{j}"])) for x in origins for c in "pq" for j in range(2, 7))
    joins = records(forward, "Quality boundary ")
    assert len(joins) == 2
    for join in joins:
        assert 3 < int(join["match"]) < int(join["trial_last"]) <= int(join["grid_last"])
        assert float(join["trial_end_q"]) == 0
        assert float(join["jump_q"]) == float(join["inward_q"])-float(join["outward_q"])
    points = records(forward, "Quality fixed_point ")
    assert len(points) == 2
    assert all(0 < float(x["eta"]) < float(x["normalized_l2"]) and x["partners"] == "1" for x in points)

    eta = records(forward, "Quality eta ")
    assert len(eta) == len(records(forward, "Quality trial_peak ")) == len(points)
    for row, point, join in zip(eta, points, joins, strict=True):
        assert row["index"] == point["index"] == join["index"]
        assert row["full"] == point["eta"]
        assert math.isclose(math.hypot(float(row["interior"]), float(row["tail"])), float(row["full"]), rel_tol=1e-12)
        assert 1 < int(row["cut_last"]) <= int(row["union_last"])
        assert 0 <= float(row["cut"]) < math.inf
        assert int(row["missing_trial"]) == max(0, int(join["saved_last"]) - int(join["trial_last"]))

    # Move just one eigenvalue in a coherent disposable copy, leaving H,
    # occupations, C and orbitals unchanged. The Rayleigh residual must stay small.
    changed = state.parent / "changed"
    shutil.copytree(directory, changed)
    altered = changed / "sweep-3"
    context = altered.with_suffix(".context")
    lines = context.read_text().splitlines()
    energies = list(map(float, lines[-1].split()))
    energies[0] += 0.125
    lines[-1] = " ".join(map(str, energies))
    mixing = altered.with_suffix(".mix")
    payload = bytearray(mixing.read_bytes())
    struct.pack_into("<d", payload, 112+48+8, float(lines[-2])+energies[0])
    mixing.write_bytes(payload)
    lines[2] = hashlib.sha256(payload).hexdigest()
    context.write_text("\n".join(lines)+"\n")
    altered.with_suffix(".ready").write_text(hashlib.sha256(context.read_bytes()).hexdigest()+"\n")
    changed_report = execute(RELATOM_SCF_ASSESS=str(altered))
    first, second = records(changed_report, "Quality root ")
    assert math.isclose(float(first["residual"]), 0.125, abs_tol=1e-12)
    assert math.isclose(float(first["delta_mu"]), -0.125, abs_tol=1e-12)
    assert float(first["rayleigh_residual"]) < 1e-12 and second == roots[1]
    assert records(changed_report, "Quality fixed_point ") == points
    assert records(changed_report, "Quality defect ") == defects
    assert all(path.read_bytes() == content for path, content in files.items())
    print("SCF assessment matched production roots, both radial probes and perturbed eigenvalue")
    for extension in ("mix", "wfn", "ready", "context"):
        target = directory / f"sweep-3.{extension}"
        target.write_bytes(files[directory / f"sweep-0.{extension}"])
        execute(reject=True, RELATOM_SCF_REPLAY=str(directory / "sweep-3"))
        target.write_bytes(files[target])
    execute(reject=True, RELATOM_SCF_REPLAY="")
    execute(reject=True, RELATOM_SCF_REPLAY=str(directory / "sweep-3"), RELATOM_SCF_CAPTURE=str(directory))
    assert all(path.read_bytes() == content for path, content in files.items())
    print(f"SCF snapshot forward/reverse match, {len(expected)} field and constraint records")


def point_origin(root: Path, binaries: Path) -> None:
    nucleus = NUCLEUS.replace("nuclear_mass_number = 20", "nuclear_mass_number = 0")
    point = "\n".join(x for x in nucleus.splitlines() if "fermi_" not in x) + "\n"
    state, launch, solver = prepare(root, binaries, [], two_roots=True, nucleus=point)
    directory = state.parent / "point"
    directory.mkdir()
    write_config(launch, scf(3, varied="1s 2s", weights=(2, 1), mode="fixed"))
    run_capture = {"RELATOM_SCF_CAPTURE": str(directory)}
    run_check = {"RELATOM_SCF_ASSESS": str(directory / "sweep-3")}
    for settings in (run_capture, run_check):
        proc = subprocess.run(solver, cwd=launch, env={**os.environ, **settings}, stdin=subprocess.DEVNULL,
                              text=True, capture_output=True, timeout=60, check=False)
        assert proc.returncode == 0, proc.stdout[-1800:] + proc.stderr
        check_diagnostics(proc.stdout + proc.stderr)
    assert proc.stdout.count("nuclear_parameters=0 fallback=F") == 4
    assert "SCF assessment complete" in proc.stdout


def replay_two_roots(root: Path, binaries: Path, launcher: list[str]) -> None:
    state, launch, solver = prepare(root, binaries, launcher, two_roots=True)
    initial = (state / "sweep.initial.wfn").read_bytes()
    reference: list[tuple[float, tuple[float, ...]]] = []
    for frozen in (False, True):
        if frozen:
            (state / "sweep.wfn").replace(state / "sweep.initial.wfn")
            (state / "sweep.mix").unlink()
        log = run(solver, scf(1 if frozen else 3, varied="" if frozen else "1s 2s", weights=(2, 1)), launch)
        reason = "frozen iteration=1" if frozen else "limit iteration=3"
        assert f"SCF stop reason={reason} " in log
        weights = re.findall(r"Weight =\s*(\S+)", log)
        selected = report_values(log)
        assert selected["levels_by_block"] == ["1 2"] and selected["level_weighting"] == "user"
        assert selected["level_weights"] == [0.666666666667, 0.333333333333]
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

    # Rebuild the reported changes from the unrounded level series. The
    # Diagnostic selection must compose with the numerical policies.
    plan = scf(3, varied="1s 2s", weights=(2, 1), mode="fixed", orbital_damping="relative",
               extra_updates=0, radial_protection="standard")
    log = run(solver, plan, launch)
    assert "SCF stop reason=fixed iteration=3" in log
    assert log.count("Weights of major contributors to ASF:") == 4
    assert log.count("Generalised occupation numbers:") == 4
    assert log.count("  SCF result") == 1 and "Fixed SCF budget completed" in log
    check_snapshots(state, launch, solver, plan, log)
    levels = [line for line in log.splitlines() if line.startswith("SCF level iter=")]
    totals = [line for line in log.splitlines() if line.startswith("SCF energy iter=")]
    assert len(levels) == 8 and len(totals) == 4
    previous: list[float] = []
    for i, line in enumerate(totals):
        fields = dict(re.findall(r"(\w+)=\s*(\S+)", line))
        pair = [dict(re.findall(r"(\w+)=\s*(\S+)", item)) for item in levels[2 * i : 2 * i + 2]]
        assert [int(x["root"]) for x in pair] == [1, 2]
        energies = [float(x["energy"]) for x in pair]
        weights = [float(x["weight"]) for x in pair]
        assert weights == [2 / 3, 1 / 3]
        changes = [x - y for x, y in zip(energies, previous or energies, strict=True)]
        assert changes == [float(x["delta"]) for x in pair]
        weighted = sum(w * abs(v) for w, v in zip(weights, changes, strict=True))
        assert math.isclose(float(fields["abs_weighted"]), weighted)
        assert float(fields["max_root"]) == max(map(abs,changes))
        assert float(fields["max_interval"]) == max(changes) - min(changes)
        previous = energies

    # Use the same initial spinors on both sides of the legacy contrast cutoff.
    (state / "sweep.initial.wfn").write_bytes(initial)
    # Leave both orbitals in method 3. Fixed half damping makes the first
    # continuous 1s trial almost cancel the input spinor before normalization.
    for damping in ("relative", "fixed=0.5"):
        log = run(solver, scf(24, varied="1s 2s", weights=(4, 1), mode="legacy",
                              orbital_damping=damping, radial_protection="guarded"), launch)
        choices = report_values(log)
        assert choices["radial_protection"] == "guarded" and choices["orbital_damping"] == damping
        assert choices["multiplier_policy"] == "smooth" and choices["extra_updates"] == "scaled"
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
            log = run(solver, scf(1, varied="1s 2s", weights=(float(weight), 1),
                                  multiplier_policy=multiplier, orbital_damping="fixed=0",
                                  extra_updates=0, radial_protection="standard"), launch)
            assert "stopping_mode" not in report_values(log) and "SCF decision iter=" not in log
            choices = report_values(log)
            assert choices["multiplier_policy"] == multiplier
            assert choices["orbital_damping"] == "fixed=0" and choices["extra_updates"] == 0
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
        if not args.launcher:
            point_origin(Path(directory) / "point", args.binaries.resolve())

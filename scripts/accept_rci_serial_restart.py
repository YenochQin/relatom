#!/usr/bin/env python3
"""Run and verify serial RCI cold and complete-restart runs against frozen MPI references."""

from __future__ import annotations

import argparse
import fcntl
import hashlib
import json
import os
import re
import shutil
import struct
import subprocess
import sys
import tarfile
import tempfile
import time
import tomllib
from dataclasses import asdict
from pathlib import Path
from typing import Any

import numpy as np
from verify_rci_restart_matrix import ROOTS, Mixing, Residuals, Restart, read_mixing

DENSE_CSF_LIMIT = 2_000
IN_MEMORY_ELEMENT_LIMIT = 268_435_456
ENERGY_ATOL_HA = 1e-10
COEFFICIENT_ATOL = 1e-8
RESIDUAL_TOL = 1e-10
GRAM_TOL = 1e-12
ROWS = re.compile(r"(\d+)\s*\(total\s+(\d+)\s*\)\s+rows read from restart file")
MPI_LAYOUTS = ("mpi1", "mpi4")
STAGES = ("cold", "restart")


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_json(path: Path) -> dict[str, Any]:
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path: Path, data: dict[str, Any]) -> None:
    pending = path.with_suffix(".tmp")
    pending.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    pending.replace(path)


def case_inputs(state: str) -> tuple[str, ...]:
    return ("nucleus.nml", f"{state}.wfn", f"{state}_desc.parquet", f"{state}_header.toml")


def read_case(case: Path) -> tuple[str, str, dict[str, Mixing], dict[str, Any]]:
    manifest_path = case / "case.json"
    manifest = read_json(manifest_path)
    state = manifest["state"]
    if not re.fullmatch(r"[A-Za-z0-9_]{1,80}", state):
        raise ValueError("invalid RCI state name in case.json")
    files = (
        *(f"input/{name}" for name in case_inputs(state)),
        *(f"{stage}/relatom.toml" for stage in STAGES),
        *(f"reference/{layout}.cimix" for layout in MPI_LAYOUTS),
        "reference/mpi_matrix_validation.json",
    )
    for name in files:
        if sha256(case / name) != manifest["sha256"][name]:
            raise ValueError(f"case file does not match its frozen SHA-256: {name}")

    for stage in STAGES:
        plan = tomllib.loads((case / stage / "relatom.toml").read_text(encoding="utf-8"))
        if plan.get("conf") != state or plan["ci-solver"].get("restart", False) is not (stage == "restart"):
            raise ValueError(f"{stage}/relatom.toml does not match the state or restart mode")

    audit = read_json(case / "reference/mpi_matrix_validation.json")
    if audit["passed"] is not True or audit["matrix"]["passed"] is not True:
        raise ValueError("MPI reference report did not pass matrix validation")
    mpi = {key: read_mixing(case / f"reference/{key}.cimix") for key in MPI_LAYOUTS}
    for label, mixing in mpi.items():
        roots = audit["layouts"][label]["roots"]
        if (mixing.basis.sha256 != manifest["sha256"][f"input/{state}_desc.parquet"]
                or asdict(mixing.basis) != audit["basis"]
                or [entry["root"] for entry in roots] != list(ROOTS)
                or [entry["energy_ha"] for entry in roots] != mixing.energies.tolist()
                or not all(entry["passed"] and 0 <= entry["normalized_residual"] <= RESIDUAL_TOL for entry in roots)):
            raise ValueError(f"{label}: reference mixing stream and passing matrix report do not match the case")
    return state, sha256(manifest_path), mpi, audit


def check_stage(data: dict[str, Any], stage: str, case_digest: str, work: Path, state: str, csfs: int) -> None:
    if (data["stage"] != stage or data["exit_code"] != 0 or data["case_sha256"] != case_digest
            or data["storage"] != "disk" or data["rows_total"] != csfs
            or data["rows_read"] != (0 if stage == "cold" else csfs)):
        raise ValueError(f"{stage}.json does not record a completed disk run for this case")
    mixing_path = work / data["evidence_dir"] / f"{state}.cimix"
    if sha256(mixing_path) != data["mixing_sha256"]:
        raise ValueError(f"{mixing_path}: saved mixing stream changed since {stage}")


def run_stage(
    stage: str, rci: Path, work: Path, case: Path, state: str, case_digest: str,
    reference: Mixing, cold: dict[str, Any] | None,
) -> None:
    attempt = Path(tempfile.mkdtemp(prefix=f"{stage}-", dir=work))
    matrix_name = f"{state}.rci.restart"
    binary_digest = sha256(rci)
    if cold is None:
        run = attempt / "calculation"
        run.mkdir()
        for name in case_inputs(state):
            shutil.copyfile(case / "input" / name, run / name)
    else:
        if binary_digest != cold["rci_sha256"]:
            raise ValueError("the complete restart must use the same rci binary as the cold run")
        run = work / cold["calculation_dir"]
        if sha256(run / matrix_name) != cold["matrix_sha256"]:
            raise ValueError("restart matrix has changed since the cold run")

    # An interrupted attempt may leave partial outputs beside the restart matrix.
    # A saved cold run can require an older executable that still writes .cilog.
    outputs = [f"{state}.{extension}" for extension in ("cimix", "cisum")]
    for name in outputs:
        if (run / name).exists():
            (run / name).rename(attempt / f"previous-{name}")
    config = attempt / "relatom.toml"
    shutil.copyfile(case / stage / "relatom.toml", config)
    shutil.copyfile(config, run / "relatom.toml")
    log_path = attempt / "run.log"
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1")
    print(f"Running {stage}. Output goes to {log_path}", flush=True)
    start = time.monotonic()
    with (
        log_path.open("wb") as log,
        subprocess.Popen([rci], cwd=run, env=env, stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT) as child,
    ):
        _, status, usage = os.wait4(child.pid, 0)
        child.returncode = os.waitstatus_to_exitcode(status)
    elapsed = time.monotonic() - start
    for name in outputs:
        if (run / name).is_file():
            (run / name).rename(attempt / name)
    if child.returncode != 0:
        raise ValueError(f"serial {stage} failed with exit code {child.returncode}. See {log_path}")

    summary = (attempt / f"{state}.cisum").read_text(errors="replace")
    csfs = reference.basis.csfs
    rows_expected = 0 if cold is None else csfs
    rows = [(int(read), int(total)) for read, total in ROWS.findall(summary)]
    if "matrix stored on disc" not in summary or rows != [(rows_expected, csfs)]:
        raise ValueError(f"{stage} should report disk storage and {rows_expected}/{csfs} restart rows. See {attempt}")
    mixing_path = attempt / f"{state}.cimix"
    if read_mixing(mixing_path).basis != reference.basis:
        raise ValueError(f"{mixing_path}: serial basis differs from the verified MPI basis")
    matrix = run / matrix_name
    matrix_digest = sha256(matrix)
    if cold is not None and matrix_digest != cold["matrix_sha256"]:
        raise ValueError(f"complete restart modified the saved matrix. See {attempt}")
    write_json(work / f"{stage}.json", {
        "stage": stage, "case_sha256": case_digest, "rci_sha256": binary_digest, "exit_code": child.returncode,
        "elapsed_seconds": elapsed, "storage": "disk", "rows_read": rows_expected, "rows_total": csfs,
        "peak_rss_bytes": usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024),
        "calculation_dir": str(run.relative_to(work)), "evidence_dir": attempt.name,
        "matrix_sha256": matrix_digest, "matrix_bytes": matrix.stat().st_size, "mixing_sha256": sha256(mixing_path),
    })


def compare_mixing(current: Mixing, reference: Mixing) -> dict[str, Any]:
    gap = float(current.energies[1] - current.energies[0])
    ref_gap = float(reference.energies[1] - reference.energies[0])
    gap_difference = abs(gap - ref_gap)
    roots = []
    for index, root in enumerate(ROOTS):
        vector, ref_vector = current.coefficients[index], reference.coefficients[index]
        overlap = float(np.dot(vector, ref_vector))
        difference = vector - (ref_vector if overlap >= 0 else -ref_vector)
        worst = int(np.argmax(np.abs(difference)))
        coefficient_error = abs(float(difference[worst]))
        energy_error = abs(float(current.energies[index] - reference.energies[index]))
        roots.append({
            "root": root, "abs_energy_difference_ha": energy_error, "raw_overlap": overlap,
            "phase_aligned_max_abs_coefficient_difference": coefficient_error,
            "phase_aligned_l2_coefficient_difference": float(np.linalg.norm(difference)), "max_difference_csf": worst + 1,
            "passed": energy_error <= ENERGY_ATOL_HA and coefficient_error <= COEFFICIENT_ATOL,
        })
    return {
        "gap_ha": gap, "reference_gap_ha": ref_gap, "abs_gap_difference_ha": gap_difference,
        "roots": roots, "passed": gap_difference <= ENERGY_ATOL_HA and all(root["passed"] for root in roots),
    }


def verify(work: Path, state: str, case_digest: str, mpi: dict[str, Mixing], audit: dict[str, Any]) -> bool:
    basis = mpi["mpi1"].basis
    phases = {stage: read_json(work / f"{stage}.json") for stage in STAGES}
    for stage, data in phases.items():
        check_stage(data, stage, case_digest, work, state, basis.csfs)
    cold, warm = (phases[stage] for stage in STAGES)
    matrix = work / cold["calculation_dir"] / f"{state}.rci.restart"
    if (cold["calculation_dir"] != warm["calculation_dir"] or cold["rci_sha256"] != warm["rci_sha256"]
            or cold["matrix_sha256"] != warm["matrix_sha256"] or sha256(matrix) != cold["matrix_sha256"]):
        raise ValueError("the cold and complete-restart runs do not share the same saved matrix and binary")

    serial = {
        stage: read_mixing(work / data["evidence_dir"] / f"{state}.cimix") for stage, data in phases.items()
    }
    if any(mixing.basis != basis for mixing in serial.values()):
        raise ValueError("the serial and MPI mixing streams have different basis identities")
    residuals = {stage: Residuals(mixing) for stage, mixing in serial.items()}
    print(f"Streaming serial matrix for both stages: {matrix}", flush=True)
    with matrix.open("rb", buffering=1 << 20) as stream:
        reader = Restart(matrix, stream, basis, 1, mpi=False)
        for row in range(1, basis.csfs + 1):
            columns, values = reader.read_row(row)
            for residual in residuals.values():
                residual.accumulate(row, columns, values)
        if stream.read(1):
            reader.fail("unexpected data after the final matrix row")

    # This is the serial solver's default storage estimate, in real64 element equivalents.
    serial_estimate = reader.entries + (reader.entries + 1) // 2 + basis.csfs + 1
    default_disk = basis.csfs > DENSE_CSF_LIMIT and serial_estimate > IN_MEMORY_ELEMENT_LIMIT
    numerics = {stage: residual.report(RESIDUAL_TOL) for stage, residual in residuals.items()}
    comparisons = {"restart_vs_cold": compare_mixing(serial["restart"], serial["cold"])}
    for stage, mixing in serial.items():
        comparisons.update({f"{stage}_vs_{layout}": compare_mixing(mixing, other) for layout, other in mpi.items()})
    passed = (
        default_disk and all(result["passed"] for result in comparisons.values())
        and all(result["max_abs_gram_error"] <= GRAM_TOL and all(root["passed"] for root in result["roots"])
                for result in numerics.values())
    )
    report = {
        "passed": passed, "basis": asdict(basis), "case_sha256": case_digest,
        "tolerances": {"energy_and_gap_atol_ha": ENERGY_ATOL_HA, "coefficient_atol": COEFFICIENT_ATOL,
                       "normalized_residual": RESIDUAL_TOL, "gram_error": GRAM_TOL},
        "serial_matrix": {
            "sha256": cold["matrix_sha256"], "bytes": cold["matrix_bytes"], "rows": reader.rows,
            "stored_elements": reader.entries, "default_disk_predicted": default_disk,
            "estimated_in_memory_elements": serial_estimate, "in_memory_element_limit": IN_MEMORY_ELEMENT_LIMIT,
            "dense_csf_limit": DENSE_CSF_LIMIT, "settings_sha256": reader.settings_sha256,
            "mpi_stored_elements": audit["matrix"]["compared_elements"],
        },
        "stages": phases, "serial_numerics": numerics, "comparisons": comparisons,
        "mpi_references": {key: {"roots": audit["layouts"][key]["roots"],
                                 "matrix_frobenius_norm_ha": audit["layouts"][key]["matrix_frobenius_norm_ha"]}
                           for key in MPI_LAYOUTS},
    }
    provenance = work / "rci_build.json"
    build_info = read_json(provenance) if provenance.is_file() else None
    if build_info is not None:
        if build_info["rci_sha256"] != cold["rci_sha256"]:
            raise ValueError("the recorded build provenance and the serial run executable differ")
        report["rci_build"] = build_info
    write_json(work / "serial_validation.json", report)
    pending_bundle = work / "serial_results.tar.gz.tmp"
    with tarfile.open(pending_bundle, "w:gz") as bundle:
        for name in ("serial_validation.json", "cold.json", "restart.json"):
            bundle.add(work / name, arcname=name)
        if build_info is not None:
            bundle.add(provenance, arcname=provenance.name)
            bundle.add(work / build_info["build_log"], arcname="suite_build.log")
        for stage, data in phases.items():
            evidence_dir = work / data["evidence_dir"]
            for name in ("relatom.toml", "run.log", f"{state}.cimix", f"{state}.cisum"):
                bundle.add(evidence_dir / name, arcname=f"{stage}/{name}")
    pending_bundle.replace(work / "serial_results.tar.gz")
    print(f"{'Passed' if passed else 'Failed'}: {work / 'serial_validation.json'}", flush=True)
    return passed


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-dir", type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--rci", type=Path, help="serial RCI executable from the default production build")
    parser.add_argument("--stage", choices=("all", *STAGES, "verify"), default="all")
    args = parser.parse_args()
    if args.stage != "verify" and args.rci is None:
        parser.error("--rci is required when running a calculation")
    try:
        case, work = args.case_dir.resolve(), args.work_dir.resolve()
        state, case_digest, mpi, audit = read_case(case)
        work.mkdir(parents=True, exist_ok=True)
        with (work / ".lock").open("a") as lock, np.errstate(over="raise", invalid="raise"):
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            for stage in STAGES:
                if args.stage not in (stage, "all"):
                    continue
                rci = args.rci.resolve(strict=True)
                if not rci.is_file() or not os.access(rci, os.X_OK):
                    raise ValueError(f"not an executable file: {rci}")
                if (work / f"{stage}.json").exists():
                    saved = read_json(work / f"{stage}.json")
                    check_stage(saved, stage, case_digest, work, state, mpi["mpi1"].basis.csfs)
                    if sha256(rci) != saved["rci_sha256"]:
                        raise ValueError(f"{stage} used a different rci binary. Choose a new work directory.")
                    print(f"Using completed {stage} result in {work / saved['evidence_dir']}", flush=True)
                    continue
                cold = None
                if stage == "restart":
                    cold = read_json(work / "cold.json")
                    check_stage(cold, "cold", case_digest, work, state, mpi["mpi1"].basis.csfs)
                run_stage(stage, rci, work, case, state, case_digest, mpi["mpi1"], cold)
            if args.stage in ("all", "verify"):
                return 0 if verify(work, state, case_digest, mpi, audit) else 1
    except BlockingIOError:
        parser.exit(2, f"{parser.prog}: another process is using {args.work_dir}\n")
    except (OSError, ValueError, KeyError, struct.error, FloatingPointError) as error:
        parser.exit(2, f"{parser.prog}: {error}\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

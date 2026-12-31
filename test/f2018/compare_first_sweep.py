"""Compare fixed one-sweep runs, including complete records and diagnostics.

The supplied builds must have matching compiler, math library and options.
Binary hashes record identity; they do not independently certify provenance.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import struct
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rmcdhf"))
from compare_rwfn import read_radial_stream
from mixing_stream import read_stream
from native_fixture import descriptors
from relatom_config import config, write_config
from test_angular_sparse_storage import parse_file

NUCLEUS = (
    "&isodata\n    nuclear_charge = 10\n    nuclear_mass_number = 20\n"
    "    fermi_diffuseness_fm = 0.52338755531043146\n    fermi_half_density_radius_fm = 3.0\n"
    "    nuclear_mass_u = 0\n    nuclear_spin = 0\n"
    "    nuclear_magnetic_dipole_moment = 0\n    nuclear_electric_quadrupole_moment = 0\n/\n"
)
CSF = "Core subshells:\n\nPeel subshells:\n  1s\nCSF(s):\n  1s ( 2)\n\n         0+\n"
BINARY_FILES = {"sweep.initial.wfn", "sweep.wfn", "sweep.mix", "sweep.spin-angular"}
NATIVE_TEXT_FILES = {"sweep.rmcdhf.summary"}
INPUT_FILES = ("nucleus.nml", "sweep_header.toml", "sweep_desc.parquet")
THREADS = {"OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_DYNAMIC": "FALSE"}
# Only these anchored, complete metadata records may differ. Scientific lines,
# warnings, stopping messages, iteration counts and runtime diagnostics stay.
METADATA = (
    r"\s*Date \(Yr/Mon/Day\): \d{4}/\d{2}/\d{2}\s*",
    r"\s*Time \(Hr/Min/Sec\): \d{2}/\d{2}/\d{2}\.\d+\s*",
    r"\s*Zone: [+-]\d{4}\s*",
)
RUN_TIMESTAMP = re.compile(r"(Date and Time:|Finish Date and Time:|Start Calculation ?:|Calculation Completed :) "
                           r"\d{4}-\d{2}-\d{2} "
                           r"\d{2}:\d{2}:\d{2}\.\d{3} [+-]\d{4}")


def solver_inputs(iteration_limit: int, *, step: float = 0.05, tolerance: float | None = 1.5625e-8,
                  **overrides: object) -> str:
    """One frozen plan for the estimator, angular generator and one-root EOL solver."""
    settings: dict[str, object] = {
        "levels_by_block": ["1"], "varied_orbitals": "1s", "max_iterations": iteration_limit,
        "grid.radial_grid_scale": 2e-7, "grid.transformed_grid_step": step,
        "grid.asymptotic_grid_step": 0.0, "grid.radial_point_count": 590,
    }
    if tolerance is not None:
        settings["working_tolerance"] = tolerance
    settings.update(overrides)
    return config("sweep", "mcdhf", **settings) + '[spin-angular]\n[wfn-estimator]\nnew_add_method = "thomas-fermi"\n'


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def normalize(text: str) -> str:
    result: list[str] = []
    wall_time = False
    for line in text.splitlines(keepends=True):
        timestamp = RUN_TIMESTAMP.fullmatch(line.rstrip("\n"))
        if re.fullmatch(r"Wall time: \d+ seconds\n?", line):
            result.append("Wall time: <wall seconds>\n")
        elif wall_time and re.fullmatch(r"\s*\d+ seconds\s*", line):
            result.append("<wall seconds>\n")
        elif timestamp:
            label = {"Start Calculation:": "Date and Time:", "Start Calculation :": "Date and Time:",
                     "Calculation Completed :": "Finish Date and Time:"}.get(timestamp[1], timestamp[1])
            result.append(f"{label} <date/time metadata>\n")
        elif any(re.fullmatch(pattern, line) for pattern in METADATA):
            result.append("<date/time metadata>\n")
        else:
            result.append(line)
        wall_time = line.strip() == "Wall time:"
    return "".join(result)


def check_diagnostics(text: str) -> None:
    if re.search(r"(?<![A-Za-z])(?:NaN|[+-]?Inf(?:inity)?)(?![A-Za-z])", text, re.I):
        raise ValueError("Nonfinite diagnostic")
    if re.search(r"Fortran runtime error|ERROR STOP|IEEE_(?:INVALID|ZERO|OVERFLOW)_FLAG", text, re.I):
        raise ValueError("Runtime failure diagnostic")


def run(binary: Path, program: str, work: Path) -> dict[str, object]:
    try:
        result = subprocess.run([str(binary)], stdin=subprocess.DEVNULL, text=True, capture_output=True,
                                cwd=work, env=os.environ | THREADS, timeout=90, check=False)
    except subprocess.TimeoutExpired as error:
        for name, data in (("stdout", error.stdout), ("stderr", error.stderr)):
            (work / f"{program}.{name}.log").write_bytes(data.encode() if isinstance(data, str) else data or b"")
        raise RuntimeError(f"{binary.name} timed out: {work}") from error
    for name, data in (("stdout", result.stdout), ("stderr", result.stderr)):
        (work / f"{program}.{name}.log").write_text(data)
    for data in (result.stdout, result.stderr):
        check_diagnostics(data)
    if result.returncode:
        raise RuntimeError(f"{binary.name} exited {result.returncode}: {work}")
    combined = result.stdout + result.stderr
    marker = {"wfn-estimator": "wfn-estimator", "spin-angular": "RANGULAR", "mcdhf": "RMCDHF"}[program]
    if f"{marker}: Execution complete." not in combined and not re.search(
        r"^Calculation Completed : .+\nWall time: (?:\d+ seconds|unavailable)$", combined, re.M
    ):
        raise ValueError(f"{binary.name}: missing completion marker")
    if program == "mcdhf":
        if re.findall(r"Iteration number\s+(\d+)", combined) != ["1"]:
            raise ValueError("Expected exactly one SCF iteration")
        # The current driver prints both the legacy warning and the detailed
        # limit message for the same stop. Neither may be duplicated.
        legacy = combined.count("Maximum iterations in SCF Exceeded.")
        detailed = combined.count("Self-consistent field did not converge within maximum_scf_iterations")
        stops = re.findall(r"^SCF stop reason=(\S+) iteration=(\d+)", combined, re.MULTILINE)
        if (legacy, detailed) not in {(1, 0), (0, 1), (1, 1)} or "Converged after" in combined:
            raise ValueError("Expected the fixed one-iteration limit, not a convergence claim")
        if stops and stops != [("limit", "1")]:
            raise ValueError(f"Unexpected SCF stop: {stops}")
    return {"returncode": result.returncode, "stdout": normalize(result.stdout), "stderr": normalize(result.stderr)}


def check_binary_files(work: Path) -> dict[str, Path]:
    paths = {name: work / name for name in BINARY_FILES}
    basis_id = sha256((work / "sweep_desc.parquet").read_bytes())
    for name in BINARY_FILES:
        path = paths[name]
        if not path.is_file() or not path.stat().st_size:
            raise ValueError(f"Missing/empty required output: {name}")
        if name == "sweep.spin-angular":
            shard = parse_file(path)
            header = shard["header"]
            if header["basis"].decode("ascii") != basis_id or (header["csf_count"], header["rank_count"]) != (1, 1):
                raise ValueError(f"Incorrect angular basis identity: {name}")
        if path.suffix == ".wfn":
            orbitals = read_radial_stream(path)
            if set(orbitals) != {(1, -1)}:
                raise ValueError(f"Unexpected orbital identity: {name}")
            orbital = orbitals[1, -1]
            if not orbital.r or not all(math.isfinite(v) for v in (orbital.energy, *orbital.r, *orbital.p, *orbital.q)):
                raise ValueError(f"Nonfinite/empty orbital: {name}")
        if name == "sweep.mix":
            block, = read_stream(path, work / "sweep_desc.parquet")
            if (block.csf_count, block.roots, block.two_j, block.parity) != (1, [1], 0, 1):
                raise ValueError("Wrong mixing block or root identity")
            values = block.energies + list(struct.unpack("<d", block.coefficients))
            if not all(map(math.isfinite, values)):
                raise ValueError("Nonfinite mixing coefficients/energy")
    return paths


def prepare_inputs(work: Path) -> dict[str, str]:
    work.mkdir()
    (work / "nucleus.nml").write_text(NUCLEUS)
    source = work / "sweep.c"
    source.write_text(CSF)
    descriptors(source)
    return {name: sha256((work / name).read_bytes()) for name in INPUT_FILES}


def exercise(bindir: Path, solver: str, work: Path, inputs: Path, input_hashes: dict[str, str]) -> dict:
    work.mkdir(parents=True)
    for name in INPUT_FILES:
        shutil.copyfile(inputs / name, work / name)
    runs = {}
    write_config(work, solver_inputs(1))
    for binary in ("wfn-estimator", "spin-angular", solver):
        runs[binary] = run(bindir / binary, binary, work)
    binaries = check_binary_files(work)
    texts = {}
    for name in sorted(NATIVE_TEXT_FILES):
        path = work / name
        if not path.is_file():
            raise ValueError(f"Missing scientific text output: {name}")
        text = path.read_text()
        check_diagnostics(text)
        texts[name] = normalize(text)
    if any(sha256((work / name).read_bytes()) != digest for name, digest in input_hashes.items()):
        raise ValueError(f"Production input changed: {work}")
    expected = {path.name for path in binaries.values()} | NATIVE_TEXT_FILES | set(INPUT_FILES)
    for binary in runs:
        expected |= {"relatom.toml", f"{binary}.stdout.log", f"{binary}.stderr.log"}
    actual = {p.name for p in work.iterdir()} - {"sweep.spin-angular.lock"}
    if actual != expected:
        raise ValueError(f"Unexpected output inventory: missing={expected-actual}, extra={actual-expected}")
    hashes = {}
    for name, path in binaries.items():
        data = path.read_bytes()
        if name == "sweep.spin-angular":
            # parse_file already validated the matching header and footer generations.
            data = data[:104] + data[112:-16] + data[-8:]
        hashes[name] = sha256(data)
    return {"hashes_excluding_generation": hashes, "runs": runs, "scientific_text": texts}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference-bindir", type=Path, required=True)
    parser.add_argument("--candidate-bindir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--solvers", nargs="+", choices=("mcdhf",), default=["mcdhf"],
                        help="Compare the serial mcdhf solver")
    args = parser.parse_args()
    output = args.output.resolve()
    reference, candidate = args.reference_bindir.resolve(), args.candidate_bindir.resolve()
    if reference == candidate:
        parser.error("Reference and candidate must be independent build directories")
    output.mkdir(parents=True, exist_ok=False)
    report: dict = {"status": "running", "solvers": args.solvers, "full_serial_scope": "mcdhf" in args.solvers,
                    "threads": THREADS, "results": {}}
    try:
        inputs = output / "inputs"
        input_hashes = prepare_inputs(inputs)
        report["inputs"] = input_hashes | {
            "sweep.c": sha256(CSF.encode()), "relatom.toml": sha256(solver_inputs(1).encode())
        }
        report["executables"] = {
            side: {name: sha256((bindir / name).read_bytes()) for name in ["wfn-estimator", "spin-angular", *args.solvers]}
            for side, bindir in (("reference", reference), ("candidate", candidate))}
        for solver in args.solvers:
            old = exercise(reference, solver, output / solver / "reference", inputs, input_hashes)
            new = exercise(candidate, solver, output / solver / "candidate", inputs, input_hashes)
            report["results"][solver] = {"reference": old, "candidate": new, "equal": old == new}
            if old != new:
                raise ValueError(f"Scientific output/diagnostic difference for {solver}")
            print(f"{solver}: four binary outputs (excluding angular generation) and all scientific text/diagnostics match")
        report["status"] = "passed"
        return 0
    except (OSError, RuntimeError, ValueError, struct.error) as error:
        report.update(status="failed", error=str(error))
        print(str(error), file=sys.stderr)
        return 1
    finally:
        (output / "comparison.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    sys.exit(main())

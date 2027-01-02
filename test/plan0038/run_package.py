"""Build the bundled tree, then run only the suites selected by the operator."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SUITE = ROOT / "suite"
APP_TARGETS = ["spin-angular", "ci-solver", "mcdhf", "hyperfine", "isotope"]
EXTRA = [
    "isotope-line-shift",
    "wfn-estimator",
    "ci-solver_diag",
    "ci-solver_mpi_diag",
    "mcdhf_mpi_diag",
    "spin-angular_diag",
    "spin-angular_mpi_diag",
]
PROBES = [
    "test.binary_writer",
    "test.binary_reader",
    "test.ci_counts",
    "test.ci_counts_mpi",
    "test.ci_row_contract",
    "test.f2018_ci-solver_matrix_summary",
    "test.f2018_rk_count",
    "test.f2018_breit_tables",
    "test.f2018_breit_tables_mpi",
    "test.f2018_rci_restart_position",
]
CONTRACTS = [
    "binary_stream_writer",
    "ci_capacity",
    "ci_compare_runs",
    "ci_counts",
    "ci_counts_overflow",
    "ci_counts_mpi",
    "ci_row_contract",
    "ci_diagonal_missing",
    "ci_diagonal_duplicate",
    "ci-solver_restart_serial",
    "ci-solver_restart_mpi_[124]",
    "ci-solver_matrix_reuse",
    "cross_basis_interrupted_retry",
    "spin-angular_lbl_reuse",
    "f2018_ci-solver_matrix_summary",
    "f2018_rk_count",
    "f2018_rci_restart_position",
    "f2018_breit_tables(_mpi)?",
]


def run(cmd: list[str], log: Path) -> int:
    print("+", *cmd, flush=True)
    with log.open("w", encoding="utf-8") as out:
        proc = subprocess.Popen(
            cmd,
            cwd=ROOT,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            errors="replace",
        )
        if proc.stdout is None:
            raise RuntimeError("missing program output")
        for line in proc.stdout:
            out.write(line)
            if not line.startswith("[ "):
                print(line, end="", flush=True)
    return proc.wait()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=4)
    parser.add_argument(
        "--a11", action="store_true", help="only the single-J multi-source regression"
    )
    parser.add_argument(
        "--full",
        action="store_true",
        help="extended regression, A11, contracts and both isolated Davidson branches",
    )
    parser.add_argument(
        "--workflows-root",
        type=Path,
        help="optional local checkout for the archive fixture",
    )
    parser.add_argument(
        "--davidson",
        choices=("memory", "disk"),
        help="isolated 53-CSF solver branch build and regression",
    )
    parser.add_argument("--build-only", action="store_true")
    parser.add_argument("--no-build", action="store_true")
    parser.add_argument(
        "--retry-lbl",
        action="store_true",
        help="build the missing LBL diagnostic in an existing build and run only spin-angular_lbl_reuse",
    )
    parser.add_argument(
        "--contracts",
        action="store_true",
        help="also run CTest contract fixtures with up to 4 MPI ranks",
    )
    parser.add_argument("--work", type=Path, default=ROOT / "work")
    parser.add_argument(
        "--reader",
        type=Path,
        default=Path(os.getenv("RUST_READER_LIB", ROOT / "lib/libcsf_descriptor.a")),
    )
    parser.add_argument(
        "--rcsfs",
        type=Path,
        default=Path(os.getenv("RCSFS_TEST_CLI", ROOT / "lib/rcsfs")),
    )
    args, other = parser.parse_known_args()
    if args.a11 and (
        args.full
        or args.davidson
        or args.retry_lbl
        or args.workflows_root
        or any(
            x.split("=")[0] in {"--input", "--cases", "--extended", "--target-nucleus"}
            for x in other
        )
    ):
        parser.error("--a11 uses its own single-J fixtures")
    if args.full:
        if (
            args.davidson
            or args.build_only
            or args.retry_lbl
            or args.contracts
            or any(
                x.split("=")[0]
                in {"--input", "--target-nucleus", "--cases", "--extended"}
                for x in other
            )
        ):
            parser.error("--full selects the built-in regression suites")
        common = [
            sys.executable,
            str(Path(__file__).resolve()),
            "--jobs",
            str(args.jobs),
            "--work",
            str(args.work),
            "--reader",
            str(args.reader),
            "--rcsfs",
            str(args.rcsfs),
            *other,
        ]
        if args.no_build:
            common.append("--no-build")
        main_args = ["--extended", "--contracts"]
        if args.workflows_root:
            main_args.extend(["--workflows-root", str(args.workflows_root)])
        results = {}
        args.work.mkdir(parents=True, exist_ok=True)
        report = args.work / f"full-{time.time_ns()}.json"
        for name, flags in (
            ("main", main_args),
            ("a11", ["--a11", "--no-build"]),
            ("memory", ["--davidson", "memory"]),
            ("disk", ["--davidson", "disk"]),
        ):
            print("Starting", name, flush=True)
            results[name] = subprocess.run([*common, *flags], check=False).returncode
            report.write_text(json.dumps(results, indent=2))
        print("Exit codes:", report, flush=True)
        raise SystemExit(int(any(results.values())))
    if args.workflows_root:
        other.extend(["--workflows-root", str(args.workflows_root)])

    if args.davidson and (
        args.retry_lbl
        or args.contracts
        or any(x.split("=")[0] in {"--input", "--extended", "--cases"} for x in other)
    ):
        parser.error("--davidson selects its own fixture and build")
    if any(
        x.split("=")[0] in {"--solver-branch", "--bin", "--output", "--reference"}
        for x in other
    ):
        parser.error("reserved internal option")
    if args.jobs <= 0 or args.build_only and args.no_build:
        parser.error("choose a positive build parallelism and one build mode")
    if args.retry_lbl and (args.build_only or args.no_build or args.contracts or other):
        parser.error("--retry-lbl only accepts build settings and an existing --work")
    if "--output" in other or "--reference" in other or "--bin" in other:
        parser.error("use --work to set the output root")
    for record in (ROOT / "SHA256SUMS").read_text().splitlines():
        sha, name = record.split("  ", 1)
        with (ROOT / name).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != sha:
                raise SystemExit(f"Package checksum mismatch: {name}")
    work = args.work.resolve()
    suite = SUITE
    if args.davidson:
        work = work / ("davidson-" + args.davidson)
        suite = work / "suite"
    build = work / "build"
    work.mkdir(parents=True, exist_ok=True)
    folder = work / (time.strftime("%Y%m%d-%H%M%S") + "-" + str(os.getpid()))
    folder.mkdir()
    print("Results:", folder, flush=True)
    for name in ("tmp", "cache"):
        (folder / name).mkdir()
    reader = args.reader.resolve(strict=True)
    rcsfs = args.rcsfs.resolve(strict=True)
    os.environ.update(
        TMPDIR=str(folder / "tmp"),
        PYTHONDONTWRITEBYTECODE="1",
        XDG_CACHE_HOME=str(folder / "cache"),
        RCSFS_TEST_CLI=str(rcsfs),
        RUST_READER_LIB=str(reader),
    )
    fc = shutil.which(os.getenv("FC", "gfortran"))
    if not fc:
        raise SystemExit("Set FC to the GNU Fortran 16 compiler")
    os.environ.update(FC=fc, OMPI_FC=fc)
    lbl_diagnostic = build / "bin/diagnostics/mcdhf_mpi_diag"
    if args.retry_lbl:
        if not (build / "CMakeCache.txt").is_file():
            parser.error("--retry-lbl requires an existing build below --work")
        if run(
            [
                "cmake",
                "--build",
                str(build),
                "--parallel",
                str(args.jobs),
                "--target",
                "mcdhf_mpi_diag",
            ],
            folder / "build-lbl.log",
        ):
            raise SystemExit(f"LBL diagnostic build failed. See {folder}")
        raise SystemExit(
            run(
                [
                    "ctest",
                    "--test-dir",
                    str(build),
                    "--output-on-failure",
                    "--no-tests=error",
                    "-R",
                    "^spin-angular_lbl_reuse$",
                ],
                folder / "contracts-lbl.log",
            )
        )
    if args.davidson and not args.no_build:
        # Change dispatch constants only in the private branch fixture.
        shutil.copytree(SUITE, suite, dirs_exist_ok=True)

        def substitute(path: Path, old: str, new: str) -> None:
            text = path.read_text()
            if text.count(old) != 1:
                raise ValueError(f"unexpected branch fixture in {path}")
            path.write_text(text.replace(old, new))

        for option in ("direct_diagonalization_limit", "initial_submatrix_order"):
            substitute(
                suite / "src/lib/core/solver_dimensions.f90",
                option + " = 2000",
                option + " = 40",
            )
        if args.davidson == "disk":
            for layout in ("serial", "mpi"):
                substitute(
                    suite
                    / "src/apps/ci-solver"
                    / layout
                    / "solve_hamiltonian_blocks.f90",
                    "limit=268435456",
                    "limit=1",
                )
    if not args.no_build:
        config = [
            "cmake",
            "-S",
            str(suite),
            "-B",
            str(build),
            "-DCMAKE_BUILD_TYPE=Release",
            "-DGRASP_FORTRAN_PROFILE=f2018-release",
            "-DGRASP_BUILD_SERIAL_APPS=ON",
            "-DGRASP_ENABLE_MPI=ON",
            "-DBUILD_TESTING=ON",
            "-DRELATOM_BUILD_DIAGNOSTICS=ON",
            "-DGRASP_JJ2LSJ_OPENMP=ON",
            f"-DCMAKE_Fortran_COMPILER={fc}",
            f"-DPython3_EXECUTABLE={sys.executable}",
            f"-DRUST_READER_LIB={reader}",
            f"-DRCSFS_TEST_CLI={rcsfs}",
        ]
        targets = APP_TARGETS + [app + "_mpi" for app in APP_TARGETS] + EXTRA + PROBES
        if args.davidson:
            targets = ["ci-solver", "ci-solver_mpi"]
        if run(config, folder / "configure.log") or run(
            [
                "cmake",
                "--build",
                str(build),
                "--parallel",
                str(args.jobs),
                "--target",
                *targets,
            ],
            folder / "build.log",
        ):
            raise SystemExit(f"Build failed with reader {reader}. See {folder}")
    if (
        not args.davidson
        and (args.contracts or not args.no_build)
        and not os.access(lbl_diagnostic, os.X_OK)
    ):
        raise SystemExit(f"Missing {lbl_diagnostic}. Rebuild before running contracts.")
    if args.build_only:
        return
    if args.davidson:
        other.extend(["--solver-branch", args.davidson, "--cases", "53"])
    status = run(
        [
            sys.executable,
            str(
                SUITE
                / "test/plan0038"
                / ("accept_a11.py" if args.a11 else "accept_reuse.py")
            ),
            "--bin",
            str(build / "bin"),
            "--reference",
            str(ROOT / "reference"),
            "--output",
            str(folder / "runs"),
            *other,
        ],
        folder / "run.log",
    )
    if args.contracts:
        # A missing fixture must not turn a smaller CTest selection into a pass.
        expression = "^(" + "|".join(CONTRACTS) + ")$"
        listing = subprocess.run(
            [
                "ctest",
                "--test-dir",
                str(build),
                "--show-only=json-v1",
                "-R",
                expression,
            ],
            capture_output=True,
            text=True,
            check=True,
        )
        (folder / "contracts.json").write_text(listing.stdout)
        names = {item["name"] for item in json.loads(listing.stdout)["tests"]}
        if len(names) != 21 or not all(
            any(re.fullmatch(pattern, name) for name in names) for pattern in CONTRACTS
        ):
            print("Incomplete contract suite", sorted(names), file=sys.stderr)
            status = 1
        status = (
            run(
                [
                    "ctest",
                    "--test-dir",
                    str(build),
                    "--output-on-failure",
                    "--no-tests=error",
                    "-R",
                    "^(" + "|".join(CONTRACTS) + ")$",
                ],
                folder / "contracts.log",
            )
            or status
        )
    print("Results:", folder, flush=True)
    raise SystemExit(status)


if __name__ == "__main__":
    main()

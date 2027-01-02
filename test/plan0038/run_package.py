"""Build the bundled tree, then run only the suites selected by the operator."""

from __future__ import annotations

import argparse
import hashlib
import os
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
    if not args.no_build:
        config = [
            "cmake",
            "-S",
            str(SUITE),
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
    if (args.contracts or not args.no_build) and not os.access(lbl_diagnostic, os.X_OK):
        raise SystemExit(f"Missing {lbl_diagnostic}. Rebuild before running contracts.")
    if args.build_only:
        return
    status = run(
        [
            sys.executable,
            str(SUITE / "test/plan0038/accept_reuse.py"),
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

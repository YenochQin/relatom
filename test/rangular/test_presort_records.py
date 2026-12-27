"""Check pre-sort pair-loop witnesses against real serial and MPI generator output."""

from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
from pathlib import Path

SUITE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SUITE / "test"))
sys.path.insert(0, str(SUITE / "scripts"))
import analyze_angular_profile
import verify_angular_records
from test_csf_descriptors import basic_blocks, write_fixture

KEY = 215


def run_command(command: list[str], directory: Path, answers: str, environment: dict[str, str] | None = None,
                timeout: int = 60) -> subprocess.CompletedProcess[str]:
    env = os.environ | {
        "MPI_TMP": str(directory),
        "OMPI_ALLOW_RUN_AS_ROOT": "1",
        "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM": "1",
        "OMPI_MCA_rmaps_base_oversubscribe": "1",
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
    }
    if environment:
        env |= environment
    return subprocess.run(
        command, cwd=directory, input=answers, text=True, capture_output=True, env=env, timeout=timeout, check=False
    )


def assert_complete(result: subprocess.CompletedProcess[str]) -> None:
    assert result.returncode == 0 and "Calculation Completed :" in result.stdout, (
        result.stdout + result.stderr
    )


def witness_records(directory: Path, ranks: int) -> list[Path]:
    if ranks == 0:
        return [directory / "records.csv"]
    return [directory / f"records.rank{rank:03d}.csv" for rank in range(ranks)]


def check_run(directory: Path, ranks: int, *, expect_equal: bool = True) -> dict:
    paths = witness_records(directory, ranks)
    assert all(path.is_file() for path in paths), paths
    report = verify_angular_records.check(directory, paths, keyorb=KEY)
    if expect_equal:
        assert report["status"] == "equal", report
    return report


def generate(root: Path, args: argparse.Namespace, name: str, ranks: int, descriptor: Path,
             answers: str, *options: str) -> tuple[subprocess.CompletedProcess[str], Path]:
    directory = root / name
    directory.mkdir()
    records = directory / "records.csv"
    if ranks == 0:
        command = [str(args.serial), "--csf-descriptors", str(descriptor),
                   "--presort-records", str(records), *options]
    else:
        command = [str(args.mpiexec), args.numproc_flag, str(ranks), str(args.mpi),
                   "--csf-descriptors", str(descriptor), "--presort-records", str(records), *options]
    result = run_command(command, directory, answers)
    return result, directory


def run(root: Path, args: argparse.Namespace) -> None:
    descriptor, header, _ = write_fixture(
        root / "inputs", ["1s"], ["2s", "2p-", "2p", "3s", "3p-", "3p"], basic_blocks()
    )
    del header

    # Full interaction: T/V, closed-shell core contributions and all blocks.
    result, directory = generate(root, args, "serial-full", 0, descriptor, "case\ny\n")
    assert_complete(result)
    report = check_run(directory, 0)
    assert report["compared_records"] > 0

    # Serial in-generator CSF-pair cache reuse.
    result, directory = generate(
        root, args, "serial-cache-reuse", 0, descriptor, "case\ny\n",
        "--reuse-cache-mib", "8", "--reuse-stats", "reuse.csv",
    )
    assert_complete(result)
    files = result.stdout.split("[Output]\n")[1].replace("\n" + " " * 20, "")
    assert "  Reuse statistics  reuse.csv" in files and (directory / "reuse.csv").is_file()
    assert "  Presort records   " + str(directory / "records.csv") in files
    report = check_run(directory, 0)
    assert report["compared_records"] > 0

    # First-order block cutoffs keep only diagonals beyond each block cutoff.
    cutoff_descriptor, _, _ = write_fixture(
        root / "cutoff-inputs", ["1s"], ["2s", "2p-", "2p", "3s", "3p-", "3p"],
        basic_blocks(), zero_order_counts=[1, 1, 1],
    )
    result, directory = generate(
        root, args, "serial-first-order", 0, cutoff_descriptor, "case\nn\n1\n1\n1\n"
    )
    assert_complete(result)
    assert result.stdout.rindex("Enter active_csf_cutoffs") < result.stdout.index("[Input]")
    assert "  Summary           fort.24" in result.stdout and (directory / "fort.24").is_file()
    check_run(directory, 0)

    if args.mpi is not None:
        # MPI full interaction with one, two and four ranks, including empty rank/block partitions.
        for ranks in (1, 2, 4):
            result, directory = generate(
                root, args, f"mpi-full-{ranks}", ranks, descriptor, "case\nn\nn\n"
            )
            assert_complete(result)
            files = result.stdout.split("[Output]\n")[1].replace("\n" + " " * 20, "")
            assert str(directory / "records.rank<rank>.csv") in files
            assert "<scratch>/mpi_<rank>.spin-angular" in files
            report = check_run(directory, ranks)
            assert report["compared_records"] > 0
            assert len(report["blocks"]) == ranks * 3

        # MPI zero-first partition from the descriptor header.
        result, directory = generate(
            root, args, "mpi-zero-first", 2, cutoff_descriptor, "case\ny\n"
        )
        assert_complete(result)
        assert "  Summary           <scratch>/000/fort.24" in result.stdout
        check_run(directory, 2)

    # Diagnostic timing detail stages are optional and cover serial and MPI paths.
    timing_dir = root / "serial-timing"
    timing_dir.mkdir()
    timing_file = timing_dir / "timings.csv"
    result = run_command(
        [str(args.serial), "--csf-descriptors", str(descriptor), "--timings", str(timing_file),
         "--timing-detail"], timing_dir, "case\ny\n",
    )
    assert_complete(result)
    generation = analyze_angular_profile.generation_report([timing_file])
    assert generation["breakdown"]["pair_filtering_and_kernels_and_staging"]["status"] == "detailed"
    assert generation["missing_stages"] == [], generation
    if args.mpi is not None:
        mpi_timing_dir = root / "mpi-timing"
        mpi_timing_dir.mkdir()
        timing_prefix = mpi_timing_dir / "timings.csv"
        result = run_command(
            [str(args.mpiexec), args.numproc_flag, "2", str(args.mpi), "--csf-descriptors", str(descriptor),
             "--timings", str(timing_prefix), "--timing-detail"], mpi_timing_dir, "case\nn\nn\n",
        )
        assert_complete(result)
        timing_files = [mpi_timing_dir / f"timings.rank{rank:03d}.csv" for rank in range(2)]
        mpi_generation = analyze_angular_profile.generation_report(timing_files)
        assert mpi_generation["ranks"] == [0, 1]
        assert mpi_generation["breakdown"]["directory_and_publish"]["status"] == "present"
        assert mpi_generation["missing_stages"] == [], mpi_generation
    failed_timing = root / "detail-only"
    failed_timing.mkdir()
    result = run_command(
        [str(args.serial), "--csf-descriptors", str(descriptor), "--timing-detail"],
        failed_timing, "case\ny\n",
    )
    assert result.returncode != 0 and "requires --timings" in result.stderr

    # Presort records cannot overwrite an existing file or use a reserved output name.
    result, directory = generate(root, args, "serial-existing", 0, descriptor, "case\ny\n")
    assert_complete(result)
    existing = directory / "records.csv"
    original = existing.read_bytes()
    result = run_command(
        [str(args.serial), "--csf-descriptors", str(descriptor), "--presort-records", str(existing)],
        directory, "case\ny\n",
    )
    assert result.returncode != 0
    assert original == existing.read_bytes()
    result = run_command(
        [str(args.serial), "--csf-descriptors", str(descriptor), "--presort-records", "case.spin-angular"],
        directory, "case\ny\n",
    )
    assert result.returncode != 0
    result = run_command(
        [str(args.serial), "--presort-records", str(root / "a.csv"),
         "--presort-records", str(root / "b.csv")],
        directory, "case\ny\n",
    )
    assert result.returncode != 0 and not (root / "a.csv").exists() and not (root / "b.csv").exists()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--serial", type=Path, required=True)
    parser.add_argument("--mpi", type=Path)
    parser.add_argument("--mpiexec", type=Path)
    parser.add_argument("--numproc-flag", default="-n")
    arguments = parser.parse_args()
    arguments.serial = arguments.serial.resolve()
    if (arguments.mpi is None) != (arguments.mpiexec is None):
        parser.error("--mpi and --mpiexec must be supplied together")
    if arguments.mpi is not None:
        arguments.mpi = arguments.mpi.resolve()
        arguments.mpiexec = arguments.mpiexec.resolve()
    with tempfile.TemporaryDirectory(prefix="presort-records-") as folder:
        run(Path(folder), arguments)
    print("Presort record witnesses match serial, cache-reuse, cutoff and MPI outputs")

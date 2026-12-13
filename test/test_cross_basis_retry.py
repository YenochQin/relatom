"""Interrupt real LBL and corrected RCI writes, then retry and consume the result."""

from __future__ import annotations

import argparse
import json
import os
import shutil
import signal
import subprocess
import sys
import tempfile
from pathlib import Path

SUITE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SUITE / "scripts"))
from radial_density.regression import records
from spin_angular_compare import Dataset, compare
from reuse_output import pair_counts
from test_rci_matrix_reuse import compare_runs

# Set limits inside each worker, before exec. The launcher, captured stdout pipe
# and test driver retain their normal limits. A reference output fixes the byte boundary.
LIMIT_WORKER = """
import os, resource, signal, sys
limit = int(sys.argv[1])
resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
resource.setrlimit(resource.RLIMIT_FSIZE, (limit, limit))
signal.signal(signal.SIGXFSZ, signal.SIG_DFL)
os.execv(sys.argv[2], sys.argv[2:])
"""

# Kill the actual preparer after the first block payload has been closed, before
# its checksum and provenance are published. Only this test child has the hook.
INTERRUPT_PREPARE = """
import os, runpy, signal, sys
from pathlib import Path
script = Path(sys.argv[1]).resolve()
sys.argv = sys.argv[1:]
sys.path.insert(0, str(script.parent))
def interrupt(event, args):
    if event == "open" and isinstance(args[0], str):
        path = Path(args[0])
        if path.name == "block-1.sha256" and path.parent.name == "output" and "w" in (args[1] or ""):
            print("Interrupting after block payload:", path.with_suffix(".bin").stat().st_size, flush=True)
            os.kill(os.getpid(), signal.SIGKILL)
sys.addaudithook(interrupt)
runpy.run_path(str(script), run_name="__main__")
"""


def partial_file_limit(control: Path, angular: bool, ranks: int) -> tuple[int, str]:
    if angular and ranks:
        # The group directory follows the (column, position, binary64) contributions.
        shards = Dataset(control).shards
        shard_name = f"mpi_{ranks - 1:03d}.spin-angular-index"
        shard = next(shard for shard in shards if shard.prefix.name == shard_name)
        return shard.directory_position - 1 - 4, shard_name + ".part-*"
    if angular:
        pattern = "spin-angular.[0-9][0-9]"
        # The final record is an 8-byte terminator. Tear the preceding coefficient payload.
        channel = max(control.glob(pattern), key=lambda path: path.stat().st_size)
        end = records(channel)[-1]
        assert end == bytes(8)
        return channel.stat().st_size - (8 + len(end)) - 4 - 4, pattern
    pattern = f"case.rci.rank{ranks - 1:03d}.restart" if ranks else "case.rci*.restart"
    shard_path = max(control.rglob(pattern), key=lambda path: path.stat().st_size)
    # Cut inside the last sparse row, leaving earlier complete records in place.
    return shard_path.stat().st_size - 4 - len(records(shard_path)[-1]) // 2, pattern


def execute(command: list[str], cwd: Path, log: str, answers: str = "") -> subprocess.CompletedProcess[str]:
    result = subprocess.run(
        command,
        cwd=cwd,
        input=answers,
        text=True,
        errors="replace",
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=60,
        check=False,
        env=os.environ
        | {
            "MPI_TMP": str(cwd),
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "OMPI_MCA_rmaps_base_oversubscribe": "1",
            # Shared-memory transport setup can itself exceed the deliberately tiny file limit.
            "OMPI_MCA_pml": "ob1",
            "OMPI_MCA_btl": "self,tcp",
        },
    )
    (cwd / f"{log}.log").write_text(result.stdout)
    return result


def make_layers(root: Path, rcsfs: str) -> dict[str, Path]:
    # Three adjacent subsets from the same 0+ Ni I block, with unchanged orbitals.
    with (SUITE / "data/test.c").open() as stream:
        header = [next(stream) for _ in range(5)]
        states = ["".join(next(stream) for _ in range(3)) for _ in range(7)]
    layers = {}
    for name, size in (("first", 3), ("middle", 5), ("last", 7)):
        folder = root / name
        folder.mkdir()
        text = folder / "case.c"
        text.write_text("".join(header + states[:size]))
        result = execute([rcsfs, "convert", str(text), "case_desc.parquet"], folder, "convert")
        assert result.returncode == 0, result.stdout
        layers[name] = folder
    return layers


def exercise(
    root: Path,
    binaries: Path,
    launcher: list[str],
    rcsfs: str,
    layers: dict[str, Path],
    angular: bool,
    ranks: int,
) -> dict:
    def run(
        work: Path,
        basis: str,
        log: str,
        *,
        package: Path | None = None,
        limit: int | None = None,
        seal: bool = True,
        expect_seal_error: bool = False,
    ) -> str:
        work.mkdir(exist_ok=True)
        if angular:
            program = "spin-angular"
            options = ["--csf-descriptors", str(layers[basis] / "case_desc.parquet")]
            if package:
                options += ["--lbl-reuse", str(package)]
            if seal:
                options.append("--save-lbl-source")
            answers = "case\n" + ("n\n" if ranks else "y\n")
        else:
            program = "ci-solver"
            for filename in ("case_desc.parquet", "case_header.toml"):
                shutil.copyfile(layers[basis] / filename, work / filename)
            shutil.copyfile(SUITE / "data/test.wfn", work / "case.wfn")
            shutil.copyfile(SUITE / "data/nucleus.nml", work / "nucleus.nml")
            options = ["--reuse-matrix", str(package)] if package else []
            if seal:
                options.append("--save-matrix-source")
            answers = "y\ncase\n" + ("n\n" if ranks else "") + "y\nn\ny\nn\nn\ny\n5\n1-2\n"
        worker = [str(binaries / (program + ("_mpi" if ranks else ""))), *options]
        command = [*(launcher if ranks else []), *worker]
        if limit is not None:
            limited = [sys.executable, "-c", LIMIT_WORKER, str(limit), *worker]
            if ranks > 1:
                # Keep the leader free to allocate the shared CSF window. Apply the
                # limit only to the last rank, whose control shard determines it.
                mpiexec, numproc, _ = launcher
                command = [mpiexec, numproc, str(ranks - 1), *worker, ":", numproc, "1", *limited]
            else:
                command = [*(launcher if ranks else []), *limited]
        result = execute(command, work, log, answers)
        if limit is not None or expect_seal_error:
            assert result.returncode != 0 and "Calculation Completed :" not in result.stdout, result.stdout
        else:
            assert result.returncode == 0 and "Calculation Completed :" in result.stdout, result.stdout
        return result.stdout

    def prepare(
        work: Path, source: str, target: str, output: Path, *, interrupt: bool = False, reject: str = ""
    ) -> str:
        script = "prepare_lbl_angular.py" if angular else "prepare_rci_matrix.py"
        command = [
            sys.executable,
            *(["-c", INTERRUPT_PREPARE] if interrupt else []),
            str(SUITE / "scripts" / script),
            "--rcsfs",
            rcsfs,
            "--output",
            str(output),
        ]
        for side, basis in (("source", source), ("target", target)):
            command += [
                f"--{side}",
                str(layers[basis] / "case_desc.parquet"),
                f"--{side}-header",
                str(layers[basis] / "case_header.toml"),
            ]
        if angular:
            command += ["--source-output", str(work)]
        else:
            shards = sorted(work.rglob("case.rci*.restart"))
            assert len(shards) == (ranks or 1), shards
            command += ["--source-restart", *map(str, shards)]
        result = execute(command, root, f"{output.name}-" + ("interrupt" if interrupt else reject or "prepare"))
        if interrupt:
            assert (
                result.returncode == -signal.SIGKILL and "Interrupting after block payload:" in result.stdout
            ), result.stdout
            assert not output.exists()
        elif reject:
            assert result.returncode != 0 and "Cannot prepare" in result.stdout and not output.exists(), (
                result.stdout
            )
        else:
            assert result.returncode == 0 and (output / "provenance.json").is_file(), result.stdout
        return result.stdout

    def check(reference: Path, candidate: Path) -> dict:
        if angular:
            report = compare(Dataset(reference), Dataset(candidate), atol=0, rtol=0)
            assert report["status"] == "equal", report
            return {
                "signed_contributions": sum(c["compared"] for c in report["channels"]),
                "max_abs_error": max(c["max_abs_error"] for c in report["channels"]),
            }
        return compare_runs(reference, candidate)

    def counts(log: str, expected: tuple[int, int]) -> None:
        rows = pair_counts(log, "LBL" if angular else "RCI")
        assert len(rows) == (ranks or 1) and tuple(sum(map(int, col)) for col in zip(*rows)) == expected, log

    first, middle, middle_control = (root / name for name in ("first-source", "retry", "middle-control"))
    first_package, next_package = root / "first-package", root / "next-package"
    run(first, "first", "source")
    prepare(first, "first", "middle", first_package)
    run(middle_control, "middle", "independent-full")
    limit, partial_pattern = partial_file_limit(middle_control, angular, ranks)
    run(middle, "middle", "interrupted", package=first_package, limit=limit)

    def partial_files() -> list[str]:
        sizes = {str(p.relative_to(middle)): p.stat().st_size for p in middle.rglob(partial_pattern)}
        matches = [name for name, size in sizes.items() if size == limit]
        assert matches, f"expected a partial numeric output at {limit} bytes in {middle}, found {sizes}"
        return matches

    partial = partial_files()
    # The retry overwrites in-place outputs. Preserve the first interruption outside
    # the input tree so --work retains the actual files as well as their names.
    for name in partial:
        saved = root / "interrupted" / name
        saved.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(middle / name, saved)
    if angular and ranks:
        for name in partial:
            path = Path(name)
            assert path.name.startswith(f"mpi_{path.parent.name}.spin-angular-index.part-"), name
    prepare(middle, "middle", "last", next_package, reject="reject-fresh")

    # Repeat over a previously sealed, same-basis generation. In-place files now have stale
    # receipts; MPI angular output keeps its last complete generation until shard rename.
    shutil.copytree(middle_control, middle, dirs_exist_ok=True)
    earlier_parts = set(middle.rglob("*.part-*"))
    run(middle, "middle", "interrupted-over-sealed", package=first_package, limit=limit)
    if angular and ranks:
        assert any(middle / name not in earlier_parts for name in partial_files())
        for shard in Dataset(middle_control).paths:
            assert (middle / shard.relative_to(middle_control)).read_bytes() == shard.read_bytes()
        prepare(middle, "middle", "last", root / "previous-generation")
        retained_source = "previous complete MPI generation"
    else:
        partial_files()
        prepare(middle, "middle", "last", next_package, reject="reject-stale")
        retained_source = "partial files rejected"
    counts(run(middle, "middle", "retry", package=first_package), (6 if angular else 5, 9 if angular else 10))
    mid_result = check(middle_control, middle)

    if not angular:
        # Fail the receipt open after the real mixing stream has been finalized.
        late = root / "late"
        blocked_receipt = (
            late / "000/case.rci.rank000.restart.source" if ranks else late / "case.rci.restart.source"
        )
        blocked_receipt.mkdir(parents=True)
        run(late, "middle", "seal-error", package=first_package, expect_seal_error=True)
        assert (late / "case.cimix").read_bytes() == (middle_control / "case.cimix").read_bytes()
        verify = [
            sys.executable,
            str(SUITE / "scripts/prepare_rci_matrix.py"),
            "verify-source",
            "--source",
            str(late / "case_desc.parquet"),
            "--mixing",
            str(late / "case.cimix"),
            "--source-restart",
            *map(str, sorted(late.rglob("case.rci*.restart"))),
        ]
        failed = execute(verify, late, "verify-incomplete")
        assert failed.returncode and "Cannot verify sealed RCI source" in failed.stdout, failed.stdout
        blocked_receipt.rmdir()
        counts(run(late, "middle", "retry-seal", package=first_package), (5, 10))
        finished = execute(verify, late, "verify-complete")
        assert finished.returncode == 0, finished.stdout
        check(middle_control, late)
        # Resuming must reject a damaged shard even when both the old receipt and mixing stream remain.
        damaged_mix = late / "short.cimix"
        damaged_mix.write_bytes((late / "case.cimix").read_bytes()[:-1])
        check_mix = verify.copy()
        check_mix[check_mix.index("--mixing") + 1] = str(damaged_mix)
        result = execute(check_mix, late, "verify-short-mixing")
        assert result.returncode and "incomplete source mixing payload" in result.stdout, result.stdout
        good = Path(verify[-1])
        copy = root / "bad-shard" / good.name
        copy.parent.mkdir()
        for suffix in ("", ".source", ".settings"):
            shutil.copyfile(str(good) + suffix, str(copy) + suffix)
        with copy.open("r+b") as file:
            file.truncate(copy.stat().st_size - 1)
        damaged = execute([*verify[:-1], str(copy)], late, "verify-damaged")
        assert damaged.returncode and "checksum mismatch" in damaged.stdout, damaged.stdout

    # Killing the transposition leaves private staging data and no public output.
    prepare(middle, "middle", "last", next_package, interrupt=True)
    unpublished = list(root.glob(".*-*/output/block-1.bin"))
    assert (
        len(unpublished) == 1
        and unpublished[0].stat().st_size > 0
        and not unpublished[0].with_suffix(".sha256").exists()
    )
    last_control = root / "last-control"
    run(last_control, "last", "independent-full", seal=False)
    fallback = root / "fallback"
    counts(run(fallback, "last", "unpublished-package", package=next_package, seal=False), (0, 28))
    check(last_control, fallback)
    prepare(middle, "middle", "last", next_package)
    last = root / "next-round"
    counts(
        run(last, "last", "after-retry", package=next_package, seal=False),
        (15 if angular else 14, 13 if angular else 14),
    )
    final_result = check(last_control, last)
    if ranks and not angular:
        # Tools writes a short relative symlink to an external scratch base in disks.
        work = root / "relative-retry"
        work.mkdir()
        external = root / "external"
        scratch = external / "mpi_tmp"
        scratch.mkdir(parents=True)
        (work / ".rci-scratch").symlink_to(external, target_is_directory=True)
        (work / "disks").write_text(f"'{work}'\n" + "'.rci-scratch/mpi_tmp'\n" * ranks)
        for attempt in (1, 2):
            run(work, "last", f"retry-{attempt}")
            result = execute([sys.executable, str(SUITE / "scripts/prepare_rci_matrix.py"), "verify-source",
                              "--source", str(work / "case_desc.parquet"), "--mixing", str(work / "case.cimix"),
                              "--source-restart", *map(str, sorted(scratch.glob("*/*.restart")))],
                             work, f"verify-{attempt}")
            assert result.returncode == 0, result.stdout
            assert (work / "case.cimix").read_bytes() == (last_control / "case.cimix").read_bytes()
    return {
        "file_limit_bytes": limit,
        "partial_numeric_files": partial,
        "interruption_over_sealed_source": retained_source,
        "unpublished_block_bytes": unpublished[0].stat().st_size,
        "middle": mid_result,
        "next": final_result,
    }


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--numproc-flag", default="-n")
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    rcsfs = os.environ.get("RCSFS_TEST_CLI") or shutil.which("rcsfs")
    assert rcsfs, "set RCSFS_TEST_CLI to a V3 rcsfs"

    def run_all(path: Path) -> None:
        layers = make_layers(path, rcsfs)
        report = {}
        for angular in (True, False):
            for ranks in (0, 2):
                label = ("lbl" if angular else "rci") + ("-mpi" if ranks else "-serial")
                folder = path / label
                folder.mkdir()
                report[label] = exercise(
                    folder,
                    args.binaries.resolve(),
                    [args.mpiexec, args.numproc_flag, str(ranks)],
                    rcsfs,
                    layers,
                    angular,
                    ranks,
                )
                print(label, report[label], flush=True)
        (path / "results.json").write_text(json.dumps(report, indent=2) + "\n")

    if args.work:
        args.work.mkdir()
        run_all(args.work.resolve())
    else:
        with tempfile.TemporaryDirectory(prefix="p8-") as work:
            run_all(Path(work).resolve())


if __name__ == "__main__":
    main()

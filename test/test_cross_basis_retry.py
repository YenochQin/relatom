"""Interrupt real sparse angular and corrected RCI writes, then retry and consume the result."""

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
from rci_stream import records
from reuse_output import pair_counts
from spin_angular_compare import Dataset, compare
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


def partial_file_limit(control: Path, ranks: int) -> tuple[int, str]:
    pattern = f"case.rci.rank{ranks - 1:03d}.restart" if ranks else "case.rci*.restart"
    shard_path = max(control.rglob(pattern), key=lambda path: path.stat().st_size)
    # Cut inside the last sparse row, leaving earlier complete records in place.
    return shard_path.stat().st_size - len(records(shard_path)[-1]) // 2, pattern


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


def check_publication(root: Path, binaries: Path, launcher: list[str], layers: dict[str, Path], ranks: int) -> dict:
    """Interrupt the last shard before its footer and retry over the same published set."""
    program = binaries / ("spin-angular_mpi" if ranks else "spin-angular")
    prefix = launcher if ranks else []
    answers = "case\nn\nn\n" if ranks else "case\ny\n"
    def generate(folder: Path, layer: str, command: list[str], log: str) -> subprocess.CompletedProcess[str]:
        folder.mkdir(exist_ok=True)
        return execute([*command, "--csf-descriptors", str(layers[layer] / "case_desc.parquet")],
                       folder, log, answers)

    control, work = root / "control", root / "retry"
    full = [*prefix, str(program)]
    assert generate(control, "middle", full, "control").returncode == 0
    assert generate(work, "first", full, "first").returncode == 0
    original = {path: path.read_bytes() for path in Dataset(work).paths}
    name = f"mpi_{ranks-1:03}.spin-angular" if ranks else "case.spin-angular"
    limit = (control / name).stat().st_size - 12
    limited = [sys.executable, "-c", LIMIT_WORKER, str(limit), str(program)]
    # Keep the leader free to allocate its shared window and limit only the final worker.
    if ranks:
        options = ["--csf-descriptors", str(layers["middle"] / "case_desc.parquet")]
        limited = [*launcher[:2], str(ranks-1), str(program), *options, ":", launcher[1], "1", *limited]
    failed = generate(work, "middle", limited, "interrupted")
    assert failed.returncode and "Calculation Completed :" not in failed.stdout, failed.stdout
    partial = list(work.glob("*.spin-angular.part*"))
    # The failing writer cleans its own file. MPI may interrupt peers before cleanup.
    assert not (work / (name + ".part")).exists(), partial
    assert all(path.read_bytes() == data for path, data in original.items())
    assert generate(work, "middle", full, "retry").returncode == 0
    assert not list(work.glob("*.spin-angular.part*"))
    report = compare(Dataset(control), Dataset(work), atol=0, rtol=0)
    assert report["status"] == "equal", report
    return {"limit": limit, "partial": [path.name for path in partial], "retry": report["status"]}


def exercise(
    root: Path,
    binaries: Path,
    launcher: list[str],
    rcsfs: str,
    layers: dict[str, Path],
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
        script = "prepare_rci_matrix.py"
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
        return compare_runs(reference, candidate)

    def counts(log: str, expected: tuple[int, int]) -> None:
        rows = pair_counts(log, "RCI")
        assert len(rows) == (ranks or 1) and tuple(sum(map(int, col)) for col in zip(*rows)) == expected, log

    first, middle, middle_control = (root / name for name in ("first-source", "retry", "middle-control"))
    first_package, next_package = root / "first-package", root / "next-package"
    run(first, "first", "source")
    prepare(first, "first", "middle", first_package)
    run(middle_control, "middle", "independent-full")
    limit, partial_pattern = partial_file_limit(middle_control, ranks)
    run(middle, "middle", "interrupted", package=first_package, limit=limit)

    # Cold writers publish only after every shard has been sealed.
    assert not list(middle.rglob("case.rci*.restart"))
    assert not list(middle.rglob(partial_pattern + ".part"))
    partial = [str(p.relative_to(middle)) for p in middle.rglob("*.restart.part")]
    shutil.copytree(middle_control, middle, dirs_exist_ok=True)
    previous = {p: p.read_bytes() for p in middle.rglob("case.rci*.restart")}
    run(middle, "middle", "interrupted-over-sealed", package=first_package, limit=limit)
    assert previous and all(p.read_bytes() == data for p, data in previous.items())
    assert not list(middle.rglob(partial_pattern + ".part"))
    retained_source = "previous restart set unchanged"
    # A stale or tampered receipt must still be rejected independently.
    victim = next(iter(previous))
    victim.write_bytes(previous[victim][:-1])
    prepare(middle, "middle", "last", next_package, reject="reject-stale")
    victim.write_bytes(previous[victim])
    counts(run(middle, "middle", "retry", package=first_package), (5, 10))
    assert not list(middle.rglob("*.restart.part"))
    mid_result = check(middle_control, middle)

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
        (14, 14),
    )
    final_result = check(last_control, last)
    if ranks:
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
        for ranks in (0, 2):
            launcher = [args.mpiexec, args.numproc_flag, str(ranks)]
            for kind in ("angular", "rci"):
                label = kind + ("-mpi" if ranks else "-serial")
                folder = path / label
                folder.mkdir()
                if kind == "angular":
                    report[label] = check_publication(folder, args.binaries.resolve(), launcher, layers, ranks)
                else:
                    report[label] = exercise(folder, args.binaries.resolve(), launcher, rcsfs, layers, ranks)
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

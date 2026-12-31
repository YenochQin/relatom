"""Check presort witnesses for serial full generation and native MPI adjacent-layer reuse."""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

SUITE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SUITE / "test"))
sys.path.insert(0, str(SUITE / "scripts"))
import verify_angular_records
from relatom_config import angular as angular_config
from relatom_config import write_config
from test_csf_descriptors import Record, Shell, basic_blocks, write_fixture

KEY = 215


def execute(command: list[str], work: Path, settings: str, name: str) -> str:
    environment = os.environ | {
        "MPI_TMP": str(work),
        "OMP_NUM_THREADS": "1",
        "OPENBLAS_NUM_THREADS": "1",
        "OMPI_ALLOW_RUN_AS_ROOT": "1",
        "OMPI_ALLOW_RUN_AS_ROOT_CONFIRM": "1",
        "OMPI_MCA_rmaps_base_oversubscribe": "1",
    }
    write_config(work, settings)
    result = subprocess.run(
        command, cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True,
        env=environment, timeout=90, check=False,
    )
    output = result.stdout + result.stderr
    (work / f"{name}.log").write_text(output, encoding="utf-8")
    assert result.returncode == 0 and "Calculation Completed :" in result.stdout, output
    return output


def run(root: Path, args: argparse.Namespace, rcsfs: str) -> None:
    blocks = basic_blocks()
    blocks[0].insert(1, blocks[0].pop(3))
    blocks[0].insert(1, Record((Shell("3d", 2, 0, 0),), 0))
    blocks.insert(1, [Record((Shell("3d", 2, 8, 2),), 8)])
    descriptor, header, _ = write_fixture(
        root / "input", ["1s"], ["2s", "3d-", "3d", "2p-", "2p", "3s", "3p-", "3p"], blocks
    )
    subprocess.run(
        [rcsfs, "csfs-split", str(descriptor), "--header", str(header), "--prefix", "lbl",
         "--space", "old=3s,2p", "--space", "new=3s,3p,3d"],
        cwd=root, check=True,
    )
    new = root / "lblnew_desc.parquet"

    def angular(work: Path, ranks: int, target: Path, records_name: str,
                *options: str) -> Path:
        work.mkdir()
        records = work / records_name
        command = (
            [str(args.serial)] if ranks == 0 else
            [str(args.mpiexec), args.numproc_flag, str(ranks), str(args.mpi)]
        )
        command += ["--presort-records", str(records), *options]
        execute(command, work, angular_config(csf_descriptors=target), "angular")
        paths = [records] if ranks == 0 else [
            work / f"{Path(records_name).stem}.rank{rank:03d}.csv" for rank in range(ranks)
        ]
        assert all(path.is_file() for path in paths), paths
        report = verify_angular_records.check(work, paths, keyorb=KEY)
        assert report["status"] == "equal", report
        return work

    angular(root / "full-serial", 0, new, "records.csv")
    if args.mpi is None:
        return
    full = angular(root / "full-mpi", 2, new, "records.csv")
    native = root / "native"
    native.mkdir()
    for stem in ("old", "new"):
        for suffix in ("_desc.parquet", "_header.toml"):
            shutil.copyfile(root / ("lbl" + stem + suffix), native / (stem + suffix))
    for suffix in ("_desc.parquet", "_header.toml"):
        shutil.copyfile(root / ("lblold" + suffix), native / ("lblold" + suffix))
    command = [str(args.mpiexec), args.numproc_flag, "2", str(args.mpi)]
    execute(command + ["--presort-records", str(native / "old.csv")], native, angular_config("old"), "save")
    execute(command + ["--presort-records", str(native / "new.csv")], native, angular_config("new", reuse=True), "reuse")
    paths = [native / f"new.rank{rank:03d}.csv" for rank in range(2)]
    assert verify_angular_records.check(native, paths, keyorb=KEY)["status"] == "incomplete"
    report = verify_angular_records.check(native, paths, keyorb=KEY, full_records=list(full.glob("records.rank*.csv")))
    assert report["status"] == "equal", report
    assert report["retained_prefix_records"] > 0, report["blocks"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--serial", type=Path, required=True)
    parser.add_argument("--mpi", type=Path)
    parser.add_argument("--mpiexec", type=Path)
    parser.add_argument("--numproc-flag", default="-n")
    parser.add_argument("--rcsfs")
    arguments = parser.parse_args()
    rcsfs = arguments.rcsfs or os.environ.get("RCSFS_TEST_CLI") or shutil.which("rcsfs")
    if not rcsfs:
        print("SKIP: set RCSFS_TEST_CLI to an rcsfs with csfs-split", file=sys.stderr)
        raise SystemExit(77)
    arguments.serial = arguments.serial.resolve()
    if (arguments.mpi is None) != (arguments.mpiexec is None):
        parser.error("--mpi and --mpiexec must be supplied together")
    if arguments.mpi is not None:
        arguments.mpi = arguments.mpi.resolve()
        arguments.mpiexec = arguments.mpiexec.resolve()
    with tempfile.TemporaryDirectory(prefix="presort-lbl-") as folder:
        run(Path(folder), arguments, str(Path(rcsfs).resolve()))
    print("Presort witnesses match serial generation and native adjacent-layer reuse")

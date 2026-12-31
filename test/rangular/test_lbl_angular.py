"""Exercise adjacent csfs-split layers through the serial and MPI producers and solvers."""

from __future__ import annotations

import argparse
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

SUITE = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(SUITE / "test"))
sys.path.insert(0, str(SUITE / "scripts"))
from angular_scf_case import angular_case, estimate_command
from compare_rangular_versions import generation_independent_hash
from relatom_config import angular as angular_config
from relatom_config import config
from reuse_output import pair_counts
from rmcdhf.compare_rwfn import read_radial_stream
from spin_angular_compare import Dataset, compare
from test_angular_sparse_storage import angular_data_files, parse_file
from test_csf_descriptors import Record, Shell, basic_blocks, write_fixture
from test_rmcdhf_mcp_paths import execute, make_basis
from windowed_lbl import check_chain


def check_files(work: Path, ranks: int) -> None:
    expected = {work / f"mpi_{rank:03}.spin-angular" for rank in range(ranks)}
    assert angular_data_files(work, recursive=True) == expected
    assert not list(work.rglob("*.lbl-source"))


def split(rcsfs: str, root: Path, descriptor: Path, header: Path, spaces: tuple[str, str]) -> None:
    subprocess.run(
        [
            rcsfs,
            "csfs-split",
            descriptor,
            "--header",
            header,
            "--prefix",
            "lbl",
            "--space",
            "old=" + spaces[0],
            "--space",
            "new=" + spaces[1],
        ],
        cwd=root,
        check=True,
    )


def run(root: Path, binaries: Path, mpiexec: str, numproc_flag: str) -> None:
    rcsfs = os.environ.get("RCSFS_TEST_CLI") or shutil.which("rcsfs")
    assert rcsfs, "set RCSFS_TEST_CLI to an rcsfs with csfs-split and match-csfs"

    def command(program: str, ranks: int) -> list[str]:
        if ranks == 0:
            return [str(binaries / program)]
        return [mpiexec, numproc_flag, str(ranks), str(binaries / (program + "_mpi"))]

    def angular(work: Path, ranks: int, descriptor: Path, *options: str) -> str:
        work.mkdir()
        return execute(
            command("spin-angular", ranks) + list(options),
            work,
            angular_config(csf_descriptors=descriptor),
            name="angular",
        )

    def counts(log: str, reused: int, regular: int) -> None:
        rows = pair_counts(log, "LBL")
        assert rows and [sum(map(int, column)) for column in zip(*rows)] == [reused, regular], log

    # Added 3d shells precede old p shells, shifting their packed indices and adding k=4,5.
    blocks = basic_blocks()
    blocks[0].insert(1, blocks[0].pop(3))  # AS2 split changes the original row order.
    blocks[0].insert(1, Record((Shell("3d", 2, 0, 0),), 0))
    blocks.insert(1, [Record((Shell("3d", 2, 8, 2),), 8)])
    descriptor, header, _ = write_fixture(
        root / "input", ["1s"], ["2s", "3d-", "3d", "2p-", "2p", "3s", "3p-", "3p"], blocks
    )
    layers = root / "layers"
    layers.mkdir()
    subprocess.run(
        [rcsfs, "csfs-split", descriptor, "--header", header, "--prefix", "as",
         "--space", "1=2s,2p", "--space", "2=3s,2p", "--space", "3=3s,3p,3d"],
        cwd=layers, check=True,
    )
    cold = root / "cold"
    log = angular(cold, 0, layers / "as3_desc.parquet")
    assert "Reuse spin-angular" not in log
    assert angular_data_files(cold) == {cold / "case.spin-angular"}
    for option in ("--save-lbl-source", "--lbl-reuse"):
        execute([*command("spin-angular", 0), option], cold, name="removed", failure="Usage:")
    reference = Dataset(cold)
    for ranks in (1, 2):
        chain = shutil.copytree(layers, root / f"chain-{ranks}")
        program = command("spin-angular", ranks)
        execute(program, chain, angular_config("as1"), name="as1")
        check_files(chain, ranks)
        if ranks == 1:
            shard = chain / "mpi_000.spin-angular"
            expected = shard.read_bytes()
            for value in ("yes", 1):
                execute(program, chain, config("as1", "spin-angular", reuse=value),
                        name="bad-choice", failure="spin-angular.reuse")
                assert shard.read_bytes() == expected
            (chain / "relatom.toml").unlink()
            execute(program, chain, name="missing-config", failure="relatom.toml")
            assert shard.read_bytes() == expected
        for layer in (2, 3):
            previous = sum(n * (n + 1) // 2 for n in Dataset(chain).ncfs)
            settings = angular_config(f"as{layer}", reuse=True)
            if layer == 3 and ranks == 1:
                broken = shutil.copytree(chain, root / "duplicate")
                path = broken / "mpi_000.spin-angular"
                with path.open("r+b") as stream:
                    stream.seek(84)
                    stream.write(struct.pack("<i", 1))
                payload = path.read_bytes()
                execute(program, broken, settings, name="retired-order", failure="Global CSC is no longer supported")
                assert path.read_bytes() == payload
            if layer == 2 and ranks == 2:
                execute(command("spin-angular", 1), chain, settings, name="layout", failure="Incompatible rank")
                execute(program, chain, angular_config("as3", reuse=True), name="skip", failure="Invalid LBL")
            log = execute(program, chain, settings, name=f"as{layer}")
            check_files(chain, ranks)
            current = Dataset(chain)
            counts(log, previous, sum(n * (n + 1) // 2 for n in current.ncfs) - previous)
            control = root / f"control-{ranks}-{layer}"
            angular(control, ranks, chain / f"as{layer}_desc.parquet")
            check_files(control, ranks)
            assert compare(Dataset(control), current, atol=0, rtol=0, keyorb=215)["status"] == "equal"
            for path in current.paths:
                assert generation_independent_hash(path) == generation_independent_hash(control / path.name)
            if layer == 3:
                assert compare(reference, current, atol=0, rtol=0, keyorb=215)["status"] == "equal"
                if ranks == 2:
                    shard = parse_file(chain / "mpi_001.spin-angular")
                    assert any(block["local_columns"] == 0 for block in shard["blocks"])
            print(f"MPI {ranks} AS{layer}: {previous} pairs reused, identical to full MPI")
        check_chain(root / f"windows-{ranks}", binaries, [mpiexec, numproc_flag, str(ranks)], ranks,
                    layers, ["as1", "as2", "as3"], power=1)

    # Optimize 1s in the parent. Import it into the child and estimate only missing orbitals.
    pool = root / "pool"
    make_basis(pool)
    split(rcsfs, pool, pool / "case_desc.parquet", pool / "case_header.toml", ("1s,2p", "2s,2p"))
    generator = command("spin-angular", 2)
    solver = command("mcdhf", 2)
    execute(generator, pool, angular_config("lblold"), name="parent")
    execute(estimate_command(binaries, pool, "lblold"), pool, name="estimate-old")
    execute([*solver, "-c", "lblold-estimate.toml"], pool, name="solve-old")
    initial = read_radial_stream(pool / "lblold.initial.wfn")[1, -1]
    optimized = read_radial_stream(pool / "lblold.wfn")[1, -1]
    assert optimized.energy != initial.energy
    execute(estimate_command(binaries, pool, "lblnew", previous="lblold.wfn"), pool, name="estimate-new")
    imported = read_radial_stream(pool / "lblnew.initial.wfn")[1, -1]
    assert imported.energy == optimized.energy
    assert len(imported.p) == len(optimized.p)
    for component in ("p", "q"):
        def distance(source: tuple[float, ...], component: str = component) -> float:
            return max(abs(x-y) for x, y in zip(getattr(imported, component), source))
        assert distance(getattr(optimized, component)) < distance(getattr(initial, component))
    outputs = []
    for mode, reuse in (("full", False), ("reuse", True)):
        work = shutil.copytree(pool, root / mode)
        log = execute(generator, work, angular_config("lblnew", reuse=reuse), name=mode)
        if reuse:
            counts(log, 4, 7)
        log = execute([*solver, "-c", "lblnew-estimate.toml"], work, name="solve-new")
        assert re.findall(r"Iteration number\s+(\d+)", log) == ["1", "2"], log
        outputs.append([(work / ("lblnew" + suffix)).read_bytes() for suffix in (".initial.wfn", ".mix", ".wfn")])
    assert outputs[0] == outputs[1], "changed fixed-iteration result after orbital transfer"
    check_chain(root / "window-scf", binaries, [mpiexec, numproc_flag, "2"], 2, pool, ["lblold", "lblnew"],
                power=20, scf_config=angular_case("lblnew"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--numproc-flag", default="-n")
    parser.add_argument("--work", type=Path)
    args = parser.parse_args()
    if args.work:
        args.work.mkdir()
        run(args.work.resolve(), args.binaries.resolve(), args.mpiexec, args.numproc_flag)
    else:
        with tempfile.TemporaryDirectory(prefix="lbl-angular-") as folder:
            run(Path(folder), args.binaries.resolve(), args.mpiexec, args.numproc_flag)

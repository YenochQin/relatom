"""Exercise adjacent csfs-split layers through the serial and MPI producers and solvers."""

from __future__ import annotations

import argparse
import hashlib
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
from reuse_output import pair_counts
from spin_angular_compare import Dataset, compare
from test_csf_descriptors import Record, Shell, basic_blocks, write_fixture
from test_rmcdhf_mcp_paths import (
    ANSWERS,
    GROUP,
    HEADER,
    execute,
    make_basis,
    pad_first_group,
)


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


def prepare_command(rcsfs: str, root: Path, source: Path, output: Path) -> list[str]:
    return [
        sys.executable,
        str(SUITE / "scripts" / "prepare_lbl_angular.py"),
        "--rcsfs",
        rcsfs,
        "--source",
        str(root / "lblold_desc.parquet"),
        "--source-header",
        str(root / "lblold_header.toml"),
        "--target",
        str(root / "lblnew_desc.parquet"),
        "--target-header",
        str(root / "lblnew_header.toml"),
        "--source-output",
        str(source),
        "--output",
        str(output),
    ]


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
            command("spin-angular", ranks) + ["--csf-descriptors", str(descriptor), *options],
            work,
            "case\n" + ("n\n" if ranks else "y\n"),
            name="angular",
        )

    def counts(log: str, reused: int, regular: int) -> None:
        rows = pair_counts(log, "LBL")
        assert rows and [sum(map(int, column)) for column in zip(*rows)] == [reused, regular], log

    def native(work: Path, layers: Path, ranks: int, *, check_failures: bool = False) -> str:
        work.mkdir()
        angular_mpi = command("spin-angular", ranks)
        for stem in ("old", "new"):
            for suffix in ("_desc.parquet", "_header.toml"):
                shutil.copyfile(layers / ("lbl" + stem + suffix), work / (stem + suffix))
        # The workflow preserves raw pairs alongside its renamed calculation inputs.
        for suffix in ("_desc.parquet", "_header.toml"):
            shutil.copyfile(layers / ("lblold" + suffix), work / ("lblold" + suffix))
        assert not list(layers.glob("*.lbl-prefix.json"))
        execute(angular_mpi, work, "old\nn\ns\n", name="save")
        answers = "new\nn\ny\n"
        if check_failures:
            shards = Dataset(work).paths
            original = {p: p.read_bytes() for p in shards}
            header_path = work / "new_header.toml"
            saved_header = header_path.read_bytes()
            assert b"[lbl.parent]" in saved_header
            header_path.write_bytes(saved_header.replace(b"layer = 2", b"layer = 3"))
            execute(angular_mpi, work, answers, name="invalid", failure="source_header_sha256")
            header_path.write_bytes(saved_header)
            execute(angular_mpi, work, "old\nn\ny\n", name="nonadjacent", failure="no LBL parent")
            execute(command("spin-angular", 1), work, answers, name="layout", failure="incompatible rank layout")
            receipt = Path(str(shards[0]) + ".lbl-source")
            saved = receipt.read_bytes()
            receipt.write_bytes(saved.replace(hashlib.sha256(original[shards[0]]).hexdigest().encode(), b"0" * 64))
            execute(angular_mpi, work, answers, name="checksum", failure="LBL shard checksum")
            receipt.write_bytes(saved)
            assert all(p.read_bytes() == payload for p, payload in original.items())
            assert not list(work.glob("*/*.part-*"))
        log = execute(angular_mpi, work, answers, name="reuse")
        assert "Reuse spin-angular coefficients from the previous layer?" in log
        for shard in Dataset(work).paths:
            assert hashlib.sha256(shard.read_bytes()).hexdigest() in Path(str(shard) + ".lbl-source").read_text()
        return log

    # Added 3d shells precede old p shells, shifting their packed indices and adding k=4,5.
    blocks = basic_blocks()
    blocks[0].insert(1, blocks[0].pop(3))  # AS2 split changes the original row order.
    blocks[0].insert(1, Record((Shell("3d", 2, 0, 0),), 0))
    blocks.insert(1, [Record((Shell("3d", 2, 8, 2),), 8)])
    descriptor, header, _ = write_fixture(
        root / "input", ["1s"], ["2s", "3d-", "3d", "2p-", "2p", "3s", "3p-", "3p"], blocks
    )
    split(rcsfs, root, descriptor, header, ("3s,2p", "3s,3p,3d"))
    old, new = root / "lblold_desc.parquet", root / "lblnew_desc.parquet"
    cold = root / "cold"
    angular(cold, 0, new)
    reference = Dataset(cold)
    total = sum(n * (n + 1) // 2 for n in reference.ncfs)
    for source_ranks, target_ranks in ((0, 0), (2, 4)):
        source = root / f"source-{source_ranks}"
        angular(source, source_ranks, old, "--save-lbl-source")
        old_set = Dataset(source)
        reused = sum(n * (n + 1) // 2 for n in old_set.ncfs)
        assert old_set.kmax == 3 and reference.kmax == 5
        package = root / f"prefix-{source_ranks}"
        subprocess.run(prepare_command(rcsfs, root, source, package), check=True)
        restored = root / f"target-{target_ranks}"
        log = angular(restored, target_ranks, new, "--lbl-reuse", str(package))
        counts(log, reused, total - reused)
        report = compare(reference, Dataset(restored), atol=0, rtol=0, keyorb=215)
        assert report["status"] == "equal", report
        print(
            f"source {source_ranks}, target {target_ranks}: {reused}/{total} pairs reused, "
            f"{sum(c['compared'] for c in report['channels'])} identical signed contributions"
        )

        if source_ranks:
            native_output = root / "native"
            counts(native(native_output, root, source_ranks, check_failures=True), reused, total - reused)
            report = compare(reference, Dataset(native_output), atol=0, rtol=0, keyorb=215)
            assert report["status"] == "equal", report
            print(f"Native LBL: {reused}/{total} pairs reused, identical signed contributions")
            # Archived flat shards and their receipts remain valid input for LBL preparation.
            flat = root / "flat-source"
            flat.mkdir()
            for path in old_set.paths:
                assert path.parent.name == f"{int(path.stem.removeprefix('mpi_')):03d}"
                for source_file in (path, path.with_suffix(path.suffix + ".lbl-source")):
                    shutil.copyfile(source_file, flat / source_file.name)
            flat_package = root / "flat-prefix"
            subprocess.run(prepare_command(rcsfs, root, flat, flat_package), check=True)
            for block in package.glob("block-*.bin"):
                assert (flat_package / block.name).read_bytes() == block.read_bytes()

            # A second independent generation in the target layout exercises empty ranks.
            same_layout = root / "same-layout"
            log = angular(same_layout, source_ranks, new, "--lbl-reuse", str(package))
            counts(log, reused, total - reused)
            mpi_full = root / "mpi-full"
            angular(mpi_full, source_ranks, new)
            assert compare(Dataset(mpi_full), Dataset(same_layout))["status"] == "equal"

        stale = root / f"stale-{source_ranks}"
        counts(angular(stale, target_ranks, old, "--lbl-reuse", str(package)), 0, reused)
        assert compare(old_set, Dataset(stale))["status"] == "equal"
        if not source_ranks:
            # Explicit block mapping forces exact matching of the same prefix.
            exact_package = root / "exact-prefix"
            cmd = prepare_command(rcsfs, root, source, exact_package)
            cmd.extend(["--block", "0=0"])
            subprocess.run(cmd, check=True)
            for block in package.glob("block-*.bin"):
                assert block.read_bytes() == (exact_package / block.name).read_bytes()
            # In the original row order a new d-shell row interrupts the first block at position 2.
            partial_package = root / "partial-prefix"
            cmd[cmd.index("--output") + 1] = str(partial_package)
            cmd[cmd.index("--target") + 1] = str(descriptor)
            cmd[cmd.index("--target-header") + 1] = str(header)
            subprocess.run(cmd, check=True)
            partial = root / "partial-target"
            partial_log = angular(partial, 0, descriptor, "--lbl-reuse", str(partial_package))
            counts(partial_log, 7, total - 7)
            full_original = root / "original-order"
            angular(full_original, 0, descriptor)
            assert compare(Dataset(full_original), Dataset(partial))["status"] == "equal"
            # One damaged target block must fall back independently.
            damaged_package = shutil.copytree(package, root / "damaged-prefix")
            with (damaged_package / "block-1.bin").open("ab") as stream:
                stream.write(b"x")
            damaged = root / "damaged"
            block_pairs = old_set.ncfs[0] * (old_set.ncfs[0] + 1) // 2
            counts(
                angular(damaged, 0, new, "--lbl-reuse", str(damaged_package)),
                reused - block_pairs,
                total - reused + block_pairs,
            )
            assert compare(reference, Dataset(damaged))["status"] == "equal"
            restricted = root / "restricted"
            restricted.mkdir()
            cmd = command("spin-angular", 0) + ["--csf-descriptors", str(new)]
            answers = "case\nn\n" + "1\n" * len(reference.ncfs)
            log = execute(cmd + ["--lbl-reuse", str(package)], restricted, answers, name="reuse")
            assert "target interaction options" in log and "reused_pairs = " in log
            full_restricted = root / "full-restricted"
            full_restricted.mkdir()
            execute(cmd, full_restricted, answers, name="cold")
            assert compare(Dataset(restricted), Dataset(full_restricted))["status"] == "equal"
            broken_source = shutil.copytree(source, root / "bad-serial")
            with (broken_source / "spin-angular.31").open("ab") as stream:
                stream.write(b"x")
        else:
            # Independent transport fixture: split one physical T term into two equal contributions.
            split_source = shutil.copytree(source, root / "duplicate-source")
            shard = split_source / "000/mpi_000.spin-angular-index"
            pad_first_group(shard, 1)
            payload = bytearray(shard.read_bytes())
            directory = HEADER.unpack_from(payload)[-3] - 1
            position = GROUP.unpack_from(payload, directory)[0] - 1
            (coefficient,) = struct.unpack_from("=d", payload, position + 24)
            assert coefficient != 0
            for offset in (8, 24):
                struct.pack_into("=d", payload, position + offset, coefficient / 2)
            shard.write_bytes(payload)
            receipt = shard.with_suffix(shard.suffix + ".lbl-source")
            lines = receipt.read_text().splitlines()
            lines[3] = hashlib.sha256(payload).hexdigest()
            receipt.write_text("\n".join(lines) + "\n")
            duplicate_package = root / "duplicate-prefix"
            subprocess.run(prepare_command(rcsfs, root, split_source, duplicate_package), check=True)
            duplicate_target = root / "duplicate-target"
            counts(
                angular(duplicate_target, 0, new, "--lbl-reuse", str(duplicate_package)), reused, total - reused
            )
            duplicate = Dataset(duplicate_target)
            assert compare(reference, duplicate, sum_duplicates=True)["status"] == "equal"
            report = compare(reference, duplicate)
            assert (
                report["channels"][0]["candidate_contributions"]
                == report["channels"][0]["reference_contributions"] + 1
            )

            broken_source = shutil.copytree(source, root / "bad-mpi")
            missing = broken_source / "001/mpi_001.spin-angular-index"
            missing.rename(broken_source / missing.name)
            foreign = root / "foreign-mpi"
            angular(foreign, 2, old, "--save-lbl-source")
            mixed = shutil.copytree(source, root / "mixed-mpi")
            for suffix in ("", ".lbl-source"):
                shard = "001/mpi_001.spin-angular-index" + suffix
                shutil.copyfile(foreign / shard, mixed / shard)
            rejected = root / "mixed-prefix"
            attempt = subprocess.run(
                prepare_command(rcsfs, root, mixed, rejected), check=False, capture_output=True, text=True
            )
            assert (
                attempt.returncode and "inconsistent indexed shard" in attempt.stderr and not rejected.exists()
            )
        bad = root / f"rejected-{source_ranks}"
        result = subprocess.run(
            prepare_command(rcsfs, root, broken_source, bad), check=False, capture_output=True, text=True
        )
        assert result.returncode != 0 and not bad.exists()
        assert ("missing" if source_ranks else "checksum mismatch") in result.stderr, result.stderr

    # A merged shard and its new receipt must themselves be usable on the next layer.
    chain = root / "chain"
    chain.mkdir()
    subprocess.run(
        [rcsfs, "csfs-split", descriptor, "--header", header, "--prefix", "as",
         "--space", "1=2s,2p", "--space", "2=3s,2p", "--space", "3=3s,3p,3d"],
        cwd=chain, check=True,
    )
    program = command("spin-angular", 2)
    execute(program, chain, "as1\nn\ns\n", name="as1")
    for layer in (2, 3):
        previous = sum(n * (n + 1) // 2 for n in Dataset(chain).ncfs)
        log = execute(program, chain, f"as{layer}\nn\ny\n", name=f"as{layer}")
        current = Dataset(chain)
        counts(log, previous, sum(n * (n + 1) // 2 for n in current.ncfs) - previous)
        control = root / f"control-{layer}"
        angular(control, 2, chain / f"as{layer}_desc.parquet")
        assert compare(Dataset(control), current, atol=0, rtol=0, keyorb=215)["status"] == "equal"
        print(f"Native AS{layer}: {previous} pairs reused, identical to full MPI")

    # Same target order, initial orbitals and two SCF iterations on each side.
    scf = root / "scf"
    scf.mkdir()
    pool = scf / "pool"
    make_basis(pool)
    split(rcsfs, scf, pool / "case_desc.parquet", pool / "case_header.toml", ("1s,2p", "2s,2p"))
    source = scf / "source"
    angular(source, 0, scf / "lblold_desc.parquet", "--save-lbl-source")
    package = scf / "prefix"
    subprocess.run(prepare_command(rcsfs, scf, source, package), check=True)
    for ranks in (0, 2):
        outputs = []
        for mode in (("full", "reuse", "native") if ranks else ("full", "reuse")):
            work = scf / f"{mode}-{ranks}"
            options = [] if mode == "full" else ["--lbl-reuse", str(package)]
            log = (native(work, scf, ranks) if mode == "native"
                   else angular(work, ranks, scf / "lblnew_desc.parquet", *options))
            if options:
                counts(log, 4, 7)
            for suffix in ("_desc.parquet", "_header.toml"):
                shutil.copyfile(scf / ("lblnew" + suffix), work / ("case" + suffix))
            shutil.copyfile(pool / "nucleus.nml", work / "nucleus.nml")
            execute(command("wfn-estimator", 0), work, "case\ny\n2\n*\n", name="estimate")
            log = execute(command("mcdhf", ranks), work, ANSWERS, name="scf")
            assert re.findall(r"Iteration number\s+(\d+)", log) == ["1", "2"], log
            outputs.append(
                [(work / ("case" + suffix)).read_bytes() for suffix in (".initial.wfn", ".mix", ".wfn")]
            )
        assert all(output == outputs[0] for output in outputs), f"changed fixed-iteration result for {ranks=}"
        print(f"SCF {ranks=}: energies, mixing vectors and radial streams bit-identical after two iterations")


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

"""Compare defaults, explicit powers and index overrides across two SCF iterations."""

from __future__ import annotations

import argparse
import csv
import re
import shutil
import struct
import tempfile
from pathlib import Path

from compare_windowed import compare_shard, without_generation
from test_angular_sparse_storage import BLOCK, BLOCK_FIELDS, HEADER, HEADER_FIELDS
from test_rmcdhf_mcp_paths import (
    ANSWERS, MAX_BATCH_RECORDS, check_group_sums, check_root_energies, density_environment, execute, expect_replay,
    make_basis,
)


def run(root: Path, binaries: Path, mpiexec: str | None) -> None:
    template = root / "inputs"
    make_basis(template)
    execute([str(binaries / "wfn-estimator")], template, "case\ny\n2\n*\n", name="orbitals")
    launcher = [mpiexec, "-n", "2"] if mpiexec else []
    suffix = "_mpi" if mpiexec else ""
    generator = [*launcher, str(binaries / f"spin-angular{suffix}")]
    solver = [*launcher, str(binaries / f"mcdhf{suffix}")]
    answers = "case\nn\nn\n" if mpiexec else "case\ny\n"
    shards = ["mpi_000.spin-angular", "mpi_001.spin-angular"] if mpiexec else ["case.spin-angular"]
    traces = ["000/case.spin-angular.bits", "001/case.spin-angular.bits"] if mpiexec else ["case.spin-angular.bits"]
    baseline: dict[str, bytes] = {}
    for power in (None, 1, 20, 23):
        source = shutil.copytree(template, root / f"source-{power}")
        env = density_environment()
        env.pop("RELATOM_ANGULAR_WINDOW_POWER", None)
        if power:
            env["RELATOM_ANGULAR_WINDOW_POWER"] = str(power)
        execute(generator, source, answers, name="angular", environment=env)
        for shard in shards:
            path = source / shard
            reference = root / "source-None" / shard
            with path.open("rb") as stream:
                stream.seek(84)
                assert struct.unpack("<i", stream.read(4)) == (100 + (power or 20),)
            if power:
                compare_shard(reference, path, power)
            if power == 20:
                assert without_generation(reference) == without_generation(path)
        cases: list[tuple[str | None, str | None]] = [("block", "64"), ("direct", "64"), ("block", "0")]
        if power is None:
            cases.insert(0, (None, None))  # Production defaults without a profiling override.
        for mode, budget in cases:
            # Zero table budget exercises the reporting callback in both replay paths.
            if mode == "direct" and power != 1:
                continue
            if budget == "0" and power == 20:
                continue
            work = shutil.copytree(source, root / f"solve-{power}-{mode}-{budget}")
            env = density_environment(mode, budget)
            env.pop("RELATOM_ANGULAR_WINDOW_POWER", None)
            env.pop("RELATOM_POTENTIAL_PROFILE", None)
            env.pop("RELATOM_POTENTIAL_INDEX", None)
            requested = {(1, "block"): "scan", (20, "block"): "lookup", (23, "block"): "bitmap",
                         (1, "direct"): "both"}.get((power, mode))
            if requested and budget != "0":
                env["RELATOM_POTENTIAL_INDEX"] = requested
                env["RELATOM_POTENTIAL_PROFILE"] = "counts"
            elif power is None and budget == "64":
                # Check the effective default through the same CSV as explicit modes.
                requested = "both"
                env["RELATOM_POTENTIAL_PROFILE"] = "counts"
            batch = ["--timings", "solver.csv"]
            if mpiexec:
                batch = ["--spin-angular-trace"]
                if power in (1, 23):
                    batch.append(f"--spin-angular-read-batch={1 if power == 1 else MAX_BATCH_RECORDS}")
            log = execute([*solver, "--spin-angular-verify", *batch], work, ANSWERS, name="scf", environment=env)
            if not mpiexec:
                with (work / "solver.csv").open(newline="") as stream:
                    timings = list(csv.DictReader(stream))
                preload = [row for row in timings if row["stage"] == "angular_preload"]
                assert len(preload) == 1 and int(preload[0]["bytes"]) > 0, preload
                reads = {"sparse_structure_read", "matrix_payload_read", "potential_payload_read"}
                assert all(int(row["bytes"]) == 0 for row in timings if row["stage"] in reads)
            profiles = list(work.rglob("*.potential.csv"))
            if "RELATOM_POTENTIAL_PROFILE" in env:
                assert len(profiles) == len(shards), profiles
                readings = []
                for profile in profiles:
                    with profile.open(newline="") as stream:
                        rows = list(csv.DictReader(stream))
                    assert rows and all(row["requested"] == requested for row in rows)
                    readings.extend(rows)
                assert any(int(row["lookup_B"]) > 0 for row in readings) == (requested in ("lookup", "both"))
                assert any(int(row["bitmap_B"]) > 0 for row in readings) == (requested in ("bitmap", "both"))
            else:
                assert not profiles
            assert ("group table to on-demand replay" in log) == expect_replay(budget, mpi=bool(mpiexec)), log
            assert re.findall(r"Iteration number\s+(\d+)", log) == ["1", "2"], log
            if mpiexec:
                check_root_energies(log, work)
            stages = set()
            for rank, name in enumerate(traces):
                lines = (work / name).read_bytes().splitlines()
                stages.update(line.split()[0] for line in lines if line.strip())
                if mpiexec:
                    for epoch in (1, 2):
                        check_group_sums(lines, rank, epoch)
            assert {b"H", b"H_shifted", b"group", b"normalized"} <= stages, stages
            for name in ["case.mix", "case.wfn", *traces]:
                content = (work / name).read_bytes()
                assert content and baseline.setdefault(name, content) == content, (power, mode, budget, name)
    old = shutil.copytree(root / "source-None", root / "retired-format")
    for name in shards:
        with (old / name).open("r+b") as stream:
            stream.seek(84)
            stream.write(struct.pack("<i", 1))
    execute(solver, old, ANSWERS, name="reject-global", failure="Global CSC is no longer supported")
    if not mpiexec:
        for variable, error in (("RELATOM_POTENTIAL_INDEX", "Expected scan, lookup, bitmap or both"),
                                ("RELATOM_POTENTIAL_PROFILE", "Expected off, counts, first or timing")):
            invalid_work = shutil.copytree(root / "source-None", root / variable)
            env = density_environment()
            env.pop("RELATOM_POTENTIAL_INDEX", None)
            env.pop("RELATOM_POTENTIAL_PROFILE", None)
            env[variable] = "invalid"
            execute([*solver, "--timings", "solver.csv"], invalid_work, ANSWERS,
                    name="invalid-setting", failure=error, environment=env)
    if mpiexec:
        for kind in ("generation", "order"):
            work = shutil.copytree(root / "source-1", root / f"mixed-{kind}")
            path = work / shards[1]
            data = bytearray(path.read_bytes())
            if kind == "order":
                struct.pack_into("<i", data, 84, 120)
            else:
                other = struct.unpack_from("<q", data, 104)[0] ^ 1
                struct.pack_into("<q", data, 104, other)
                struct.pack_into("<q", data, len(data) - 16, other)
            path.write_bytes(data)
            execute(solver, work, ANSWERS, name="reject", failure="inconsistent spin-angular shard")
    else:
        work = shutil.copytree(root / "source-1", root / "corrupt")
        shard = work / shards[0]
        data = bytearray(shard.read_bytes())
        block = dict(zip(BLOCK_FIELDS, BLOCK.unpack_from(data, HEADER.size), strict=True))
        fields = dict(zip(HEADER_FIELDS, HEADER.unpack_from(data), strict=True))
        slot_offset = block["directory_offset"] + 8 * (fields["kmax"] + 3) + 4 * block["group_count"]
        assert block["group_count"] > 0
        struct.pack_into("<i", data, slot_offset, 0)
        shard.write_bytes(data)
        execute(solver, work, ANSWERS, name="rejected", failure="Invalid slot")
        for invalid in ("0", "24", "x"):
            env = density_environment()
            env["RELATOM_ANGULAR_WINDOW_POWER"] = invalid
            execute(generator, work, answers, name=f"power-{invalid}", environment=env, failure="Expected 1 through 23")
            assert shard.read_bytes() == data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="windowed-csc-") as folder:
        run(Path(folder), args.binaries.resolve(), args.mpiexec)

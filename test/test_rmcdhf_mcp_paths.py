"""Compare the ordinary MPI EOL MCP paths and exercise rank-local format boundaries."""

from __future__ import annotations

import argparse
import csv
import math
import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

from angular_scf_case import angular_case, estimate_command
from mixing_stream import read_stream
from native_fixture import descriptors
from relatom_config import angular, diagnostic, write_config
from test_angular_sparse_storage import parse_file
from test_csf_descriptors import Record, Shell, text_record

MAX_BATCH_RECORDS = 262_144
ISODATA = Path(__file__).resolve().parents[1] / "data" / "nucleus.nml"

# GNU 16.2.1, T6/DEFCOR8 before the terminal report change, two MPI ranks.
# Two equally weighted roots in 0+ and 1- blocks. Both epochs were compared
# byte-for-byte against the same fixture after the report change.
REFERENCE_ENERGIES = (
    (-774.6263102805, -488.6973378799),
    (-774.6863914062, -488.6841559427),
    (-774.6862299237, -488.6843161829),
)
# (rank, block, channel, label) -> sums before occupation normalization in epochs 1 and 2.
REFERENCE_CONTRACTIONS = {
    (0, 1, 31, 217): (1.930976995531147e-05, 1.8885418897295052e-05),
    (0, 1, 32, 10031042): (-0.001094089238637673, -0.001083921560282167),
    (0, 1, 32, 10031257): (1.9309769955311464e-05, 1.8885418897295045e-05),
    (0, 2, 33, 10077268): (-0.055555555555555566, -0.055555555555555566),
    (1, 1, 31, 217): (-0.017646390941546176, -0.01742055697403197),
    (1, 1, 32, 9984817): (-0.017646390941546172, -0.01742055697403197),
    (1, 1, 32, 10031042): (7.786105044937591e-05, 7.588060980010956e-05),
    (1, 1, 33, 10077268): (-0.0002781680085593664, -0.0002800797313727354),
    (1, 1, 33, 10077483): (4.9094352311670065e-06, 4.879894676362957e-06),
}


def check_root_energies(log: str, work: Path) -> None:
    printed = re.findall(r"^Level +1 +Energy =\s*(\S+)", log, re.MULTILINE)
    for value, reference in zip(printed, (e for pair in REFERENCE_ENERGIES for e in pair), strict=True):
        assert re.fullmatch(r"-?\d\.\d{12}E[+-]\d{3}", value), value
        assert math.isclose(float(value), reference, rel_tol=0, abs_tol=1e-9), (value, reference)
    blocks = read_stream(work / "case.mix", work / "case_desc.parquet")
    assert [(b.two_j, b.parity, b.roots) for b in blocks] == [(0, 1, [1]), (2, -1, [1])]
    for block, reference in zip(blocks, REFERENCE_ENERGIES[-1], strict=True):
        assert math.isclose(block.energies[0], reference, rel_tol=0, abs_tol=1e-9), (block.energies, reference)


def check_group_sums(lines: list[bytes], rank: int, epoch: int) -> int:
    expected = {key for key in REFERENCE_CONTRACTIONS if key[0] == rank}
    observed = set()
    for line in lines:
        fields = line.split()
        if fields[0] != b"group" or int(fields[1]) != epoch:
            continue
        key = (rank, int(fields[3]), int(fields[4]), int(fields[5]))
        value, = struct.unpack(">d", bytes.fromhex(fields[6].decode("ascii")))
        reference = REFERENCE_CONTRACTIONS[key][epoch - 1]
        assert math.isclose(value, reference, rel_tol=1e-10), (epoch, key, value, reference)
        observed.add(key)
    assert observed == expected, (epoch, observed, expected)
    return len(observed)


def make_basis(folder: Path, *, reversed_order: bool = False) -> None:
    folder.mkdir()
    def pair(orbital: str) -> Record:
        return Record((Shell(orbital, 2),), 0)

    open_pair = Record((Shell("1s", 1, 1, 1), Shell("2s", 1, 1, 1)), 0)
    even = [pair("1s"), open_pair, pair("2s"), pair("2p-")]
    if reversed_order:
        even.reverse()
    odd = Record((Shell("1s", 1, 1, 1), Shell("2p-", 1, 1, 1)), 2, -1)
    path = folder / "case.c"
    path.write_text(
        "Core subshells:\n\nPeel subshells:\n1s 2s 2p-\nCSF(s):\n"
        + "".join(map(text_record, even)) + " *\n" + text_record(odd),
        encoding="ascii",
    )
    descriptors(path)
    shutil.copyfile(ISODATA, folder / "nucleus.nml")


def expect_replay(budget: str | None, *, mpi: bool) -> bool:
    # An unmeasured MPI domain has no automatic cache grant. Keep testing this
    # default as well as explicit table/replay runs on hosts without procfs.
    return budget == "0" or (mpi and budget is None and not Path("/proc/meminfo").exists())


def density_environment(budget: str | None = None) -> dict[str, str]:
    env = os.environ.copy()
    env.pop("RELATOM_MEMORY_POLICY", None)
    if budget is not None and not Path("/proc/meminfo").exists():
        env["RELATOM_MEMORY_POLICY"] = "report"
    if budget is None:
        env.pop("RELATOM_CONTRACTION_MIB", None)
    else:
        env["RELATOM_CONTRACTION_MIB"] = budget
    return env


def execute(
    command: list[str], work: Path, settings: str = "", *, name: str, failure: str | None = None,
    environment: dict[str, str] | None = None,
) -> str:
    if settings:
        write_config(work, settings)
    result = subprocess.run(
        command, cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=30, check=False,
        env=(environment if environment is not None else os.environ) | {
            "MPI_TMP": str(work),
            "OMP_NUM_THREADS": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "OMPI_MCA_rmaps_base_oversubscribe": "1",
        },
    )
    output = result.stdout + result.stderr
    (work / f"{name}.log").write_text(output)
    if failure:
        assert result.returncode != 0 and failure in output, output
        assert "SIGSEGV" not in output, output
    else:
        assert result.returncode == 0 and "Calculation Completed :" in output, output
    return output


def check_energy_resets(inputs: Path, command: list[str]) -> None:
    # The mismatched Z=28 seed and Z=6 potential cause one reset per 1s update.
    work = shutil.copytree(inputs, inputs.parent / "reset")
    nucleus = work / "nucleus.nml"
    nucleus.write_text(re.sub(r"nuclear_charge\s*=\s*\S+", "nuclear_charge = 6.0", nucleus.read_text()))
    result = subprocess.run(
        command, cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True, timeout=30, check=False,
        env=os.environ | {"MPI_TMP": str(work), "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
    )
    message = "reset to lower_trial_energy_bound"
    assert result.returncode == 0 and message not in result.stdout, result.stdout + result.stderr
    resets = [line for line in result.stderr.splitlines() if message in line]
    assert all("orbital_energy_parameters(1s)" in line for line in resets), result.stderr
    rows = [line.split() for line in result.stdout.splitlines() if line.startswith("  1s ") and len(line) == 80]
    assert len(resets) == len(rows) >= 2 and len(set(resets)) >= 2, (rows, result.stderr)
    assert int(rows[0][-1].split("/")[0]) > 0 and rows[1][-1].startswith("0/"), result.stdout
    # Each analytic return belongs to the next orbital update, even for repeated 1s solves.
    fallback = "Returned hydrogenic function"
    assert fallback not in result.stderr, result.stderr
    pending = 0
    for line in result.stdout.splitlines():
        if fallback in line:
            assert re.search(r"for\s+1s\s+with effective charge", line), line
            pending += 1
        elif line.startswith("  1s ") and len(line) == 80:
            assert pending == int(line.split()[-1].startswith("0/")), result.stdout
            pending = 0
    assert pending == 0, result.stdout


def check_multiplier_sides(indexed: Path, solver: list[str]) -> None:
    def read_potentials(work: Path, rank: str) -> list[list[bytes]]:
        lines = (work / rank / "case.spin-angular.bits").read_bytes().splitlines()
        return [line.split() for line in lines if line.startswith((b"multiplier_radial ", b"multiplier "))]

    # Keep the original launch-directory regression even on hosts with a short TMPDIR.
    parent = indexed.parent / ("deep-launch-" + "d" * 120)
    parent.mkdir()
    # Exchange composition also requests the frozen member of a multiplier pair.
    for varied, orbital_ids in [("1s", {1}), ("2s", {2}), ("1s,2s", {1, 2})]:
        runs = []
        for name in ("ordinary", "debug"):
            work = shutil.copytree(indexed, parent / f"multipliers-{varied}-{name}")
            settings = angular_case(varied=varied, iterations=1) + "spin_angular_verify=true\nspin_angular_trace=true\n"
            if name == "debug":
                settings += 'debug=["exchange_composition"]\n'
            (work / "relatom.toml").write_text(settings, encoding="utf-8")
            # The frozen-side comparator requires one table build per epoch.
            execute(solver, work, name="scf",
                    environment=density_environment(budget="64"))
            runs.append(work)
        ordinary, diagnostic = runs
        for output in ("case.mix", "case.wfn"):
            assert (ordinary / output).read_bytes() == (diagnostic / output).read_bytes()
        for rank in ("000", "001"):
            used, both = read_potentials(ordinary, rank), read_potentials(diagnostic, rank)
            assert {int(row[2]) for row in used if row[0] == b"multiplier_radial"} == orbital_ids
            assert {int(row[2]) for row in both if row[0] == b"multiplier_radial"} == {1, 2}
            assert any(row[0] == b"multiplier" for row in used)
            assert used == [row for row in both if row[0] == b"multiplier" or int(row[2]) in orbital_ids]
        if varied == "1s":
            for work in runs:
                (work / "scf.log").rename(work / "scf.stdout")
            compare = Path(__file__).resolve().parents[1] / "scripts/compare_frozen_multiplier_runs.py"
            command = [sys.executable, str(compare), str(diagnostic), str(ordinary), "--state", "case",
                       "--ranks", "2", "--pairs", "1", "--before-calls", "3", "--after-calls", "2"]
            subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
            wrong_count = subprocess.run([*command[:-1], "5"], capture_output=True, text=True, check=False)
            assert wrong_count.returncode != 0 and "wrong potential count" in wrong_count.stderr
            capped = subprocess.run([*command, "--converged"], capture_output=True, text=True, check=False)
            assert capped.returncode != 0 and "SCF convergence criterion" in capped.stderr


def run_paths(root: Path, binaries: Path, mpiexec: str) -> None:
    launcher = [mpiexec, "-n", "2"]
    template = root / "template"
    make_basis(template)
    execute(estimate_command(binaries, template), template, name="orbitals")
    indexed = shutil.copytree(template, root / "indexed")
    execute([*launcher, str(binaries / "spin-angular_mpi")], indexed, angular(), name="angular")
    shards = sorted(p for p in indexed.glob("mpi_*.spin-angular*") if p.suffix != ".lock")
    assert [p.name for p in shards] == ["mpi_000.spin-angular", "mpi_001.spin-angular"]
    raw = [parse_file(path) for path in shards]
    assert raw[1]["blocks"][1]["local_columns"] == 0
    # Stale files from an indexed run must not shadow the published shards.
    for rank in ("000", "001"):
        (indexed / rank / f"mpi_{rank}.spin-angular-index").write_bytes(b"obsolete")
    (indexed / "relatom.toml").write_text(angular_case(), encoding="utf-8")
    solver = [*launcher, str(binaries / "mcdhf_mpi")]
    check_energy_resets(indexed, solver)
    observed = [*launcher, str(diagnostic(binaries / "mcdhf_mpi"))]
    retained: dict[str, bytes] = {}
    for name, mode, budget, batch in (
        ("default", None, None, None),
        ("direct", "direct", "64", 1),
        ("block", "block", "64", MAX_BATCH_RECORDS),
        ("replay", None, "0", 1),
    ):
        work = shutil.copytree(indexed, root / name)
        settings = angular_case() + "spin_angular_trace=true\nspin_angular_verify=true\n"
        if mode:
            settings += f'density_mode="{mode}"\n'
        if batch is not None:
            settings += f"spin_angular_read_batch={batch}\n"
        log = execute(observed, work, settings, name="scf", environment=density_environment(budget))
        assert re.findall(r"Iteration number\s+(\d+)", log) == ["1", "2"], log
        assert ("group table to on-demand replay" in log) == expect_replay(budget, mpi=True), log
        assert "SCF stop reason=limit iteration=2" in log
        check_root_energies(log, work)
        for filename in ("case.mix", "case.wfn", "000/case.spin-angular.bits", "001/case.spin-angular.bits"):
            data = (work / filename).read_bytes()
            assert retained.setdefault(filename, data) == data, (name, filename)
        stages = set()
        for rank, shard in enumerate(raw):
            folder = work / f"{rank:03}"
            lines = (folder / "case.spin-angular.bits").read_bytes().splitlines()
            stages.update(line.split()[0] for line in lines)
            with (folder / "case.spin-angular.io.csv").open(newline="") as stream:
                trace = list(csv.DictReader(stream))
            calls = [row for row in trace if row["phase"] == "potential_coefficients"]
            assert {(row["epoch"], row["orbital"]) for row in calls} == {("1", "1"), ("2", "1")}
            assert len(calls) > 2
            scans = [row for row in trace if row["source"] == "contraction" and row["phase"] == "channel"]
            densities = {row["source"] for row in trace if row["phase"] == "density"}
            assert densities == {"direct" if mode == "direct" else "window"}
            if expect_replay(budget, mpi=True):
                assert scans and all(row["orbital"] == "1" and int(row["channel"]) >= 31 for row in scans)
                continue
            assert scans and all(row["channel"] == "0" for row in scans)
            assert max(Counter((r["epoch"], r["block"]) for r in scans).values()) == 1
            for epoch in ("1", "2"):
                used = check_group_sums(lines, rank, int(epoch))
                assert sum(int(r["groups_read"]) for r in scans if r["epoch"] == epoch) == used
                for row in (r for r in scans if r["epoch"] == epoch):
                    block = shard["blocks"][int(row["block"]) - 1]
                    assert int(row["groups_read"]) + int(row["groups_skipped"]) == block["group_count"]
                    assert int(row["contributions"]) + int(row["skipped_contributions"]) == block["contribution_count"]
            assert not any(row["source"] == "matrix_skip" for row in trace)
            for row in trace:
                if row["source"] == "matrix" and row["phase"] == "channel":
                    block = shard["blocks"][int(row["block"]) - 1]
                    assert row["channel"] == "0"
                    assert int(row["groups_read"]) == block["group_count"]
                    assert int(row["contributions"]) == block["contribution_count"]
                    assert row["reason"].startswith("ANG-CSFS batch_records=")
        assert {b"group", b"normalized", b"DA", b"YA", b"XA", b"H", b"H_shifted", b"multiplier", b"radial"} <= stages
    check_multiplier_sides(indexed, observed)
    for option in ("0", str(MAX_BATCH_RECORDS + 1), "-2", "2.5", '""', "9223372036854775807"):
        execute(solver, indexed, angular_case() + f"spin_angular_read_batch={option}\n",
                name="bad-batch", failure="spin_angular_read_batch")
    write_config(indexed, angular_case())
    for option in ("--mcp-trace", "--mcp-verify", "--mcp-read-batch=1", "--spin-angular-read-batch=1"):
        execute([*solver, option], indexed, name="retired-option", failure="Usage:")
    reordered = root / "reordered"
    make_basis(reordered, reversed_order=True)
    for name, error in (("basis", "basis identifier does not match"), ("rank", "Incompatible rank"), ("mixed", "inconsistent spin-angular"),
                        ("truncated", "Open "), ("missing", "Open "), ("old-layout", "Open ")):
        work = shutil.copytree(indexed, root / name)
        shard = work / shards[1].name
        if name == "basis":
            for suffix in ("_desc.parquet", "_header.toml"):
                shutil.copyfile(reordered / ("case" + suffix), work / ("case" + suffix))
        elif name == "rank":
            shutil.copyfile(shards[0], shard)
        elif name == "mixed":
            data = bytearray(shard.read_bytes())
            data[104] ^= 1
            data[-16] ^= 1
            shard.write_bytes(data)
        elif name == "truncated":
            shard.write_bytes(shard.read_bytes()[:-1])
        elif name == "old-layout":
            shard.rename(work / "001" / (shard.name + "-index"))
        else:
            shard.unlink()
        execute(solver, work, name="rejected", failure=error)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec", required=True)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="mcdhf-paths-") as temporary:
        run_paths(Path(temporary), args.binaries.resolve(), args.mpiexec)

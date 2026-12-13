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

from mixing_stream import read_stream
from native_fixture import descriptors
from test_csf_descriptors import Record, Shell, text_record

HEADER = struct.Struct("=8s8i12q64s")
BLOCK = struct.Struct("=8s5q")
GROUP = struct.Struct("=4q")
FOOTER = struct.Struct("=8s3q")
DEFAULT_BATCH_RECORDS = 65_536
MAX_BATCH_RECORDS = 262_144
ANSWERS = "case\ny\n1\n1\n1\n1s\n1s\n2\n"
ISODATA = Path(__file__).resolve().parents[1] / "data" / "nucleus.nml"

# Two-rank legacy scan (c1377aa0), same CSFs and two equally weighted roots.
# Energies are in Hartree, with blocks 0+ and 1- in each pair.
REFERENCE_ENERGIES = (
    (-774.6263102805, -488.6973378799),
    (-774.6862294063, -488.6843167000),
    (-774.6862304524001, -488.68431565416853),
)
# (rank, block, channel, label) -> sums before occupation normalization in epochs 1 and 2.
REFERENCE_CONTRACTIONS = {
    (0, 1, 31, 217): (1.9309769955310613e-5, 1.8887770059748085e-5),
    (0, 1, 32, 10031042): (-0.0010940892386376172, -0.0010839691703154767),
    (0, 1, 32, 10031257): (1.9309769955310607e-5, 1.8887770059748078e-5),
    (0, 2, 33, 10077268): (-0.055555555555555566, -0.055555555555555566),
    (1, 1, 31, 217): (-0.017646390941546287, -0.017421960100240264),
    (1, 1, 32, 9984817): (-0.017646390941546283, -0.017421960100240264),
    (1, 1, 32, 10031042): (7.786105044937689e-5, 7.589283564856227e-5),
    (1, 1, 33, 10077268): (-0.00027816800855936624, -0.0002800647836122092),
    (1, 1, 33, 10077483): (4.9094352311670344e-6, 4.880027384137663e-6),
}


def check_root_energies(log: str, work: Path) -> None:
    printed = re.findall(r"^Level +1 +Energy =\s*(\S+)", log, re.M)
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


def indexed_blocks(path: Path) -> list[tuple[bytes, list[list[tuple[int, int, bytes]]]]]:
    payload = path.read_bytes()
    header = HEADER.unpack_from(payload)
    block_count, channels = header[12], header[13] + 2
    directory = header[-3] - 1
    start = HEADER.size
    blocks = []
    for _ in range(block_count):
        _, _, _, position, columns, rows = BLOCK.unpack_from(payload, start)
        position -= 1
        start += BLOCK.size
        first, counts, totals = (
            struct.unpack_from(f"={channels}q", payload, start + i * 8 * channels)
            for i in range(3)
        )
        start += 24 * channels
        block_channels = []
        for group_start, group_count, total in zip(first, counts, totals, strict=True):
            groups = []
            for index in range(group_start - 1, group_start - 1 + group_count):
                offset, size, label, count = GROUP.unpack_from(payload, directory + index * GROUP.size)
                assert size == count * 16
                groups.append((label, count, payload[offset - 1 : offset - 1 + size]))
            assert sum(group[1] for group in groups) == total
            block_channels.append(groups)
        blocks.append((payload[position : position + 4 * (columns + rows)], block_channels))
    return blocks


def pad_first_group(shard: Path, records: int) -> None:
    """Insert zero contributions before the first group's original records."""
    data = bytearray(shard.read_bytes())
    header = list(HEADER.unpack_from(data))
    directory = header[-3] - 1
    position, size, label, count = GROUP.unpack_from(data, directory)
    offset = position - 1
    padding = (bytes(data[offset : offset + 8]) + bytes(8)) * records
    header[-3] += len(padding)
    HEADER.pack_into(data, 0, *header)

    channels = header[13] + 2
    first_total = HEADER.size + BLOCK.size + 16 * channels
    total, = struct.unpack_from("=q", data, first_total)
    struct.pack_into("=q", data, first_total, total + records)
    for block in range(1, header[12]):
        block_offset = HEADER.size + block * (BLOCK.size + 24 * channels)
        fields = list(BLOCK.unpack_from(data, block_offset))
        fields[3] += len(padding)
        BLOCK.pack_into(data, block_offset, *fields)
    GROUP.pack_into(data, directory, position, size + len(padding), label, count + records)
    for entry in range(directory + GROUP.size, len(data) - FOOTER.size, GROUP.size):
        start, size, label, count = GROUP.unpack_from(data, entry)
        GROUP.pack_into(data, entry, start + len(padding), size, label, count)
    tag, generation, _, groups = FOOTER.unpack_from(data, len(data) - FOOTER.size)
    FOOTER.pack_into(data, len(data) - FOOTER.size, tag, generation, header[-3], groups)
    data[offset:offset] = padding
    shard.write_bytes(data)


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


def execute(
    command: list[str], work: Path, answers: str = "", *, name: str, failure: str | None = None
) -> str:
    result = subprocess.run(
        command, cwd=work, input=answers, text=True, capture_output=True, timeout=30,
        env=os.environ | {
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
    # MPI defaults include extra orbital updates within each iteration.
    work = shutil.copytree(inputs, inputs.parent / "reset")
    nucleus = work / "nucleus.nml"
    nucleus.write_text(re.sub(r"nuclear_charge\s*=\s*\S+", "nuclear_charge = 6.0", nucleus.read_text()))
    result = subprocess.run(
        command, cwd=work, input=ANSWERS, text=True, capture_output=True, timeout=30,
        env=os.environ | {"MPI_TMP": str(work), "OPENBLAS_NUM_THREADS": "1", "OMP_NUM_THREADS": "1"},
    )
    message = "reset to lower_trial_energy_bound"
    assert result.returncode == 0 and message not in result.stdout, result.stdout + result.stderr
    resets = [line for line in result.stderr.splitlines() if message in line]
    assert all("orbital_energy_parameters(1s)" in line for line in resets), result.stderr
    rows = [line.split() for line in result.stdout.splitlines() if line.startswith("1s ") and len(line) == 80]
    assert len(resets) == len(rows) >= 2 and len(set(resets)) >= 2, (rows, result.stderr)
    assert int(rows[0][-2]) > 0 and rows[1][-2] == "0", result.stdout
    # Each analytic return belongs to the next orbital update, even for repeated 1s solves.
    fallback = "Returned hydrogenic function"
    assert fallback not in result.stderr, result.stderr
    pending = 0
    for line in result.stdout.splitlines():
        if fallback in line:
            assert re.search(r"for\s+1s\s+with effective charge", line), line
            pending += 1
        elif line.startswith("1s ") and len(line) == 80:
            assert pending == int(line.split()[-2] == "0"), result.stdout
            pending = 0
    assert pending == 0, result.stdout


def check_multiplier_sides(indexed: Path, solver: list[str]) -> None:
    def read_potentials(work: Path, rank: str) -> list[list[bytes]]:
        lines = (work / rank / "case.spin-angular.bits").read_bytes().splitlines()
        return [line.split() for line in lines if line.startswith((b"multiplier_radial ", b"multiplier "))]

    # Keep the original launch-directory regression even on hosts with a short TMPDIR.
    parent = indexed.parent / ("deep-launch-" + "d" * 120)
    parent.mkdir()
    # 27 prints the exchange-potential composition, including the frozen member.
    # Five general flags and nine radial flags precede it. Six debug flags follow.
    debug = "case\nn\ny\n\n" + "n\n" * 14 + "y\n" + "n\n" * 6
    for varied, orbital_ids in [("1s", {1}), ("2s", {2}), ("1s,2s", {1, 2})]:
        controls = f"1\n1\n1\n{varied}\n{varied}\n1\n"
        runs = []
        for name, answers in [("ordinary", "case\ny\n" + controls),
                              ("debug", debug + "n\nn\n" + controls + "n\n1\n")]:
            work = shutil.copytree(indexed, parent / f"multipliers-{varied}-{name}")
            execute([*solver, "--spin-angular-verify", "--spin-angular-trace"], work, answers, name="scf")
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
                       "--ranks", "2", "--pairs", "1", "--before-calls", "7", "--after-calls", "6"]
            subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
            wrong_count = subprocess.run([*command[:-1], "5"], capture_output=True, text=True)
            assert wrong_count.returncode != 0 and "wrong potential count" in wrong_count.stderr
            capped = subprocess.run([*command, "--converged"], capture_output=True, text=True)
            assert capped.returncode != 0 and "SCF convergence criterion" in capped.stderr


def run_paths(root: Path, binaries: Path, mpiexec: str) -> None:
    launcher = [mpiexec, "-n", "2"]
    template = root / "template"
    make_basis(template)
    execute([str(binaries / "wfn-estimator")], template, "case\ny\n2\n*\n", name="orbitals")
    indexed = shutil.copytree(template, root / "indexed")
    execute([*launcher, str(binaries / "spin-angular_mpi")], indexed, "case\nn\n", name="angular")
    raw = {}
    for rank in ("000", "001"):
        shard = indexed / rank / f"mpi_{rank}.spin-angular-index"
        assert not (indexed / shard.name).exists()
        raw[rank] = indexed_blocks(shard)

    solver = str(binaries / "mcdhf_mpi")
    check_energy_resets(indexed, [*launcher, solver])
    stages = set()
    total_reads = 0
    retained_bits = {}
    retained_outputs = {}
    for name, batch in (("scf-first", None), ("scf-repeat", None), ("single-record", 1), ("four-MiB", MAX_BATCH_RECORDS)):
        work = shutil.copytree(indexed, root / name)
        args = [] if batch is None else [f"--spin-angular-read-batch={batch}"]
        log = execute([*launcher, solver, "--spin-angular-trace", "--spin-angular-verify", *args], work, ANSWERS, name="scf")
        assert re.findall(r"Iteration number\s+(\d+)", log) == ["1", "2"], log
        check_root_energies(log, work)
        for suffix in (".mix", ".wfn"):
            data = (work / ("case" + suffix)).read_bytes()
            assert retained_outputs.setdefault(suffix, data) == data
        run_reads = 0
        for rank in ("000", "001"):
            data = (work / rank / "case.spin-angular.bits").read_bytes()
            assert retained_bits.setdefault(rank, data) == data
            lines = data.splitlines()
            stages.update(line.split()[0] for line in lines)
            with (work / rank / "case.spin-angular.io.csv").open(newline="") as stream:
                trace = list(csv.DictReader(stream))
            calls = [row for row in trace if row["phase"] == "potential_coefficients"]
            assert {row["epoch"] for row in calls} == {"1", "2"}
            assert {row["orbital"] for row in calls} == {"1"}, "only the varied 1s needs a potential"
            assert Counter((row["epoch"], row["orbital"]) for row in calls)["1", "1"] > 2
            scans = [row for row in trace if row["source"] == "contraction"]
            assert not any(row["source"] == "potential" for row in trace)
            assert max(Counter((row["epoch"], row["block"], row["channel"]) for row in scans).values()) == 1
            for epoch in ("1", "2"):
                used = check_group_sums(lines, int(rank), int(epoch))
                hits = sum(int(row["groups_read"]) for row in scans if row["epoch"] == epoch)
                assert hits == used, (rank, epoch, hits, used)
                if rank == "001":
                    # This block contains a V group coupling only the fixed 2s and 2p-.
                    row = next(row for row in scans if (row["epoch"], row["block"], row["channel"]) == (epoch, "1", "33"))
                    assert int(row["groups_skipped"]) == 1 and int(row["bytes_skipped"]) > 0
            run_reads += sum(int(row["bytes_read"]) for row in scans)
            assert not any(row["source"] == "matrix_skip" for row in trace)
            assert {row["block"] for row in trace if row["source"] == "matrix"} == {"1", "2"}
            for row in trace:
                if row["source"] == "matrix" and row["phase"] == "channel":
                    block, channel = int(row["block"]) - 1, int(row["channel"]) - 31
                    groups = raw[rank][block][1][channel]
                    cap = batch or DEFAULT_BATCH_RECORDS
                    reads = sum((count + cap - 1) // cap for _, count, _ in groups)
                    assert row["reason"] == f"batch_records={cap} payload_reads={reads}"
                    assert int(row["groups_read"]) == len(groups)
                    assert int(row["contributions"]) == sum(group[1] for group in groups)
                    assert int(row["bytes_read"]) == sum(32 + len(group[2]) for group in groups)
        assert run_reads == 1056, (name, run_reads)
        total_reads = run_reads
    assert {b"group", b"DA", b"YA", b"XA", b"H", b"multiplier", b"radial"} <= stages
    print(f"Two MPI ranks, two iterations: potential record bytes = {total_reads}")
    flat = shutil.copytree(indexed, root / "flat")
    for shard in flat.glob("*/mpi_*.spin-angular-index"):
        shard.rename(flat / shard.name)
    execute([*launcher, solver], flat, ANSWERS, name="scf")
    for suffix, data in retained_outputs.items():
        assert (flat / ("case" + suffix)).read_bytes() == data

    check_multiplier_sides(indexed, [*launcher, solver])

    work = shutil.copytree(indexed, root / "four-MiB-boundary")
    shard = work / "001/mpi_001.spin-angular-index"
    pad_first_group(shard, MAX_BATCH_RECORDS)
    log = execute([*launcher, solver, "--spin-angular-trace", "--spin-angular-verify",
                   f"--spin-angular-read-batch={MAX_BATCH_RECORDS}"], work, ANSWERS, name="scf")
    check_root_energies(log, work)
    for suffix, data in retained_outputs.items():
        assert (work / ("case" + suffix)).read_bytes() == data
    for rank, data in retained_bits.items():
        assert (work / rank / "case.spin-angular.bits").read_bytes() == data
    with (work / "001/case.spin-angular.io.csv").open(newline="") as stream:
        boundary_reads = [
            row for row in csv.DictReader(stream)
            if row["phase"] == "channel" and int(row["max_group"]) > MAX_BATCH_RECORDS
        ]
    assert {row["source"] for row in boundary_reads} == {"matrix", "contraction"}
    for row in boundary_reads:
        reads = int(row["groups_read"]) + 1
        assert row["reason"] == f"batch_records={MAX_BATCH_RECORDS} payload_reads={reads}"

    for index, bad in enumerate(("0", str(MAX_BATCH_RECORDS + 1), "-2", "2.5", "", "99999999999999999999")):
        execute([*launcher, solver, f"--spin-angular-read-batch={bad}"], indexed, name=f"bad-batch-{index}", failure="spin-angular ")
    execute([*launcher, solver, "--spin-angular-read-batch=524288"], indexed, name="eight-MiB-rejected",
            failure=f"spin-angular batch must contain 1 to {MAX_BATCH_RECORDS} records")

    for option in ("--mcp-trace", "--mcp-verify", "--mcp-read-batch=1"):
        execute([*launcher, solver, option], indexed, name="retired-option", failure="unknown option")

    reordered = root / "reordered"
    make_basis(reordered, reversed_order=True)
    for name, expected in [
        ("basis", "basis identifier does not match"),
        ("rank", "incompatible rank layout"),
        ("truncated", "spin-angular index truncated shard"),
        ("missing", "spin-angular index open"),
        ("old-layout", "spin-angular index open"),
        ("generation", "shards generated by different runs"),
        ("group", "invalid group length"),
        ("column-span-lower", "contribution position outside its sparse column"),
        ("column-span-upper", "contribution position outside its sparse column"),
        ("sparse-32-limit", "invalid sparse block dimensions or offset"),
        ("sparse-32-overflow", "invalid sparse block dimensions or offset"),
    ]:
        work = shutil.copytree(indexed, root / name)
        shard = work / "001/mpi_001.spin-angular-index"
        if name == "basis":
            for suffix in ("_desc.parquet", "_header.toml"):
                shutil.copyfile(reordered / f"case{suffix}", work / f"case{suffix}")
        elif name == "rank":
            shutil.copyfile(work / "000/mpi_000.spin-angular-index", shard)
        elif name == "truncated":
            with shard.open("r+b") as stream:
                stream.truncate(shard.stat().st_size - 1)
        elif name == "missing":
            # A flat copy of the missing rank must not complete a partial current layout.
            shard.rename(work / shard.name)
        elif name == "old-layout":
            for rank in ("000", "001"):
                target = work / rank
                (target / f"mpi_{rank}.spin-angular-index").rename(target / "case.mpi.spin-angular-index")
                shutil.copyfile(target / "case.mpi.spin-angular-index", target / "case.mpi.mcpidx")
        elif name == "group":
            with shard.open("r+b") as stream:
                header = HEADER.unpack(stream.read(HEADER.size))
                stream.seek(header[-3] - 1 + 8)
                stream.write(struct.pack("=q", 0))
        elif name.startswith("column-span-"):
            # Rank 1 owns columns 2 and 4. Both sides of their shared boundary are valid block positions.
            with shard.open("r+b") as stream:
                header = HEADER.unpack(stream.read(HEADER.size))
                _, _, _, sparse, columns, _ = BLOCK.unpack(stream.read(BLOCK.size))
                assert columns == 2
                stream.seek(sparse - 1)
                end2, end4 = struct.unpack("=2i", stream.read(8))
                assert 0 < end2 < end4
                stream.seek(header[-3] - 1)
                offset, _, _, _ = GROUP.unpack(stream.read(GROUP.size))
                stream.seek(offset - 1)
                column, position = (4, end2) if name.endswith("lower") else (2, end2 + 1)
                stream.write(struct.pack("=ii", column, position))
        elif name.startswith("sparse-32-"):
            count = 2**31 - (1 if name.endswith("limit") else 0)
            with shard.open("r+b") as stream:
                stream.seek(HEADER.size + BLOCK.size - 8)
                stream.write(struct.pack("=q", count))
        else:
            with shard.open("r+b") as stream:
                stream.seek(HEADER.size - 64 - 24)
                generation = struct.unpack("=q", stream.read(8))[0] + 1
                stream.seek(-8, os.SEEK_CUR)
                stream.write(struct.pack("=q", generation))
                stream.seek(-24, os.SEEK_END)
                stream.write(struct.pack("=q", generation))
        execute([*launcher, solver], work, ANSWERS, name="scf", failure=expected)


def run_format_probe(root: Path, probe: Path, mpiexec: str) -> None:
    def run(scenario: str) -> str:
        output = subprocess.run(
            [mpiexec, "-n", "2", str(probe), scenario], cwd=root, text=True,
            env=os.environ | {"OMPI_MCA_rmaps_base_oversubscribe": "1"},
            capture_output=True, timeout=30,
        )
        assert output.returncode == 0, output.stdout + output.stderr
        return output.stdout

    report = run("sparsity-count")
    assert report.count("-" * 30 + " Block 12 completed " + "-" * 30 + "\n\n") == 1, report
    assert re.search(r"3000000000\s*/\s*5000050000", report)
    run("roundtrip")
    path = root / "probe-0.spin-angular-index"
    data = path.read_bytes()
    header = list(HEADER.unpack_from(data))
    directory = header[-3] - 1
    first, _, label, _ = GROUP.unpack_from(data, directory)
    _, _, second_label, _ = GROUP.unpack_from(data, directory + GROUP.size)
    large_count = 1 + 2**31 // 16
    last_position = first + large_count * 16
    new_directory = last_position + 16
    header[-3] = new_directory
    with path.open("wb") as stream:
        stream.write(HEADER.pack(*header))
        stream.write(data[HEADER.size : first - 1])
        stream.seek(HEADER.size + BLOCK.size + 32)
        stream.write(struct.pack("=q", large_count + 1))
        stream.seek(last_position - 1)
        stream.write(struct.pack("=iiQ", 1, 1, 0x3FF0000000000001))
        stream.write(GROUP.pack(first, large_count * 16, label, large_count))
        stream.write(GROUP.pack(last_position, 16, second_label, 1))
        stream.write(FOOTER.pack(b"MCPDONE1", header[-4], new_directory, 2))
    run("large-offset")
    print("PASS segmented groups, empty rank and channel, 64-bit sparsity and stream positions")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binaries", type=Path)
    parser.add_argument("--mpiexec", required=True)
    parser.add_argument("--probe", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if args.output is None:
        with tempfile.TemporaryDirectory(prefix="rmcdhf-mcp-") as temporary:
            run_paths(Path(temporary), args.binaries.resolve(), args.mpiexec)
            run_format_probe(Path(temporary), args.probe.resolve(), args.mpiexec)
    else:
        args.output.mkdir()
        run_paths(args.output.resolve(), args.binaries.resolve(), args.mpiexec)
        run_format_probe(args.output.resolve(), args.probe.resolve(), args.mpiexec)

"""Direct jj–LSJ conversion of synthetic mixing vectors and V3 descriptors.

No atomic solver or external Python package is needed. Synthetic mixing vectors
are numerical test data, not calculated atomic eigenstates.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import math
import os
import sys
from fractions import Fraction
from itertools import combinations, islice
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from relatom_config import config, diagnostic, report_values, write_config
import re
import shutil
import struct
import subprocess
import tempfile

from mixing_stream import Block, read_stream, write_stream
from native_fixture import descriptors

FIXTURES = Path(__file__).resolve().parent


def prepare(work: Path, case: str, identity: bool = False, unused_orbitals: bool = False, *, state: str = "test") -> None:
    work.mkdir(parents=True, exist_ok=True)
    csf_file = work / f"{state}.c"
    if case == "nine-shells":
        # More than six jj and seven LS shells force both terminal formats to continue.
        shells = "".join(f"  {n}s " for n in range(1, 10))
        occupation = "".join(f"  {n}s ( 2)" for n in range(1, 10))
        csf_file.write_text(f"Core subshells:\n\nPeel subshells:\n{shells.rstrip()}\nCSF(s):\n"
                            f"{occupation}\n{'0':>81}\n{'0+':>83}\n")
    else:
        shutil.copyfile(FIXTURES / f"{case}.c", csf_file)
    text = csf_file.read_text().splitlines()
    if unused_orbitals:
        text[3] = "  1s " + text[3] + "   5s"
        csf_file.write_text("\n".join(text) + "\n")
    descriptors(csf_file)
    groups: list[list[str]] = [[]]
    for line in text[5:]:
        if line.strip() == "*":
            groups.append([])
        else:
            groups[-1].append(line)
    groups = [g for g in groups if g]
    counts = [len(g) // 3 for g in groups]
    assert all(len(g) % 3 == 0 for g in groups)
    electrons = sum(map(int, re.findall(r"\(\s*(\d+)\)", groups[0][0])))
    nw = len(text[3].split())
    nvec = counts if identity else [min(2, n) for n in counts]

    blocks = []
    for group, n, v in zip(groups, counts, nvec, strict=True):
        last = group[2].strip().split()[-1]
        twice_j = int(2 * Fraction(last[:-1]))
        parity = 1 if last[-1] == "+" else -1
        vectors: list[float] = []
        for k in range(v):
            if identity:
                values = [float(j == k) for j in range(n)]
            else:
                # All configurations survive default EPSNEW; concentrate
                # norm in the first configuration to exercise early stop.
                values = [0.01 * (-1.0 if (j + k) % 2 else 1.0) for j in range(n)]
                values[k] = math.sqrt(1.0 - (n - 1) * 0.0001)
            vectors.extend(values)
        blocks.append(Block(twice_j, parity, n, list(range(1, v + 1)), [-10.0 + 0.01 * i for i in range(v)],
                            struct.pack(f"<{len(vectors)}d", *vectors)))
    write_stream(work / f"{state}.mix", electrons, nw, blocks, work / f"{state}_desc.parquet")
    write_nucleus(work)


def write_nucleus(work: Path) -> None:
    # Point-nucleus metadata for parser tests only.
    (work / "nucleus.nml").write_text(
        "&isodata\n    nuclear_charge = 10\n    nuclear_mass_number = 0\n"
        "    nuclear_mass_u = 20\n    nuclear_spin = 0\n"
        "    nuclear_magnetic_dipole_moment = 0\n    nuclear_electric_quadrupole_moment = 0\n/\n"
    )


def input_text(mode: str, unique: bool = False, *, ci: bool = False, state: str = "test",
               work: Path | None = None, **options: object) -> str:
    if mode == "omitted":
        options.update(max_omitted_percent=25, coefficient_threshold=1e-12,
                       write_csf_list=True, write_ls_expansion=True)
    elif mode != "default":
        options["max_omitted_percent"] = 0
    if mode in {"selected", "sparse"}:
        assert work is not None
        levels = [""] * len(read_stream(work / f"{state}.mix"))
        if mode == "sparse":
            levels[2], levels[5] = "22,1", "4"
        else:
            levels[1] = "2,1"
        options.update(all_levels=False, levels_by_block=levels)
    if mode == "seniority":
        options["d_shell_label_convention"] = 0
    return config(state, "jj2lsj", source="ci" if ci else "mcdhf",
                  unique_labeling=unique, **options)


def run(executable: Path, work: Path, mode: str, threads: int,
        force_serial: bool = False, unique: bool = False,
        profile: bool = False, post_serial: bool = False, *, ci: bool = False, state: str = "test") -> str:
    env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE", OPENBLAS_NUM_THREADS="1")
    if profile:
        executable = diagnostic(executable)
        env["JJ2LSJ_PROFILE"] = "1"
    write_config(work, input_text(mode, unique, ci=ci, state=state, work=work,
                                  serial=force_serial, post_serial=post_serial))
    result = subprocess.run([str(executable)], stdin=subprocess.DEVNULL,
                            text=True, capture_output=True, cwd=work, env=env,
                            timeout=30, check=False)
    output = result.stdout + result.stderr
    (work / "run.log").write_text(output)
    assert result.returncode == 0, (executable, work.name, mode, threads, result.returncode, output)
    assert "Transform cache" not in output and ".lsj.transform.cache" not in output
    assert all(len(line) <= 80 for line in result.stdout.splitlines()), result.stdout
    stages = re.findall(r"(?m)^\[.*\]$", result.stdout)
    assert stages[:2] == ["[configurations]", "[LS coupling conversion]"], stages
    options, conversion = result.stdout.split("[LS coupling conversion]")
    assert options.count("[configurations]") == 1
    settings = report_values(result.stdout)
    assert settings["source"] == ("ci" if ci else "mcdhf")
    assert settings["unique_labeling"] == unique
    assert settings["default_settings"] == (mode == "default")
    if mode != "default":
        assert settings["max_omitted_percent"] == (25 if mode == "omitted" else 0)
        assert settings["d_shell_label_convention"] == (0 if mode == "seniority" else 1)
    if "jj2lsj OpenMP:" in conversion:
        assert not force_serial and threads > 1
        assert conversion.count("jj2lsj OpenMP:") == 1
        assert f" jj2lsj OpenMP:\n  max threads       = {threads}\n" in conversion
        batches = re.findall(r"(?m)^  LS rows per batch = ([1-9]\d*)$", conversion)
        assert len(batches) == conversion.count("LS rows processed in block") > 0, conversion
    else:
        assert "LS row backend    Serial" in conversion
    if "Coefficient dump complete" not in result.stdout:
        assert stages[2:] == ["[Output]"], stages
        stem = f"{state}.{'ci' if ci else 'mcdhf'}.lsj."
        expected = [stem + "labels"]
        if mode != "default":
            expected.extend([stem + "csf-list", stem + "expansion"])
        if unique:
            expected.extend([stem + "unique-labels", stem + "unique-labels.summary"])
        if profile:
            expected.append(stem + "profile.csv")
        manifest = conversion.split("[Output]\n")[1].split("\n\n")[0].replace("\n" + " " * 20, "")
        assert [line[20:] for line in manifest.splitlines()] == expected, manifest
        assert all((work / name).is_file() for name in expected)
    assert "Name of state:" not in output, output
    assert "Calculation Completed :" in output or "Coefficient dump complete" in output, output
    assert "program stop" not in output.lower(), output
    return output


def vectors(raw: bytes) -> list[list[list[float]]]:
    offset = 0
    blocks = []
    while offset < len(raw):
        _, count, length = struct.unpack_from("=3i", raw, offset)
        offset += 12
        block = []
        for _ in range(count):
            block.append(list(struct.unpack_from(f"={length}d", raw, offset)))
            offset += 8 * length
        blocks.append(block)
    return blocks


def check_intermediate_j(root: Path, executable: Path, coefficients: Path) -> None:
    # Closed 1s, one partner of each p shell and a final s shell. Swap which
    # partner is missing so both the first and the following shell see each case.
    for first, second, j1, j2, sign in (("2p-", "3p ", "1/2", "3/2", 1), ("2p ", "3p-", "3/2", "1/2", -1)):
        reference: bytes | None = None
        for padded in (False, True):
            work = root / f"partners-{first.strip()}-{padded}"
            work.mkdir()
            peel = f"  {first}  {second}  4s"
            if padded:
                peel = "  2s " + peel + "   5s"
            csf = work / "test.c"
            csf.write_text(f"Core subshells:\n  1s\nPeel subshells:\n{peel}\nCSF(s):\n"
                           f"  {first}( 1)  {second}( 1)  4s ( 1)\n{j1:>9}{j2:>9}      1/2\n"
                           "                 1       1/2+\n")
            descriptors(csf)
            block = Block(1, 1, 1, [1], [-10.0], struct.pack("<d", 1.0))
            write_stream(work / "test.mix", 5, 1 + len(peel.split()), [block], work / "test_desc.parquet")
            write_nucleus(work)
            output = run(executable, work, "full", 4)
            report = output.split("Definition of leading CSF:", 1)[1].strip().splitlines()
            assert report[1].split() == [j1, j2, "1/2"]
            assert report[2].split() == ["1", "1/2"]
            run(coefficients, work, "full", 4)
            raw = (work / "coefficients.raw").read_bytes()
            if padded:
                assert raw == reference
            else:
                reference = raw
                # Signed LS components in the order produced by 4c2d579.
                expected = [0.0, sign * math.sqrt(8 / 27), -sign / 3, math.sqrt(1 / 3),
                            math.sqrt(1 / 6), sign * math.sqrt(5 / 54)]
                for value, target in zip(vectors(raw)[0][0], expected, strict=True):
                    assert abs(value - target) < 2e-12, (first, second, value, target)


def check_structural_zeros(root: Path, coefficients: Path) -> None:
    def compare(work: Path, settings: str) -> list[list[float]]:
        write_config(work, settings)
        for threads, flags in ((1, ["--all-columns"]), (1, []), (4, [])):
            env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE")
            subprocess.run([coefficients, *flags], cwd=work, env=env, stdin=subprocess.DEVNULL, text=True,
                           capture_output=True, timeout=30, check=True)
            raw = (work / "coefficients.raw").read_bytes()
            if flags:
                expected = raw
            else:
                assert raw == expected, (work, settings, threads)
        return vectors(expected)[0]

    # 2p 3d 4s and 2p 3d 5s share a nontrivial 3d factor before the mismatch.
    work = root / "late-mismatch"
    prepare(work, "threshold", identity=True)
    for mode in ("default", "full"):
        assert compare(work, input_text(mode))[1][3] == 0.0

    def cross_term(cutoff: float) -> float:
        settings = input_text("default", coefficient_threshold=cutoff, write_csf_list=True, write_ls_expansion=True)
        return compare(work, settings)[1][3]

    # Derive the exact boundary from this build, not a rounded report.
    value = cross_term(0.5)
    assert -0.32 < value < -0.31
    assert cross_term(abs(value)) == value
    assert cross_term(math.nextafter(abs(value), 1.0)) == value
    assert cross_term(math.nextafter(abs(value), 0.0)) == 0.0

    # Signed-zero mixing entries and an active, nontrivial restricted group.
    work = root / "signed-zeros"
    prepare(work, "even", identity=True)
    blocks = read_stream(work / "test.mix")
    for block in blocks:
        values = bytearray(block.coefficients)
        for i in range(block.csf_count):
            for j in range(i):
                struct.pack_into("<d", values, 8 * (i * block.csf_count + j), -0.0)
        block.coefficients = bytes(values)
    write_stream(work / "test.mix", 2, 16, blocks, work / "test_desc.parquet")
    compare(work, input_text("full"))


def check_row_commits(work: Path, coefficients: Path, openmp: bool) -> None:
    # Each ns^2 configuration gives one J=0 row. A zero cutoff retains every column.
    work.mkdir()
    n = 18
    shells = "".join(f"{i:3d}s " for i in range(1, n + 1))
    entries = "".join(f"{i:3d}s ( 2)\n{'0':>9}\n{'0+':>11}\n" for i in range(1, n + 1))
    csf = work / "test.c"
    csf.write_text(f"Core subshells:\n\nPeel subshells:\n{shells.rstrip()}\nCSF(s):\n{entries}")
    descriptors(csf)
    write_nucleus(work)
    # With 100% omission the second root stays exactly on the boundary until
    # its first nonzero row. The first root has already passed at row one.
    for stop in (1, 8, 9, 16, 17, 18):
        values = [0.0] * (2 * n)
        values[0] = values[n + stop - 1] = 0.75
        if stop < n:
            values[n + stop] = -0.125  # Would survive if the next row were committed.
        block = Block(0, 1, n, [1, 2], [-10.0, -9.99], struct.pack(f"<{2*n}d", *values))
        write_stream(work / "test.mix", 2, n, [block], work / "test_desc.parquet")
        for threads, force in ((1, False), (2, False), (4, False), (4, True)):
            env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE")
            write_config(work, input_text("default", serial=force, max_omitted_percent=100, coefficient_threshold=0))
            result = subprocess.run([coefficients], cwd=work, stdin=subprocess.DEVNULL, text=True, env=env,
                                    capture_output=True, timeout=30, check=True)
            assert f"LS rows processed in block 1: {stop}/{n}" in result.stdout
            if openmp and threads > 1 and not force:
                assert f"LS rows per batch = {4*threads}\n" in result.stdout
            else:
                assert "LS row backend    Serial" in result.stdout and "LS rows per batch" not in result.stdout
            raw = (work / "coefficients.raw").read_bytes()
            if threads == 1:
                reference = raw
                first, second = vectors(raw)[0]
                assert first[0] > 0.7 and second[stop-1] > 0.7
                assert all(x == 0.0 for x in second[:stop-1])
                assert raw[12 + 8*(n+stop):] == bytes(8*(n-stop))
            else:
                assert raw == reference, (stop, threads, force)

        # Move both vectors into nonadjacent global slots. The unselected
        # identity columns must neither allocate LS vectors nor affect the stop.
        columns = [float(i == j) for j in range(n) for i in range(n)]
        columns[n:2*n] = values[:n]
        columns[-n:] = values[n:]
        sparse = Block(0, 1, n, list(range(1, n + 1)), [-10.0 + i / 100 for i in range(n)],
                       struct.pack(f"<{n*n}d", *columns))
        write_stream(work / "test.mix", 2, n, [sparse], work / "test_desc.parquet")
        write_config(work, input_text("default", all_levels=False, levels_by_block=[f"2,{n}"],
                                      max_omitted_percent=100, coefficient_threshold=0))
        for threads in (1, 4):
            env = dict(os.environ, OMP_NUM_THREADS=str(threads), OMP_DYNAMIC="FALSE")
            result = subprocess.run([coefficients], cwd=work, stdin=subprocess.DEVNULL, text=True, env=env,
                                    capture_output=True, timeout=30, check=True)
            assert f"LS rows processed in block 1: {stop}/{n}" in result.stdout
            assert (work / "coefficients.raw").read_bytes() == reference, (stop, threads)


def check_compact_mixing(work: Path, executable: Path, coefficients: Path) -> None:
    prepare(work, "even", identity=True)
    path = work / "test.mix"
    blocks = read_stream(path)
    # Keep 22 roots in block 3 but only one in most others. The physical
    # root IDs in the last block differ from both the selected and file positions.
    for index, block in enumerate(blocks, 1):
        n = block.csf_count
        roots = list(range(n, 0, -1)) if index == 3 else [n]
        if index == len(blocks):
            roots = [n, 2, 5]
        block.roots = roots
        block.energies = [-index - root / 64 for root in roots]
        values = [(-1.0 if root % 2 else 1.0) if j == root else -0.0 for root in roots for j in range(1, n + 1)]
        if index == len(blocks):
            # Keep the same CSF support after dropping the middle vector.
            values[n - 1] = 0.8
            values[1] = 0.6
        block.coefficients = struct.pack(f"<{len(values)}d", *values)
    write_stream(path, 2, 16, blocks, work / "test_desc.parquet")
    check_toml_selection(work, executable)
    env = dict(os.environ, OMP_NUM_THREADS="4", OMP_DYNAMIC="FALSE")
    last_block = [""] * 6 + ["3,1"]
    duplicates = [""] * 6 + ["3,1,3"]
    for selection, option in ((None, "--check-mixing"), (last_block, "--check-mixing"),
                              (duplicates, "--check-mixing"), (last_block, "--reverse")):
        settings = input_text("full") if selection is None else input_text("full", all_levels=False, levels_by_block=selection)
        write_config(work, settings)
        subprocess.run([coefficients, option], stdin=subprocess.DEVNULL, cwd=work, env=env, text=True,
                       timeout=30, capture_output=True, check=True)
        raw = (work / "coefficients.raw").read_bytes()
        if selection is None:
            reference = vectors(raw)[-1]
            assert len(reference) == 3 and reference[0] != reference[2]
        else:
            # The input parser normalizes "3 1" to ascending positions 1 and 3.
            assert struct.unpack_from("=3i", raw) == (7, 2, len(reference[0]))
            expected = reference[2] + reference[0] if option == "--reverse" else reference[0] + reference[2]
            assert raw[12:] == struct.pack(f"={len(expected)}d", *expected)

    def reject(data: bytes, message: str, settings: str = input_text("default")) -> None:
        path.write_bytes(data)
        write_config(work, settings)
        result = subprocess.run([executable], cwd=work, env=env, stdin=subprocess.DEVNULL, text=True,
                                capture_output=True, timeout=30, check=False)
        assert result.returncode != 0 and message in result.stderr, result

    original = path.read_bytes()
    reject(original[:-1], "Truncated mixing coefficient matrix")
    for field in (2, 3, 5):
        damaged = bytearray(original)
        struct.pack_into("<q", damaged, struct.calcsize("<8s5q64s") + field * 8, 0)
        reject(bytes(damaged), "Invalid mixing block directory entry")
    damaged = bytearray(original)
    struct.pack_into("<q", damaged, struct.calcsize("<8s5q64s") + len(blocks) * 48, 0)
    reject(bytes(damaged), "Invalid ASF root index")


def check_toml_selection(fixture: Path, executable: Path) -> None:
    """Exercise both validation layers before any other run writes reports in the fixture."""
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
    root = fixture.parent / "selection"

    def invoke(case: str, ci: bool = False, **options: object) -> tuple[Path, subprocess.CompletedProcess[str]]:
        work = shutil.copytree(fixture, root / case)
        if ci:
            (work / "test.mix").rename(work / "test.cimix")
        write_config(work, input_text("full", unique=True, ci=ci, **options))
        result = subprocess.run([executable], cwd=work, env=env, stdin=subprocess.DEVNULL,
                                text=True, capture_output=True, timeout=30, check=False)
        return work, result

    def reject(case: str, field: str, reason: str, **options: object) -> None:
        work, result = invoke(case, **options)
        assert result.returncode > 0, (case, result)
        assert f"Error [config] conf=test jj2lsj.{field}: {reason}" in result.stderr, (case, result)
        assert "[Output]" not in result.stdout and "Calculation Completed :" not in result.stdout, case
        assert not list(work.glob("test.*lsj.*")), case

    key = "levels_by_block"
    skipped = [""] * 6
    selected = skipped + ["1"]
    reject("all-with-list", key, "unknown or incompatible key", levels_by_block=selected)
    reject("explicit-all", key, "unknown or incompatible key", all_levels=True, levels_by_block=selected)
    reject("missing", key, "required", all_levels=False)
    reject("scalar", key, "expected array", all_levels=False, levels_by_block="1")
    reject("integer", key + ".7", "invalid string", all_levels=False, levels_by_block=skipped + [1])
    reject("defaults", "default_settings", "true conflicts with custom settings",
           default_settings=True, all_levels=False, levels_by_block=selected)
    reject("empty", key, "invalid selection size", all_levels=False, levels_by_block=skipped + [""])
    reject("length", key, "expected one entry per mixing block", all_levels=False, levels_by_block=["1"])
    reject("single-root", key + ".2", "invalid stored ASF position",
           all_levels=False, levels_by_block=["", "2"] + [""] * 5)

    # The first block contributes one position to the expanded i32 count.
    # At the limit, the last range must reach Fortran's block bounds check.
    invalid = {
        "invalid index": ("abc", "1 2x", "1 - x", "1 -- 3", "0", "1 -", "1-", "-1", "1--3",
                          "1-0", "1-2-3", "1-2x", "1 - 3", "3 - 1 2", "+1", "2147483648", "00000000001"),
        "descending range": ("3-1",),
        "invalid string": (" ", "1 ", "1\t2"),
        "empty selection": (",",),
        "invalid stored ASF position": ("4", "100001", "1-4", "1-2147483646"),
    }
    for reason, entries in invalid.items():
        for index, entry in enumerate(entries):
            reject(f"{reason}-{index}", key + ".7", reason, all_levels=False,
                   levels_by_block=["1"] + [""] * 5 + [entry])
    reject("expanded-count", key, "invalid selection size", all_levels=False,
           levels_by_block=skipped + ["1-2147483647,1"])

    # Positions 1, 2, 3 map to physical roots 10, 2, 5. Check that order
    # independently of the byte comparisons against the canonical list.
    groups = (
        (skipped, (10,), ("1", "01", " 1", "1,")),
        (skipped, (2,), ("2", "2-2")),
        (skipped, (10, 2), ("1,2", "2 1")),
        (skipped, (10, 5), ("1,3", "3,1,3", "1,,3", "1, 3")),
        (skipped, (10, 2, 5), ("1,2,3", "1-3", "1-2 2-3")),
        (["1"] + [""] * 5, (16, 10, 5), ("1,3", "3 1")),
    )
    suffixes = ("labels", "csf-list", "expansion", "unique-labels", "unique-labels.summary")
    for group, (prefix, roots, entries) in enumerate(groups):
        reference: dict[str, bytes] | None = None
        for source in ("mcdhf", "ci"):
            for index, entry in enumerate(entries):
                case = f"{source}-{group}-{index}"
                work, result = invoke(case, ci=source == "ci", all_levels=False, levels_by_block=prefix + [entry])
                assert result.returncode == 0 and "Calculation Completed :" in result.stdout, (case, result)
                reports = {s: (work / f"test.{source}.lsj.{s}").read_bytes() for s in suffixes}
                assert all(reports.values()), case
                ids = re.findall(rb"(?m)^ *(\d+) +\d+ +[+-] ", reports["labels"])
                assert tuple(map(int, ids)) == roots, (case, ids)
                if reference is None:
                    reference = reports
                for suffix in suffixes:
                    assert reports[suffix] == reference[suffix], (case, entry, suffix)


def check_ranking_workspace(work: Path, executable: Path, coefficients: Path) -> None:
    # Three closed s shells give one LS row per retained configuration.
    work.mkdir()
    n = 1004
    shells = "".join(f"{i:3d}s " for i in range(1, 21))
    records = "".join(f"{i:3d}s ( 2){j:3d}s ( 2){k:3d}s ( 2)\n{'0':>27}\n{'0+':>29}\n"
                      for i, j, k in islice(combinations(range(1, 21), 3), n))
    csf = work / "test.c"
    csf.write_text(f"Core subshells:\n\nPeel subshells:\n{shells.rstrip()}\nCSF(s):\n{records}")
    descriptors(csf)
    write_nucleus(work)

    for count in (1, 2, 3, 4, 999, 1000, 1001, n):
        # The leading jj identifier exceeds the insertion buffer even when
        # only one column survives. The final insertion displaces tied entries.
        values = [-0.0] * (n - count)
        unit = 1 / math.sqrt(count + 3)
        values.extend(unit if i % 2 else -unit for i in range(count - 1))
        values.append(2 * unit)
        block = Block(0, 1, n, [1], [-10.0], struct.pack(f"<{n}d", *values))
        write_stream(work / "test.mix", 6, 20, [block], work / "test_desc.parquet")
        run(coefficients, work, "full", 1)
        amplitudes = vectors((work / "coefficients.raw").read_bytes())[0][0]
        assert len(amplitudes) == count
        output = run(executable, work, "full", 4)
        for coupling, data in (("jj", values), ("LS", amplitudes)):
            report = output.split(f"Weights of major contributors to ASF in {coupling}-coupling:")[1]
            pairs = re.findall(r"(\d+\.\d+) of (\d+)", report.split("Total sum over")[0])
            order = sorted(range(len(data)), key=lambda i: -(data[i] * data[i]))[:5]
            expected = [(f"{data[i] * data[i]:.5f}", str(i + 1)) for i in order if data[i] != 0]
            if coupling == "LS":
                expected += [("0.00000", "0")] * (5 - count)
            assert pairs == expected, (coupling, count, pairs, expected)

    # Nonempty basis, but each weight is below the default 0.001 print cutoff.
    # The legacy STOP may return success, so check the diagnostic and completion marker.
    unit = 1 / math.sqrt(n)
    values = [unit if i % 2 else -unit for i in range(n)]
    block = Block(0, 1, n, [1], [-10.0], struct.pack(f"<{n}d", *values))
    write_stream(work / "test.mix", 6, 20, [block], work / "test_desc.parquet")
    write_config(work, input_text("full"))
    result = subprocess.run([executable], cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True,
                            env=dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"), timeout=30)
    assert f"LS rows processed in block 1: {n}/{n}" in result.stdout, result
    assert "program stop C" in result.stderr and "No LS-CSFs generated" not in result.stderr, result
    assert "Calculation Completed :" not in result.stdout


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("executable", type=Path)
    parser.add_argument("coefficients", type=Path)
    parser.add_argument("--openmp", type=int, choices=(0, 1), required=True)
    args = parser.parse_args()
    executable = args.executable.resolve()
    coefficients = args.coefficients.resolve()
    # Report the scalar reference separately from within-build thread comparisons.
    direct_digest = hashlib.sha256()
    comparisons = 0
    truncated = False
    with tempfile.TemporaryDirectory(prefix="jj2lsj-regression-") as temporary:
        root = Path(temporary)
        check_ranking_workspace(root / "ranking-workspace", executable, coefficients)
        check_compact_mixing(root / "compact-mixing", executable, coefficients)
        check_intermediate_j(root, executable, coefficients)
        check_structural_zeros(root, coefficients)
        check_row_commits(root / "row-commits", coefficients, bool(args.openmp))
        # Multiple 2D terms must retain their distinct seniority or Nielson-Koster suffixes.
        for case, default, seniority in (("d3", "12", "13"), ("d5", "123", "135")):
            for mode, suffixes in (("default", default), ("seniority", seniority)):
                work = root / f"{case}-{mode}"
                prepare(work, case, identity=True)
                run(executable, work, mode, 1)
                labels = (work / "test.mcdhf.lsj.labels").read_text().splitlines()
                terms = sorted(line.split()[-1] for line in labels if "_2D" in line)
                assert terms == [f"3d({case[1]})_2D{suffix}" for suffix in suffixes], (case, mode, terms)

        for mode in ("default", "seniority"):
            work = root / f"d10-{mode}"
            prepare(work, "d10", identity=True)
            output = run(executable, work, mode, 1)
            lines = [line.split() for line in output.splitlines()]
            assert ["electron_count", "=", "10"] in lines, output
            assert ["total_csf_count", "=", "1"] in lines, output
            assert ["mix_orbital_count", "=", "2"] in lines, output
            assert ["block_count", "=", "1"] in lines, output
            assert re.search(r"(?m)^\s*(nelec|ncftot|nw|nblock)\s*=", output) is None, output
            counts = [line for line in output.splitlines() if line.strip().split(" ")[0] in
                      {"electron_count", "total_csf_count", "mix_orbital_count", "block_count"}]
            assert len(counts) == 4 and {line.index("=") for line in counts} == {22}, counts
            block_header = ["block", "block_csf", "block_ASF", "2J+1", "parity"]
            assert block_header in lines, output
            assert lines[lines.index(block_header) + 1] == ["1", "1", "1", "1", "1"], output
            heading = lines.index(block_header)
            assert output.splitlines()[heading] == "      block   block_csf   block_ASF   2J+1 parity"
            assert [m.end() for m in re.finditer(r"\S+", output.splitlines()[heading])] == [
                m.end() for m in re.finditer(r"\S+", output.splitlines()[heading + 1])
            ]
            label_line = (work / "test.mcdhf.lsj.labels").read_text().splitlines()[2]
            assert label_line.split()[-1] == "3d(10)_1S", (mode, label_line)

        # Empty peel orbitals stay in the mixing header, but the descriptor
        # reader compacts them before constructing and indexing LS parents.
        reference = root / "compact"
        padded = root / "unused-peel"
        for work, unused in ((reference, False), (padded, True)):
            prepare(work, "f3", unused_orbitals=unused)
            run(executable, work, "default", 1)
            run(coefficients, work, "default", 1)
        for output in ("test.mcdhf.lsj.labels", "coefficients.raw"):
            assert (padded / output).read_bytes() == (reference / output).read_bytes(), output

        # A same-width block with the wrong parity cannot label this basis.
        mixing = padded / "test.mix"
        raw = bytearray(mixing.read_bytes())
        first_block_parity = struct.calcsize("<8s5q64sq")
        old_parity, = struct.unpack_from("<q", raw, first_block_parity)
        struct.pack_into("<q", raw, first_block_parity, -old_parity)
        mixing.write_bytes(raw)
        write_config(padded, input_text("default"))
        result = subprocess.run([executable], cwd=padded, stdin=subprocess.DEVNULL, text=True,
                                capture_output=True, timeout=30, check=False)
        assert result.returncode != 0 and "does not match descriptor symmetry" in result.stderr

        for case in ("even", "odd", "f3"):
            for mode in ("default", "full", "omitted", "selected"):
                scalar = root / f"{case}-{mode}-scalar"
                prepare(scalar, case, identity=(mode in ("full", "selected")))
                run(coefficients, scalar, mode, 4, force_serial=True)
                expected = (scalar / "coefficients.raw").read_bytes()
                assert expected
                # Use the unindexed 4.1 path as a separate reference for every frozen fixture.
                subprocess.run([coefficients, "--all-columns"], cwd=scalar, text=True, stdin=subprocess.DEVNULL,
                               env=dict(os.environ, OMP_NUM_THREADS="1"), capture_output=True,
                               timeout=30, check=True)
                assert (scalar / "coefficients.raw").read_bytes() == expected, (case, mode, "full scan")
                direct_digest.update(expected)
                parsed = vectors(expected)
                assert all(math.isfinite(x) for b in parsed for v in b for x in v)
                if mode == "full":
                    # Identity jj columns give an independent orthonormality
                    # check of the full signed LS-jj transformation.
                    for block in parsed:
                        for i, left in enumerate(block):
                            for j, right in enumerate(block):
                                product = sum(x*y for x, y in zip(left, right))
                                assert abs(product - float(i == j)) < 2e-12, (case, i, j, product)
                if mode == "omitted":
                    truncated |= any(v[-1] == 0.0 and 0.75 < sum(x*x for x in v) < 0.999999
                                     for b in parsed for v in b)
                run(executable, scalar, mode, 4, force_serial=True)
                if mode == "default":
                    assert (scalar / "test.mcdhf.lsj.labels").read_bytes() == (
                        FIXTURES / f"{case}.expected.lbl"
                    ).read_bytes(), (case, "label reference")
                outputs = {p.name: p.read_bytes() for p in scalar.glob("test.mcdhf.lsj.*")}
                for repeat, threads in enumerate((1, 2, 4, 4)):
                    parallel = root / f"{case}-{mode}-{threads}-{repeat}"
                    prepare(parallel, case, identity=(mode in ("full", "selected")))
                    output = run(coefficients, parallel, mode, threads)
                    assert (parallel / "coefficients.raw").read_bytes() == expected, (case, mode, threads)
                    assert ("jj2lsj OpenMP:" in output) == bool(args.openmp and threads > 1)
                    run(executable, parallel, mode, threads)
                    for name, data in outputs.items():
                        assert (parallel / name).read_bytes() == data, (case, mode, threads, name)
                    comparisons += 1
        assert truncated, "Fixture did not exercise early truncation with a zero LS tail"

        # Compare sparse identity columns with the nonzero entries of the full transform.
        full = vectors((root / "even-full-scalar" / "coefficients.raw").read_bytes())
        for threads in (1, 4):
            work = root / f"sparse-{threads}"
            prepare(work, "even", identity=True)
            run(coefficients, work, "sparse", threads)
            raw = (work / "coefficients.raw").read_bytes()
            sparse = vectors(raw)
            assert [len(b) for b in sparse] == [2, 1]
            for actual, original in zip(sparse[0] + sparse[1], [full[2][0], full[2][21], full[5][3]], strict=True):
                assert [x for x in actual if x != 0] == [x for x in original if x != 0]
            output = run(executable, work, "sparse", threads, profile=True)
            with (work / "test.mcdhf.lsj.profile.csv").open() as handle:
                kept = [(int(r["block"]), int(r["items"])) for r in csv.DictReader(handle) if r["phase"] == "screen"]
            assert kept == [(3, 2), (6, 1)]
            # The input parser sorts the requested root numbers. Never print the compact position.
            for root_id, j in ((1, 2), (22, 2), (4, 5)):
                assert re.search(rf"(?m)^\s*{root_id}\s+{j}\s+\+\s+1\.00000 of {root_id}$", output)
            if threads == 1:
                sparse_reference = raw
            else:
                assert raw == sparse_reference

        # At the default cutoff the two roots together retain the third column exactly.
        work = root / "joint-mask"
        prepare(work, "even")
        blocks = read_stream(work / "test.mix")
        n = blocks[0].csf_count
        values = [0.0] * (2 * n)
        values[0] = values[-1] = math.sqrt(1.0 - 0.0025**2 - 0.002**2)
        values[2], values[n + 2] = 0.0025, -0.0025
        values[3], values[n + 3] = 0.002, -0.002
        blocks[0].coefficients = struct.pack(f"<{len(values)}d", *values)
        write_stream(work / "test.mix", 2, 16, blocks, work / "test_desc.parquet")
        run(executable, work, "default", 4, profile=True)
        with (work / "test.mcdhf.lsj.profile.csv").open() as handle:
            assert next(int(r["items"]) for r in csv.DictReader(handle) if r["phase"] == "screen") == 3

        # A root can lose all leading components even if another root keeps the block nonempty.
        values[n:] = [0.0] * n
        blocks[0].coefficients = struct.pack(f"<{len(values)}d", *values)
        write_stream(work / "test.mix", 2, 16, blocks, work / "test_desc.parquet")
        write_config(work, input_text("default"))
        failed = subprocess.run([executable], cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True,
                                env=dict(os.environ, OMP_NUM_THREADS="1"), timeout=30, check=False)
        assert failed.returncode != 0 and "No leading jj-CSF in block 1 for level 2" in failed.stderr, failed

        # An empty list cannot supply a parity or a leading CSF, even in a noninitial block.
        work = root / "empty-mask"
        prepare(work, "even", identity=True)
        for block in (1, 3):
            selection = [""] * len(read_stream(work / "test.mix"))
            selection[block - 1] = "1"
            write_config(work, input_text("default", all_levels=False, levels_by_block=selection, coefficient_threshold=2))
            failed = subprocess.run([executable], cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True,
                                    timeout=30, check=False)
            assert failed.returncode != 0 and f"No jj-CSFs retained in block {block}" in failed.stderr, failed
            assert "out of range" not in failed.stderr and "[Output]" not in failed.stdout

        work = root / "long-csf"
        prepare(work, "nine-shells", identity=True)
        output = run(executable, work, "full", 2)
        jj, ls = output.split("Definition of leading CSF:")[1:]
        for definition in (jj, ls):
            assert re.findall(r"(\d)s *\( 2\)", definition) == list("123456789"), definition

        work = root / "weight-warning"
        prepare(work, "even", identity=True)
        blocks = read_stream(work / "test.mix")
        values = bytearray(blocks[0].coefficients)
        struct.pack_into("<d", values, 8 * (blocks[0].csf_count + 1), 0.7)
        blocks[0].coefficients = bytes(values)
        orbitals = len((work / "test.c").read_text().splitlines()[3].split())
        write_stream(work / "test.mix", 2, orbitals, blocks, work / "test_desc.parquet")
        output = run(executable, work, "full", 2)
        assert "Warning [LS coupling conversion] Absolute weight sum below 0.998, level = 2" in output
        assert "sum of weights in LSJ =" in output and "Attention!!!" not in output

        # Invalid selection, thresholds and conventions must fail before opening reports.
        work = root / "invalid-settings"
        prepare(work, "even", identity=True)
        for invalid in ({"all_levels": False, "levels_by_block": ["99"]}, {"max_omitted_percent": "bad"},
                        {"d_shell_label_convention": 2}, {"d_shell_label_convention": "/"},
                        {"max_omitted_percent": 0, "write_csf_list": True},
                        {"max_omitted_percent": 0, "write_ls_expansion": False},
                        {"max_omitted_percent": 0, "coefficient_threshold": 0.5}):
            write_config(work, input_text("default", **invalid))
            failed = subprocess.run([executable], cwd=work, stdin=subprocess.DEVNULL, text=True, capture_output=True,
                                    timeout=30, check=False)
            assert failed.returncode != 0 and "jj2lsj" in failed.stderr, failed
            assert "[Output]" not in failed.stdout
            assert not list(work.glob("test.*lsj.*"))

        # A previous run's cache, including a damaged or staged file, is never an input or output.
        for scenario, payload in (("clean", None), ("old", b"LSJ-TRANlegacyLSJ-DONE"), ("damaged", b"LSJ-")):
            work = root / scenario
            prepare(work, "even", identity=True)
            previous = {}
            if payload is not None:
                for suffix in ("T", "transform.cache", "transform.cache.part123"):
                    path = work / f"test.lsj.{suffix}"
                    path.write_bytes(payload)
                    previous[path.name] = payload
            run(executable, work, "full", 4)
            reports = {p.name: p.read_bytes() for p in work.glob("test.mcdhf.lsj.*")}
            if payload is None:
                clean_reports = reports
            else:
                assert reports == clean_reports
            run(executable, work, "default", 4)  # Omit stale optional reports from the manifest.
            assert {p.name: p.read_bytes() for p in work.glob("test.lsj.*")} == previous

        # The same state can retain both sets of optional reports.
        work = root / "mcdhf-and-ci"
        prepare(work, "even", identity=True)
        shutil.copyfile(work / "test.mix", work / "test.cimix")
        run(executable, work, "full", 1, unique=True, profile=True)
        suffixes = ("labels", "csf-list", "expansion", "unique-labels", "unique-labels.summary")
        expected_reports = {suffix: (work / f"test.mcdhf.lsj.{suffix}").read_bytes() for suffix in suffixes}
        assert all(expected_reports.values())
        mcdhf_profile = work / "test.mcdhf.lsj.profile.csv"
        expected_profile = mcdhf_profile.read_bytes()
        run(executable, work, "full", 1, unique=True, profile=True, ci=True)
        ci_profile = work / "test.ci.lsj.profile.csv"
        ci_data = ci_profile.read_bytes()
        for suffix, expected_report in expected_reports.items():
            assert (work / f"test.ci.lsj.{suffix}").read_bytes() == expected_report
            assert (work / f"test.mcdhf.lsj.{suffix}").read_bytes() == expected_report
        for legacy_name in ("test.lsj.c", "test.lsj.j", "test.uni.lsj.lbl", "test.uni.lsj.sum"):
            assert not (work / legacy_name).exists()
        prepare(work, "even", state="other-state")
        run(executable, work, "default", 1, profile=True, state="other-state")
        assert mcdhf_profile.read_bytes() == expected_profile
        assert ci_profile.read_bytes() == ci_data
        assert {path.name for path in work.glob("*.profile.csv")} == {
            "test.mcdhf.lsj.profile.csv", "test.ci.lsj.profile.csv", "other-state.mcdhf.lsj.profile.csv",
        }

        for threads in (1, 4):
            work = root / f"unique-{threads}"
            prepare(work, "even")
            run(executable, work, "default", threads, unique=True, profile=True)
            labels = [(work / f"test.mcdhf.lsj.{suffix}").read_bytes()
                      for suffix in ("unique-labels", "unique-labels.summary")]
            assert all(labels)
            with (work / "test.mcdhf.lsj.profile.csv").open() as handle:
                unique_profile = list(csv.DictReader(handle))
            assert {"unique_read", "unique_assign_summary", "unique_write", "unique_total"} <= {
                row["phase"] for row in unique_profile}
            if threads == 1:
                scalar_labels = labels
            else:
                assert labels == scalar_labels
        # Same block with many ASFs: ordered output despite parallel ranking,
        # and profiling must not change any scientific output bytes.
        for single_post in (True, False):
            work = root / f"profile-{single_post}"
            prepare(work, "even", identity=True)
            run(executable, work, "full", 4, profile=True, post_serial=single_post)
            profile_path = work / "test.mcdhf.lsj.profile.csv"
            outputs = {p.name: p.read_bytes() for p in work.glob("test.mcdhf.lsj.*") if p != profile_path}
            if single_post:
                post_reference = outputs
            else:
                assert outputs == post_reference
            with profile_path.open() as handle:
                rows = list(csv.DictReader(handle))
            assert rows[-1]["phase"] == "total"
            for phase, suffix in [("label_bytes", "labels"), ("csf_bytes", "csf-list"), ("vector_bytes", "expansion")]:
                measured = next(int(r["items"]) for r in rows if r["phase"] == phase)
                assert measured == (work / f"test.mcdhf.lsj.{suffix}").stat().st_size
            assert all(float(r["seconds"]) >= 0 for r in rows)
            phases = {r["phase"] for r in rows}
            assert "jcoup" not in phases
            assert not phases.intersection({"f5_index", "f6_index", "f7_index"})
            assert not any(phase.startswith("unique_") for phase in phases)
            assert not list(work.glob("test.mcdhf.lsj.unique-labels*"))
            assert {"csf_read_parse", "mix_read", "mix_release", "transform", "jj_stdout", "ls_rank_wall",
                    "label_format", "label_write"} <= phases
            workers = [int(r["items"]) for r in rows if r["phase"] == "ls_rank_wall"]
            assert max(workers) == (1 if single_post or not args.openmp else 4)
        assert not list((root / "even-full-scalar").glob("*.profile.csv"))
    print(f"Direct coefficient SHA-256 = {direct_digest.hexdigest()}")
    print(f"{comparisons} signed-double/file comparisons; orthonormality, truncation, direct input and unique labels passed")


if __name__ == "__main__":
    main()

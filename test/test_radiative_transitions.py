"""Check radiative line lists against one-electron multipoles and a nickel fixture."""

from __future__ import annotations

import argparse
import csv
import math
import shutil
import struct
import subprocess
import tempfile
from pathlib import Path
from typing import NamedTuple

from mixing_stream import Block, write_stream
from native_fixture import descriptors, write_radial_stream
from relatom_config import config, report_values
from test_biorthogonal_states import GRID, ISOTOPE, RNT, H
from test_descriptor_pipeline import execute

C = 137.035999139
KAYSERS = 2 * 109737.31568508
SMALL_GAP = 2.0**-33  # Ha, smaller than the resolution of the LSJ label energies.
AU_RATE = (9.10938356e-28 / 1.054571800e-27) * (
    4.803204673e-10**2 / 1.054571800e-27
) ** 2
# Nonrelativistic length-gauge reduced dipoles for 1s,2s -> 2p_3/2.
D1 = math.sqrt(4 / 3) * 256 / (81 * math.sqrt(6))
D2 = -6.0
WEAK_NORM = math.hypot(-D2, 0.997 * D1)
WEAK = (-D2 / WEAK_NORM, 0.997 * D1 / WEAK_NORM)
# Signed reduced elements in the positive input phase. Direct identity-transform
# control at Suite 5a664b58, 0.375 Ha (E1) and 0.005 Ha (M1), report precision.
REFERENCE = {
    (1, "C"): 1.48984,
    (1, "B"): 1.48985,
    (2, "C"): 4.99214e-5,
    (2, "B"): -5.99971,
    (1, "M"): 1.15470,
}


def transition_config(first: str, last: str, *multipoles: str, source: str = "mcdhf", **options: bool) -> str:
    return config(first, "transition", source=source, final_state=last, multipoles=multipoles, **options)


def biorth_config(first: str, last: str) -> str:
    return config(first, "biorthtransform", source="mcdhf", final_state=last)


def radial(
    n: int, kappa: int
) -> tuple[int, int, float, float, list[float], list[float]]:
    p, q = [], []
    for r in GRID:
        if n == 1:
            large = 2 * r * math.exp(-r)
            derivative = -large
            origin = 2.0
        elif kappa == -1:
            common = r * math.exp(-r / 2) / math.sqrt(8)
            large = (2 - r) * common
            derivative = (r / 2 - 2) * common
            origin = 1 / math.sqrt(2)
        elif (n, kappa) == (4, -4):
            # Circular 4f_7/2: P = N r^4 exp(-r/4), Q = -P/(8c).
            origin = 1 / math.sqrt(2**9 * math.factorial(8))
            large = origin * r**4 * math.exp(-r / 4)
            derivative = -large / 4
        else:
            common = r * math.exp(-r / 2) / math.sqrt(24)
            large = r * common
            derivative = (3 - r / 2) * common if kappa == 1 else -large / 2
            origin = 1 / math.sqrt(24)
        p.append(large)
        q.append(derivative / (2 * C))
    norm = math.sqrt(
        H
        * math.fsum(
            (r + RNT) * (a * a + b * b) for r, a, b in zip(GRID, p, q, strict=True)
        )
    )
    return (
        n,
        kappa,
        0.5 / n**2,
        origin / norm,
        [x / norm for x in p],
        [x / norm for x in q],
    )


def fixture(work: Path, case: str) -> None:
    work.mkdir()
    (work / "nucleus.nml").write_text(ISOTOPE)
    a, b = WEAK if case == "weak" else (1.0, 0.0)
    energy = -0.3125 if case == "half-gap" else -0.5
    odd_energy = {"half-gap": -0.1275, "degenerate": -0.125, "small-gap": -0.125 - SMALL_GAP}.get(case, -0.13)
    even_rows = [
        f"  {ns}s ( 1)\n      1/2\n       1/2+\n"
        for ns in ((2, 1) if case == "donor" else (1, 2))
    ]
    for stem in ("left", "right"):
        if stem == "left":
            peel = "  1s   2s   2p-"
            rows = "".join(even_rows) + " *\n  2p-( 1)\n      1/2\n       1/2-\n"
            orbitals = [(1, -1), (2, -1), (2, 1)]
            blocks = [
                Block(
                    1, 1, 2, [1, 2], [energy, energy], struct.pack("<4d", a, b, -b, a)
                ),
                Block(1, -1, 1, [1], [odd_energy], struct.pack("<d", 1.0)),
            ]
        else:
            peel = "  2p"
            rows = "  2p ( 1)\n      3/2\n       3/2-\n"
            orbitals = [(2, -2)]
            blocks = [
                Block(
                    3,
                    -1,
                    1,
                    [1],
                    [-0.125],
                    struct.pack("<d", -1.0 if case == "flip" else 1.0),
                )
            ]
        csf = work / f"{stem}.c"
        csf.write_text(f"Core subshells:\n\nPeel subshells:\n{peel}\nCSF(s):\n{rows}")
        descriptors(csf)
        csf.unlink()
        write_radial_stream(
            work / f"{stem}.wfn", GRID, [radial(n, k) for n, k in orbitals]
        )
        write_stream(
            work / f"{stem}.mix",
            1,
            len(orbitals),
            blocks,
            work / f"{stem}_desc.parquet",
        )


class Line(NamedTuple):
    energy: float
    wavelength: float
    rate: float
    gf: float
    strength: float
    element: float | None


class Level(NamedTuple):
    file: str
    root: int
    j: str
    parity: str


CSV_COLUMNS = [
    "upper_file", "upper_pos", "upper_j", "upper_parity",
    "lower_file", "lower_pos", "lower_j", "lower_parity", "energy",
    "transition_rate_C", "gf_C", "line_strength_C", "transition_rate_B", "gf_B", "line_strength_B",
    "transition_type", "wavelength_vacuum_angstrom", "wavelength_air_angstrom",
]


def read_report(path: Path, signed: bool) -> dict[tuple[Level, Level, str, str], Line]:
    phase_columns = ["matrix_element_C", "matrix_element_B"] if signed else []
    result = {}
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        assert reader.fieldnames == CSV_COLUMNS + phase_columns
        for row in reader:
            assert None not in row and None not in row.values(), row
            assert row["wavelength_air_angstrom"] == ""
            upper, lower = (
                Level(row[f"{prefix}_file"], int(row[f"{prefix}_pos"]), row[f"{prefix}_j"], row[f"{prefix}_parity"])
                for prefix in ("upper", "lower")
            )
            energy = float(row["energy"])
            wavelength = float(row["wavelength_vacuum_angstrom"])
            multipole = row["transition_type"]
            properties = ("transition_rate", "gf", "line_strength")
            if multipole.startswith("M"):
                assert all(row[f"{column}_C"] == "" for column in properties)
                if signed:
                    assert row["matrix_element_C"] == ""
                gauges = (("M", "B"),)
            else:
                assert multipole.startswith("E")
                gauges = (("C", "C"), ("B", "B"))
            for gauge, column_suffix in gauges:
                fields = [float(row[f"{column}_{column_suffix}"]) for column in properties]
                if signed:
                    fields.append(float(row[f"matrix_element_{column_suffix}"]))
                assert all(map(math.isfinite, [energy, wavelength, *fields])), row
                key = (upper, lower, multipole, gauge)
                assert key not in result, row
                result[key] = Line(energy, wavelength, *fields[:3], fields[3] if signed else None)
    return result


def read_lines(path: Path, reverse: bool, signed: bool) -> dict[tuple[int, str], Line]:
    first, last = ("f1", "f2") if reverse else ("f2", "f1")
    result = {}
    lines = read_report(path, signed)
    for (upper, lower, multipole, gauge), line in lines.items():
        assert upper == Level(first, 1, "3/2", "-")
        assert multipole in ("E1", "M1")
        assert lower == Level(
            last, lower.root, "1/2", "+" if multipole == "E1" else "-"
        )
        result[lower.root, gauge] = line
    return result


def close(
    actual: float, expected: float, *, rel: float = 1.5e-5, absolute: float = 0
) -> None:
    assert math.isclose(actual, expected, rel_tol=rel, abs_tol=absolute), (
        actual,
        expected,
    )


def close_line(actual: Line, expected: Line, *, rel: float = 1e-6) -> None:
    for value, reference in zip(actual, expected, strict=True):
        if value is None or reference is None:
            assert value is reference
        else:
            close(value, reference, rel=rel)


def check_lines(lines: dict[tuple[int, str], Line], case: str) -> None:
    wanted = set(REFERENCE)
    if case == "degenerate":
        wanted.remove((1, "M"))
    assert set(lines) == wanted, (case, lines)
    for (root, gauge), line in lines.items():
        gap = (0.005 if gauge == "M" else 0.375) / (2 if case == "half-gap" else 1)
        close(line.energy, gap * KAYSERS, rel=0, absolute=0.0051)
        close(line.wavelength, 1e8 / (gap * KAYSERS), rel=0, absolute=0.0051)
        magnetic_factor = 4 * C * C if gauge == "M" else 1.0
        # Upper 2p_3/2 statistical weight is four for both dipoles.
        close(
            line.rate, AU_RATE * (gap / C) ** 3 * line.strength / (3 * magnetic_factor)
        )
        close(line.gf, 2 * gap * line.strength / (3 * magnetic_factor))
        if line.element is not None:
            close(line.element**2, line.strength)
        if case == "half-gap":
            continue
        expected = REFERENCE[root, gauge]
        if case == "weak" and gauge != "M":
            a, b = WEAK
            u, v = REFERENCE[1, gauge], REFERENCE[2, gauge]
            expected = a * u + b * v if root == 1 else -b * u + a * v
        if case == "flip":
            expected = -expected
        # The six printed significant digits of the two component amplitudes
        # limit a prediction for a canceled amplitude to an absolute error.
        error = 6e-6 if case == "weak" else 7e-6 * abs(expected)
        close(math.sqrt(line.strength), abs(expected), rel=0, absolute=error)
        if line.element is not None:
            close(line.element, expected, rel=0, absolute=error)


def regression(root: Path, binary: Path, launcher: list[str], reader: Path | None = None) -> None:
    signed = binary.name == "transition_phase"
    report_suffix = ".mcdhf.transition.phase.csv" if signed else ".mcdhf.transition.csv"
    bio = binary.with_name("biorthtransform_mpi" if launcher else "biorthtransform")

    def transition(
        work: Path, reverse: bool = False, restricted: bool = False
    ) -> dict[tuple[int, str], Line]:
        first, last = ("right", "left") if reverse else ("left", "right")
        plan = transition_config(first, last, "E1", "M1", m1_different_j=restricted)
        execute(binary, work, plan, launcher, native=True)
        report = work / f"{first}.{last}{report_suffix}"
        assert not report.with_suffix("").exists()
        assert not report.with_suffix(".lsj").exists()
        return read_lines(report, reverse, signed)

    all_lines = {}
    for case in ("strong", "weak", "flip", "half-gap", "degenerate", "donor"):
        work = root / case
        fixture(work, case)
        execute(bio, work, biorth_config("left", "right"), launcher, native=True)
        if case == "strong":
            stdout = (work / (bio.name + ".stdout")).read_text()
            stderr = (work / (bio.name + ".stderr")).read_text()
            for side in ("initial", "final"):
                for action in ("Reading", "Finished reading"):
                    message = f"{action} radial wavefunctions for the {side} state"
                    assert stdout.count(message) == 1 and message not in stderr, (stdout, stderr)
            # Two initial blocks and one final block, each read on every rank.
            for message in ("Reading mixing coefficients", "Finished reading mixing coefficients."):
                assert stdout.count(message) == 3 and message not in stderr, (stdout, stderr)
            directories = (work, work / "000", work / "001") if launcher else (work,)
            old_scratch = {directory / "fort.93" for directory in directories}
            for path in old_scratch:
                path.write_bytes(b"unrelated file\n")
        lines = transition(work)
        if case == "strong":
            assert set(work.rglob("fort.93")) == old_scratch
            assert all(path.read_bytes() == b"unrelated file\n" for path in old_scratch)
        if case != "donor":
            check_lines(lines, case)
        all_lines[case] = lines
    strong = all_lines["strong"]
    # The finite-wavelength calculation with Pauli small components approaches
    # the hydrogenic E1 dipole and the M1 fine-structure LS limit.
    close(strong[1, "B"].strength, D1**2, rel=2e-4)
    close(strong[2, "B"].strength, D2**2, rel=2e-4)
    close(strong[1, "M"].strength, 4 / 3, rel=2e-4)
    close(all_lines["weak"][1, "B"].strength, 1.92595e-5, rel=0, absolute=2e-10)
    for key, line in strong.items():
        half = all_lines["half-gap"][key]
        close(half.rate / line.rate, (half.strength / line.strength) / 8)
    work = root / "strong"
    forward = work / "biorth/left/right/mcdhf"
    original_manifest = (forward / "manifest").read_bytes()
    reverse_plan = transition_config("right", "left", "E1", "M1")
    execute(binary, work, reverse_plan, launcher, native=True, failure="Cannot lock biorthogonal results")
    execute(bio, work, biorth_config("right", "left"), launcher, native=True)
    reverse = transition(work, reverse=True)
    assert reverse.keys() == strong.keys()
    for key, line in reverse.items():
        close_line(line, strong[key])

    # Distinguish a pair that differs only in its last byte, through the manifest, cache and CSV.
    first, last = "S" * 126 + "1", "S" * 126 + "2"
    for short, long_name in (("left", first), ("right", last)):
        for suffix in ("_desc.parquet", "_header.toml", ".mix", ".wfn"):
            shutil.copyfile(work / f"{short}{suffix}", work / f"{long_name}{suffix}")
    execute(bio, work, biorth_config(first, last), launcher, native=True)
    execute(binary, work, transition_config(first, last, "E1", "M1"), launcher, native=True)
    pair_directory = Path("state-pairs") / first
    assert read_lines(work / pair_directory / f"{last}{report_suffix}", False, signed) == strong
    assert len(list(work.rglob(str(pair_directory / f"{last}.rtransition.e1.angular.cache")))) == (2 if launcher else 1)

    # Reuse the initial state with a different final prefix in the same directory.
    for suffix in ("_desc.parquet", "_header.toml", ".mix", ".wfn"):
        shutil.copyfile(work / f"right{suffix}", work / f"another{suffix}")
    execute(bio, work, biorth_config("left", "another"), launcher, native=True)
    execute(binary, work, transition_config("left", "another", "E1", "M1"), launcher, native=True)
    assert read_lines(work / f"left.another{report_suffix}", False, signed) == strong
    assert (forward / "manifest").read_bytes() == original_manifest

    # An interrupted writer must not publish a mixed batch. Force the final mixing
    # OPEN to fail after the radial files and initial mixing have been written.
    final_mix = forward / "final.biorth.mix"
    final_mix.unlink()
    final_mix.mkdir()
    execute(bio, work, biorth_config("left", "right"), launcher, native=True, failure="Cannot create")
    assert not (forward / "manifest").exists()
    execute(binary, work, transition_config("left", "right", "E1", "M1"), launcher, native=True,
            failure="Missing biorthogonal manifest")
    final_mix.rmdir()
    execute(bio, work, biorth_config("left", "right"), launcher, native=True)
    assert transition(work) == strong

    with final_mix.open("ab") as stream:
        stream.write(b"changed")
    execute(binary, work, transition_config("left", "right", "E1", "M1"), launcher, native=True,
            failure="Biorthogonal output digest mismatch")
    with final_mix.open("r+b") as stream:
        stream.truncate(final_mix.stat().st_size - len(b"changed"))
    assert transition(work) == strong

    original_mix = work / "right.mix"
    with original_mix.open("ab") as stream:
        stream.write(b"changed")
    execute(binary, work, transition_config("left", "right", "E1", "M1"), launcher, native=True,
            failure="Biorthogonal input digest mismatch")
    with original_mix.open("r+b") as stream:
        stream.truncate(original_mix.stat().st_size - len(b"changed"))
    assert transition(work) == strong
    caches = sorted(work.rglob("4.left.right.rtransition.e1.angular.cache"))
    ranks = 2 if launcher else 1
    assert len(caches) == ranks
    if reader:
        for kind, code in (("e1", "-1"), ("m1", "1")):
            files = sorted(work.rglob(f"4.left.right.rtransition.{kind}.angular.cache"))
            assert len(files) == ranks
            for rank, path in enumerate(files):
                subprocess.run(
                    [reader, path, code, str(rank if launcher else -1), str(ranks), "strong"], check=True
                )

    def repeat(message: str, count: int, restricted: bool = False, *, diagnostic: bool = False) -> None:
        assert transition(work, restricted=restricted) == strong
        stdout = (work / (binary.name + ".stdout")).read_text()
        stderr = (work / (binary.name + ".stderr")).read_text()
        expected, other = (stderr, stdout) if diagnostic else (stdout, stderr)
        assert expected.count(message) == count and message not in other, (stdout, stderr)
        listing = stdout.split("[Output]")[1].replace("\n" + " " * 20, "")
        if diagnostic:
            assert "Angular cache" in listing, listing
            if launcher and count == 1:
                assert "    Shards written  1 / 2" in listing, listing
        else:
            assert "Angular cache" not in listing, listing
        if launcher:
            # Single-shard failures below target only the last rank.
            for rank in range(ranks):
                hits = int(rank == ranks - 1) if count == 1 else count // ranks
                assert expected.count(f"Rank {rank}: {message}") == hits, expected

    repeat("Angular data read from file:", 2 * ranks)
    shard = caches[-1]
    original = shard.read_bytes()
    assert not list(work.rglob("*.cache.part*"))
    assert original.startswith(b"TRN--ANG") and original.endswith(b"TRN-DONE")
    # A single worker cannot replace an obstructed target. Peers that hit
    # their cache must leave the shared reduction through the MPI abort path.
    other_shards = {p: p.read_bytes() for p in caches[:-1]}
    shard.unlink()
    shard.mkdir()
    execute(binary, work, transition_config("left", "right", "E1", "M1"), launcher, native=True, failure="angular.cache")
    assert shard.is_dir() and not list(work.rglob("*.cache.part*"))
    assert all(p.read_bytes() == raw for p, raw in other_shards.items())
    shard.rmdir()
    shard.write_bytes(original)
    for damaged in (struct.pack("<I", 16) + original, b"RADKT001" + original[8:],
                    original[:-16] + bytes(8) + original[-8:]):
        shard.write_bytes(damaged)
        repeat("Rebuilding incompatible", 1, diagnostic=True)
        assert shard.read_bytes() == original
    # Both digest slots are valid hex but they identify the opposite direction.
    swapped = original[:64] + original[128:192] + original[64:128] + original[192:]
    assert swapped != original
    shard.write_bytes(swapped)
    repeat("Rebuilding incompatible", 1, diagnostic=True)
    assert shard.read_bytes() == original
    # Orbital 4 exists only on the final side. The in-range label (4,4)
    # cannot refer to an initial radial function.
    radix, orbitals, ni, nf = struct.unpack_from("<4i", original, 16)
    label_offset = 192 + 16 * orbitals + 12 * (ni + nf) + 12
    wrong_side = bytearray(original)
    struct.pack_into("<i", wrong_side, label_offset, 4 * radix + 4)
    shard.write_bytes(wrong_side)
    repeat("Rebuilding incompatible", 1, diagnostic=True)
    assert shard.read_bytes() == original
    shutil.copyfile(root / "donor" / shard.relative_to(work), shard)
    repeat("Rebuilding incompatible", 1, diagnostic=True)
    shard.write_bytes(shard.read_bytes()[:-8])
    repeat("Rebuilding incompatible", 1, diagnostic=True)
    if launcher:
        shutil.copyfile(caches[0], shard)
        repeat("Rebuilding incompatible", 1, diagnostic=True)
    repeat("Rebuilding incompatible", ranks, restricted=True, diagnostic=True)

    # Reject the former colliding state pairs before opening a report.
    old_report = work / ("left.dot.right" + report_suffix)
    old_report.write_bytes(b"archived report\n")
    reports = {path: path.read_bytes() for path in work.glob("*.transition*")}
    for first, last in (("left.dot", "right"), ("left", "dot.right")):
        execute(binary, work, transition_config(first, last, "E1"), launcher, native=True,
                failure="state name")
    assert {path: path.read_bytes() for path in work.glob("*.transition*")} == reports

    # A forbidden request must not replace an earlier CSV or probe an old shard.
    report = work / ("left.right" + report_suffix)
    saved = report.read_bytes(), report.stat().st_mtime_ns
    for shard in caches:
        shard.with_name(shard.name.replace(".e1.", ".e3.")).write_bytes(b"historical")
    before = {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in work.rglob("*.angular.cache")}
    execute(binary, work, transition_config("left", "right", "E3", "E3"), launcher, native=True, skipped=True)
    stdout = (work / (binary.name + ".stdout")).read_text()
    assert stdout.count("Skipping E3 for left -> right: forbidden by parity or J triangle") == 1
    assert "[Output]" not in stdout and " angular coefficients sorted" not in stdout
    skipped_errors = (work / (binary.name + ".stderr")).read_text().strip()
    assert not skipped_errors, skipped_errors
    assert saved == (report.read_bytes(), report.stat().st_mtime_ns)
    assert before == {p: (p.read_bytes(), p.stat().st_mtime_ns) for p in work.rglob("*.angular.cache")}
    for cache in work.rglob("4.left.right.rtransition.*.angular.cache"):
        cache.unlink()
    execute(
        binary,
        work,
        transition_config("left", "right", "E1", "M1", dump_angular_data=False),
        launcher,
        native=True,
    )
    assert read_lines(report, False, signed) == strong
    assert not list(work.rglob("4.left.right.rtransition.*.angular.cache"))
    assert "Angular cache" not in (work / (binary.name + ".stdout")).read_text().split("[Output]")[1]
    assert not list(work.rglob("*.cache.part*"))


def bessel_boundary_lines(work: Path, binary: Path) -> None:
    """Exercise the last sample of j0 and the series denominator of j10."""
    # Keep the orbital products nonzero at the last point. The synthetic
    # energies put the final argument at the requested series boundary.
    # References use the same contraction with an independent 80-digit
    # spherical Bessel table (see evidence-0142).
    cases = (
        (
            1, "  2p ", 1.17,
            (-58074.81743345089, 39699.90555458142),
            (2561103.711870971, 77209030.35620211),
        ),
        (
            9, " 10m ", 0.9,
            (-6.666223762935145e61, 2.280830039244214e-13),
            (3.164091544610156e62, 5.138439289186245e-12),
        ),
    )
    for rank, shell, last_argument, coulomb, babushkin in cases:
        folder = work / f"E{rank}"
        folder.mkdir(parents=True)
        (folder / "nucleus.nml").write_text(ISOTOPE)
        j = f"{2 * rank + 1}/2"
        csf = folder / "atom.c"
        csf.write_text(
            f"Core subshells:\n\nPeel subshells:\n  1s {shell}\nCSF(s):\n"
            "  1s ( 1)\n      1/2\n       1/2+\n *\n"
            f"{shell}( 1)\n{j:>9}\n{j:>10}-\n"
        )
        descriptors(csf)
        orbitals = []
        for n, ratio in ((1, 0.01), (rank + 1, -0.02)):
            large = [(r / GRID[-1]) ** n / math.sqrt(GRID[-1]) for r in GRID]
            orbitals.append((n, -n, 0.5 / n**2, 1.0, large, [ratio * x for x in large]))
        write_radial_stream(folder / "atom.wfn", GRID, orbitals)
        unit_vector = struct.pack("<d", 1.0)
        blocks = [
            Block(1, 1, 1, [1], [-last_argument * C / GRID[-1]], unit_vector),
            Block(2 * rank + 1, -1, 1, [1], [0.0], unit_vector),
        ]
        write_stream(folder / "atom.mix", 1, 2, blocks, folder / "atom_desc.parquet")
        execute(binary, folder, transition_config("atom", "atom", f"E{rank}"), [], native=True)
        lines = read_report(folder / "atom.atom.mcdhf.transition.phase.csv", signed=True)
        assert len(lines) == 2
        for gauge, (element, rate) in (("C", coulomb), ("B", babushkin)):
            line = lines[Level("f", 1, j, "-"), Level("f", 1, "1/2", "+"), f"E{rank}", gauge]
            assert line.element is not None
            close(line.element, element)
            close(line.rate, rate)


def selection(work: Path, binary: Path, launcher: list[str]) -> None:
    # right contains one J=3/2 odd level. M1 and E2 are individually allowed,
    # but the different-J option removes both. E1 fails parity alone.
    fixture(work, "strong")
    execute(binary, work, transition_config("right", "right", "E1", "M1", "E2", "E1", m1_different_j=True, e2_different_j=True), launcher, native=True, skipped=True)
    stdout = (work / (binary.name + ".stdout")).read_text()
    assert stdout.count("Skipping E1 for right -> right: forbidden by parity or J triangle") == 1
    for label in ("M1", "E2"):
        assert stdout.count(f"Skipping {label} for right -> right: excluded by the different-J option") == 1
    assert "[Output]" not in stdout and not (work / (binary.name + ".stderr")).read_text().strip()
    assert not list(work.rglob("*.angular.cache")) and not list(work.glob("*.csv"))

    # An allowed zero-gap block still produces a header, even with an empty MPI rank.
    execute(binary, work, transition_config("right", "right", "E1", "M1", "M1"), launcher, native=True)
    stdout = (work / (binary.name + ".stdout")).read_text()
    assert stdout.count("Skipping E1 ") == stdout.count("Transition M1 angular coefficients sorted") == 1
    assert not list(work.rglob("*.e1.angular.cache"))
    assert len(list(work.rglob("*.m1.angular.cache"))) == (2 if launcher else 1)
    report, = work.glob("*.csv")
    assert len(report.read_text().splitlines()) == 1
    assert not read_report(report, binary.name == "transition_phase")


def higher_multipoles(work: Path, binary: Path, launcher: list[str]) -> None:
    work.mkdir()
    (work / "nucleus.nml").write_text(ISOTOPE)
    csf = work / "atom.c"
    csf.write_text(
        "Core subshells:\n\nPeel subshells:\n  1s   2p   4f\nCSF(s):\n"
        "  1s ( 1)\n      1/2\n       1/2+\n *\n"
        "  2p ( 1)\n      3/2\n       3/2-\n *\n"
        "  4f ( 1)\n      7/2\n       7/2-\n"
    )
    descriptors(csf)
    orbitals = [radial(n, -n) for n in (1, 2, 4)]
    write_radial_stream(work / "atom.wfn", GRID, orbitals)

    # Long-wave reduced moments for the two allowed lines. The radial
    # integrals are analytic: integral(r^m exp(-a r) dr) = m! / a^(m+1).
    norm_4f = 1 / math.sqrt(2**9 * math.factorial(8))
    e3 = math.sqrt(8 / 7) * 2 * norm_4f * math.factorial(8) / 1.25**9
    m2 = math.sqrt(4 / 5) * 1.5 * 2 / math.sqrt(24) * math.factorial(5) / 1.5**6
    signed = binary.name == "transition_phase"
    suffix = ".phase" if signed else ""
    reference_elements = {}
    for case, scale, phase in (("full", 1, 1), ("half", 0.5, 1), ("flip", 1, -1)):
        blocks = [
            Block(2 * n - 1, parity, 1, [1], [-scale / (2 * n**2)],
                  struct.pack("<d", phase if n == 1 else 1))
            for n, parity in ((1, 1), (2, -1), (4, -1))
        ]
        write_stream(work / "atom.mix", 1, 3, blocks, work / "atom_desc.parquet")
        execute(binary, work, transition_config("atom", "atom", "E3", "M2"), launcher, native=True)
        report = work / f"atom.atom.mcdhf.transition{suffix}.csv"
        lines = read_report(report, signed)
        lower = Level("f", 1, "1/2", "+")
        expected = {
            (Level("f", 1, j, "-"), lower, multipole, gauge)
            for j, multipole, gauge in (("7/2", "E3", "B"), ("7/2", "E3", "C"), ("3/2", "M2", "M"))
        }
        assert set(lines) == expected, lines
        for (_, _, multipole, gauge), line in lines.items():
            rank, n = (3, 4) if multipole == "E3" else (2, 2)
            gap = scale * (0.5 - 0.5 / n**2)
            close(line.energy, gap * KAYSERS, rel=0, absolute=0.0051)
            # At fixed orbitals the leading Coulomb moment carries the
            # ratio of the orbital energy difference to the imposed gap.
            moment = {"M": m2, "B": e3, "C": e3 / scale}[gauge]
            close(line.strength, moment**2, rel=2e-4)
            # A and gf have different powers of the photon frequency.
            double_factorial = math.prod(range(1, 2 * rank + 2, 2))
            factor = (2 * rank + 1) * (rank + 1) / (rank * double_factorial**2)
            if gauge == "M":
                factor /= 4 * C**2
            close(line.gf, line.strength * factor * gap * (gap / C)**(2 * rank - 2))
            upper_weight = 2 * n  # j = n - 1/2 for these circular orbitals
            close(line.rate, 2 * line.strength * factor * AU_RATE / upper_weight * (gap / C)**(2 * rank + 1))
            if signed:
                assert line.element is not None
                close(line.element**2, line.strength)
                # With all input CSFs positive the phase entry point at
                # b4ca4e49 prints positive E3 (both gauges) and M2.
                assert math.copysign(1, line.element) == phase
                if case == "full":
                    reference_elements[gauge] = line.element
                elif case == "flip":
                    close(line.element, -reference_elements[gauge])
        report.rename(work / f"{case}{suffix}.report")
        (work / "atom.mix").rename(work / f"{case}.mix")


def nickel(work: Path, binary: Path, launcher: list[str]) -> None:
    work.mkdir()
    data = Path(__file__).resolve().parents[1] / "data"
    state = "nickel-transition_state"
    for source, target in (
        ("nucleus.nml", "nucleus.nml"),
        ("test.wfn", f"{state}.wfn"),
        ("test.mix", f"{state}.mix"),
        ("test.lsj.lbl", f"{state}.mcdhf.lsj.labels"),
        ("test_desc.parquet", f"{state}_desc.parquet"),
        ("test_header.toml", f"{state}_header.toml"),
    ):
        shutil.copyfile(data / source, work / target)
    signed = binary.name == "transition_phase"
    report_suffix = ".mcdhf.transition.phase.csv" if signed else ".mcdhf.transition.csv"
    report = work / f"{state}.{state}{report_suffix}"
    execute(binary, work, transition_config(state, state, "M1", "E2"), launcher, native=True)
    lines = read_report(report, signed)
    assert not (work / "biorth").exists()
    assert not list(work.glob(f"{state}_CP.*"))
    assert not report.with_suffix("").exists()
    assert not report.with_suffix(".lsj").exists()
    if signed:
        phase_csv = report.read_bytes()
        execute(
            binary.with_name("transition"), work, transition_config(state, state, "M1", "E2"), launcher, native=True
        )
        ordinary_report = work / f"{state}.{state}.mcdhf.transition.csv"
        ordinary = read_report(ordinary_report, False)
        assert ordinary == {key: line._replace(element=None) for key, line in lines.items()}
        assert not ordinary_report.with_suffix("").exists()
        assert not ordinary_report.with_suffix(".lsj").exists()
        assert report.read_bytes() == phase_csv
    assert {g: sum(k[-1] == g for k in lines) for g in ("M", "C", "B")} == {
        "M": 14,
        "C": 25,
        "B": 25,
    }
    upper, lower = Level("f", 1, "3", "+"), Level("f", 1, "4", "+")
    for multipole, gauge, rate, element in (
        ("M1", "M", 6.81481e-2, -2.59645),
        ("E2", "C", 6.06554e-8, 0.871642),
        ("E2", "B", 3.03212e-10, 0.0616278),
    ):
        line = lines[upper, lower, multipole, gauge]
        close(line.energy, 1379.17, rel=0, absolute=0.0051)
        close(line.rate, rate)
        close(line.strength, element**2)
        if signed:
            close(line.element, element)
    # The last TOML assignment must survive exact record boundaries without a newline.
    prefix, assignment = transition_config(state, state, "M1", "E2").rstrip().rsplit("\n", 1)
    for width in (256, 512, 768):
        execute(binary, work, prefix + "\n" + assignment.rjust(width), launcher, native=True)
        assert read_report(report, signed) == lines
    # Reject invalid ranks before computation, then preserve order and remove duplicates.
    for invalid in ("E0", "M0", "E10"):
        execute(binary, work, transition_config(state, state, "M1", invalid), launcher,
                native=True, failure="multipoles")
    options = transition_config(state, state, "E2", "M1", "E2", "M1", e2_different_j=True, dump_angular_data=False)
    execute(binary, work, options, launcher, native=True)
    stdout = (work / (binary.name + ".stdout")).read_text()
    assert report_values(stdout)["multipoles"] == ["E2", "M1"]
    assert read_report(report, signed) == {
        key: value for key, value in lines.items() if key[2] == "M1" or key[0].j != key[1].j
    }
    with report.open(newline="") as stream:
        order = [row["transition_type"] for row in csv.DictReader(stream)]
    assert order == sorted(order) and set(order) == {"M1", "E2"}

    # Reuse the filenames and change both angular selections. The reference
    # for this run consists exactly of the unequal-J rows from the first run.
    execute(binary, work, transition_config(state, state, "M1", "E2", m1_different_j=True, e2_different_j=True), launcher, native=True)
    assert read_report(report, signed) == {
        k: v for k, v in lines.items() if k[0].j != k[1].j
    }

    # A same-state CI run takes both cursors from the original .cimix.
    ci_mix = work / f"{state}.cimix"
    payload = (work / f"{state}.mix").read_bytes()
    ci_plan = transition_config(state, state, "M1", "E2", source="ci")
    directory_count_offset = struct.calcsize("<8s2q")
    zero_blocks = bytearray(payload)
    struct.pack_into("<q", zero_blocks, directory_count_offset, 0)

    def patched(offset: int, value: int) -> bytes:
        raw = bytearray(payload)
        struct.pack_into("<q", raw, offset, value)
        return bytes(raw)

    ci_report = work / report.name.replace(".mcdhf.", ".ci.")
    ci_report.write_bytes(b"prior report")
    before = {p: p.read_bytes() for p in work.rglob("*.angular.cache")}
    for malformed, message in (
        (zero_blocks, "Invalid mixing stream counts"),
        (patched(8, 27), "Mixing dimensions"),
        (patched(16, 1), "Mixing dimensions"),
        (patched(112, 2), "Mixing block J mismatch"),
        (patched(120, -1), "Mixing block parity mismatch"),
        (patched(128, 0), "Invalid mixing block directory entry"),
        (patched(136, 0), "Invalid mixing block directory entry"),
        (payload[:112], "Truncated mixing block directory or level table"),
    ):
        ci_mix.write_bytes(malformed)
        execute(binary, work, ci_plan, launcher, native=True, failure=message)
        assert ci_report.read_bytes() == b"prior report"
        assert before == {p: p.read_bytes() for p in work.rglob("*.angular.cache")}
    ci_mix.write_bytes(payload)
    execute(binary, work, ci_plan, launcher, native=True)
    assert read_report(ci_report, signed) == lines
    assert not ci_report.with_suffix("").exists()
    assert not ci_report.with_suffix(".lsj").exists()


def check_small_gap(work: Path, binary: Path, launcher: list[str]) -> None:
    fixture(work, "small-gap")
    bio = binary.with_name("biorthtransform_mpi" if launcher else "biorthtransform")
    execute(bio, work, biorth_config("left", "right"), launcher, native=True)
    for state in ("left", "right"):
        (work / f"{state}.mcdhf.lsj.labels").write_text("Stale labels from another calculation\n")

    signed = binary.name == "transition_phase"
    suffix = ".mcdhf.transition.phase" if signed else ".mcdhf.transition"
    forward_lines: dict[tuple[int, str], Line] = {}
    for reverse in (False, True):
        first, last = ("right", "left") if reverse else ("left", "right")
        if reverse:
            execute(bio, work, biorth_config("right", "left"), launcher, native=True)
        report = work / f"{first}.{last}{suffix}.csv"
        old_reports = (report.with_suffix(""), report.with_suffix(".lsj"))
        for old_report in old_reports:
            old_report.write_bytes(b"archived report\n")
        execute(binary, work, transition_config(first, last, "E1", "M1"), launcher, native=True)
        baseline = read_lines(report, reverse, signed)
        assert set(baseline) == set(REFERENCE)
        if reverse:
            for key, line in baseline.items():
                close_line(line, forward_lines[key])
        else:
            forward_lines = baseline
        for key, line in baseline.items():
            wavenumber = (SMALL_GAP if key[1] == "M" else 0.375) * KAYSERS
            close(line.energy, wavenumber, rel=1e-6)
            close(line.wavelength, 1e8 / wavenumber, rel=1e-6)

        # In nondefault mode the radial-grid answer follows the multipole settings directly.
        options = transition_config(first, last, "E1", "M1", dump_angular_data=False)
        execute(binary, work, options, launcher, native=True)
        assert read_lines(report, reverse, signed) == baseline
        assert all(old_report.read_bytes() == b"archived report\n" for old_report in old_reports)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--reader", type=Path)
    parser.add_argument("--mpiexec")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    launcher = [args.mpiexec, "-n", "2"] if args.mpiexec else []
    with tempfile.TemporaryDirectory(prefix="rad-") as tmp:
        root = args.output.resolve() if args.output else Path(tmp)
        root.mkdir(exist_ok=True)
        regression(root, args.binary.resolve(), launcher, args.reader)
        check_small_gap(root / "small-gap", args.binary.resolve(), launcher)
        nickel(root / "ni", args.binary.resolve(), launcher)
        selection(root / "selection", args.binary.resolve(), launcher)
        higher_multipoles(root / "multipoles", args.binary.resolve(), launcher)
        if args.binary.name == "transition_phase":
            bessel_boundary_lines(root / "bessel", args.binary.resolve())


if __name__ == "__main__":
    main()

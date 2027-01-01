"""Check radial estimates and saved-orbital input on the default grids."""

from __future__ import annotations

import argparse
import math
import re
import struct
import subprocess
import sys
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory

from high_l import encode_header, read_radial_stream, run

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compare_rwfn import Orbital, nodes
from native_fixture import write_radial_stream
from relatom_config import config, diagnostic, report_values, write_config


def radial_overlap(left: Orbital, right: Orbital, rnt: float, step: float) -> float:
    # Simpson integration in x = log(1 + r/RNT), with dr/dx = r + RNT.
    y = [
        (p1 * p2 + q1 * q2) * (r + rnt)
        for r, p1, p2, q1, q2 in zip(left.r, left.p, right.p, left.q, right.q)
    ]
    y.extend([0.0] * (2 if len(y) % 2 else 3))
    return step / 3 * (y[0] + 4 * math.fsum(y[1:-1:2]) + 2 * math.fsum(y[2:-1:2]))


def verify_orbitals(path: Path, rnt: float, step: float, grid_points: int) -> dict[tuple[int, int], Orbital]:
    orbitals = read_radial_stream(path)
    assert list(orbitals) == [(1, -1), (2, -1), (2, 1), (2, -2)]
    # Use the same quadrature allowance as the existing Ni/Zn high-l regression.
    tolerance = 100 * step**6
    for orbital in orbitals.values():
        assert 1 < len(orbital.r) <= grid_points
        assert all(
            math.isclose(r, rnt * math.expm1(step * i), rel_tol=1e-12)
            for i, r in enumerate(orbital.r)
        ), (path, orbital.n, orbital.kappa)
        assert orbital.energy > 0 and all(math.isfinite(value) for value in (
            orbital.energy, orbital.origin, *orbital.p, *orbital.q
        ))
        angular_l = orbital.kappa if orbital.kappa > 0 else -orbital.kappa - 1
        assert nodes(orbital) == orbital.n - angular_l - 1
        assert abs(radial_overlap(orbital, orbital, rnt, step) - 1.0) < tolerance
    for left, right in combinations(orbitals.values(), 2):
        if left.kappa == right.kappa:
            assert abs(radial_overlap(left, right, rnt, step)) < tolerance
    return orbitals


def write_inputs(directory: Path, point_nucleus: bool) -> None:
    directory.mkdir()
    isodata = (Path(__file__).parent / "fixtures/Ni.nucleus.nml").read_text().splitlines()
    if point_nucleus:
        isodata[2] = "    nuclear_mass_number = 0"
    (directory / "nucleus.nml").write_text("\n".join(isodata) + "\n")
    (directory / "case_header.toml").write_text(encode_header([], ["1s", "2s", "2p-", "2p"], 2))


def read_orbital_table(log: str) -> dict[str, list[str]]:
    lines = log.splitlines()
    table_start = lines.index("Initial orbitals after orthogonalization") + 1
    header = lines[table_start]
    assert header.split() == ["Orb.", "Binding_(Eh)", "Origin_par.", "Origin_exp.", "<r>_(a0)", "Last", "Source"]
    numeric_edges = [header.index(label) + len(label) for label in header.split()[1:-1]]
    source_start = header.index("Source")
    assert max(map(len, lines)) <= 80, log
    rows = {}
    current = table_start + 1
    while lines[current].strip():
        line = lines[current]
        current += 1
        cells = list(re.finditer(r"\S+", line[:source_start]))
        assert len(cells) == 6 and cells[0].start() == 0
        assert [cell.end() for cell in cells[1:]] == numeric_edges, (header, line)
        source = line[source_start:].rstrip()
        if not source:
            source = lines[current].strip()
            current += 1
        assert source and not source[0].isspace(), line
        rows[cells[0].group()] = [cell.group() for cell in cells[1:]] + [source]
    assert list(rows) == ["1s", "2s", "2p-", "2p"]
    return rows


def check_default_grid(binary: Path, root: Path, point_nucleus: bool) -> None:
    rnt = (math.exp(-65 / 16) if point_nucleus else 2e-6) / 28
    step = 0.0625 if point_nucleus else 0.05
    grid_points = 220 if point_nucleus else 590
    for name, option in (("tf", 2), ("hydrogenic", 3), ("custom", 4)):
        generated = root / name
        write_inputs(generated, point_nucleus)
        method = {2: "thomas-fermi", 3: "hydrogenic", 4: "shifted-hydrogenic"}[option]
        log = run(binary, generated, new_add_method=method, **({"z_shift": 0.5} if option == 4 else {}))
        assert "grid" not in report_values(log)
        reference = verify_orbitals(generated / "case.initial.wfn", rnt, step, grid_points)
        rows = read_orbital_table(log)
        assert "source_wfn" not in log
        # Read back the grid from all radial arrays even when the default
        # grid parameters are intentionally omitted from the terminal.
        assert max(len(o.r) for o in reference.values()) <= grid_points
        for subshell, kappa in (("1s", -1), ("2s", -1), ("2p-", 1), ("2p", -2)):
            exponent = math.sqrt(kappa**2 - (28 / 137.035999139)**2)
            assert rows[subshell][2] == (f"{exponent:.6f}" if point_nucleus else str(abs(kappa)))
        # Compare the reported P0 and grid extent with the written, orthogonalized 2s orbital.
        assert math.isclose(float(rows["2s"][1]), reference[2, -1].origin, rel_tol=0, abs_tol=0.5e-6)
        assert int(rows["2s"][4]) == len(reference[2, -1].r)
        for row in rows.values():
            source = row[5]
            if option == 2:
                assert source == "Thomas-Fermi"
            else:
                charge = r"-?\d\.\d{7}E[+-]\d{3}"
                match = re.fullmatch(
                    rf"Screened hydrogenic \(Z_eff = ({charge})(?:, custom Z shift = ({charge}))?\)", source,
                )
                assert match, source
                assert float(match[1]) == (28.5 if option == 4 else 28.0)
                if option == 4:
                    assert float(match[2]) == 0.5
                else:
                    assert match[2] is None

        imported = root / f"{name}-import"
        write_inputs(imported, point_nucleus)
        grid = max((orbital.r for orbital in reference.values()), key=len)
        # Reverse the record order and flip orbital phase in the saved input.
        seed = [
            (orbital.n, orbital.kappa, orbital.energy, -orbital.origin,
             [-p for p in orbital.p], [-q for q in orbital.q])
            for orbital in reversed(list(reference.values()))
        ]
        write_radial_stream(imported / "saved seed.wfn", grid, seed)
        log = run(binary, imported, previous_wfn="./saved seed.wfn")
        assert "source_wfn = saved seed.wfn\nInitial orbitals" in log
        initial, files = log.split("[Output]")
        assert initial.index("[configurations]") < initial.index("[Initial orbitals]") < initial.index("source_wfn = saved seed.wfn")
        assert "saved seed.wfn" not in files and "case.initial.wfn" in files
        assert "Summary" not in files and "Debug" not in files
        assert all(row[5] == "source_wfn" for row in read_orbital_table(log).values())
        restored = verify_orbitals(imported / "case.initial.wfn", rnt, step, grid_points)
        for key, old in reference.items():
            new = restored[key]
            assert new.energy == old.energy
            phase = math.copysign(1.0, radial_overlap(old, new, rnt, step))
            for before, after in ((old.p, new.p), (old.q, new.q)):
                before_padded = before + (0.0,) * (len(grid) - len(before))
                after_padded = after + (0.0,) * (len(grid) - len(after))
                assert max(abs(a - phase * b) for a, b in zip(before_padded, after_padded, strict=True)) < (
                    100 * step**6 * max(abs(value) for value in old.p)
                ), (name, key)


def check_bad_inputs(binary: Path, root: Path) -> None:
    # Use the finite-nucleus default grid and a stream written by rwfnestimate.
    source = (root / "tf/case.initial.wfn").read_bytes()
    _, count, points = struct.unpack_from("<8sii", source)
    short_orbital = bytearray(source)
    invalid_n = bytearray(source)
    too_many_points = bytearray(source)
    duplicate_radius = bytearray(source)
    insufficient_extent = bytearray(source)
    excessive_extent = bytearray(source)
    struct.pack_into("<i", invalid_n, 16, 0)
    struct.pack_into("<i", too_many_points, 24, points + 1)
    struct.pack_into("<i", short_orbital, 24, 1)
    grid_offset = 16 + 32 * count
    struct.pack_into("<d", duplicate_radius, grid_offset + 8, 0.0)
    struct.pack_into("<i", insufficient_extent, 24, 2)
    struct.pack_into("<d", excessive_extent, grid_offset + 8 * (points - 1), 1e7)
    for label, payload, diagnostic in (
        ("invalid-n", invalid_n, "Invalid orbital metadata"),
        ("out-of-range-points", too_many_points, "Invalid orbital metadata"),
        ("truncated", source[:-1], "Invalid radial wavefunction header"),
        ("one-point", short_orbital, "Too few radial points"),
        ("duplicate-radius", duplicate_radius, "strictly increasing"),
        ("insufficient-extent", insufficient_extent, "covers too few active grid points"),
        ("excessive-extent", excessive_extent, "extends beyond the active grid"),
    ):
        directory = root / label
        write_inputs(directory, point_nucleus=False)
        (directory / "seed.wfn").write_bytes(payload)
        write_config(directory, config("case", "wfn-estimator", previous_wfn="seed.wfn"))
        result = subprocess.run(
            [str(binary)], cwd=directory, stdin=subprocess.DEVNULL,
            text=True, capture_output=True, timeout=30, check=False,
        )
        log = result.stdout + result.stderr
        (directory / f"{binary.name}.log").write_text(log)
        assert result.returncode > 0 and diagnostic in log, log
        # INQUIRE(NAME=) can report either the supplied name or its absolute path.
        reported = re.search(r"^Input file: (.+)$", log, re.MULTILINE)
        assert reported and (directory / reported[1]).samefile(directory / "seed.wfn"), log
        assert not (directory / "case.initial.wfn").exists()


def check_coarse_input(binary: Path, root: Path) -> None:
    write_inputs(root, point_nucleus=False)
    # Two distinct source radii span many target points on the default grid.
    write_radial_stream(root / "seed.wfn", [0.0, 0.05], [(1, -1, 1.0, 20.0, [0.0, 1.0], [0.0, 0.01])])
    log = run(binary, root, previous_wfn="seed.wfn", new_add_method="hydrogenic")
    rows = read_orbital_table(log)
    assert "source_wfn = seed.wfn\nInitial orbitals" in log
    assert rows["1s"][5] == "source_wfn"
    assert all(rows[subshell][5].startswith("Screened hydrogenic (Z_eff = ") for subshell in ("2s", "2p-", "2p"))
    imported = read_radial_stream(root / "case.initial.wfn")[(1, -1)]
    assert imported.energy == 1.0 and len(imported.p) > 2
    assert all(math.isclose(q, 0.01 * p, rel_tol=1e-12) for p, q in zip(imported.p, imported.q, strict=True))


def exercise(binary: Path, root: Path) -> None:
    for name, point_nucleus in (("point", True), ("finite", False)):
        directory = root / name
        directory.mkdir()
        check_default_grid(binary, directory, point_nucleus)
        print(f"{name}: verified Thomas–Fermi and hydrogenic orbitals and saved-orbital import")
    check_coarse_input(binary, root / "coarse")
    mixed = root / "mixed"
    write_inputs(mixed, point_nucleus=False)
    for name in ("first", "second"):
        (mixed / name).mkdir()
        (mixed / name / "seed.wfn").write_bytes((root / "finite/tf/case.initial.wfn").read_bytes())
    log = run(binary, mixed, previous_wfn="first/seed.wfn", previous_orb="1s", new_add_method="file", new_add_wfn="second/seed.wfn")
    assert "source_wfn_1 = first/seed.wfn\nsource_wfn_2 = second/seed.wfn\n" in log
    assert [row[5] for row in read_orbital_table(log).values()] == ["source_wfn_1"] + ["source_wfn_2"] * 3
    deep = Path(*(["同名 long prefix"] * 18))
    sources = [deep / folder / "seed.wfn" for folder in ("first", "second")]
    for source in sources:
        (mixed / source).parent.mkdir(parents=True)
        (mixed / source).write_bytes((mixed / "first/seed.wfn").read_bytes())
    log = run(binary, mixed, previous_wfn=sources[0], previous_orb="1s", new_add_method="file", new_add_wfn=sources[1])
    for index, source in enumerate(sources, 1):
        assert f"source_wfn_{index} = {source}" in log.replace("\n", ""), log
    assert [row[5] for row in read_orbital_table(log).values()] == ["source_wfn_1"] + ["source_wfn_2"] * 3

    # The truncated prefix at the former 256-byte limit points at an existing file.
    prefix = "/".join(["d" * 62] * 4 + ["keep"])
    sentinel = mixed / prefix
    sentinel.parent.mkdir(parents=True)
    sentinel.write_bytes(b"unchanged")
    oversized = prefix + "长" * 256 + "z"
    assert len(oversized.encode()) == 1025
    # A nonexistent 1024-byte input reaches the file lookup intact, even on
    # filesystems where an actual open of that length is unsupported.
    boundary = "/".join(["x" * 63] * 15 + ["尾" + "y" * 61])
    assert len(boundary.encode()) == 1024
    for program, options, failure in (
        (binary, {"previous_wfn": boundary}, "file not found: " + boundary),
        (binary, {"previous_wfn": oversized}, "previous_wfn: path too long"),
        (binary, {"new_add_method": "file", "new_add_wfn": oversized}, "new_add_wfn"),
        (diagnostic(binary), {"new_add_method": "thomas-fermi", "debug_file": oversized}, "debug_file: unknown or incompatible key"),
    ):
        write_config(mixed, config("case", "wfn-estimator", **options))
        result = subprocess.run([program], cwd=mixed, stdin=subprocess.DEVNULL, text=True,
                                capture_output=True, timeout=10, check=False)
        assert result.returncode != 0 and failure in result.stderr, result
        assert sentinel.read_bytes() == b"unchanged"
    check_bad_inputs(binary, root / "finite")
    print("Rejected malformed saved-orbital streams before publishing initial orbitals")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--workdir", type=Path)
    args = parser.parse_args()
    binary = args.binary.resolve()
    if args.workdir:
        args.workdir.mkdir()
        exercise(binary, args.workdir)
    else:
        with TemporaryDirectory(prefix="rwfn-default-") as directory:
            exercise(binary, Path(directory))


if __name__ == "__main__":
    main()

"""Check wavefunction-quality inspect on analytic, corrupted and read-only fixtures.

Plan 0019 P1. Positive fixtures hold hydrogenic orbitals on a replica of the production
default grid, so the rebuilt-grid check and the production quadrature are exercised against
analytic norms, overlaps and radial moments. Negative fixtures corrupt one field at a time.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import os
import stat
import struct
import subprocess
import sys
import tempfile
from dataclasses import dataclass
from decimal import Decimal, localcontext
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from relatom_config import config as inspection_config, report_values, write_config
from mixing_stream import Block, write_stream
from native_fixture import write_radial_stream

TABLES = ("orbitals.csv", "overlaps.csv", "blocks.csv", "roots.csv")
HEADERS = {
    "orbitals.csv": "orbital_index,n,kappa,label,status,reason,point_count,last_radius_bohr,energy_parameter_hartree,"
    "origin_parameter,integration_method,norm_minus_one,mean_radius_bohr,mean_square_radius_bohr2,node_count,"
    "hydrogenic_node_count,first_extremum_sign",
    "overlaps.csv": "first_index,first_label,second_index,second_label,kappa,common_last_index,integration_method,"
    "overlap,orthogonality_error",
    "blocks.csv": "block_index,two_j,parity,csf_count,level_count,first_level,coefficient_offset_bytes,status,reason,"
    "gram_max_error,gram_row_level,gram_column_level,energies_nondecreasing",
    "roots.csv": "global_level,block_index,level_in_block,two_j,parity,root,status,reason,energy_hartree,"
    "coefficient_norm,norm_minus_one,dominant_csf,dominant_coefficient",
}
WFN_HEADER = 16
WFN_ORBITAL = 32
MIX_HEADER = 112
MIX_BLOCK = 48
MIX_LEVEL = 16


def default_grid(charge: float, rows: int, point_nucleus: bool = False) -> list[float]:
    """Replicate initialize_radial_grid for a default exponential grid.

    gfortran folds exp(-65/16) with MPFR, so the point-nucleus scale is rounded correctly here.
    The grid step itself goes through the same libm exp as the Fortran program.
    """
    if point_nucleus:
        with localcontext() as context:
            context.prec = 60
            scale = float((Decimal(-65) / Decimal(16)).exp()) / charge
        step = 0.5**4
    else:
        scale = 2.0e-6 / charge
        step = 5.0e-2
    growth = math.exp(step)
    grid = [0.0]
    coordinate = 1.0
    for _ in range(1, rows):
        coordinate = growth * coordinate
        grid.append(scale * (coordinate - 1.0))
    return grid


def hydrogen_orbitals(grid: list[float]) -> list[tuple[int, int, float, float, list[float], list[float]]]:
    """Nonrelativistic hydrogen 1s, 2s and 2p radial functions with Q = 0."""

    def end(radius: float) -> int:
        return next(index for index, value in enumerate(grid) if value > radius)

    def p1s(r: float) -> float:
        return 2.0 * r * math.exp(-r)

    def p2s(r: float) -> float:
        return r * (1.0 - 0.5 * r) * math.exp(-0.5 * r) / math.sqrt(2.0)

    def p2p(r: float) -> float:
        return r * r * math.exp(-0.5 * r) / (2.0 * math.sqrt(6.0))

    inner, outer = end(40.0), end(80.0)
    return [
        (1, -1, 0.5, 2.0, [p1s(r) for r in grid[:inner]], [0.0] * inner),
        (2, -1, 0.125, 0.7, [p2s(r) for r in grid[:outer]], [0.0] * outer),
        (2, 1, 0.125, 0.05, [p2p(r) for r in grid[:outer]], [0.0] * outer),
        (2, -2, 0.125, 0.04, [p2p(r) for r in grid[:outer]], [0.0] * outer),
    ]


def mixing_blocks(second_vector: tuple[float, float, float] = (-0.8, 0.6, 0.0)) -> list[Block]:
    first = struct.pack("<3d", 0.6, 0.8, 0.0) + struct.pack("<3d", *second_vector)
    return [
        Block(two_j=1, parity=1, csf_count=3, roots=[1, 2], energies=[-0.5, -0.125], coefficients=first),
        Block(two_j=3, parity=-1, csf_count=2, roots=[1], energies=[-0.125], coefficients=struct.pack("<2d", 0.28, 0.96)),
    ]


@dataclass
class Result:
    exit_code: int
    stdout: str
    stderr: str
    summary: dict | None
    tables: dict[str, list[dict[str, str]]]


class Harness:
    def __init__(self, binary: Path, root: Path) -> None:
        self.binary = binary
        self.root = root
        self.runs = 0

    def case(self, name: str) -> Path:
        directory = self.root / "cases" / name
        directory.mkdir(parents=True)
        return directory

    def standard_inputs(self, name: str, state: str = "case", wfn: bool = True, mix: bool = True,
                        orbitals: int = 4) -> Path:
        directory = self.case(name)
        grid = default_grid(1.0, 360)
        if wfn:
            write_radial_stream(directory / f"{state}.wfn", grid, hydrogen_orbitals(grid))
        if mix:
            write_stream(directory / f"{state}.mix", 1, orbitals, mixing_blocks())
        return directory

    def run(self, arguments: list[str], env: dict[str, str] | None = None, *, settings: str | None = None) -> Result:
        """The process must leave its working directory and input files unchanged."""
        self.runs += 1
        work = self.root / "work" / str(self.runs)
        work.mkdir(parents=True)
        if settings is not None:
            write_config(work, settings)
        before = digests(work)
        completed = subprocess.run([str(self.binary), *arguments], cwd=work, env=env,
                                   stdin=subprocess.DEVNULL, capture_output=True, text=True,
                                   timeout=120, check=False)
        assert digests(work) == before, f"working directory changed: {sorted(p.name for p in work.iterdir())}"
        return Result(completed.returncode, completed.stdout, completed.stderr, None, {})

    def inspect(self, input_dir: Path, state: str = "case", env: dict[str, str] | None = None) -> Result:
        before = digests(input_dir)
        output = self.root / "reports" / f"{input_dir.name}-{self.runs + 1}"
        result = self.run([], env, settings=inspection_config(state, "wavefunction-quality", input_dir=input_dir, output_dir=output))
        assert digests(input_dir) == before, "inspect changed an input file"
        assert sorted(path.name for path in output.iterdir()) == sorted((*TABLES, "summary.json")), \
            sorted(path.name for path in output.iterdir())
        assert result.stdout.startswith("wavefunction-quality\n\n    RelAtom ")
        assert result.stdout.splitlines()[3] == "    Inspect saved radial orbitals and mixing coefficients."
        assert "Wall time:" not in result.stdout and "Calculation Completed" not in result.stdout
        assert [line for line in result.stdout.splitlines() if line.startswith("[")] == [
            "[configurations]", "[Checks]", "[Results]", "[Output]",
        ]
        logical = result.stdout.replace("\n" + " " * 20, "")
        assert report_values(result.stdout) == {
            "conf": state, "toml_file": "relatom.toml", "input_dir": str(input_dir), "output_dir": str(output)
        }
        assert "wavefunction-quality inspect:" in logical and f"(exit {result.exit_code})" in logical
        outputs = logical.split("[Output]\n")[1].splitlines()
        assert [line[20:] for line in outputs] == [str(output), str(output / "summary.json"),
                                                   *(str(output / table) for table in TABLES)], outputs
        result.summary = json.loads((output / "summary.json").read_text())
        for table in TABLES:
            text = (output / table).read_text()
            assert text.splitlines()[0] == HEADERS[table], (table, text.splitlines()[0])
            result.tables[table] = list(csv.DictReader(text.splitlines()))
        assert result.summary["exit_code"] == result.exit_code, (result.summary["exit_code"], result.exit_code)
        for record in result.summary["inputs"]:
            if record["present"]:
                assert record["unchanged"] and record["sha256_before"] == before[record["file"]], record
        return result


def digests(directory: Path) -> dict[str, str]:
    return {path.name: hashlib.sha256(path.read_bytes()).hexdigest() for path in sorted(directory.iterdir())}


def patch(path: Path, offset: int, data: bytes) -> None:
    raw = bytearray(path.read_bytes())
    raw[offset:offset + len(data)] = data
    path.write_bytes(bytes(raw))


def wfn_value_offset(orbital_count: int, rows: int, column: int, row: int) -> int:
    """Column 0 holds the radii, columns 2k-1 and 2k hold P and Q of orbital k. Rows start at 1."""
    return WFN_HEADER + WFN_ORBITAL * orbital_count + 8 * (rows * column + row - 1)


def near(value: str, expected: float, tolerance: float) -> bool:
    return abs(float(value) - expected) <= tolerance


def check_analytic(harness: Harness) -> None:
    directory = harness.standard_inputs("analytic")
    # Node tracing writes a fixed log in the solver's directory. The evaluator must not.
    result = harness.inspect(directory, env={**os.environ, "GRASP_TRACE_COUNT": "1"})
    assert result.exit_code == 0, result
    summary = result.summary
    assert summary["status"] == "ok" and summary["evaluation_complete"], summary
    grid = summary["wavefunction"]["grid"]
    assert grid["status"] == "verified" and grid["family"] == "default_finite_nucleus", grid
    assert grid["nuclear_charge"] == 1.0 and grid["radial_grid_scale_bohr"] == 2.0e-6, grid
    assert summary["wavefunction"]["integration_method"] == "production_quadrature"
    assert summary["pairing"]["status"] == "unverified_pair", summary["pairing"]
    assert summary["mixing"]["block_shift"]["status"] == "unavailable"
    orbitals = result.tables["orbitals.csv"]
    assert [row["label"] for row in orbitals] == ["1s", "2s", "2p-", "2p"], orbitals
    moments = {"1s": (1.5, 3.0), "2s": (6.0, 42.0), "2p-": (5.0, 30.0), "2p": (5.0, 30.0)}
    nodes = {"1s": "0", "2s": "1", "2p-": "0", "2p": "0"}
    for row in orbitals:
        mean, square = moments[row["label"]]
        assert row["status"] == "ok" and row["integration_method"] == "production_quadrature", row
        assert near(row["norm_minus_one"], 0.0, 1e-13), row
        assert near(row["mean_radius_bohr"], mean, 1e-13 * mean), row
        assert near(row["mean_square_radius_bohr2"], square, 1e-13 * square), row
        assert row["node_count"] == nodes[row["label"]] == row["hydrogenic_node_count"], row
        assert float(row["first_extremum_sign"]) == 1.0, row
    overlaps = result.tables["overlaps.csv"]
    assert [(row["first_label"], row["second_label"]) for row in overlaps] == [("1s", "2s")], overlaps
    assert near(overlaps[0]["overlap"], 0.0, 1e-13), overlaps
    blocks = result.tables["blocks.csv"]
    assert [(row["two_j"], row["parity"], row["status"]) for row in blocks] == [("1", "+", "ok"), ("3", "-", "ok")]
    assert all(near(row["gram_max_error"], 0.0, 1e-15) for row in blocks), blocks
    roots = result.tables["roots.csv"]
    assert [(row["global_level"], row["root"], row["dominant_csf"]) for row in roots] == \
        [("1", "1", "2"), ("2", "2", "1"), ("3", "1", "2")], roots
    assert float(roots[1]["dominant_coefficient"]) == -0.8 and float(roots[0]["energy_hartree"]) == -0.5, roots
    print("analytic fixture: production quadrature, moments, nodes and Gram checks passed")


def check_screening_grid(harness: Harness) -> None:
    """A one-ulp change keeps the grid valid but rules out the production quadrature."""
    directory = harness.standard_inputs("perturbed_grid", mix=False)
    path = directory / "case.wfn"
    offset = wfn_value_offset(4, 360, 0, 101)
    radius = struct.unpack_from("<d", path.read_bytes(), offset)[0]
    patch(path, offset, struct.pack("<d", math.nextafter(radius, math.inf)))
    result = harness.inspect(directory)
    assert result.exit_code == 0, result
    wavefunction = result.summary["wavefunction"]
    assert wavefunction["grid"]["status"] == "unverified", wavefunction["grid"]
    assert wavefunction["integration_method"] == "trapezoid_file_radii"
    assert result.summary["mixing"]["status"] == "unavailable" and result.tables["roots.csv"] == []
    for row in result.tables["orbitals.csv"]:
        assert row["integration_method"] == "trapezoid_file_radii" and near(row["norm_minus_one"], 0.0, 1e-3), row
    print("perturbed grid: trapezoid screen reported with its own label")


def check_point_grid(harness: Harness) -> None:
    directory = harness.case("point_grid")
    grid = default_grid(2.0, 200, point_nucleus=True)
    write_radial_stream(directory / "case.wfn", grid, [(1, -1, 2.0, 4.0, [2.0 * r * math.exp(-r) for r in grid],
                                                         [0.0] * len(grid))])
    result = harness.inspect(directory)
    assert result.exit_code == 0, result
    grid_summary = result.summary["wavefunction"]["grid"]
    assert grid_summary["family"] == "default_point_nucleus" and grid_summary["nuclear_charge"] == 2.0, grid_summary
    assert grid_summary["radial_point_count"] == 220, grid_summary
    print("point-nucleus default grid identified")


def expect_wavefunction_rejection(harness: Harness, name: str, mutate, reason: str,
                                  orbital_reasons: dict[int, str] | None = None) -> Result:
    directory = harness.standard_inputs(name)
    mutate(directory / "case.wfn")
    result = harness.inspect(directory)
    assert result.exit_code == 2, (name, result.exit_code, result.stderr)
    assert result.summary["status"] == "invalid_input", result.summary
    wavefunction = result.summary["wavefunction"]
    assert wavefunction["status"] == "invalid_input", wavefunction
    assert reason in json.dumps(wavefunction), (reason, wavefunction)
    for index, text in (orbital_reasons or {}).items():
        row = result.tables["orbitals.csv"][index - 1]
        assert row["status"] == "invalid_input" and text in row["reason"], row
    # The companion mixing file is still checked.
    assert result.summary["mixing"]["status"] == "ok", result.summary["mixing"]
    return result


def check_wavefunction_rejections(harness: Harness) -> None:
    rows = 360

    def truncate(path: Path) -> None:
        path.write_bytes(path.read_bytes()[:-8])

    def signature(path: Path) -> None:
        patch(path, 0, b"RAD--XXX")

    def nonfinite(path: Path) -> None:
        patch(path, wfn_value_offset(4, rows, 3, 10), struct.pack("<d", math.nan))

    def duplicate(path: Path) -> None:
        patch(path, WFN_HEADER + 3 * WFN_ORBITAL + 4, struct.pack("<i", 1))

    def padding(path: Path) -> None:
        points = struct.unpack_from("<i", path.read_bytes(), WFN_HEADER + 8)[0]
        patch(path, wfn_value_offset(4, rows, 1, points + 5), struct.pack("<d", 1.0e-300))

    def nonmonotonic(path: Path) -> None:
        raw = path.read_bytes()
        first, second = wfn_value_offset(4, rows, 0, 50), wfn_value_offset(4, rows, 0, 51)
        patch(path, first, raw[second:second + 8] + raw[first:first + 8])

    def origin(path: Path) -> None:
        patch(path, wfn_value_offset(4, rows, 0, 1), struct.pack("<d", 1.0e-12))

    def long_orbital(path: Path) -> None:
        patch(path, WFN_HEADER + WFN_ORBITAL + 8, struct.pack("<i", rows + 1))

    def reserved(path: Path) -> None:
        patch(path, WFN_HEADER + 12, struct.pack("<i", 7))

    def oversized_amplitude(path: Path) -> None:
        patch(path, wfn_value_offset(4, rows, 1, 20), struct.pack("<d", 1.0e60))

    def oversized_radius(path: Path) -> None:
        patch(path, wfn_value_offset(4, rows, 0, rows), struct.pack("<d", 1.0e60))

    expect_wavefunction_rejection(harness, "wfn_truncated", truncate, "RAD--WFN stream length disagrees with its header")
    expect_wavefunction_rejection(harness, "wfn_signature", signature, "Expected RAD--WFN signature")
    result = expect_wavefunction_rejection(harness, "wfn_nan", nonfinite, "orbitals failed file checks",
                                           {2: "nonfinite P or Q at row 10"})
    other = result.tables["orbitals.csv"][0]
    assert other["status"] == "ok" and near(other["norm_minus_one"], 0.0, 1e-13), other
    assert result.tables["overlaps.csv"] == [], result.tables["overlaps.csv"]
    expect_wavefunction_rejection(harness, "wfn_duplicate", duplicate, "orbitals failed file checks",
                                  {3: "duplicate orbital key", 4: "duplicate orbital key"})
    expect_wavefunction_rejection(harness, "wfn_padding", padding, "orbitals failed file checks",
                                  {1: "nonzero padding at row"})
    expect_wavefunction_rejection(harness, "wfn_nonmonotonic", nonmonotonic, "stored radii are not strictly increasing")
    expect_wavefunction_rejection(harness, "wfn_origin", origin, "first stored radius is not zero")
    expect_wavefunction_rejection(harness, "wfn_effective_end", long_orbital, "orbitals failed file checks",
                                  {2: "effective end outside the stored grid"})
    expect_wavefunction_rejection(harness, "wfn_reserved", reserved, "orbitals failed file checks",
                                  {1: "nonzero reserved metadata field"})
    # Finite but absurd values would overflow r^2 P^2 and must not pass as missing metrics.
    expect_wavefunction_rejection(harness, "wfn_oversized_amplitude", oversized_amplitude, "orbitals failed file checks",
                                  {1: "P or Q beyond 1e50 at row 20"})
    expect_wavefunction_rejection(harness, "wfn_oversized_radius", oversized_radius, "stored radius beyond 1e50 bohr")
    print("wavefunction rejections: truncation, signature, NaN, duplicate, padding, grid, metadata and magnitude")


def expect_mixing_rejection(harness: Harness, name: str, mutate, reason: str) -> Result:
    directory = harness.standard_inputs(name)
    mutate(directory / "case.mix")
    result = harness.inspect(directory)
    assert result.exit_code == 2, (name, result.exit_code, result.stderr)
    assert result.summary["status"] == "invalid_input", result.summary
    assert result.summary["mixing"]["status"] == "invalid_input", result.summary["mixing"]
    assert reason in json.dumps(result.summary["mixing"]) + json.dumps(result.tables), (reason, result.summary["mixing"])
    assert result.summary["wavefunction"]["status"] == "ok"
    return result


def check_mixing_rejections(harness: Harness) -> None:
    level_table = MIX_HEADER + 2 * MIX_BLOCK
    coefficients = level_table + 3 * MIX_LEVEL

    def incomplete(path: Path) -> None:
        patch(path, 0, b"GRMIXTMP")

    def truncate(path: Path) -> None:
        path.write_bytes(path.read_bytes()[:-8])

    def energy(path: Path) -> None:
        patch(path, level_table + MIX_LEVEL + 8, struct.pack("<d", math.inf))

    def root_range(path: Path) -> None:
        patch(path, level_table, struct.pack("<q", 4))

    def duplicate_root(path: Path) -> None:
        patch(path, level_table + MIX_LEVEL, struct.pack("<q", 1))

    def coefficient(path: Path) -> None:
        patch(path, coefficients + 8 * 4, struct.pack("<d", math.nan))

    def oversized(path: Path) -> None:
        patch(path, coefficients + 8 * 6, struct.pack("<d", 1.0e60))

    expect_mixing_rejection(harness, "mix_incomplete", incomplete, "Incomplete mixing stream")
    expect_mixing_rejection(harness, "mix_truncated", truncate, "Truncated mixing coefficient matrix")
    expect_mixing_rejection(harness, "mix_energy", energy, "Nonfinite ASF energy")
    expect_mixing_rejection(harness, "mix_root_range", root_range, "Invalid ASF root index")
    expect_mixing_rejection(harness, "mix_duplicate_root", duplicate_root, "duplicate ASF root index")
    result = expect_mixing_rejection(harness, "mix_nan", coefficient, "nonfinite coefficient at CSF 2")
    first, second, third = result.tables["roots.csv"]
    assert first["status"] == "ok" and second["status"] == "invalid_input" and third["status"] == "ok", \
        result.tables["roots.csv"]
    block = result.tables["blocks.csv"][0]
    assert block["status"] == "invalid_input" and block["gram_max_error"] == "", block
    assert result.tables["blocks.csv"][1]["status"] == "ok"
    result = expect_mixing_rejection(harness, "mix_oversized", oversized, "coefficient beyond 1e50 at CSF 1")
    assert [row["status"] for row in result.tables["blocks.csv"]] == ["ok", "invalid_input"], result.tables
    print("mixing rejections: incomplete, truncated, energy, root index, duplicate root, NaN and magnitude")


def check_identity_and_metrics(harness: Harness) -> None:
    directory = harness.standard_inputs("orbital_mismatch", orbitals=5)
    result = harness.inspect(directory)
    assert result.exit_code == 2 and result.summary["pairing"]["status"] == "invalid_input", result.summary
    # A file can be well formed but carry non-orthonormal vectors. Inspect reports, it does not judge.
    directory = harness.case("nonorthogonal")
    grid = default_grid(1.0, 360)
    write_radial_stream(directory / "case.wfn", grid, hydrogen_orbitals(grid))
    write_stream(directory / "case.mix", 1, 4, mixing_blocks((0.6, 0.8, 0.0)))
    result = harness.inspect(directory)
    assert result.exit_code == 0, result
    block = result.tables["blocks.csv"][0]
    assert near(block["gram_max_error"], 1.0, 1e-15) and (block["gram_row_level"], block["gram_column_level"]) == \
        ("1", "2"), block
    assert result.summary["mixing"]["max_gram_error"]["block_index"] == 1
    directory = harness.standard_inputs("mixing_only", wfn=False)
    result = harness.inspect(directory)
    assert result.exit_code == 0 and result.summary["wavefunction"]["status"] == "unavailable", result.summary
    assert result.tables["orbitals.csv"] == [] and result.summary["pairing"]["status"] == "not_applicable"
    print("identity and metrics: orbital-count mismatch, Gram error location and single-file input")


def check_read_only_inputs(harness: Harness) -> None:
    directory = harness.standard_inputs("read_only")
    for path in directory.iterdir():
        path.chmod(stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
    directory.chmod(stat.S_IRUSR | stat.S_IXUSR | stat.S_IRGRP | stat.S_IXGRP | stat.S_IROTH | stat.S_IXOTH)
    try:
        result = harness.inspect(directory)
    finally:
        directory.chmod(stat.S_IRWXU)
        for path in directory.iterdir():
            path.chmod(stat.S_IRUSR | stat.S_IWUSR)
    assert result.exit_code == 0 and result.summary["status"] == "ok", result
    print("read-only input directory evaluated with unchanged hashes")


def check_command_line(harness: Harness) -> None:
    directory = harness.standard_inputs("command_line")
    output = harness.root / "reports" / "command_line"
    result = harness.run(["--help"])
    assert "[configurations]" not in result.stdout and "[Output]" not in result.stdout
    assert result.exit_code == 0 and "Usage: wavefunction-quality [-c FILE]" in result.stdout, result
    missing = harness.run([])
    assert missing.exit_code == 2 and "Error [config] cannot read relatom.toml" in missing.stderr
    assert "[Output]" not in missing.stdout
    config = harness.root / "inspect.toml"
    config.write_text(
        'conf = "case"\n[wavefunction-quality]\n'
        f'input_dir = {json.dumps(str(directory))}\n'
        f'output_dir = {json.dumps(str(harness.root / "reports" / "from-config"))}\n'
    )
    inspected = harness.run(["-c", str(config)])
    assert inspected.exit_code == 0, inspected
    assert inspected.stdout.count("[configurations]") == 1 and "[Input]" not in inspected.stdout
    assert "mode " not in inspected.stdout.split("[configurations]")[1].split("[Checks]")[0]
    rejected = harness.run(["inspect", "--state", "case", "--input-dir", str(directory), "--output-dir", str(output)])
    assert rejected.exit_code == 2 and "Usage:" in rejected.stderr
    standard = {"input_dir": directory, "output_dir": output}
    for state, options in (
        ("case", standard | {"mode": "assess"}), ("case", {"input_dir": directory}),
        ("case", standard | {"output_dir": ""}), ("case", standard | {"grid": "x"}),
        ("../case", standard), ("case", standard | {"input_dir": directory / "missing"}),
        ("absent", standard),
    ):
        result = harness.run([], settings=inspection_config(state, "wavefunction-quality", **options))
        assert "[Output]" not in result.stdout
        assert result.exit_code == 2 and result.stderr, (options, result)
        assert not output.exists(), options
    existing = harness.root / "reports" / "existing"
    existing.mkdir(parents=True)
    (existing / "summary.json").write_text("{}\n")
    result = harness.run([], settings=inspection_config("case", "wavefunction-quality", input_dir=directory, output_dir=existing))
    assert result.exit_code == 2 and "already exists" in result.stderr, result
    assert [path.name for path in existing.iterdir()] == ["summary.json"]
    assert (existing / "summary.json").read_text() == "{}\n"
    if sys.platform.startswith("linux"):
        # mkdir succeeds, but appending the first CSV name exceeds the kernel's path limit.
        limit = os.pathconf(harness.root, "PC_PATH_MAX")
        parent = harness.root
        while limit - len(os.fsencode(parent)) > 220:
            parent /= "d" * 199
        parent.mkdir(parents=True, exist_ok=True)
        long_dir = parent / ("x" * (limit - len(os.fsencode(parent)) - 9))
        result = harness.run([], settings=inspection_config("case", "wavefunction-quality", input_dir=directory, output_dir=long_dir))
        assert result.exit_code == 1 and result.stderr.startswith("wavefunction-quality: Error [Output]"), result
        assert "[Output]" not in result.stdout and not any(long_dir.iterdir())
    print("command line: usage, unknown mode and option, unsafe state, missing input and existing output rejected")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="wavefunction-quality-", dir=Path.cwd()) as temporary:
        harness = Harness(args.binary.resolve(), Path(temporary))
        check_analytic(harness)
        check_screening_grid(harness)
        check_point_grid(harness)
        check_wavefunction_rejections(harness)
        check_mixing_rejections(harness)
        check_identity_and_metrics(harness)
        check_read_only_inputs(harness)
        check_command_line(harness)


if __name__ == "__main__":
    main()

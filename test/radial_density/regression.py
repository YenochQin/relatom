"""Exercise real GRASP readers/angular algebra with analytic one-electron states.

All generated inputs/outputs live in a disposable directory. The native rCSFs
CLI prepares descriptors offline; legacy CSF text is removed before every run.
MPI mode also checks the repository's multi-level Ni fixture against the serial
executable on the same suite grid.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from mixing_stream import Block, read_stream, write_stream
from native_fixture import descriptors, write_radial_stream
from test_biorthogonal_states import orbital_values

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "rmcdhf"))
from compare_rwfn import read_radial_stream


def records(path: Path) -> list[bytes]:
    data = path.read_bytes()
    result: list[bytes] = []
    offset = 0
    while offset < len(data):
        size = struct.unpack_from("=i", data, offset)[0]
        end = offset + 4 + size
        assert size >= 0 and end + 4 <= len(data), "bad Fortran record"
        assert struct.unpack_from("=i", data, end)[0] == size
        result.append(data[offset + 4 : end])
        offset = end + 4
    return result


def write_records(path: Path, rows: list[bytes]) -> None:
    with path.open("wb") as stream:
        for row in rows:
            marker = struct.pack("=i", len(row))
            stream.write(marker + row + marker)


def doubles(values: list[float]) -> bytes:
    return struct.pack(f"={len(values)}d", *values)


def fixture(folder: Path, gap: bool, multiblock: bool, *, native: bool = True) -> None:
    """s state = .8|1s> + .6|ns>; optional pure p_3/2 state.

    The two J weights are 2 and 4. The expected s block is therefore
    outer([.8,.6],[.8,.6])/3 and the p block has occupation 2/3.
    """
    folder.mkdir()
    ns = 3 if gap else 2
    orbitals = [(1, -1), (ns, -1)] + ([(2, -2)] if multiblock else [])
    text = f"Core subshells:\n\nPeel subshells:\n  1s   {ns}s"
    text += "   2p" if multiblock else ""
    text += f"\nCSF(s):\n  1s ( 1)\n      1/2\n       1/2+\n  {ns}s ( 1)\n      1/2\n       1/2+\n"
    if multiblock:
        text += " *\n  2p ( 1)\n      3/2\n       3/2-\n"
    (folder / "case.c").write_text(text)
    # Use a finite nucleus, exercising the suite's default full radial grid.
    (folder / "nucleus.nml").write_text(
        "&isodata\n    nuclear_charge = 1\n    nuclear_mass_number = 1\n"
        "    fermi_diffuseness_fm = 0.5233875553\n    fermi_half_density_radius_fm = 1\n"
        "    nuclear_mass_u = 1\n    nuclear_spin = 0.5\n"
        "    nuclear_magnetic_dipole_moment = 1\n    nuclear_electric_quadrupole_moment = 0\n/\n"
    )
    count = len(orbitals)
    blocks = [Block(1, 1, 2, [1], [-0.5], doubles([0.8, 0.6]))]
    if multiblock:
        blocks.append(Block(3, -1, 1, [1], [-0.125], doubles([1.0])))
    if native:
        descriptors(folder / "case.c")
        write_stream(folder / "case.mix", 1, count, blocks, folder / "case_desc.parquet")
    else:
        rows = [b"G92MIX", struct.pack("=6i", 1, count, count, len(blocks), count, len(blocks))]
        for index, block in enumerate(blocks, 1):
            rows += [
                struct.pack("=5i", index, block.csf_count, 1, block.two_j + 1, block.parity),
                struct.pack("=i", 1),
                doubles([block.energies[0], 0.0]),
                block.coefficients,
            ]
        write_records(folder / "case.mix", rows)
    shutil.copyfile(folder / "case.mix", folder / "case.cimix")
    grid = [2e-6 * math.expm1(0.05 * i) for i in range(590)]
    radial_orbitals = []
    for n, kappa in orbitals:
        if kappa == -2:
            p = [r * r * math.exp(-r / 2) / math.sqrt(24) for r in grid]
            pz = 1 / math.sqrt(24)
        elif n == 1:
            p = [2 * r * math.exp(-r) for r in grid]
            pz = 2.0
        else:
            p = [r * (2 - r) * math.exp(-r / 2) / math.sqrt(8) for r in grid]
            pz = 1 / math.sqrt(2)
        radial_orbitals.append((n, kappa, 0.5 / n**2, pz, p, [0.0] * len(grid)))
    if native:
        write_radial_stream(folder / "case.wfn", grid, radial_orbitals)
    else:
        rows = [b"G92RWF"]
        for n, kappa, energy, origin, p, q in radial_orbitals:
            rows += [struct.pack("=iidi", n, kappa, energy, len(grid)), doubles([origin] + p + q), doubles(grid)]
        write_records(folder / "case.wfn", rows)


def run(
    command: list[str], folder: Path, stdin: str | None = None, success: bool = True
) -> str:
    env = dict(
        os.environ,
        OMP_NUM_THREADS="1",
        OPENBLAS_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    for text_fixture in folder.glob("*.c"):
        descriptors(text_fixture)
        assert text_fixture.with_name(
            f"{text_fixture.stem}_desc.parquet"
        ).is_file()
        assert text_fixture.with_name(f"{text_fixture.stem}_header.toml").is_file()
        text_fixture.unlink()
    assert not list(folder.glob("*.c")), "radial-density must use descriptor-only CSF inputs"
    result = subprocess.run(
        command,
        check=False,
        cwd=folder,
        input=stdin,
        text=True,
        capture_output=True,
        timeout=90,
        env=env,
    )
    output = result.stdout + result.stderr
    (folder / "run.log").write_text(output)
    if success:
        assert result.returncode == 0 and "Calculation Completed :" in output, output
        if "--help" not in command and any(Path(item).name in {"radial-density", "radial-density_mpi"} for item in command):
            _, confirmed = result.stdout.split("[Input]")
            inputs, stage = confirmed.split("[Radial density]")
            progress, files = stage.split("[Output]")
            assert "Orbital ordering" in inputs and inputs.count("Mixing file blocks") == 1
            assert "How do you want to order" not in confirmed
            assert "Radial density: CSF " in progress and "Radial density complete (" in progress
            assert "  Density " in files and "  Natural orbitals " in files
            assert ".natural-orbitals" in files.replace("\n" + " " * 20, "")
    else:
        assert result.returncode != 0, output
        assert "[Output]" not in result.stdout
    return output


def degenerate_fixture(folder: Path) -> None:
    """Two equally weighted roots span the plane perpendicular to (1, 1, 1)."""
    folder.mkdir()
    csf = folder / "case.c"
    csf.write_text(
        "Core subshells:\n\nPeel subshells:\n  1s   2s   3s\nCSF(s):\n"
        + "".join(f"  {n}s ( 1)\n      1/2\n       1/2+\n" for n in (1, 2, 3))
    )
    descriptors(csf)
    csf.unlink()
    (folder / "nucleus.nml").write_text(
        "&isodata\n    nuclear_charge = 1\n    nuclear_mass_number = 1\n"
        "    fermi_diffuseness_fm = 0.5233875553\n    fermi_half_density_radius_fm = 1\n"
        "    nuclear_mass_u = 1\n    nuclear_spin = 0.5\n"
        "    nuclear_magnetic_dipole_moment = 1\n    nuclear_electric_quadrupole_moment = 0\n/\n"
    )
    u, v = 1 / math.sqrt(2), 1 / math.sqrt(6)
    write_stream(
        folder / "case.mix", 1, 3,
        [Block(1, 1, 3, [1, 2], [-0.5, -0.5], doubles([u, -u, 0.0, v, v, -2*v]))],
        folder / "case_desc.parquet",
    )
    grid = [2e-6 * math.expm1(0.05 * i) for i in range(590)]
    write_radial_stream(folder / "case.wfn", grid, [
        (n, -1, 0.5/n**2, orbital_values(n, False, False, 0.0),
         [r*orbital_values(n, False, False, r) for r in grid], [0.0]*len(grid))
        for n in (1, 2, 3)
    ])


def read_blocks(output: str, title: str) -> dict[int, list[list[float]]]:
    lines = output.splitlines()
    kappa = ndim = 0
    result: dict[int, list[list[float]]] = {}
    for i, line in enumerate(lines):
        if line.split()[:2] == ["kappa", "="]:
            kappa = int(line.split()[-1])
        elif line.startswith("block_orbital_count ="):
            ndim = int(line.split()[-1])
        elif line.strip() == title:
            result[kappa] = []
            columns = 1 if title == "occupations in output orbital order:" else ndim
            records = iter(lines[i + 1:])
            for _ in range(ndim):
                values = next(records).split()[1:]
                while len(values) < columns:
                    continuation = next(records)
                    assert continuation.startswith("     "), continuation
                    values.extend(continuation.split())
                assert len(values) == columns
                result[kappa].append([float(x) for x in values])
    return result


def run_interactive_failure(command: list[str], folder: Path, answers: str) -> str:
    """Give each process a finite stdin without relying on MPI EOF forwarding."""
    input_path = folder / "interactive.inp"
    input_path.write_text(answers)
    launcher = (
        "import os, sys\n"
        "with open(sys.argv[1], 'rb') as stream:\n"
        "    os.dup2(stream.fileno(), 0)\n"
        "os.execv(sys.argv[2], sys.argv[2:])\n"
    )
    # Interactive commands end with the executable and have no application args.
    return run(
        [*command[:-1], sys.executable, "-c", launcher, str(input_path), command[-1]],
        folder,
        success=False,
    )


def close(a: float, b: float, tolerance: float = 2e-10) -> None:
    assert math.isfinite(a) and math.isfinite(b)
    assert abs(a - b) <= tolerance * max(1.0, abs(a), abs(b)), (a, b)


def check_eigensystem(output: str, electron_count: int) -> None:
    matrices = read_blocks(output, "density matrix:")
    occupations = read_blocks(output, "occupations in output orbital order:")
    eigenvectors = read_blocks(output, "eigenvectors in output orbital order (columns printed as rows):")
    assert matrices and matrices.keys() == occupations.keys() == eigenvectors.keys()
    trace = 0.0
    for kappa, matrix in matrices.items():
        values = [row[0] for row in occupations[kappa]]
        vectors = eigenvectors[kappa]
        for i, (row, value, vec) in enumerate(zip(matrix, values, vectors, strict=True)):
            trace += row[i]
            assert -1e-10 <= value <= 2*abs(kappa)+1e-10
            for j, other in enumerate(vectors):
                close(matrix[i][j], matrix[j][i])
                close(math.fsum(a*b for a, b in zip(vec, other, strict=True)), float(i == j))
                close(math.fsum(a*b for a, b in zip(matrix[j], vec, strict=True)), value*vec[j])
    close(trace, electron_count)
    close(math.fsum(row[0] for block in occupations.values() for row in block), electron_count)


def check_degenerate(output: str, folder: Path) -> None:
    check_eigensystem(output, 1)
    matrix = read_blocks(output, "density matrix:")[-1]
    occupations = read_blocks(output, "occupations in output orbital order:")[-1]
    vectors = read_blocks(output, "eigenvectors in output orbital order (columns printed as rows):")[-1]
    for value, expected in zip(sorted(row[0] for row in occupations), (0.0, 0.5, 0.5), strict=True):
        close(value, expected)
    for i, row in enumerate(matrix):
        for j, value in enumerate(row):
            projector = math.fsum(vec[i]*vec[j] for (occ,), vec in zip(occupations, vectors, strict=True) if occ > 0.25)
            expected = float(i == j)-1/3
            close(projector, expected)
            close(value, expected/2)

    source = read_radial_stream(folder / "case.wfn")
    natural = read_radial_stream(folder / "case.mcdhf.natural-orbitals")
    assert source.keys() == natural.keys()
    for orbital, vec in zip(natural.values(), vectors, strict=True):
        for index, (p, q) in enumerate(zip(orbital.p, orbital.q, strict=True)):
            close(p, math.fsum(c*original.p[index] for c, original in zip(vec, source.values(), strict=True)))
            close(q, math.fsum(c*original.q[index] for c, original in zip(vec, source.values(), strict=True)))
        close(orbital.origin, math.fsum(c*original.origin for c, original in zip(vec, source.values(), strict=True)))
    for i, orbital in enumerate(natural.values()):
        for j, other in enumerate(natural.values()):
            overlap = 0.05*math.fsum(
                (radius + 2e-6)*(p*other_p + q*other_q)
                for radius, p, q, other_p, other_q in zip(orbital.r, orbital.p, orbital.q, other.p, other.q, strict=True)
            )
            close(overlap, float(i == j))


def check_analytic(output: str, folder: Path, multiblock: bool, ci: bool = False) -> None:
    matrices = read_blocks(output, "density matrix:")
    occupations = read_blocks(output, "occupations in output orbital order:")
    scale = 1 / 3 if multiblock else 1.0
    for actual, expected in zip(
        [value for row in matrices[-1] for value in row],
        [0.64, 0.48, 0.48, 0.36],
        strict=True,
    ):
        close(actual, scale * expected)
    close(occupations[-1][0][0], scale)
    close(occupations[-1][1][0], 0.0)
    if multiblock:
        close(matrices[-2][0][0], 2 / 3)
    close(sum(row[0] for block in occupations.values() for row in block), 1.0)
    # Check the binary NOs reconstruct the weighted radial density. This also
    # exercises the cross term and the P/Q rotations independently of MPI.
    source = "ci" if ci else "mcdhf"
    orbitals = read_radial_stream(folder / f"case.{source}.natural-orbitals")
    by_kappa: dict[int, int] = {}
    grid = max((orbital.r for orbital in orbitals.values()), key=len)
    reconstructed = [0.0] * len(grid)
    for orbital in orbitals.values():
        slot = by_kappa.get(orbital.kappa, 0)
        occupation = occupations[orbital.kappa][slot][0]
        by_kappa[orbital.kappa] = slot + 1
        for index, (p, q) in enumerate(zip(orbital.p, orbital.q, strict=True)):
            reconstructed[index] += occupation * (p * p + q * q)
    densities: list[dict[float, float]] = []
    for line in (folder / ("case.cidensity" if ci else "case.density")).read_text().splitlines()[2:]:
        parts = line.split()
        if len(parts) == 3 and parts[0].isdigit():
            densities.append({})
        elif len(parts) == 3:
            r, density, _ = map(float, parts)
            densities[-1][r] = density
    assert len(densities) == (2 if multiblock else 1)
    for i, r in enumerate(grid[1:], 1):
        key = float(f"{r:.10E}")
        expected = densities[0].get(key, 0.0)
        if multiblock:
            expected = (expected + 2 * densities[1].get(key, 0.0)) / 3
        close(reconstructed[i], expected, 3e-9)


def compare_outputs(reference: Path, actual: Path, name: str, actual_ci: bool = False) -> None:
    first = read_radial_stream(reference / f"{name}.mcdhf.natural-orbitals")
    source = "ci" if actual_ci else "mcdhf"
    second = read_radial_stream(actual / f"{name}.{source}.natural-orbitals")
    assert list(first) == list(second)
    for key, orbital in first.items():
        other = second[key]
        assert orbital.energy == other.energy and len(orbital.r) == len(other.r)
        close(orbital.origin, other.origin, 2e-8)
        for values, actual_values in ((orbital.p, other.p), (orbital.q, other.q), (orbital.r, other.r)):
            for x, y in zip(values, actual_values, strict=True):
                close(x, y, 2e-8)
    def density_rows(
        path: Path,
    ) -> tuple[list[str], dict[tuple[int, float], tuple[float, float]]]:
        headers: list[str] = []
        rows: dict[tuple[int, float], tuple[float, float]] = {}
        for line in path.read_text().splitlines()[2:]:
            parts = line.split()
            if len(parts) == 3 and parts[0].isdigit():
                headers.append(line)
            elif len(parts) == 3:
                r, density, rho = map(float, parts)
                rows[len(headers), r] = (density, rho)
        return headers, rows

    ah, a = density_rows(reference / (name + ".density"))
    bh, b = density_rows(actual / (name + (".cidensity" if actual_ci else ".density")))
    assert ah == bh
    # Positive-only output can omit a different subnormal tail row after
    # changing summation order. Missing rows represent zero, within tolerance.
    for key in a.keys() | b.keys():
        for v, w in zip(a.get(key, (0.0, 0.0)), b.get(key, (0.0, 0.0)), strict=True):
            close(v, w, 2e-8)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--serial", required=True, type=Path)
    parser.add_argument("--mpi", type=Path)
    parser.add_argument("--mpiexec")
    parser.add_argument("--numproc-flag", default="-n")
    parser.add_argument("--ranks", default=2, type=int)
    parser.add_argument("--data", required=True, type=Path)
    args = parser.parse_args()
    serial = [str(args.serial.resolve())]
    parallel = (
        [args.mpiexec, args.numproc_flag, str(args.ranks), str(args.mpi.resolve())]
        if args.mpi
        else serial
    )
    with tempfile.TemporaryDirectory(prefix="radial-density-regression-") as temporary:
        root = Path(temporary)
        for case, gap, multiblock in [("weighted", False, True), ("gap", True, False)]:
            baseline = root / (case + "-serial")
            fixture(baseline, gap, multiblock)
            output = run(serial + ["case", "--nonci"], baseline)
            check_analytic(output, baseline, multiblock)
            target = root / (case + "-candidate")
            fixture(target, gap, multiblock)
            output = run(parallel + ["case", "--ci"], target)
            check_analytic(output, target, multiblock, ci=True)
            compare_outputs(baseline, target, "case", actual_ci=True)

            natural = baseline / "case.mcdhf.natural-orbitals"
            mcdhf_bytes = natural.read_bytes()
            run(parallel + ["case", "--ci"], baseline)
            assert natural.read_bytes() == mcdhf_bytes
            assert not (baseline / "case.nw").exists()
            compare_outputs(baseline, baseline, "case", actual_ci=True)

        target = root / "archived-orbitals"
        fixture(target, False, False)
        for name in ("case.natural.wfn", "case.ci.natural.wfn"):
            shutil.copyfile(target / "case.wfn", target / name)
        inputs = {path: path.read_bytes() for path in target.glob("*.wfn")}
        run(parallel + ["case", "--nonci"], target)
        run(parallel + ["case", "--ci"], target)
        assert all(path.read_bytes() == content for path, content in inputs.items())

        target = root / "degenerate"
        degenerate_fixture(target)
        check_degenerate(run(parallel + ["case", "--nonci"], target), target)

        # Existing repository data: 1042 CSFs, 5 J blocks, 9 levels.
        baseline = root / "ni-serial"
        baseline.mkdir()
        for name in ("nucleus.nml", "test.mix", "test.wfn", "test_desc.parquet", "test_header.toml"):
            shutil.copyfile(args.data / name, baseline / name)
        ni_output = run(serial + ["test", "--nonci"], baseline)
        check_eigensystem(ni_output, 28)
        if args.mpi:
            target = root / "ni-mpi"
            target.mkdir()
            for name in ("nucleus.nml", "test.mix", "test.wfn", "test_desc.parquet", "test_header.toml"):
                shutil.copyfile(args.data / name, target / name)
            check_eigensystem(run(parallel + ["test", "--nonci"], target), 28)
            compare_outputs(baseline, target, "test")
        target = root / "interactive"
        fixture(target, False, False)
        output = run(parallel, target, stdin="y\ncase\nn\n1\n")
        assert output.count("Name of state:") == 1, output
        check_analytic((target / "run.log").read_text(), target, False)
        long_state = "case".ljust(127, "_")
        for suffix in ("_desc.parquet", "_header.toml", ".mix", ".wfn"):
            shutil.copyfile(target / f"case{suffix}", target / f"{long_state}{suffix}")
        run(parallel + [long_state, "--nonci", "--order=1"], target)
        assert (target / f"{long_state}.density").read_bytes() == (target / "case.density").read_bytes()
        program_name = "radial-density_mpi" if args.mpi else "radial-density"
        assert f"Usage: {program_name} name " in run(parallel + ["--help"], root)
        run(parallel + ["--unknown"], root, success=False)
        for invalid in ("x" * 128, "x" * 257, "two states", "case.natural"):
            output = run(parallel + [invalid], root, success=False)
            assert "1 to 127 characters" in output, output
        run(parallel + ["missing"], root, success=False)
        if not args.mpi:
            target = root / "debug"
            fixture(target, False, False)
            run(serial, target, stdin="n\ncase\nn\ny\n\ny\nn\nn\nn\nn\nn\nn\n2\n")
            assert (target / "rdensity.dbg").stat().st_size > 0
            assert not (target / "rdensity.db").exists()

            target = root / "archived-mixing"
            fixture(target, False, False)
            for native_suffix, old_suffix, flag in ((".mix", ".m", "--nonci"), (".cimix", ".cm", "--ci")):
                native = target / f"case{native_suffix}"
                archived = native.rename(native.with_suffix(old_suffix))
                output = run(serial + ["case", flag], target, success=False)
                assert native.name in output and not native.exists() and archived.stat().st_size > 0
        # Interactive READ failures must report the runtime message and reach
        # the shared failure path without consuming invalid input or hanging MPI.
        output = run_interactive_failure(parallel, root, "y\n")
        assert "Cannot read state name:" in output, output
        assert "Mixing coefficients from a CI calc.?" not in output, output
        for case, answer in [("missing-order", ""), ("invalid-order", "invalid\n")]:
            target = root / case
            fixture(target, False, False)
            output = run_interactive_failure(parallel, target, "y\ncase\nn\n" + answer)
            assert "Cannot read orbital ordering:" in output, output
            assert not (target / "case.density").exists()
            assert not (target / "case.mcdhf.natural-orbitals").exists()
        target = root / "unsupported-wavefunction"
        fixture(target, False, False)
        wavefunction = target / "case.wfn"
        previous_stream = b"GRWFRAD1" + wavefunction.read_bytes()[8:]
        for payload in (previous_stream, (args.data / "test.w").read_bytes()):
            wavefunction.write_bytes(payload)
            output = run(parallel + ["case", "--nonci"], target, success=False)
            assert "Invalid radial wavefunction header" in output, output
        # All ranks must terminate on malformed mixing data instead of waiting
        # indefinitely for a collective. Subprocess timeout checks this too.
        target = root / "truncated"
        fixture(target, False, False)
        (target / "case.mix").write_bytes((target / "case.mix").read_bytes()[:-8])
        run(parallel + ["case"], target, success=False)
        target = root / "wrong-mixing-symmetry"
        fixture(target, False, True)
        descriptor = target / "case_desc.parquet"
        mixing = target / "case.mix"
        blocks = read_stream(mixing, descriptor)
        blocks[1].two_j = 5
        write_stream(mixing, 1, 3, blocks, descriptor)
        output = run(parallel + ["case", "--nonci"], target, success=False)
        assert "Mixing block J or parity does not match the CSF basis" in output, output
        assert not (target / "case.density").exists() and not (target / "case.mcdhf.natural-orbitals").exists()
    print(f"{program_name} regression passed ({args.ranks if args.mpi else 0} MPI ranks)")


if __name__ == "__main__":
    main()

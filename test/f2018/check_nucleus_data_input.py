"""Exercise the generator, production loading and MPI distribution of isotope data."""
import math
import os
import resource
import shutil
import subprocess
import sys
import tempfile
import tomllib
from pathlib import Path

FINITE_NUCLEUS = [2, 28, 57.919981762715999, 4.1774940282010959, 0.52338755531043146, 1, 1, 1]


def atomic_units(fields: list[float]) -> list[float]:
    # Independent B0 references. The namelist remains in u and fm.
    model, charge, mass, radius, diffuseness, *moments = fields
    fm_to_bohr = 1.0e-13 / 0.52917721067e-8
    return [model, charge, mass / 5.48579909070e-4, radius * fm_to_bohr, diffuseness * fm_to_bohr, *moments]


def check_serial(probe: Path, fixture: Path, generator: Path) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="nucleus data input ") as scratch:
        directory = Path(scratch)
        path = directory / "nickel nucleus.nml"
        shutil.copyfile(fixture, path)
        env = os.environ | {"TMPDIR": scratch}
        normal = subprocess.run([probe, path], cwd=directory, env=env, text=True, capture_output=True, check=True)
        assert [float(field) for field in normal.stdout.split()] == atomic_units(FINITE_NUCLEUS), normal.stdout

        generated = directory / "nucleus.nml"
        positional = (
            "Atomic number:\n1\nMass number:\n0\nFermi a:\n0\nFermi c:\n0\n"
            "Mass:\n0\nSpin:\n0\nDipole:\n0\nQuadrupole:\n0\n"
        )
        for name, contents in (("isodata", positional), ("isodata.nml", fixture.read_text())):
            (directory / name).write_text(contents)
            result = subprocess.run([probe, generated], cwd=directory, text=True, capture_output=True, check=False)
            assert result.returncode > 0 and not result.stdout.strip(), result.stderr
            assert f"Opening nucleus data file: {generated}" in result.stderr, result.stderr

        config = directory / "relatom.toml"
        for expected in (
            FINITE_NUCLEUS,
            [2, 28, 0, *FINITE_NUCLEUS[3:]],
            [0, 28, FINITE_NUCLEUS[2], 0, 0, 0, 0, 0],
            [0, 28, 0, 0, 0, 0, 0, 0],
        ):
            settings = {
                "nuclear_charge": 28,
                "nuclear_mass_number": 58 if expected[0] else 0,
                "nuclear_mass_u": expected[2],
                "nuclear_spin": expected[5],
                "nuclear_magnetic_dipole_moment": expected[6],
                "nuclear_electric_quadrupole_moment": expected[7],
            }
            if expected[0]:
                settings["fermi_diffuseness_fm"] = expected[4]
                settings["fermi_half_density_radius_fm"] = expected[3]
            config.write_text(
                'conf="case"\n[nucleus]\n' + "".join(f"{k}={v}\n" for k, v in settings.items()),
                encoding="utf-8",
            )
            run = subprocess.run([generator], stdin=subprocess.DEVNULL, cwd=directory, text=True, capture_output=True, check=True)
            banner, confirmed = run.stdout.split("[configurations]\n")
            parameters, files = confirmed.split("[Output]\n")
            assert "[Input]" not in run.stdout and not run.stderr
            assert "nuclear_electric_quadrupole_moment" not in banner
            values = tomllib.loads(parameters)
            assert values.pop("toml_file") == "relatom.toml" and values.pop("conf") == "case"
            assert values.keys() == settings.keys()
            assert all(math.isclose(values[k],v,rel_tol=5e-12) for k,v in settings.items()), values
            assert not list(directory.glob("*.log"))
            assert files.startswith("  Nuclear data      nucleus.nml\n")
            result = subprocess.run([probe, generated], cwd=directory, text=True, capture_output=True, check=True)
            assert [float(field) for field in result.stdout.split()] == atomic_units(expected), result.stdout
            original = generated.read_bytes()
            result = subprocess.run([generator], stdin=subprocess.DEVNULL, cwd=directory, text=True, capture_output=True, check=False)
            assert result.returncode > 0 and generated.read_bytes() == original, result.stderr
            assert "Error [Output] Opening nucleus.nml" in result.stderr and "[Output]" not in result.stdout
            generated.unlink()

        for bad in ("", "nuclear_charge=nan", 'nuclear_charge="invalid"'):
            config.write_text(f'conf="case"\n[nucleus]\n{bad}\n', encoding="utf-8")
            failed = subprocess.run([generator], stdin=subprocess.DEVNULL, cwd=directory, text=True, capture_output=True, check=False)
            assert failed.returncode != 0 and "conf=case nucleus.nuclear_charge" in failed.stderr
            assert not generated.exists() and "Calculation Completed" not in failed.stdout

        generated.write_text(positional)
        invalid = subprocess.run([probe, generated], cwd=directory, text=True, capture_output=True, check=False)
        assert invalid.returncode > 0 and "Reading &isodata NAMELIST" in invalid.stderr, invalid.stderr

        generated.write_text("&isodata nuclear_charge=1 /\n")
        invalid = subprocess.run([probe, generated], cwd=directory, text=True, capture_output=True, check=False)
        assert invalid.returncode > 0 and "Specify finite nuclear_charge, nuclear_mass_number" in invalid.stderr

        soft, hard = resource.getrlimit(resource.RLIMIT_NOFILE)
        if soft == resource.RLIM_INFINITY or soft > 64:
            resource.setrlimit(resource.RLIMIT_NOFILE, (64, hard))
        missing = directory / "missing nucleus.nml"
        for file, mode in ((path, "exhaust"), (missing, "read")):
            result = subprocess.run([probe, file, mode], cwd=directory, env=env, text=True, capture_output=True, check=False)
            assert result.returncode > 0, (result.returncode, result.stderr)
            assert f"Opening nucleus data file: {file}" in result.stderr, result.stderr
            assert not result.stdout.strip(), result.stdout


def replace_field(records: list[str], name: str, value: str) -> list[str]:
    return [f"{name} = {value}\n" if record.partition("=")[0].strip() == name else record for record in records]


def check_mpi(command: list[str], fixture: Path) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd(), prefix="nucleus data MPI ") as scratch:
        directory = Path(scratch)
        path = directory / "nucleus.nml"
        records = fixture.read_text().splitlines(keepends=True)
        point_records = replace_field(records, "nuclear_mass_number", "0")
        point_records = replace_field(point_records, "nuclear_mass_u", "0")
        for contents, expected in (
            (records, FINITE_NUCLEUS),
            (replace_field(records, "nuclear_mass_u", "0"), [2, 28, 0, *FINITE_NUCLEUS[3:]]),
            (replace_field(records, "nuclear_mass_number", "0"), [0, 28, FINITE_NUCLEUS[2], 0, 0, 1, 1, 1]),
            (point_records, [0, 28, 0, 0, 0, 1, 1, 1]),
        ):
            path.write_text("".join(contents))
            result = subprocess.run([*command, path], cwd=directory, capture_output=True, text=True, check=True)
            rank_data = sorted([float(field) for field in line.split()] for line in result.stdout.splitlines())
            assert rank_data == [[rank, *atomic_units(expected)] for rank in (0, 1)], result.stdout

        for contents, message in (
            (None, f"Opening nucleus data file: {path}"),
            (["Invalid header\n", *records[1:]], "Input I/O failure"),
            (replace_field(records, "nuclear_mass_u", "invalid"), "Input I/O failure"),
            (records[:-2], "Input I/O failure"),
        ):
            if contents is None:
                path.unlink()
                shutil.copyfile(fixture, directory / "isodata.nml")
            else:
                path.write_text("".join(contents))
            result = subprocess.run([*command, path], cwd=directory, capture_output=True, text=True, timeout=10, check=False)
            assert result.returncode > 0, (result.returncode, result.stderr)
            assert result.stderr.count(message) == 1, result.stderr
            if contents is not None:
                assert f"Input file: {path}" in result.stderr, result.stderr
            assert not result.stdout.strip(), result.stdout


if __name__ == "__main__":
    fixture = Path(sys.argv[1]).resolve()
    if sys.argv[2] == "mpi":
        check_mpi(sys.argv[3:], fixture)
    else:
        check_serial(Path(sys.argv[3]).resolve(), fixture, Path(sys.argv[4]).resolve())

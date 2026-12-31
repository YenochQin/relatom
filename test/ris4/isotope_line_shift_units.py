"""Exercise isotope-line-shift with the fixed-width rows written by isotope and isotope_mpi."""

import math
import re
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import NamedTuple


sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from relatom_config import config, report_values, write_config


def line_input(upper: str = "upper", lower: str = "lower", *, source: str = "mcdhf",
               fitted: bool = False, unit: str = "GHz", relativistic: bool = False) -> str:
    return config(upper, "isotope-line-shift", lower_state=lower, source=source,
                  fitted_factors=fitted, report_mode="para", units=unit, relativistic_mass=relativistic)


class Level(NamedTuple):
    number: int
    energy: float
    nms: tuple[float, float, float]
    sms: tuple[float, float, float]
    sms_unit: str


UPPER = (
    Level(101, -9.0, (0.5, -0.1, 0.4), (50.0, 10.0, 60.0), "MHz"),
    Level(102, -8.0, (0.7, -0.2, 0.5), (0.4, -0.1, 0.3), "GHz"),
)
LOWER = (
    Level(201, -10.0, (0.2, 0.02, 0.22), (0.2, 0.02, 0.22), "GHz"),
    Level(202, -9.5, (0.3, -0.02, 0.28), (-75.0, 25.0, -50.0), "MHz"),
)
MASS_COLUMNS = (0, 2)  # Nonrelativistic and total relativistic terms.
SMS_GHZ = {101: (0.05, 0.06), 102: (0.4, 0.3), 201: (0.2, 0.22), 202: (-0.075, -0.05)}


def fields(*values: float) -> str:
    # Match the ES20.9E3 fields written by both ISOTOPE programs.
    result = []
    for value in values:
        mantissa, exponent = f"{value:.9E}".split("E")
        result.append(f"{mantissa:>15}E{int(exponent):+04d}")
    return "".join(result)


def ris4_report(path: Path, levels: tuple[Level, ...], *, fitted: bool) -> None:
    def prefix(level: Level) -> str:
        return f" {level.number:3d}     {'   0'}{' +  '}   "

    lines = [f"{'Number of eigenvalues: ':>24}{len(levels):3d}", "", "", " Level  J Parity  Energy"]
    lines.extend(prefix(level) + fields(level.energy) + "  (a.u.)" for level in levels)
    for name in ("Normal", "Specific"):
        lines.extend(("", "", f" Level  J Parity  {name} mass shift parameter"))
        for level in levels:
            lines.extend(("", "                             <K^1>             <K^2+K^3>          <K^1+K^2+K^3>"))
            values = level.nms if name == "Normal" else level.sms
            unit = "GHz" if name == "Normal" else level.sms_unit
            # The unconverted row and the converted row occupy separate records.
            lines.append(prefix(level) + fields(*values) + "  (a.u.)")
            label = f"  ({unit} u)" if unit else ""
            lines.append(" " * 20 + fields(*values) + label)
    if fitted:
        lines.extend(("", "", " Level  J Parity  Electron density in atomic units", "", " Dens. (a.u.)"))
    else:
        lines.extend(("", "", " Electron density in atomic units", "", " Level  J Parity        DENS (a.u.)", ""))
    lines.extend(prefix(level) + fields(0.3) for level in levels)
    if fitted:
        lines.extend(("", "", " Field shift electronic factors", "", " F0 (GHz/fm^2) F2 (GHz/fm^4) F4 (GHz/fm^6) F6 (GHz/fm^8)"))
        for level in levels:
            f0 = level.nms[0]
            lines.append(prefix(level) + fields(f0, 2*f0, 3*f0, 4*f0) + f"{0.0:10.4f}")
        lines.extend(("", "", " Corrected field shift electronic factors", "", " F0VED0 (GHz/fm^2) F0VED1 (GHz/fm^4)"))
        lines.extend(prefix(level) + fields(level.nms[0], 2*level.nms[0]) for level in levels)
    path.write_text("\n".join(lines) + "\n")


def run_line_shift(binary: Path, directory: Path, unit: str, *, ci: bool = False, relativistic: bool = False,
              fitted: bool = False, upper: tuple[Level, ...] = UPPER,
              nuclear_mass_number: int = 20,
              old_suffix: str | None = None, labels_enabled: bool = False) -> tuple[subprocess.CompletedProcess[str], Path]:
    source = "ci" if ci else "mcdhf"
    for name, levels in (("upper", upper), ("lower", LOWER)):
        suffix = old_suffix if old_suffix is not None else f".{source}.isotope-shift"
        ris4_report(directory / (name + suffix), levels, fitted=fitted)
        if not labels_enabled:
            continue
        labels = [" Pos   J   Parity      Energy Total      Comp. of ASF"]
        for level in levels:
            labels.append(f"{level.number:3d} {'0':>4}     +        {level.energy:16.9f}     100.000%")
            labels.append(" " * 36 + f"{source}_{name}_{level.number}")
        (directory / f"{name}.{source}.lsj.labels").write_text("\n".join(labels) + "\n")
    (directory / "nucleus.nml").write_text(
        f"&isodata\n    nuclear_charge = 10\n    nuclear_mass_number = {nuclear_mass_number}\n"
        "    fermi_diffuseness_fm = 0.52\n    fermi_half_density_radius_fm = 3.0\n"
        "    nuclear_mass_u = 0\n    nuclear_spin = 0\n"
        "    nuclear_magnetic_dipole_moment = 0\n    nuclear_electric_quadrupole_moment = 0\n/\n"
    )
    write_config(directory, line_input(source=source, fitted=fitted, unit=unit, relativistic=relativistic))
    result = subprocess.run(
        [str(binary)], cwd=directory, stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=10, check=False,
    )
    return result, directory / f"upper.lower.{'cifi' if ci else 'fi'}"


def check_mixed_units(binary: Path) -> None:
    cases = (
        ("GHz", 1.0, False, False, False),
        ("MHz", 1000.0, True, False, False),
        ("meV", 1 / 241.798926, False, True, True),
    )
    for unit, scale, ci, relativistic, fitted in cases:
        with tempfile.TemporaryDirectory(prefix="isotope-line-shift-mixed-units-") as work:
            result, report = run_line_shift(binary, Path(work), unit, ci=ci, relativistic=relativistic, fitted=fitted)
            assert result.returncode == 0 and report.is_file(), result.stderr + result.stdout
            startup, interaction = result.stdout.split("=" * 80)
            assert "Output file:" in startup and "Default settings?" not in interaction
            source = "ci" if ci else "mcdhf"
            assert "[configurations]" in interaction and "[Input]" not in interaction
            values = report_values(result.stdout)
            assert values["source"] == source and values["report_mode"] == "para"
            assert values["units"] == unit and values["fitted_factors"] == fitted
            assert values["relativistic_mass"] == relativistic
            assert values["conf"] == "upper" and values["lower_state"] == "lower"
            assert f"[Output]\n  Line shifts       {report.name}\n" in interaction, interaction
            assert "[Results]" not in interaction and "LINE MASS SHIFT PARAMETERS" not in interaction
            assert "program isotope-line-shift finished" not in result.stdout
            assert result.stdout.count("Calculation Completed :") == 1, result.stdout
            assert "Name of state:" not in result.stdout
            block, field_block = report.read_text().split("LINE MASS SHIFT PARAMETERS", 1)[1].split(
                "LINE FIELD SHIFT PARAMETERS", 1,
            )
            assert f"SMS ({unit} u)" in block, block
            rows = [line for line in block.splitlines() if line[:4].strip().isdigit()]
            assert len(rows) == len(UPPER) * len(LOWER), rows
            column = MASS_COLUMNS[relativistic]
            for row, (upper, lower) in zip(rows, ((a, b) for a in UPPER for b in LOWER), strict=True):
                assert (int(row[0:4]), int(row[17:20])) == (upper.number, lower.number), row
                nms = (upper.nms[column] - lower.nms[column]) * scale
                sms = (SMS_GHZ[upper.number][relativistic] - SMS_GHZ[lower.number][relativistic]) * scale
                fields = [row[start:start + 18].strip() for start in (62, 80, 98)]
                assert all(re.fullmatch(r"-?\d\.\d{7}E[+-]\d{3}", field) for field in fields), row
                observed = list(map(float, fields))
                for actual, expected in zip(observed, (nms, sms, nms + sms), strict=True):
                    assert math.isclose(actual, expected, rel_tol=1e-7, abs_tol=1e-12), (unit, row, actual, expected)

            first_field_row = next(line for line in field_block.splitlines() if line[:4].strip().isdigit())
            if fitted:
                f0 = float(first_field_row[44:62])
                assert math.isclose(f0, 0.3 * scale, rel_tol=1e-7), first_field_row
                assert "NaN" not in field_block, field_block
            else:
                assert "NaN" in first_field_row, first_field_row


def check_report_exponents(binary: Path) -> None:
    for ci, source in ((False, "mcdhf"), (True, "ci")):
        with tempfile.TemporaryDirectory(prefix="isotope-line-shift-exponent-") as work:
            directory = Path(work)
            result, report = run_line_shift(binary, directory, "GHz", ci=ci, fitted=True)
            assert result.returncode == 0, result.stderr
            original = report.read_bytes()
            state = directory / f"lower.{source}.isotope-shift"
            text = state.read_text()
            # Corrupt one field at a time, including non-leading columns and converted rows.
            for section, row, marker in (
                ("energy", fields(LOWER[0].energy), "D"),
                ("energy", fields(LOWER[0].energy), "e"),
                ("energy", fields(LOWER[0].energy), " "),
                ("NMS", fields(*LOWER[1].nms) + "  (a.u.)", "d"),
                ("NMS", fields(*LOWER[1].nms) + "  (GHz u)", "D"),
                ("SMS", fields(*LOWER[1].sms) + "  (a.u.)", "D"),
                ("SMS", fields(*LOWER[1].sms) + "  (MHz u)", "d"),
                ("contact density", fields(0.3) + "\n", "D"),
                ("field factors", fields(0.2, 0.4, 0.6, 0.8), "d"),
                ("corrected field factors", fields(0.3, 0.6) + "\n", "D"),
            ):
                assert row in text
                pos = text.rindex(row) + row.rindex("E")
                state.write_text(text[:pos] + marker + text[pos + 1:])
                result = subprocess.run(
                    [binary], cwd=directory, stdin=subprocess.DEVNULL, capture_output=True, text=True, timeout=10, check=False,
                )
                assert result.returncode != 0, (section, marker)
                assert f"expected E exponent for {section} in {state.name}" in result.stderr.replace("\n  ", ""), result.stderr
                assert report.read_bytes() == original


def check_invalid_units(binary: Path) -> None:
    for label in ("THz", ""):
        with tempfile.TemporaryDirectory(prefix="isotope-line-shift-invalid-unit-") as work:
            first = UPPER[0]._replace(sms_unit=label)
            result, report = run_line_shift(binary, Path(work), "GHz", upper=(first, UPPER[1]))
            assert result.returncode != 0, result.stdout
            assert "unsupported SMS unit in upper.mcdhf.isotope-shift" in result.stderr.replace("\n  ", ""), result.stderr
            assert not report.exists(), report


def check_source_reports(binary: Path) -> None:
    for ci, source in ((False, "mcdhf"), (True, "ci")):
        with tempfile.TemporaryDirectory(prefix="isotope-line-shift-sources-") as work:
            result, report = run_line_shift(binary, Path(work), "GHz", ci=ci, labels_enabled=True)
            assert result.returncode == 0, result.stderr
            contents = report.read_text()
            assert f"{source}_upper_101" in contents and f"{source}_lower_201" in contents
            label = Path(work) / f"upper.{source}.lsj.labels"
            label.write_text("\n".join(label.read_text().splitlines()[:2]) + "\n")
            failed = subprocess.run([binary], cwd=work, stdin=subprocess.DEVNULL, capture_output=True, text=True,
                                    timeout=10, check=False)
            assert failed.returncode != 0 and "Error [Input]" in failed.stderr and label.name in failed.stderr
            assert "[Output]" not in failed.stdout
        for suffix in (f".{source}.isotope-shift.factors", f".{source}.isotope-shift.txt", ".ci" if ci else ".i"):
            with tempfile.TemporaryDirectory(prefix="isotope-line-shift-retired-") as work:
                result, _ = run_line_shift(binary, Path(work), "GHz", ci=ci, old_suffix=suffix)
                assert result.returncode != 0 and f"upper.{source}.isotope-shift" in result.stderr, result


def check_long_state_names(binary: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="isotope-line-shift-long-") as temporary:
        directory = Path(temporary)
        result, reference = run_line_shift(binary, directory, "GHz")
        assert result.returncode == 0, result.stderr
        initial = "U" * 127
        ris4_report(directory / f"{initial}.mcdhf.isotope-shift", UPPER, fitted=False)
        for length in (124, 125, 127):
            final = "L" * length
            ris4_report(directory / f"{final}.mcdhf.isotope-shift", LOWER, fitted=False)
            write_config(directory, line_input(initial, final))
            result = subprocess.run(
                [binary], cwd=directory, stdin=subprocess.DEVNULL,
                capture_output=True, text=True, timeout=10, check=False,
            )
            assert result.returncode == 0, result.stdout + result.stderr
            assert all(len(line) <= 80 for line in result.stdout.splitlines()), result.stdout
            settings = report_values(result.stdout)
            assert settings["conf"] == initial and settings["lower_state"] == final
            report = (directory / f"{initial}.{final}.fi" if length == 124
                      else directory / "state-pairs" / initial / f"{final}.fi")
            assert report.read_text().split("LINE MASS SHIFT PARAMETERS")[1] == (
                reference.read_text().split("LINE MASS SHIFT PARAMETERS")[1]
            )


def check_invalid_config(binary: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="isotope-line-shift-config-") as work:
        directory = Path(work)
        run_line_shift(binary, directory, "GHz")
        for invalid in ({}, {"report_mode": "bad"}, {"units": "bad"},
                        {"report_mode": "both", "mass_1_u": "bad"}):
            write_config(directory, config("upper", "isotope-line-shift", source="mcdhf",
                                           lower_state="lower", fitted_factors=False, **invalid))
            result = subprocess.run([binary], cwd=directory, stdin=subprocess.DEVNULL,
                                    capture_output=True, text=True, timeout=10, check=False)
            assert result.returncode != 0 and "isotope-line-shift." in result.stderr, result
            assert "[Output]" not in result.stdout


def check_point_nucleus(binary: Path) -> None:
    with tempfile.TemporaryDirectory(prefix="isotope-line-shift-point-nucleus-") as work:
        result, report = run_line_shift(binary, Path(work), "GHz", nuclear_mass_number=0)
        assert result.returncode == 0, result.stderr + result.stdout
        reference = report.read_text().split("LINE MASS SHIFT PARAMETERS", 1)[0]
        assert "Point nucleus:" in reference
        for label in ("c:", "r_rms:", "t:"):
            line = next(line for line in reference.splitlines() if line.strip().startswith(label))
            assert float(line.split()[1]) == 0.0, line


if __name__ == "__main__":
    tool = Path(sys.argv[1]).resolve()
    check_mixed_units(tool)
    check_report_exponents(tool)
    check_long_state_names(tool)
    check_invalid_units(tool)
    check_invalid_config(tool)
    check_source_reports(tool)
    check_point_nucleus(tool)
    print("isotope-line-shift E exponents, mixed MHz/GHz records, conversions, and error handling passed")

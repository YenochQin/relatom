"""Exercise wfn-estimator's header-only input and reports."""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import tempfile
import unittest
from pathlib import Path

from high_l import encode_header, orbital_tables, validate
from relatom_config import config, diagnostic, report_values, write_config

BINARY = Path()
FIXTURES = Path(__file__).parent / "fixtures"


class HeaderInput(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory(prefix="rwfn-header-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.counter = 0
        self.core, self.peel, self.expected = orbital_tables()
        self.header = encode_header(self.core, self.peel, 28)

    def run_case(
        self, *, toml: str | None = None, csf: str | None = None,
        settings: dict[str, object] | None = None, arguments: list[str] | None = None,
        filename: str | None = "header.toml", descriptor: bytes | None = None,
    ) -> tuple[subprocess.CompletedProcess[str], Path]:
        self.counter += 1
        directory = self.root / str(self.counter)
        directory.mkdir()
        shutil.copyfile(FIXTURES / "Ni.nucleus.nml", directory / "nucleus.nml")
        options = dict(settings or {"new_add_method": "thomas-fermi"})
        tool = "debug" in options or "debug_file" in options
        command = [str(diagnostic(BINARY) if tool else BINARY)]
        original = None
        if toml is not None:
            path = directory / (filename or "case_header.toml")
            path.write_text(toml, encoding="utf-8")
            original = hashlib.sha256(path.read_bytes()).hexdigest()
            if filename is not None:
                options["header"] = filename
        if csf is not None:
            (directory / "rcsf.inp").write_text(csf)
        if descriptor is not None:
            (directory / "rcsf_desc.parquet").write_bytes(descriptor)
        if arguments is not None:
            command += arguments
        write_config(directory, config("case", "wfn-estimator", **options))
        result = subprocess.run(command, cwd=directory, stdin=subprocess.DEVNULL, text=True,
                                capture_output=True, timeout=30, check=False)
        (directory / "stdout.log").write_text(result.stdout)
        (directory / "stderr.log").write_text(result.stderr)
        if original is not None:
            self.assertEqual(original, hashlib.sha256(path.read_bytes()).hexdigest())
        return result, directory

    def assert_success(self, result: subprocess.CompletedProcess[str]) -> None:
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn("Calculation Completed :", result.stdout)
        self.assertLessEqual(max(len(line.expandtabs()) for line in result.stdout.splitlines()), 80, result.stdout)
        self.assertNotIn("TOML header:", result.stdout)

    def assert_rejected(self, toml: str, message: str) -> None:
        result, directory = self.run_case(toml=toml)
        self.assertNotEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertIn(message, result.stderr)
        self.assertFalse((directory / "case.initial.wfn").exists())

    def test_default_and_explicit_header_are_byte_identical_for_all_estimation_modes(self) -> None:
        for mode in ("thomas-fermi", "hydrogenic", "shifted-hydrogenic"):
            with self.subTest(mode=mode):
                settings: dict[str, object] = {"new_add_method": mode}
                if mode == "shifted-hydrogenic":
                    settings["z_shift"] = 2.0
                default, default_dir = self.run_case(toml=self.header, settings=settings, filename=None)
                new, toml_dir = self.run_case(toml=self.header, settings=settings)
                self.assert_success(default)
                self.assert_success(new)
                self.assertEqual(report_values(new.stdout)["new_add_method"], mode)
                self.assertEqual((default_dir / "case.initial.wfn").read_bytes(), (toml_dir / "case.initial.wfn").read_bytes())
                self.assertFalse((toml_dir / "rcsf.inp").exists())
                if mode == "thomas-fermi":
                    self.assertRegex(new.stdout, r"(?m)^\d+\w-?\s+\S+\s+\d\.\d{6}E-\d{3}\s+")
                    validate(toml_dir / "case.initial.wfn", self.expected, 28)

    def test_speed_of_light_field(self) -> None:
        # Reuse a fixed orbital so even extreme formatting inputs need no new estimate.
        header = encode_header([], ["1s"], 2)
        baseline, seed = self.run_case(toml=header)
        self.assert_success(baseline)
        for speed, expected in (
            (None, "137.0359991390"),
            (100000.0, "100000.0000000000"),
            (1e40, "1.0000000000E+040"),
        ):
            with self.subTest(speed=expected):
                settings = {"default_settings": False, "previous_wfn": f"../{seed.name}/case.initial.wfn"}
                if speed is not None:
                    settings["speed_of_light_au"] = speed
                result, directory = self.run_case(toml=header, settings=settings)
                self.assert_success(result)
                line = "Speed of light (atomic units)    =  " + expected
                self.assertAlmostEqual(report_values(result.stdout)["speed_of_light_au"] / float(expected), 1.0)
                self.assertIn(line, (directory / "case.wfn-estimator.summary").read_text().splitlines())

    def test_no_core_and_closed_core_only(self) -> None:
        cases = [([], self.core + self.peel, 28), (["1s"], [], 2)]
        for core, peel, electrons in cases:
            with self.subTest(electrons=electrons):
                header_text = encode_header(core, peel, electrons)
                default, default_dir = self.run_case(toml=header_text, filename=None)
                explicit, explicit_dir = self.run_case(toml=header_text)
                self.assert_success(default)
                self.assert_success(explicit)
                self.assertEqual((default_dir / "case.initial.wfn").read_bytes(), (explicit_dir / "case.initial.wfn").read_bytes())

    def test_toml_syntax_and_long_paths(self) -> None:
        baseline, baseline_dir = self.run_case(toml=self.header, filename=None)
        self.assert_success(baseline)
        multiline = "[csf_info]\n# total includes closed core\nelectron_count=2_8\n"
        for key, labels in (("inactive_core", self.core), ("peel_subshells", self.peel)):
            multiline += f"{key}=[\n"
            multiline += ", # orbital metadata\n".join(json.dumps(label) for label in labels)
            multiline += ",\n]\n"
        multiline += "[extra]\nlabel='中文 metadata'\n"
        escaped = self.header.replace('"1s"', r'"1\u0073"')
        inline = (
            f"csf_info = {{electron_count=28, inactive_core={json.dumps(self.core)}, "
            f"peel_subshells={json.dumps(self.peel)}}}\n"
        )
        literal = self.header.replace('"', "'")
        for encoding in [multiline, escaped, inline, literal]:
            with self.subTest(encoding=encoding[:50]):
                result, directory = self.run_case(toml=encoding, filename="输入 with spaces " + "x" * 140 + ".toml")
                self.assert_success(result)
                self.assertEqual((baseline_dir / "case.initial.wfn").read_bytes(), (directory / "case.initial.wfn").read_bytes())

    def test_header_ignores_csf_files_and_block_metadata(self) -> None:
        result, _ = self.run_case(
            toml=self.header + '\n[block_info]\nblock_lengths = "invalid"\n',
            filename="case_header.toml",
            csf="deliberately invalid text\n",
            descriptor=b"deliberately invalid Parquet",
        )
        self.assert_success(result)

    def test_control_character_in_saved_filename_is_rejected(self) -> None:
        result, _ = self.run_case(toml=self.header, settings={"previous_wfn": "abc\tlongname.wfn"})
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("control character", result.stderr)

    def test_final_source_legend_follows_revisions(self) -> None:
        seed, folder = self.run_case(toml=self.header)
        self.assert_success(seed)
        source = folder / "seed.wfn"
        (folder / "case.initial.wfn").rename(source)
        for revise in (False, True):
            with self.subTest(revise=revise):
                settings = {"default_settings": False, "previous_wfn": f"../{folder.name}/{source.name}"}
                if revise:
                    settings["revisions"] = [{"orbitals": "*", "new_add_method": "thomas-fermi"}]
                result, directory = self.run_case(toml=self.header, settings=settings)
                self.assert_success(result)
                output = result.stdout.split("[Initial orbitals]\n")[1].split("[Output]")[0]
                output = output.split("Initial orbitals after orthogonalization", 1)[1]
                summary = (directory / "case.wfn-estimator.summary").read_text()
                if revise:
                    self.assertNotIn("source_wfn", output + summary)
                    self.assertIn("Thomas-Fermi", output)
                else:
                    legend = f"source_wfn = {source.name}\n"
                    self.assertIn(legend + "Initial orbitals after orthogonalization\n", result.stdout)
                    self.assertIn(legend, summary)
                    self.assertIn(" source_wfn\n", output)

    def test_nondefault_reports_use_estimator_name(self) -> None:
        result, directory = self.run_case(
            toml=self.header, settings={"new_add_method": "hydrogenic", "debug_file": "case.wfn-estimator.dbg"},
        )
        self.assert_success(result)
        summary = directory / "case.wfn-estimator.summary"
        report = summary.read_text()
        self.assertTrue(report.startswith("wfn-estimator\n"))
        self.assertIn("CSF header: header.toml", report)
        self.assertNotIn("CSFs", report)
        self.assertTrue((directory / "case.wfn-estimator.dbg").is_file())
        self.assertIn("Orbital estimates before orthogonalization", result.stdout)
        final_report = report.split("Initial orbitals after orthogonalization", 1)[1]
        self.assertIn("Orb.  Binding_(Eh)  Origin_par. Origin_exp.     <r>_(a0)  Last Source\n", final_report)
        self.assertIn("Screened hydrogenic (Z_eff = ", final_report)
        self.assertIn("Wrote initial wavefunction: case.initial.wfn", final_report)
        self.assertIn(final_report.split("Wrote initial wavefunction:")[0].rstrip(), result.stdout)
        initial, files = result.stdout.split("[Output]\n")
        self.assertIn("[Initial orbitals]", initial)
        self.assertNotIn("Initial orbitals after orthogonalization", files)
        self.assertIn("  Initial orbitals  case.initial.wfn", files)
        self.assertIn("  Summary           case.wfn-estimator.summary", files)
        self.assertIn("  Debug             case.wfn-estimator.dbg", files)
        self.assertEqual(result.stdout.split("[Output]")[1].count("case.initial.wfn"), 1)
        self.assertFalse(summary.with_suffix(".summary.txt").exists())

    def test_missing_and_invalid_electron_counts(self) -> None:
        valid = self.header
        self.assert_rejected(valid.replace("electron_count = 28\n", ""), "regenerate old headers with rCSFs")
        for value in [True, "28", 28.0, [28]]:
            with self.subTest(value=value):
                self.assert_rejected(encode_header(self.core, self.peel, value), "electron_count must be an integer")
        for value in [0, -1, 2147483648]:
            with self.subTest(value=value):
                self.assert_rejected(encode_header(self.core, self.peel, value), "electron_count must be positive")
        self.assert_rejected(encode_header(self.core, self.peel, 17), "smaller than the closed-core population")
        self.assert_rejected(encode_header(self.core, self.peel, 9999), "exceeds the orbital table capacity")

    def test_bad_toml_and_schema(self) -> None:
        self.assert_rejected("[csf_info\n", "cannot parse TOML header")
        self.assert_rejected(self.header + "electron_count=29\n", "cannot parse TOML header")
        self.assert_rejected("[header_info]\nelectron_count=28\n", "[csf_info]")
        self.assert_rejected("[csf_info]\nelectron_count=28\n", "inactive_core must be an array")
        self.assert_rejected("[csf_info]\nelectron_count=28\ninactive_core=[]\n", "peel_subshells must be an array")
        self.assert_rejected(self.header.replace('"1s"', "3"), "entries must be orbital strings")

    def test_invalid_orbital_tables(self) -> None:
        for label, diagnostic in [("1s", "duplicate orbital"), ("0s", "must exceed l"),
                                  ("1p", "must exceed l"), ("4z", "unsupported orbital letter"),
                                  ("12o", "unsupported orbital letter"), ("+12s", "invalid subshell label"),
                                  ("4s-", "invalid relativistic suffix"), ("6h--", "invalid subshell suffix"),
                                  ("p", "invalid subshell label"), ("12", "invalid subshell label"),
                                  ("11s 12s", "invalid subshell"), ("11s,12s", "invalid subshell"),
                                  ("11s\n12s", "invalid subshell")]:
            with self.subTest(label=label):
                self.assert_rejected(encode_header(self.core, self.peel + [label], 28), diagnostic)
        self.assert_rejected(encode_header([], [], 28), "empty orbital table")
        self.assert_rejected(encode_header([], [f"{n}s" for n in range(1, 129)], 28), "max_orbitals capacity")

    def test_cli_errors_and_help(self) -> None:
        help_result, directory = self.run_case(arguments=["--help"])
        self.assertEqual(help_result.returncode, 0)
        self.assertIn("Usage: wfn-estimator [-c FILE]", help_result.stdout)
        self.assertFalse((directory / "case.initial.wfn").exists())
        for arguments in (["--header"], ["--unknown"], ["--csf-text", "a", "--header", "b"],
                          ["--header", "a", "--header", "b"], ["--header", "missing.toml"]):
            with self.subTest(arguments=arguments):
                result, _ = self.run_case(arguments=arguments)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("Usage:", result.stderr)
        for name in ("missing.toml", "case.initial.wfn", "case.wfn-estimator.summary", "case.wfn-estimator.dbg"):
            with self.subTest(name=name):
                options = {"new_add_method": "thomas-fermi", "header": name}
                if name.endswith(".dbg"):
                    options["debug_file"] = name
                result, _ = self.run_case(settings=options)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("cannot parse TOML header" if name == "missing.toml" else "reserved output name", result.stderr)

    def test_retired_text_filename_option_is_rejected(self) -> None:
        result, _ = self.run_case(csf="legacy text", arguments=["--csf-text", "rcsf.inp"])
        self.assertNotEqual(result.returncode, 0)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, required=True)
    options, remaining = parser.parse_known_args()
    BINARY = options.binary.resolve()
    unittest.main(argv=[__file__, *remaining])

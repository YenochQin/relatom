"""Negative tests for matrix coverage and lossless warning budgets; no SCF."""
from copy import deepcopy
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from matrix import cases, configure_command
from warning_inventory import (BASELINE, category, command_parts, compare, digest, inventory,
                               make_baseline, parse_diagnostics, read_baseline, record_path, write_json)


class MatrixWarningTests(unittest.TestCase):
    def test_cartesian_matrix_and_explicit_switches(self) -> None:
        configurations = cases()
        self.assertEqual(len(configurations), 24)
        self.assertEqual(len({case["id"] for case in configurations}), 24)
        self.assertTrue(all(not case["features"]["csfg"] for case in configurations))
        for profile in ("f2018-check", "f2018-audit", "f2018-release"):
            self.assertEqual(len({tuple(case["features"].values()) for case in configurations
                                  if case["profile"] == profile}), 8)
            for mpi in (False, True):
                enabled = [case["features"] for case in configurations
                           if case["profile"] == profile and case["features"]["mpi"] == mpi]
                self.assertEqual({(f["serial"], f["openmp"]) for f in enabled},
                                 {(False, False), (False, True), (True, False), (True, True)})
        for case in configurations:
            command = configure_command(case, Path("/build space"), Path("/compiler/gfortran-16"),
                                        Path("/mpi/fort"), Path("/mpi/exec"))
            for axis, flag in (("serial", "GRASP_BUILD_SERIAL_APPS"), ("mpi", "GRASP_ENABLE_MPI"),
                               ("openmp", "GRASP_JJ2LSJ_OPENMP")):
                self.assertIn(f"-D{flag}={'ON' if case['features'][axis] else 'OFF'}", command)
            self.assertFalse(any("GRASP_BUILD_CSFG" in arg for arg in command))

    def test_reviewed_baseline_covers_every_diagnostic_configuration(self) -> None:
        baseline = read_baseline(BASELINE)
        self.assertEqual(baseline["compiler_series"], "16.2")
        with tempfile.TemporaryDirectory() as tmp:
            external = Path(tmp) / "exact-version.json"
            raw = json.loads(BASELINE.read_text())
            raw.pop("compiler_series", None)
            external.write_text(json.dumps(raw))
            self.assertNotIn("compiler_series", read_baseline(external))
        diagnostic_cases = {case["id"]: case for case in cases()
                            if case["profile"] != "f2018-release"}
        self.assertTrue(baseline["compiler_version"].startswith("16."))
        self.assertEqual(set(baseline["cases"]), set(diagnostic_cases))
        root = Path(__file__).resolve().parents[2]
        angular = "src/diagnostics/apps/spin-angular/"
        sources = baseline["source_files"]
        groups = {}
        for group, count in (("common", 12), ("serial", 3), ("mpi", 3)):
            paths = sorted((root / angular / group).glob("*.f90"))
            self.assertEqual(len(paths), count, group)
            groups[group] = {path.relative_to(root).as_posix() for path in paths}
        migrated = set().union(*groups.values())
        self.assertEqual({name for name in sources if name.startswith(angular)}, migrated)
        for name in sorted(migrated):
            self.assertEqual(sources[name], digest(root / name), name)
        retired = ("src/lib/core/memory_ledger.f90", "src/apps/spin-angular/diagnostics/")
        self.assertFalse([name for name in sources if name.startswith(retired)])
        for case_id, case in diagnostic_cases.items():
            with self.subTest(case=case_id):
                budget = baseline["cases"][case_id]
                self.assertEqual(budget["profile"], case["profile"])
                self.assertEqual(budget["features"], case["features"])
                self.assertIn("test/f2018/radial_orbital_interpolation_contracts.f90", budget["files"])
                self.assertIn("<build>/src/apps/spin-angular/common/angular_staging_config.f90", budget["files"])
                # The windowed producer and consumer are built even in library-only cases.
                for source in ("src/apps/spin-angular/common/angular_window_writer.f90",
                               "src/apps/mcdhf/common/angular_window_operations.f90",
                               "src/lib/core/angular_window_storage.f90", "src/diagnostics/lib/core/memory_ledger.f90",
                               "test/rangular/windowed_csc_probe.f90", "test/rangular/window_reuse_probe.f90"):
                    self.assertIn(source, budget["files"])
                    self.assertIn(source, sources)
                expected = groups["common"].copy()
                for variant in ("serial", "mpi"):
                    if case["features"][variant]:
                        expected.update(groups[variant])
                self.assertEqual({name for name in budget["files"] if name.startswith(angular)}, expected)
                self.assertFalse([name for name in budget["files"] if name.startswith(retired)])
                self.assertIn("relatom_base", budget["target_compilation_counts"])
                self.assertNotIn("grasp_shared", budget["target_compilation_counts"])
                self.assertEqual(budget["target_compilation_counts"]["test.radial_orbital_interpolation"], 1)

    def test_parser_never_silently_discards_output(self) -> None:
        self.assertEqual(parse_diagnostics("[]\n[]\n"), [])
        self.assertEqual(len(parse_diagnostics('[{"kind":"warning","message":"one"}]\n[]')), 1)
        for text in ('warning text', '[{"message":"no kind"}]', '{}', '[]\ntrailing output'):
            with self.subTest(text=text), self.assertRaises(ValueError):
                parse_diagnostics(text)

    def test_sarif_retains_warnings_and_locations(self) -> None:
        warning = {
            "level": "warning", "ruleId": "-Wunused-variable", "message": {"text": "Unused variable"},
            "locations": [{"physicalLocation": {
                "artifactLocation": {"uri": "file:///src/with%20space.f90"},
                "region": {"startLine": 4, "startColumn": 3},
            }}],
        }
        notification = {"level": "warning", "message": {"text": "Driver warning"}}
        document = json.dumps({"version": "2.1.0", "runs": [{
            "results": [warning], "invocations": [{"toolExecutionNotifications": [notification]}],
        }]})
        self.assertEqual(parse_diagnostics(document, "sarif-stderr"), [
            {"kind": "warning", "option": "-Wunused-variable", "message": "Unused variable",
             "locations": [{"caret": {"file": "/src/with space.f90", "line": 4, "column": 3}}]},
            {"kind": "warning", "option": "", "message": "Driver warning"},
        ])
        for invalid in ("", "[]", document + "\nunparsed warning"):
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                parse_diagnostics(invalid, "sarif-stderr")

    def observation(self) -> dict:
        return {"case": "check-s1-m1-c1-o1", "profile": "f2018-check",
                "features": {key: True for key in ("serial", "mpi", "csfg", "openmp")},
                "compiler_version": "15.3.0", "compilation_count": 2,
                "target_compilation_counts": {"demo": 2},
                "files": {"src/a.f90": "a", "src/quiet.f90": "b"},
                "diagnostics": {"known": {"file": "src/a.f90", "target": "demo", "line": 3, "column": 1,
                    "option": "-Wmaybe-uninitialized", "message": "x may be used uninitialized",
                    "category": "correctness-review"}},
                "counts": {"known": 1}, "category_counts": {"correctness-review": 1}}

    def test_known_risk_is_not_certified_as_resolved(self) -> None:
        observation = self.observation()
        result = compare(observation, make_baseline([observation]))
        self.assertEqual(result["status"], "passed")
        self.assertFalse(result["correctness_warnings_clear"])

    def test_new_warning_cannot_be_offset_by_a_removed_one(self) -> None:
        observation = self.observation()
        baseline = make_baseline([observation])
        changed = deepcopy(observation)
        changed["diagnostics"]["new"] = changed["diagnostics"].pop("known")
        changed["counts"] = {"new": 1}
        with self.assertRaisesRegex(ValueError, "New/increased"):
            compare(changed, baseline)
        changed = deepcopy(observation)
        changed["counts"]["known"] = 2
        with self.assertRaisesRegex(ValueError, "New/increased"):
            compare(changed, baseline)

    def test_missing_coverage_and_version_change_are_rejected(self) -> None:
        observation = self.observation()
        baseline = make_baseline([observation])
        for field, value in (("files", {"src/a.f90": "a"}), ("compilation_count", 1),
                             ("target_compilation_counts", {"another-target": 2}),
                             ("compiler_version", "15.4.0"), ("case", "absent")):
            changed = deepcopy(observation)
            changed[field] = value
            with self.subTest(field=field), self.assertRaises(ValueError):
                compare(changed, baseline)
        with self.assertRaisesRegex(ValueError, "schema"):
            compare(observation, {**baseline, "schema_version": 2})
        changed = deepcopy(observation)
        changed["case"] = "another"
        changed["files"]["src/a.f90"] = "modified"
        with self.assertRaisesRegex(ValueError, "Source changed"):
            make_baseline([observation, changed])

    def test_gnu16_patch_releases_still_enforce_the_same_budget(self) -> None:
        observation = {**self.observation(), "compiler_version": "16.2.0"}
        baseline = {**make_baseline([observation]), "compiler_series": "16.2"}
        server = {**observation, "compiler_version": "16.2.1"}
        self.assertEqual(compare(server, baseline)["status"], "passed")
        with self.assertRaisesRegex(ValueError, "New/increased"):
            compare({**server, "counts": {"known": 2}}, baseline)
        for version in ("15.2.1", "16.3.0"):
            with self.subTest(version=version), self.assertRaisesRegex(ValueError, "compiler version differs"):
                compare({**server, "compiler_version": version}, baseline)

    def test_warning_categories_keep_correctness_separate(self) -> None:
        for option, text in (("-Warray-bounds", "bad index"), ("", "INTENT mismatch in argument"),
                             ("-Wsurprising", "Array larger than limit")):
            self.assertEqual(category(option, text), "correctness-review")
        self.assertEqual(category("", "Fortran 2018 obsolescent feature: Labeled DO"), "obsolescent-standard")
        self.assertEqual(category("-Wunused-variable", "Unused x"), "general")

    @patch("warning_inventory.subprocess.check_output", return_value="15.3.0\n")
    def test_records_must_cover_current_commands_sources_and_objects(self, _version) -> None:
        with tempfile.TemporaryDirectory(prefix="warning test ") as temp:
            source = Path(temp) / "source"
            build = Path(temp) / "build"
            build.mkdir(parents=True)
            source.mkdir()
            path = source / "unit.f90"
            path.write_text("end\n")
            obj = build / "CMakeFiles/demo.dir/unit.f90.o"
            obj.parent.mkdir(parents=True)
            obj.write_bytes(b"object")
            flags = ["-std=f2018", "-pedantic-errors", "-Wall", "-Wextra", "-Werror=implicit-interface",
                     "-Werror=implicit-procedure", "-O2"]
            command = ["/compiler/gfortran-15", *flags, "-o", str(obj), "-c", str(path)]
            filename, object_name, normalized = command_parts(command, build, source, build)
            self.assertIn("<build>/CMakeFiles/demo.dir/unit.f90.o", normalized)
            write_json(build / "f2018-features.json", {"profile": "f2018-audit", "serial": 0,
                       "mpi": 0, "csfg": 0, "openmp": 0})
            (build / "CMakeCache.txt").write_text(f"CMAKE_HOME_DIRECTORY:INTERNAL={source}\n"
                "CMAKE_Fortran_COMPILER:FILEPATH=/compiler/gfortran-15\n")
            commands = [{"directory": str(build), "file": str(path), "arguments": command}]
            (build / "compile_commands.json").write_text(json.dumps(commands))
            record = record_path(build, object_name)
            with self.assertRaisesRegex(ValueError, "Missing warning record"):
                inventory(build)
            write_json(record, {"source": filename, "object": object_name, "command": normalized,
                "source_sha256": digest(path), "object_sha256": digest(obj), "diagnostics": []})
            self.assertEqual(inventory(build)["counts"], {})
            path.write_text("! changed\nend\n")
            with self.assertRaisesRegex(ValueError, "Stale warning record"):
                inventory(build)
            path.write_text("end\n")
            obj.write_bytes(b"foreign object")
            with self.assertRaisesRegex(ValueError, "Stale warning record"):
                inventory(build)
            obj.write_bytes(b"object")
            # A configured Fortran input may be generated outside the source tree.
            generated = build / "src/apps/spin-angular/common/angular_staging_config.f90"
            generated.parent.mkdir(parents=True)
            generated.write_text("end\n")
            command[-1] = str(generated)
            filename, _, normalized = command_parts(command, build, source, build)
            self.assertEqual(filename, "<build>/src/apps/spin-angular/common/angular_staging_config.f90")
            commands[0]["file"] = str(generated)
            (build / "compile_commands.json").write_text(json.dumps(commands))
            write_json(record, {"source": filename, "object": object_name, "command": normalized,
                "source_sha256": digest(generated), "object_sha256": digest(obj), "diagnostics": []})
            self.assertEqual(inventory(build)["files"], {filename: digest(generated)})
            generated.write_text("! changed\nend\n")
            with self.assertRaisesRegex(ValueError, "Stale warning record"):
                inventory(build)
            generated.write_text("end\n")
            commands[0]["arguments"].append("-g")
            (build / "compile_commands.json").write_text(json.dumps(commands))
            with self.assertRaisesRegex(ValueError, "Stale warning record"):
                inventory(build)


if __name__ == "__main__":
    unittest.main()

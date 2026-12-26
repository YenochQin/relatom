"""Negative checks for the acceptance gate; no Fortran calculations."""
import tempfile
import unittest
from pathlib import Path

from check import (
    check_commands,
    check_feature_commands,
    check_junit,
    check_roster,
    requirements,
)


class AcceptanceTests(unittest.TestCase):
    def test_roster_requires_each_configured_group(self) -> None:
        for features in (set(), {"serial"}, {"mpi"}, {"serial", "mpi"}):
            targets, tests = requirements(features)
            check_roster(features, targets, tests)
            with self.assertRaises(ValueError):
                check_roster(features, targets, tests - {"core_quadrature"})
            with self.assertRaises(ValueError):
                check_roster(features, targets - {"relatom_base"}, tests)

    def test_mcdhf_source_checks_are_required_even_without_app_targets(self) -> None:
        targets, tests = requirements(set())
        for name in ("f2018_mcdhf_source_layout", "f2018_mcdhf_source_rejections"):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, name):
                check_roster(set(), targets, tests - {name})

    def test_disabled_targets_and_empty_tests_are_rejected(self) -> None:
        targets, tests = requirements(set())
        with self.assertRaises(ValueError):
            check_roster(set(), targets | {"mcdhf_mpi"}, tests)
        with self.assertRaises(ValueError):
            check_roster(set(), targets, set())

    def test_removed_csfg_feature_is_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, "CSFG support has been removed"):
            requirements({"serial", "mpi", "csfg"})
        with self.assertRaisesRegex(ValueError, "CSFG support has been removed"):
            check_feature_commands([], {"csfg": True})

    def test_every_compile_command_is_checked(self) -> None:
        compiler = Path("/compiler/gfortran-15")
        flags = ["-std=f2018", "-pedantic-errors", "-Wall", "-Wextra", "-Werror=implicit-interface",
                 "-Werror=implicit-procedure", "-O0", "-g",
                 "-fcheck=all", "-fbacktrace", "-ffpe-trap=invalid,zero,overflow"]
        good = {"file": "source.f90", "arguments": [str(compiler), *flags]}
        check_commands([good], "f2018-check", compiler)
        for bad_flag in ("-fallow-argument-mismatch", "-fno-automatic", "-std=legacy", "-O3",
                         "-ffast-math", "-fdefault-integer-8", "-Wno-implicit-interface",
                         "-fcheck=none", "-ffpe-trap=none", "-w"):
            with self.subTest(flag=bad_flag), self.assertRaises(ValueError):
                check_commands([good, {**good, "arguments": [*good["arguments"], bad_flag]}], "f2018-check", compiler)
        with self.assertRaises(ValueError):
            check_commands([{**good, "arguments": [str(compiler), "-std=f2018"]}], "f2018-check", compiler)
        with self.assertRaises(ValueError):
            check_commands([{**good, "arguments": ["/compiler/gfortran-16", *flags]}], "f2018-check", compiler)

    def test_openmp_commands_match_the_feature(self) -> None:
        command = {"file": "convert.f90", "arguments": ["gfortran-15", "-fopenmp", "-c", "convert.f90",
                   "-o", "CMakeFiles/jj2lsj_conversion.dir/convert.f90.o"]}
        check_feature_commands([command], {"openmp": True})
        with self.assertRaises(ValueError):
            check_feature_commands([command], {"openmp": False})
        serial = {**command, "arguments": [arg for arg in command["arguments"] if arg != "-fopenmp"]}
        check_feature_commands([serial], {"openmp": False})
        with self.assertRaises(ValueError):
            check_feature_commands([serial], {"openmp": True})

    def test_skips_failures_missing_and_duplicate_results_fail(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "tests.xml"
            path.write_text('<testsuite><testcase name="a"/></testsuite>')
            self.assertEqual(check_junit(path, {"a"}), {"a": "passed"})
            for content in ('<testcase name="a"><skipped/></testcase>',
                            '<testcase name="a"><failure/></testcase>', '',
                            '<testcase name="a"/><testcase name="a"/>'):
                path.write_text(f"<testsuite>{content}</testsuite>")
                with self.assertRaises(ValueError):
                    check_junit(path, {"a"})

    def test_openmp_does_not_leak_into_angular_or_shared_libraries(self) -> None:
        for target in ("spin-angular", "spin-angular_mpi", "core", "relatom_base", "spin_angular"):
            command = {"file": "source.f90", "arguments": ["gfortran-15", "-fopenmp", "-c", "source.f90",
                       "-o", f"CMakeFiles/{target}.dir/source.f90.o"]}
            with self.subTest(target=target), self.assertRaises(ValueError):
                check_feature_commands([command], {"openmp": True})

    def test_minimal_production_flags_and_csfg_boundary(self) -> None:
        compiler = Path("/compiler/gfortran-15")
        command = {"file": "source.f90", "arguments": [str(compiler), "-O2"]}
        check_commands([command], "f2018-release", compiler)
        with self.assertRaises(ValueError):
            check_commands([command], "f2018-audit", compiler)
        with self.assertRaises(ValueError):
            check_commands([command], "legacy", compiler)
        leaked = {**command, "file": "/src/apps/rmcdhf90_csfg_mpi/getaldwt.f90"}
        with self.assertRaisesRegex(ValueError, "CSFG source leaked"):
            check_feature_commands([leaked], {"openmp": False, "csfg": False})


if __name__ == "__main__":
    unittest.main()

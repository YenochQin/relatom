"""Exercise the MCDHF source checks on disposable source and build trees."""

import json
import shutil
import tempfile
import unittest
from pathlib import Path

from check_source_layout import LayoutError, check_layout

REFERENCE = Path(__file__).resolve().parents[2] / "docs/reference"


class SourceLayoutTests(unittest.TestCase):
    def setUp(self) -> None:
        temp = tempfile.TemporaryDirectory(prefix="mcdhf-layout-")
        self.addCleanup(temp.cleanup)
        self.source = Path(temp.name) / "source"
        self.build = Path(temp.name) / "build"
        self.build.mkdir()
        self.reference = self.source / "docs/reference"
        self.reference.mkdir(parents=True)
        for name in ("rmcdhf_upstream_snapshot.json", "rmcdhf_f2018_compatibility.json"):
            shutil.copyfile(REFERENCE / name, self.reference / name)

        self.common = self.source / "src/apps/mcdhf/common"
        self.serial = self.source / "src/apps/mcdhf/serial"
        self.mpi = self.source / "src/apps/mcdhf/mpi"
        for folder in (self.common, self.serial, self.mpi):
            folder.mkdir(parents=True)
        self.solver = self.common / "solve_radial_orbital.f90"
        self.solver.write_text("module solve_radial_orbital_interface\nend module\n")
        (self.serial / "rmcdhf_main.f90").write_text("program rmcdhf_main\nend program\n")
        (self.mpi / "rmcdhf_mpi_main.f90").write_text("program rmcdhf_mpi_main\nend program\n")
        self.configure()
        check_layout(self.source, self.build)

    def configure(self, *extra: tuple[str, Path], serial: bool = True, mpi: bool = True) -> None:
        targets = {"rmcdhf_common": self.common}
        if serial:
            targets["mcdhf"] = self.serial
        if mpi:
            targets["mcdhf_mpi"] = self.mpi
        (self.build / "f2018-targets.txt").write_text("".join(name + "\n" for name in targets))
        (self.build / "f2018-features.json").write_text(json.dumps({"serial": serial, "mpi": mpi}))
        sources = [(name, path) for name, folder in targets.items() for path in folder.glob("*.f90")]
        commands = [
            {
                "directory": str(self.build),
                "file": str(path),
                "output": f"src/CMakeFiles/{name}.dir/{path.name}.o",
            }
            for name, path in [*sources, *extra]
        ]
        (self.build / "compile_commands.json").write_text(json.dumps(commands))

    def test_changed_import_record(self) -> None:
        for name in ("rmcdhf_upstream_snapshot.json", "rmcdhf_f2018_compatibility.json"):
            with self.subTest(name=name):
                record = self.reference / name
                record.write_bytes(record.read_bytes() + b"\n")
                with self.assertRaisesRegex(LayoutError, f"import record.*{name}"):
                    check_layout(self.source, self.build)
                shutil.copyfile(REFERENCE / name, record)

    def test_retired_program(self) -> None:
        for parent, variant in (
            ("appl", "rmcdhf90_mem"),
            ("apps", "rmcdhf_orbopt_mpi"),
            ("apps", "rmcdhf_mem_strict_mpi"),
            ("apps", "rmcdhf_mem_diag_mpi"),
        ):
            with self.subTest(variant=variant):
                folder = self.source / "src" / parent / variant
                folder.mkdir(parents=True)
                with self.assertRaisesRegex(LayoutError, f"Retired.*{variant}"):
                    check_layout(self.source, self.build)
                folder.rmdir()

    def test_diagnostic_target_requires_its_own_entry_point(self) -> None:
        entry = self.source / "src/diagnostics/apps/mcdhf/serial/rmcdhf_main.f90"
        entry.parent.mkdir(parents=True)
        entry.write_text("program probe\nend program\n")
        for candidate in (self.serial / "rmcdhf_main.f90", entry):
            self.configure(("mcdhf_diag", candidate))
            with (self.build / "f2018-targets.txt").open("a") as stream:
                stream.write("mcdhf_diag\n")
            if candidate == entry:
                check_layout(self.source, self.build)
            else:
                with self.assertRaisesRegex(LayoutError, "Missing diagnostic entry point"):
                    check_layout(self.source, self.build)

    def test_retired_build_target(self) -> None:
        with (self.build / "f2018-targets.txt").open("a") as stream:
            stream.write("rmcdhf_mem_diag_mpi\n")
        with self.assertRaisesRegex(LayoutError, "Retired.*rmcdhf_mem_diag_mpi"):
            check_layout(self.source, self.build)

    def test_normal_edits_and_independent_app_sources(self) -> None:
        self.solver.write_text("module solve_radial_orbital_interface\ninteger :: iterations\nend module\n")
        for folder in (self.serial, self.mpi):
            (folder / "connect_mcp_files.f90").write_text("module connect_mcp_files_interface\nend module\n")
        self.configure()
        check_layout(self.source, self.build)

    def test_restored_shared_copy(self) -> None:
        for folder, name in ((self.serial, self.solver.name), (self.mpi, "renamed.F90")):
            with self.subTest(name=name):
                copy = folder / name
                copy.write_text(self.solver.read_text().upper())
                with self.assertRaisesRegex(LayoutError, f"Shared.*{name}"):
                    check_layout(self.source, self.build)
                copy.unlink()

    def test_shared_implementation_moved_back_to_app(self) -> None:
        self.solver.rename(self.serial / self.solver.name)
        self.configure()
        with self.assertRaisesRegex(LayoutError, "Missing.*solve_radial_orbital"):
            check_layout(self.source, self.build)

    def test_selectable_solvers(self) -> None:
        for serial, mpi in ((True, False), (False, True), (False, False)):
            with self.subTest(serial=serial, mpi=mpi):
                self.configure(serial=serial, mpi=mpi)
                check_layout(self.source, self.build)

    def test_target_must_follow_feature_switch(self) -> None:
        for enabled in (True, False):
            with self.subTest(enabled=enabled):
                self.configure(mpi=enabled)
                (self.build / "f2018-features.json").write_text(
                    json.dumps({"serial": True, "mpi": not enabled})
                )
                with self.assertRaisesRegex(LayoutError, "target.*mcdhf_mpi"):
                    check_layout(self.source, self.build)

    def test_unregistered_source(self) -> None:
        (self.common / "new_term.f90").write_text("module new_term\nend module\n")
        with self.assertRaisesRegex(LayoutError, "not compiled.*new_term"):
            check_layout(self.source, self.build)
        self.configure()
        check_layout(self.source, self.build)

    def test_wrong_source_in_solver_target(self) -> None:
        self.configure(("mcdhf", self.solver))
        with self.assertRaisesRegex(LayoutError, "unexpected source.*solve_radial_orbital"):
            check_layout(self.source, self.build)

    def test_unrelated_generated_file_and_test_reuse(self) -> None:
        self.configure(
            ("rangular_support", self.build / "angular_staging_config.f90"),
            ("test.solver", self.solver),
        )
        check_layout(self.source, self.build)

    def test_two_app_copies_after_shared_module_is_removed(self) -> None:
        shared = self.common / "radial_update.f90"
        shared.write_text("module radial_update\nend module\n")
        self.configure()
        check_layout(self.source, self.build)

        shared.rename(self.serial / "local_update.f90")
        (self.mpi / "mpi_update.f90").write_text("MODULE RADIAL_UPDATE ! former shared module\nEND MODULE\n")
        self.configure()
        with self.assertRaisesRegex(LayoutError, "Unreviewed serial/MPI.*radial_update"):
            check_layout(self.source, self.build)


if __name__ == "__main__":
    unittest.main()

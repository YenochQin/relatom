"""Exercise each transition subdirectory's install entry against an older layout."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main(cmake: str, ar: str, build: Path, common: Path, serial_enabled: bool) -> None:
    readers = ("load_initial_lsj_labels_interface.mod", "load_final_lsj_labels_interface.mod")
    obsolete_modules = (*readers, "write_lsj_transition_probability_interface.mod")
    writer = "transition_line_report.mod"
    retired_arrays = ("coefficient", "label", "matrix")
    old_common_modules = (
        *obsolete_modules, "transition_lsj_probability.mod", "transition_input_summary.mod",
        *(f"resize_transition_{kind}_arrays_interface.mod" for kind in retired_arrays),
    )
    entries = ("common", "serial") if serial_enabled else ("common",)
    for entry in entries:
        with tempfile.TemporaryDirectory(dir=Path.cwd()) as directory:
            prefix = Path(directory)
            lib = prefix / "lib"
            former = lib / "transition_serial"
            former.mkdir(parents=True)
            serial_archive = lib / common.name.replace("transition_common", "transition_serial")
            # The old serial archive owned the LSJ readers and the text level report.
            legacy_member = prefix / "load_initial_lsj_labels.f90.o"
            legacy_member.write_bytes(b"retired member")
            subprocess.run([ar, "rc", str(serial_archive), str(legacy_member)], check=True)
            if serial_enabled:
                archive_time = (common.parent / serial_archive.name).stat().st_mtime_ns
                os.utime(serial_archive, ns=(archive_time, archive_time))
            for retired in (*obsolete_modules, "write_transition_level_energies_interface.mod"):
                (former / retired).write_bytes(b"retired interface")
            keep = former / "unrelated.mod"
            keep.write_bytes(b"keep")
            install = [cmake, "--install", str(build / "src/apps/transition" / entry), "--prefix", directory]
            if not serial_enabled:
                rejected = subprocess.run(install, capture_output=True, text=True)
                assert rejected.returncode and "GRASP_BUILD_SERIAL_APPS=ON" in rejected.stderr
                assert all((former / name).is_file() for name in obsolete_modules)
                assert not (lib / common.name).exists()
                serial_archive.unlink()
            # A partial prior install may already have left a stale common interface.
            current = lib / "transition_common" / writer
            current.parent.mkdir()
            for retired in old_common_modules:
                (current.parent / retired).write_bytes(b"retired interface")
            current.write_bytes(b"stale interface")
            provider = build / "modules/transition_common" / current.name
            stamp = provider.stat().st_mtime_ns
            os.utime(current, ns=(stamp, stamp))
            subprocess.run(install, check=True)
            assert current.read_bytes() == provider.read_bytes()
            assert all(not (current.parent / name).exists() for name in old_common_modules)
            assert keep.read_bytes() == b"keep"
            assert (lib / common.name).is_file()
            assert all(not (former / name).exists() for name in (*obsolete_modules, "write_transition_level_energies_interface.mod"))
            if serial_enabled:
                members = subprocess.check_output([ar, "t", serial_archive], text=True)
                assert "read_transition_options.f90.o" in members
                assert legacy_member.name not in members
                assert "write_transition_level_energies.f90.o" not in members
            members = subprocess.check_output([ar, "t", lib / common.name], text=True)
            assert "transition_line_report.f90.o" in members
            assert all(f"resize_transition_{kind}_arrays.f90.o" not in members for kind in retired_arrays)
            assert "transition_lsj_probability.f90.o" not in members


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], Path(sys.argv[3]), Path(sys.argv[4]), sys.argv[5] == "1")

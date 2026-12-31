"""Build a legacy application with installed-layout modules and archives."""
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile


def check(app: str, executable: str, make: str, modules: Path, archives: Path, reader: Path, fc: str, mpifc: str, lapack: str) -> None:
    lib = Path(__file__).resolve().parents[1] / "src/lib"
    original = lib.parent / "apps" / app
    # Both serial transition drivers share a directory and have separate Make rules.
    phase = executable == "transition_phase"
    makefile = "Makefile.phase" if phase else "Makefile"
    config_name = "BUILDCONF.phase.sh" if phase else "BUILDCONF.sh"
    # Regeneration must keep every application source that CMake compiles.
    build_config = (original / config_name).read_text()
    assert f"EXE={executable}\n" in build_config
    config = build_config.split('FILES="', 1)[1].split('"', 1)[0]
    sources = re.sub(r"#[^\n]*", "", config).split()
    cmake = (original / "CMakeLists.txt").read_text()
    definition = re.search(rf"add_executable\({re.escape(executable)}\s+([^)]+)\)", cmake)
    assert definition, executable
    cmake_sources = re.findall(r"\b\w+\.f90\b", definition[1])
    assert sources == cmake_sources, (app, sources, cmake_sources)
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temporary:
        root = Path(temporary)
        src = root / "src/apps" / app
        src.mkdir(parents=True)
        (root / "src/lib").symlink_to(lib)
        common = original.parent / "common"
        if common.is_dir():
            (src.parent / "common").symlink_to(common, target_is_directory=True)
        for filename in [makefile, *sources]:
            shutil.copyfile(original / filename, src / filename)
        installed = root / "prefix/lib"
        installed.mkdir(parents=True)
        for directory in modules.iterdir():
            if directory.is_dir() and not directory.name.startswith(("observed","test.","csf_text_oracle")):
                (installed / directory.name).symlink_to(directory)
        for archive in archives.glob("*.a"):
            if "_observed" not in archive.name and archive.name != "libcsf_descriptor.a":
                (installed / archive.name).symlink_to(archive)
        # An imported reader can live outside the Fortran archive directory.
        (installed / "libcsf_descriptor.a").symlink_to(reader.resolve(strict=True))

        retired = {
            "spin-angular": ("configure_debug_output_interface",),
            "spin-angular_mpi": ("configure_debug_output_interface", "configure_debug_output_mpi_interface"),
            "biorthtransform_mpi": ("sort_biorthogonal_mcp_interface", "invert_dense_submatrix_interface",
                                    "build_subshell_transformation_matrix_interface"),
            "transition_mpi": (
                "sort_transition_angular_coefficients_interface", "transition_lsj_probability",
                "resize_transition_coefficient_arrays_interface", "resize_transition_label_arrays_interface",
                "resize_transition_matrix_arrays_interface",
            ),
        }
        command = [make, "-f", makefile, "-j4", f"GRASP={installed.parent}", f"FC={fc}", f"FC_MPI={mpifc}", f"LAPACK_LIBS={lapack}"]
        subprocess.run(command, cwd=src, check=True)
        if executable in retired:
            marker = src / "unrelated.mod"
            marker.write_bytes(b"keep")
            for name in retired[executable]:
                (src / f"{name}.mod").write_bytes(b"obsolete module")
            subprocess.run(command, cwd=src, check=True)
            assert all(not (src / f"{name}.mod").exists() for name in retired[executable])
            assert marker.read_bytes() == b"keep"
        assert (installed.parent / "bin" / executable).is_file()
        subprocess.run([*command, "-q"], cwd=src, check=True)


if __name__ == "__main__":
    app, executable, make, modules, archives, reader, fc, mpifc, lapack = sys.argv[1:]
    version = subprocess.run([make, "--version"], capture_output=True, text=True)
    if "GNU Make" not in version.stdout:
        sys.exit(77)
    check(app, executable, make, Path(modules), Path(archives), Path(reader), fc, mpifc, lapack)

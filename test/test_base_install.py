"""Upgrade the old library names in a disposable prefix and link an external Fortran caller."""

import subprocess
import sys
import tempfile
from pathlib import Path


def check(cmake: str, build: Path, compiler: str) -> None:
    with tempfile.TemporaryDirectory(dir=Path.cwd()) as temp:
        work = Path(temp)
        prefix = work / "install"
        lib = prefix / "lib"
        retired = {
            "grasp_shared": [
                "grasp_parameters",
                "scf_stopping",
                "active_symmetry_block",
            ],
            "wavefunction_quality": [
                "radial_equation_defects",
                "quality_report_format",
            ],
        }
        for name, modules in retired.items():
            directory = lib / name
            directory.mkdir(parents=True)
            (lib / f"lib{name}.a").write_bytes(b"old archive")
            for module in [*modules, "unrelated"]:
                (directory / f"{module}.mod").write_bytes(b"old interface")
        retired_runtime = {
            "core": ("yes_no_input", "memory_ledger", "radial_ascii_plot", "solver_profile", "physical_constants",
                     "physical_constants_initialization"),
            "rmcdhf_common": ("radial_equation_defects", "scf_snapshot", "scf_diagnostics"),
            "jj2lsj_conversion": ("jj2lsj_profile",),
            "biorthogonal_common": ("biorthogonal_profile",),
            "angular_runtime": (
                "angular_solver_input", "closed_shell_mcp", "mcp_coefficient_output", "breit_angular_coefficient_buffer",
            ),
            "angular_mpi_runtime": ("mpi_calculation_state", "mpi_mcp_calculation_input"),
        }
        stale = []
        for target, names in retired_runtime.items():
            if not (build / "modules" / target).is_dir():
                continue
            (lib / target).mkdir()
            for name in names:
                path = lib / target / f"{name}.mod"
                path.write_bytes(b"old collector")
                stale.append(path)
        subprocess.run(
            [cmake, "--install", build, "--prefix", prefix],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        assert not any(path.exists() for path in stale)
        assert not (prefix / "bin/diagnostics").exists()
        assert not list((prefix / "bin").glob("*_diag*"))
        assert not list(lib.glob("*_observed*"))
        assert not list(lib.glob("test.*"))
        assert not (lib / "csf_text_oracle").exists()
        assert not list(lib.glob("*/debug_output_settings.mod"))
        for name, modules in retired.items():
            assert not (lib / f"lib{name}.a").exists()
            assert all(
                not (lib / name / f"{module}.mod").exists() for module in modules
            )
            assert (lib / name / "unrelated.mod").read_bytes() == b"old interface"
        for module, owner in (
            ("grasp_parameters", "relatom_base"),
            ("physical_constants", "relatom_base"),
            ("mathematical_constants", "relatom_base"),
            ("atomic_unit_conversions", "relatom_base"),
            ("relativistic_parameters", "relatom_base"),
            ("radial_status", "core"),
            ("scf_stopping", "rmcdhf_common"),
            ("radial_trial_steps", "rmcdhf_common"),
            ("breit_frequency_scale", "rci_common"),
            ("transition_matrix_workspace", "transition_common"),
            ("biorthogonal_subshell_layout", "biorthogonal_common"),
            ("jj_tensor_coupling_tables", "spin_angular"),
        ):
            assert list(lib.glob(f"*/{module}.mod")) == [
                lib / owner / f"{module}.mod"
            ], module
        (work / "consumer.f90").write_text("""program consumer
    use iso_fortran_env, only: real64
    use radial_wavefunctions, only: current_radial_orbitals, allocate_radial_orbital_set
    use grasp_parameters, only: max_radial_points
    use physical_constants, only: vacuum_speed_of_light_au
    use mathematical_constants, only: pi
    use atomic_unit_conversions, only: hartree_to_wavenumber_cm
    use relativistic_parameters, only: initialize_relativity, relativity
    use radial_status, only: match_problem
    use scf_stopping, only: scf_energy_test, energy_passed
    implicit none (type, external)
    integer :: status
    real(real64), parameter :: reference(2) = [pi, vacuum_speed_of_light_au]
    if (any(abs(reference-[acos(-1.0_real64), 137.035999139_real64]) > 0)) error stop "constants"
    if (abs(hartree_to_wavenumber_cm-219474.63137016_real64) > 0) error stop "conversion"
    call initialize_relativity(2.0_real64)
    if (abs(relativity%inverse_speed_of_light_au()-0.5_real64) > 0) error stop "light speed"
    call allocate_radial_orbital_set(current_radial_orbitals, 1, status)
    if (status /= 0) error stop "allocation"
    if (size(current_radial_orbitals%large_components,1) /= max_radial_points) error stop "capacity"
    if (match_problem(0,12) /= "no_sign_change") error stop "matching"
    if (scf_energy_test(2,1.0_real64,1.0_real64,1.e-8_real64) /= energy_passed) error stop "stopping"
end program consumer
""")
        subprocess.run(
            [
                compiler,
                f"-I{lib}/relatom_base",
                f"-I{lib}/core",
                f"-I{lib}/rmcdhf_common",
                "consumer.f90",
                f"-L{lib}",
                "-lrmcdhf_common",
                "-lcore",
                "-lrelatom_base",
                "-o",
                "consumer",
            ],
            cwd=work,
            check=True,
        )
        subprocess.run([work / "consumer"], cwd=work, check=True)


if __name__ == "__main__":
    check(sys.argv[1], Path(sys.argv[2]).resolve(), sys.argv[3])

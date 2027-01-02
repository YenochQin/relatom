"""Check production wavefunction procedure interfaces at alternate suite capacities."""

from __future__ import annotations

import re
import subprocess
import sys
import tempfile
from pathlib import Path

STATE_SOURCES = (
    "lib/relatom_base/cal_constants.f90",
    "lib/relatom_base/grasp_parameters.f90",
    "lib/relatom_base/radial_grid_state.f90",
    "lib/core/radial_potential.f90",
    "apps/mcdhf/common/scf_radial_potentials.f90",
    "lib/relatom_base/radial_quadrature_workspace.f90",
)

# Compile the production module procedures and their USE dependencies in order.
# The probe only needs their .mod files for procedure-pointer association.
PROCEDURE_SOURCES = (
    "lib/relatom_base/mathematical_constants.f90",
    "lib/relatom_base/physical_constants.f90",
    "lib/relatom_base/atomic_unit_conversions.f90",
    "lib/relatom_base/relativistic_parameters.f90",
    "lib/relatom_base/coulomb_parameters.f90",
    "lib/relatom_base/atomic_calculation_state.f90",
    "lib/relatom_base/orbital_csf_basis.f90",
    "apps/wfn-estimator/integrate_radial_tail.f90",
    "lib/relatom_base/radial_wavefunctions.f90",
    "lib/core/radial_equation_coefficients.f90",
    "lib/core/radial_difference_coefficients.f90",
    "lib/relatom_base/nuclear_model_parameters_state.f90",
    "lib/core/radial_status.f90",
    "lib/core/radial_dirac_coefficients.f90",
    "lib/relatom_base/blas_lapack_interfaces.f90",
    "lib/core/radial_origin_blocks.f90",
    "lib/core/radial_origin_solution.f90",
    "lib/core/radial_stepping_coefficients.f90",
    "apps/wfn-estimator/integrate_homogeneous_radial_segment.f90",
    "lib/relatom_base/input_error_handling.f90",
    "lib/relatom_base/calculation_file_units.f90",
    "lib/core/radial_node_count_settings.f90",
    "lib/core/radial_extrema.f90",
    "lib/core/radial_node_count.f90",
    "lib/core/radial_quadrature_weights.f90",
    "lib/core/radial_quadrature.f90",
    "apps/wfn-estimator/solve_homogeneous_radial_equation.f90",
    "apps/wfn-estimator/initial_orbital_selection.f90",
    "apps/wfn-estimator/initial_orbital_source.f90",
    "apps/wfn-estimator/estimate_thomas_fermi_orbitals.f90",
    "lib/core/weighted_radial_overlap.f90",
    "lib/core/orbital_samples.f90",
    "lib/core/radial_orbital_interpolation.f90",
    "lib/core/posix_services.f90",
    "lib/core/memory_arithmetic.f90",
    "lib/core/memory_budget.f90",
    "lib/core/binary_stream_codec.f90",
    "lib/core/binary_stream_publish.f90",
    "lib/core/binary_stream_io.f90",
    "lib/core/binary_stream_channel.f90",
    "lib/core/binary_stream_output.f90",
    "lib/core/binary_stream_writer.f90",
    "lib/core/radial_wavefunction_format.f90",
    "lib/core/radial_orbital_mapping.f90",
    "lib/core/orbital_projection_steps.f90",
    "lib/core/radial_orbital_orthogonalization.f90",
    "lib/core/radial_input_operations.f90",
    "apps/wfn-estimator/estimate_from_saved_orbitals.f90",
    "lib/core/terminal_output.f90",
    "apps/wfn-estimator/write_initial_wavefunction_summary.f90",
)


def main() -> None:
    compiler = sys.argv[1]
    suite = Path(__file__).resolve().parents[2]
    with tempfile.TemporaryDirectory(prefix="standard-grasp-capacity-") as temporary:
        work = Path(temporary)
        sources = [suite / "src" / source for source in STATE_SOURCES]
        capacities = work / sources[0].name
        text = sources[0].read_text()
        for name, original, replacement in (("max_radial_points", 590, 790), ("max_orbitals", 127, 149)):
            pattern = rf"^(\s*integer\s*,\s*parameter\s*::\s*{name}\s*=\s*){original}\b"
            text, count = re.subn(pattern, rf"\g<1>{replacement}", text, flags=re.IGNORECASE | re.MULTILINE)
            assert count == 1, f"alternate-capacity test expects one pristine {name} declaration"
        capacities.write_text(text)
        sources[0] = capacities

        flags = [compiler, "-std=f2018", "-fcheck=all"]
        result = subprocess.run(
            [*flags, "-fsyntax-only", *sources, *(suite / "src" / source for source in PROCEDURE_SOURCES)],
            cwd=work, capture_output=True, text=True, timeout=60, check=False,
        )
        assert result.returncode == 0, result.stderr
        for fixture in ["shared_grid_capacity.f90", "standard_grasp/interface_capacity.f90"]:
            binary = work / Path(fixture).stem
            result = subprocess.run(
                [*flags, *sources, suite / "test" / fixture, "-o", binary],
                cwd=work, capture_output=True, text=True, timeout=60, check=False,
            )
            assert result.returncode == 0, result.stderr
            subprocess.run([str(binary)], cwd=work, check=True, timeout=10)
        print("Ordinary GRASP radial/orbital interfaces: 790 / 800 / 149")


if __name__ == "__main__":
    main()

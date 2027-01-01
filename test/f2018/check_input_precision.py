"""Check the shared angular cutoff, historical EPS declarations and MPI environment helper."""
from __future__ import annotations

import argparse
import os
from pathlib import Path
import re
import subprocess
import tempfile


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("compiler")
    parser.add_argument("module_directory", type=Path)
    parser.add_argument("--baseline-ref")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[2]

    def source(relative: str, *historical_paths: str) -> str:
        if args.baseline_ref:
            for candidate in (relative, *historical_paths):
                command = ["git", "show", f"{args.baseline_ref}:{candidate}"]
                result = subprocess.run(command, cwd=root, capture_output=True, text=True)
                if result.returncode == 0:
                    return result.stdout
            raise ValueError(f"{relative} missing in baseline {args.baseline_ref}")
        return (root/relative).read_text()

    with tempfile.TemporaryDirectory(prefix="input-contract-") as temporary:
        work = Path(temporary)
        if not args.baseline_ref:
            # Generator and consumer share one parameter in the segmented layout.
            # Import the compiled constants to check both kind and exact value.
            path = work / "angular_cutoff.f90"
            path.write_text("""program angular_cutoff
    use iso_fortran_env, only: real64
    use angular_reader, only: angular_threshold
    use angular_screening, only: angular_convention
    use angular_screening, only: intermediate_cutoff, emission_cutoff, ci_angular_cutoff, hamiltonian_element_cutoff
    use numeric_constants, only: quasispin_tolerance, cg_denominator_guard, recurrence_weight_guard, occupation_bias
    use mcp_generation_options, only: angular_coefficient_cutoff
    implicit none (type, external)
    if (angular_convention /= 2) error stop "Final convention"
    if (kind(angular_threshold) /= real64 .or. kind(angular_coefficient_cutoff) /= real64) error stop "cutoff kind"
    if (angular_threshold /= 1.0e-12_real64 .or. angular_coefficient_cutoff /= angular_threshold) error stop "cutoff value"
    if (intermediate_cutoff /= 0.0_real64 .or. emission_cutoff /= 1.0e-12_real64) error stop "Final angular cutoff"
    if (ci_angular_cutoff /= 1.0e-12_real64 .or. hamiltonian_element_cutoff /= 1.0e-12_real64) error stop "CI cutoffs"
    if (any([quasispin_tolerance,cg_denominator_guard,recurrence_weight_guard,occupation_bias] /= 1.0e-8_real64)) &
        error stop "independent guards"
end program
""")
            binary = work / "angular_cutoff"
            modules = args.module_directory.resolve().parent
            subprocess.run(
                [args.compiler, "-std=f2018", "-fcheck=all", "-I" + str(modules / "angular_runtime"),
                 "-I" + str(modules / "rangular_support"), "-I" + str(modules / "relatom_base"),
                 str(path), "-o", str(binary)],
                check=True, cwd=work,
            )
            subprocess.run([str(binary)], check=True, cwd=work)
        variants = ("rmcdhf", "rmcdhf_mpi") if args.baseline_ref else ()
        for variant in variants:
            mode = "mpi" if variant.endswith("_mpi") else "serial"
            text = source(f"src/apps/mcdhf/{mode}/assemble_orbital_potential_coefficients.f90",
                          f"src/apps/{variant.removeprefix('r')}/assemble_orbital_potential_coefficients.f90",
                          f"src/apps/{variant}/assemble_orbital_potential_coefficients.f90",
                          f"src/apps/{variant}/setcof.f90", f"src/appl/{variant}/setcof.f90")
            statements = re.findall(r"^\s*real[^\n]*,\s*parameter\s*::\s*eps\s*=[^\n]+", text, re.I | re.M)
            assert len(statements) == 1
            declaration = statements[0]
            if args.baseline_ref:
                # Translate historical kind spellings before compiling the probe.
                declaration = re.sub(r"\b(real\s*\(\s*)(?:double|wp)(\s*\))", r"\g<1>real64\2", declaration, flags=re.I)
                declaration = re.sub(r"(?<=[0-9.])_(?:double|wp)\b", "_real64", declaration, flags=re.I)
            probe = ("program eps_contract\nuse, intrinsic :: iso_fortran_env, only: real64\nimplicit none (type, external)\n"
                     + declaration + "\nif (kind(eps) /= real64) error stop 'EPS does not use 64-bit reals'\n"
                     + "if (real(eps,real64) /= 1.0e-10_real64) error stop 'EPS value lost precision'\nend program\n")
            path = work/f"{variant}.f90"
            path.write_text(probe)
            binary = work/variant
            subprocess.run([args.compiler, "-std=f2018", "-fcheck=all", "-I"+str(args.module_directory.resolve()),
                            str(path), "-o", str(binary)], check=True, cwd=work, capture_output=True, text=True)
            result = subprocess.run([str(binary)], capture_output=True, text=True)
            assert result.returncode == 0, (variant, result.stdout+result.stderr)
            print(variant + ": working-precision EPS verified")

        # Current MPI jobs read mpi_tmp from TOML. f2018_cpath_io_mpi exercises
        # that path. Only historical CPATH revisions have an environment helper.
        if not args.baseline_ref:
            return
        text = source("src/lib/mpi/mpi_work_paths.f90", "src/lib/mpi90/cpath.f90")
        helper = re.search(
            r"^\s*function getenv_allocating\([^\n]+\n.*?^\s*end"
            r"(?:[ \t]+function(?:[ \t]+getenv_allocating)?)?[ \t]*$", text, re.M | re.S)
        assert helper
        # The contained helper is private to CPATH; compile its exact source
        # body, without changing production visibility or introducing a copy.
        program = """program environment_contract
implicit none
character(:), allocatable :: value
logical :: found
found = getenv_allocating('GRASP_IO_TEST_MISSING', value)
if (found .or. allocated(value)) error stop 'missing variable'
found = getenv_allocating('GRASP_IO_TEST_SHORT', value)
if (.not.found) error stop 'first allocation'
if (value /= 'a') error stop 'short value'
found = getenv_allocating('GRASP_IO_TEST_SHORT', value)
if (.not.found .or. value /= 'a') error stop 'same length'
found = getenv_allocating('GRASP_IO_TEST_LONG', value)
if (.not.found .or. value /= 'long path with spaces') error stop 'reallocation'
found = getenv_allocating('GRASP_IO_TEST_EMPTY', value)
if (.not.found .or. len(value) /= 0) error stop 'empty variable'
found = getenv_allocating('GRASP_IO_TEST_MISSING', value)
if (found .or. len(value) /= 0) error stop 'missing variable changed value'
print *, 'PASS CPATH environment helper'
contains
""" + helper[0] + "\nend program\n"
        path = work/"environment.f90"
        path.write_text(program)
        binary = work/"environment"
        subprocess.run([args.compiler, "-std=f2018", "-fcheck=all", "-fno-frontend-optimize", str(path), "-o", str(binary)],
                       check=True, cwd=work, capture_output=True, text=True)
        env = os.environ | {"GRASP_IO_TEST_SHORT": "a", "GRASP_IO_TEST_LONG": "long path with spaces", "GRASP_IO_TEST_EMPTY": ""}
        env.pop("GRASP_IO_TEST_MISSING", None)
        subprocess.run([str(binary)], env=env, check=True)


if __name__ == "__main__":
    main()

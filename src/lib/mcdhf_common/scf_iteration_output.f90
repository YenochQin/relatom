! Shared rank-zero report for the serial and MPI orbital updates.
module scf_iteration_output
    use, intrinsic :: iso_fortran_env, only: output_unit, real64
    implicit none (type, external)
    private
    public :: write_orbital_heading, write_orbital_update
contains
    subroutine write_orbital_heading()
        write (output_unit, "(a8,1x,a16,1x,a6,1x,a16,1x,a16,1x,a10)") &
            "Subshell", "Energy (hartree)", "Method", "Origin parameter", "Self-consistency", "Norm - 1"
        write (output_unit, "(9x,a16,1x,a13,1x,a10)") "Damping", "matching_grid", "last_grid"
    end subroutine write_orbital_heading

    subroutine write_orbital_update(orbital, norm_error, damping, matching_grid)
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels, orbital_energy_parameters
        use scf_iteration_state, only: radial_solution_methods, orbital_self_consistency_errors
        use radial_wavefunctions, only: current_radial_orbitals

        integer, intent(in) :: orbital, matching_grid
        real(real64), intent(in) :: norm_error, damping
        character(8) :: label

        write (label, "(i0,a)") orbital_principal_n(orbital), trim(orbital_symmetry_labels(orbital))
        write (output_unit, "(a8,1x,es16.7e3,1x,i6,1x,es16.3e3,1x,es16.2e3,1x,es10.2e3)") &
            adjustr(label), orbital_energy_parameters(orbital), radial_solution_methods(orbital), &
            current_radial_orbitals%origin_parameters(orbital), orbital_self_consistency_errors(orbital), norm_error
        write (output_unit, "(9x,f16.3,1x,i13,1x,i10)") damping, matching_grid, current_radial_orbitals%last_grid_index(orbital)
    end subroutine write_orbital_update
end module scf_iteration_output

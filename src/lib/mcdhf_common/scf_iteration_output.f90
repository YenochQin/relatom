! Shared rank-zero report for the serial and MPI orbital updates.
module scf_iteration_output
    use, intrinsic :: iso_fortran_env, only: output_unit, real64
    implicit none (type, external)
    private
    public :: write_orbital_heading, write_orbital_update
    public :: write_iteration_heading, write_average_energy
contains
    subroutine write_iteration_heading(iteration)
        use terminal_output, only: terminal_columns
        integer, intent(in) :: iteration

        write (output_unit, "(/,a)") repeat("=", terminal_columns)
        if (iteration < 1000) then
            write (output_unit, "(a,i3)") " Iteration number ", iteration
        else
            write (output_unit, "(a,i0)") " Iteration number ", iteration
        end if
    end subroutine write_iteration_heading

    subroutine write_average_energy(energy)
        real(real64), intent(in) :: energy

        write (output_unit, "(a,t32,a,es18.10e3,a)") "Average energy", "= ", energy, " Hartrees"
    end subroutine write_average_energy

    subroutine write_orbital_heading()
        write (output_unit, "(a5,1x,a15,2x,a4,2x,a11,1x,a10,1x,a10,3(1x,a5))") &
            "Orb. ", "Energy_(Eh)", "Meth", "Origin_par.", "SC_error", "Norm_-_1", "Damp", "Match", "Last"
    end subroutine write_orbital_heading

    subroutine write_orbital_update(orbital, norm_error, damping, matching_grid)
        use orbital_csf_basis, only: orbital_principal_n, orbital_symmetry_labels, orbital_energy_parameters
        use scf_iteration_state, only: radial_solution_methods, orbital_self_consistency_errors
        use radial_wavefunctions, only: current_radial_orbitals

        integer, intent(in) :: orbital, matching_grid
        real(real64), intent(in) :: norm_error, damping
        character(5) :: label

        write (label, "(i0,a)") orbital_principal_n(orbital), trim(orbital_symmetry_labels(orbital))
        write (output_unit, "(a5,1x,es15.7e3,2x,i4,2x,es11.3e3,2(1x,es10.2e3),1x,f5.3,2(1x,i5))") &
            label, orbital_energy_parameters(orbital), radial_solution_methods(orbital), &
            current_radial_orbitals%origin_parameters(orbital), orbital_self_consistency_errors(orbital), norm_error, &
            damping, matching_grid, current_radial_orbitals%last_grid_index(orbital)
    end subroutine write_orbital_update
end module scf_iteration_output

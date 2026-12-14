! Write the initial and final biorthogonal orbitals as separate RAD--WFN streams on the common grid.
module write_transformed_radial_wavefunctions_interface
    use input_error_handling, only: close_output
    implicit none (type, external)

    ! Module interface
    private
    public :: write_transformed_radial_wavefunctions
contains

    subroutine write_transformed_radial_wavefunctions(paths)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: output_unit
        use biorthogonal_orbital_sets, only: final_orbital_energy_parameters, initial_orbital_energy_parameters, &
            final_orbital_count, initial_orbital_count, final_orbital_principal_n, final_orbital_kappa, &
            initial_orbital_principal_n, initial_orbital_kappa
        use calculation_state_files, only: state_files
        use radial_grid_state, only: radial_grid, radial_point_count
        use radial_wavefunction_format, only: write_radial_orbital_set
        use radial_wavefunctions, only: radial_orbital_set, final_radial_orbitals, initial_radial_orbitals
        implicit none (type, external)

        ! Arguments and local declarations
        type(state_files), intent(in) :: paths(2)

        write (output_unit, "(a,t23,a,i0)") "initial_orbital_count", "= ", initial_orbital_count
        call write_orbitals(paths(1)%orbitals, initial_radial_orbitals, &
            initial_orbital_principal_n, initial_orbital_kappa, initial_orbital_energy_parameters)
        write (output_unit, "(a,t23,a,i0)") "final_orbital_count", "= ", final_orbital_count
        call write_orbitals(paths(2)%orbitals, final_radial_orbitals, &
            final_orbital_principal_n, final_orbital_kappa, final_orbital_energy_parameters)

    contains

        subroutine write_orbitals(path, orbitals, principal_n, kappa, energies)
            use input_error_handling, only: open_required_file
            use, intrinsic :: iso_fortran_env, only: real64
            character(*), intent(in) :: path
            type(radial_orbital_set), intent(in) :: orbitals
            integer, intent(in) :: principal_n(:), kappa(:)
            real(real64), intent(in) :: energies(:)
            integer :: wavefunction_output_unit

            call open_required_file(wavefunction_output_unit, path, &
                action="write", status="replace", access="stream", form="unformatted")
            call write_radial_orbital_set(wavefunction_output_unit, size(orbitals%last_grid_index), principal_n, kappa, &
                energies, orbitals%last_grid_index, orbitals%origin_parameters, orbitals%large_components, &
                orbitals%small_components, radial_grid(:radial_point_count))
            call close_output(wavefunction_output_unit, path)
        end subroutine write_orbitals
    end subroutine write_transformed_radial_wavefunctions
end module write_transformed_radial_wavefunctions_interface

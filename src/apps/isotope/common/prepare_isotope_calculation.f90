! Prepare the radial grid, nuclear potential, and orbitals after loading isotope data.
module prepare_isotope_calculation_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_isotope_calculation
contains

    subroutine prepare_isotope_calculation(state_name)
        use calculation_state_files, only: orbital_input_path
        use property_radial_grid, only: initialize_property_radial_grid
        use nuclear_coulomb_potential, only: calculate_nuclear_coulomb_potential
        use radial_wavefunction_input, only: read_radial_wavefunction_file
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_name

        call initialize_property_radial_grid
        ! Compute the radial nuclear Coulomb potential multiplied by -r.
        call calculate_nuclear_coulomb_potential
        ! Load the radial wavefunctions
        call read_radial_wavefunction_file (orbital_input_path(state_name))
        return
    end subroutine prepare_isotope_calculation
end module prepare_isotope_calculation_interface

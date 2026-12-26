module read_radial_density_input_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: read_radial_density_input
contains

    ! Initialize the property grid using the loaded nuclear data and read the radial wavefunctions.
    subroutine read_radial_density_input(state_name)
        use calculation_state_files, only: orbital_input_path
        use property_radial_grid, only: initialize_property_radial_grid
        use radial_wavefunction_input, only: read_radial_wavefunction_file
        implicit none (type, external)

        ! Arguments
        character(*), intent(in) :: state_name

        call initialize_property_radial_grid
        call read_radial_wavefunction_file (orbital_input_path(state_name))
        return
    end subroutine read_radial_density_input
end module read_radial_density_input_interface

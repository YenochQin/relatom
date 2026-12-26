! Write the initial radial orbital estimates in the Suite wavefunction format.
module write_initial_radial_wavefunctions_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_initial_radial_wavefunctions
contains

    subroutine write_initial_radial_wavefunctions(initial_wavefunction_path)
        ! Module dependencies
        use radial_wavefunction_format, only: write_radial_orbitals
        use radial_wavefunctions, only: current_radial_orbitals
        implicit none (type, external)

        ! Arguments
        character(len=*), intent(in) :: initial_wavefunction_path

        call write_radial_orbitals(initial_wavefunction_path)
        deallocate(current_radial_orbitals)
        return
    end subroutine write_initial_radial_wavefunctions
end module write_initial_radial_wavefunctions_interface

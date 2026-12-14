! Write the initial radial orbital estimates in the Suite wavefunction format.
module write_initial_radial_wavefunctions_interface
    use input_error_handling, only: close_output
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

        ! Local declarations
        integer :: wavefunction_output_unit, open_status

        open(newunit=wavefunction_output_unit, file=initial_wavefunction_path, status="replace", form="unformatted", &
            access="stream", action="write", iostat=open_status)
        if (open_status /= 0) error stop "Cannot create initial radial wavefunction: "//trim(initial_wavefunction_path)
        call write_radial_orbitals(wavefunction_output_unit)

        call close_output(wavefunction_output_unit, initial_wavefunction_path)
        deallocate(current_radial_orbitals)
        return
    end subroutine write_initial_radial_wavefunctions
end module write_initial_radial_wavefunctions_interface

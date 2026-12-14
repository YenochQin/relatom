! Save the optimized radial orbitals for subsequent CI and property calculations.
module write_scf_radial_wavefunctions_interface
    use input_error_handling, only: close_output
    implicit none (type, external)

    ! Module interface
    private
    public :: write_scf_radial_wavefunctions
contains

    subroutine write_scf_radial_wavefunctions(output_wavefunction_path)
        use input_error_handling, only: open_required_file
        ! Module dependencies
        use radial_wavefunction_format, only: write_radial_orbitals
        implicit none (type, external)

        ! Arguments and local declarations
        integer :: wavefunction_output_unit
        character , intent(in) :: output_wavefunction_path*(*)

        call open_required_file(wavefunction_output_unit, output_wavefunction_path, &
            action="write", status="replace", form="unformatted", access="stream")
        call write_radial_orbitals(wavefunction_output_unit)
        call close_output(wavefunction_output_unit, output_wavefunction_path)

        return
    end subroutine write_scf_radial_wavefunctions
end module write_scf_radial_wavefunctions_interface

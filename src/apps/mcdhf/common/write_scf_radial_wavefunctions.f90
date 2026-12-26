! Save the optimized radial orbitals for subsequent CI and property calculations.
module write_scf_radial_wavefunctions_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: write_scf_radial_wavefunctions
contains

    subroutine write_scf_radial_wavefunctions(output_wavefunction_path)
        ! Module dependencies
        use radial_wavefunction_format, only: write_radial_orbitals
        implicit none (type, external)

        character(*), intent(in) :: output_wavefunction_path

        call write_radial_orbitals(output_wavefunction_path)
    end subroutine write_scf_radial_wavefunctions
end module write_scf_radial_wavefunctions_interface

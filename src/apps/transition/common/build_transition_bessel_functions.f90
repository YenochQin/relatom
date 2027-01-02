module build_transition_bessel_functions_interface
    use iso_fortran_env, only: real64
    use transition_bessel_table, only: tabulate, scale_columns
    use transition_radial_factors, only: multipole_factors, prepare_multipole_factors
    implicit none (type, external)
    private
    public :: build_transition_bessel_functions
    interface build_transition_bessel_functions
        module procedure build_single_table, build_block_table
    end interface
contains
    subroutine build_single_table(radial_wave_number)
        real(real64), intent(in) :: radial_wave_number
        type(multipole_factors) :: factors

        call prepare_multipole_factors(factors)
        call build_block_table(radial_wave_number,factors)
    end subroutine

    subroutine build_block_table(radial_wave_number,factors)
        real(real64), intent(in) :: radial_wave_number
        type(multipole_factors), intent(in) :: factors

        call tabulate(radial_wave_number,factors)
        call scale_columns(factors)
    end subroutine
end module build_transition_bessel_functions_interface

module build_transition_bessel_functions_interface
    use iso_fortran_env, only: real64
    use transition_bessel_table, only: tabulate, scale_columns
    implicit none (type, external)
    private
    public :: build_transition_bessel_functions
contains
    subroutine build_transition_bessel_functions(radial_wave_number)
        real(real64), intent(in) :: radial_wave_number
        integer :: first_column,last_column

        call tabulate(radial_wave_number,first_column,last_column)
        call scale_columns(first_column,last_column)
    end subroutine
end module build_transition_bessel_functions_interface

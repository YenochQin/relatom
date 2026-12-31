module build_transition_bessel_functions_interface
    use iso_fortran_env, only: real64
    use transition_bessel_table, only: tabulate, scale_columns
    use debug_output_settings, only: angular_debug_unit, ensure_debug_output, rmcdhf_debug_flags
    use transition_bessel_workspace, only: transition_spherical_bessel_values
    use transition_matrix_workspace, only: transition_multipole_rank
    use radial_grid_state, only: radial_point_count
    implicit none (type, external)
    private
    public :: build_transition_bessel_functions
contains
    subroutine build_transition_bessel_functions(radial_wave_number)
        real(real64), intent(in) :: radial_wave_number
        integer :: first_column,last_column
        integer :: bessel_output_column,bessel_output_order,trace_radial_index

        call tabulate(radial_wave_number,first_column,last_column)
        if (rmcdhf_debug_flags(16)) then
            do bessel_output_column = first_column, last_column
                bessel_output_order = transition_multipole_rank - 2 + bessel_output_column
                call ensure_debug_output()
                write (angular_debug_unit, '(/," Bessel function of order ",i3,/(7es18.10e3))') &
                    bessel_output_order, (transition_spherical_bessel_values(trace_radial_index,bessel_output_column), &
                        trace_radial_index=1,radial_point_count)
            end do
        end if
        call scale_columns(first_column,last_column)
    end subroutine
end module build_transition_bessel_functions_interface

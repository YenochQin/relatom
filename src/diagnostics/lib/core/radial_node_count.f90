module radial_node_count
    use iso_fortran_env, only: real64, output_unit
    use grasp_parameters, only: max_radial_points
    use radial_extrema, only: radial_peaks,find_extrema,count_signs
    use radial_grid_state, only: radial_grid
    use debug_output_settings, only: trace_rank
    implicit none (type, external)
    private
    public :: count_radial_nodes
contains
    subroutine count_radial_nodes(radial_values,last_radial_index,node_count,first_extremum_sign)
        real(real64), intent(in) :: radial_values(max_radial_points)
        integer, intent(in) :: last_radial_index
        integer, intent(out) :: node_count
        real(real64), intent(out) :: first_extremum_sign
        type(radial_peaks) :: peaks
        integer :: sample_index
        integer, parameter :: node_count_trace_orbital_index = 0
        integer :: trace_status
        character(len=8) :: trace_setting
        logical, save :: trace_enabled = .false., trace_initialized = .false.
        if (.not. trace_initialized) then
            call get_environment_variable("GRASP_TRACE_COUNT", trace_setting, status=trace_status)
            trace_enabled = trace_status == 0 .and. (trace_setting(1:1) == "1" .or. trace_setting(1:1) == "y")
            trace_initialized = .true.
        end if
        call find_extrema(radial_values,last_radial_index,peaks)
        call count_signs(radial_values,peaks,node_count,first_extremum_sign)
        if (trace_enabled .and. last_radial_index > 300 .and. trace_rank == 0) then
            write (output_unit,"(A,I0,A,I0,A,ES16.8E3,A,ES16.8E3,A,I0)") "COUNT_TRACE orbital=", &
                node_count_trace_orbital_index, " last_radial_index=", last_radial_index, " peak_amplitude=", peaks%peak, &
                " extremum_cutoff=", peaks%cutoff, " node_count=", node_count
            write (output_unit,"(A,I0)") "COUNT_EXTREMA orbital=", node_count_trace_orbital_index
            do sample_index = 1, peaks%count
                if (peaks%indices(sample_index) > 0) then
                    write (output_unit,"(I0,A,I0,A,ES16.8E3,A,ES16.8E3)") &
                        sample_index, ",", peaks%indices(sample_index), ",", &
                        & radial_grid(peaks%indices(sample_index)), ",", &
                        & abs(radial_values(peaks%indices(sample_index)))
                end if
            end do
        end if
    end subroutine
end module radial_node_count

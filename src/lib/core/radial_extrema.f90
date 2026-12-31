! Samples and the cutoff used to count physically significant radial nodes.
module radial_extrema
    use iso_fortran_env, only: real64
    use grasp_parameters, only: max_radial_points
    use atomic_calculation_state, only: working_tolerance
    use radial_node_count_settings, only: relative_extremum_cutoff
    implicit none (type, external)
    private
    public :: find_extrema, count_signs

    type, public :: radial_peaks
        integer :: indices(max_radial_points)
        integer :: count
        real(real64) :: peak,cutoff
    end type
contains
    subroutine find_extrema(radial_values,last_radial_index,peaks)
        real(real64), intent(in) :: radial_values(max_radial_points)
        integer, intent(in) :: last_radial_index
        type(radial_peaks), intent(out) :: peaks
        integer :: sample_index,extremum_index,remaining_extrema
        real(real64) :: segment_max_amplitude,sample_amplitude,absolute_sign_sum,extremum_amplitude
        peaks%count = 1
        segment_max_amplitude = 0.0_real64
        peaks%indices(1) = 1
        peaks%peak = 0.0_real64
        do sample_index = 2, last_radial_index
            sample_amplitude = abs(radial_values(sample_index))
            absolute_sign_sum = abs(sign(1.0_real64,radial_values(sample_index))+sign(1.0_real64,radial_values(sample_index-1)))
            if (absolute_sign_sum <= working_tolerance) then
                peaks%count = peaks%count + 1
                peaks%indices(peaks%count) = 0
                segment_max_amplitude = 0.0_real64
            end if
            if (sample_amplitude > segment_max_amplitude) then
                segment_max_amplitude = sample_amplitude
                peaks%indices(peaks%count) = sample_index
            end if
            if (sample_amplitude <= peaks%peak) cycle
            peaks%peak = sample_amplitude
        end do
        extremum_index = 0
        ! Ignore segment extrema below the configured fraction of the sampled peak amplitude.
        peaks%cutoff = relative_extremum_cutoff*peaks%peak
        do
            extremum_index = extremum_index + 1
            if (extremum_index > peaks%count) exit
            if (peaks%indices(extremum_index) == 0) then
                extremum_amplitude = 0.0_real64
            else
                extremum_amplitude = abs(radial_values(peaks%indices(extremum_index)))
            end if
            if (extremum_amplitude < peaks%cutoff) then
                peaks%count = peaks%count - 1
                remaining_extrema = peaks%count - extremum_index
                peaks%indices(extremum_index:remaining_extrema+extremum_index) = &
                    & peaks%indices(extremum_index+1:remaining_extrema+1+extremum_index)
                extremum_index = extremum_index - 1
            end if
        end do
    end subroutine

    subroutine count_signs(radial_values,peaks,node_count,first_extremum_sign)
        real(real64), intent(in) :: radial_values(max_radial_points)
        type(radial_peaks), intent(in) :: peaks
        integer, intent(out) :: node_count
        real(real64), intent(out) :: first_extremum_sign
        integer :: sample_index
        real(real64) :: absolute_sign_sum
        ! Count sign changes between retained extrema so sub-threshold oscillations do not add nodes.
        node_count = 0
        do sample_index = 2, peaks%count
            absolute_sign_sum = abs(sign(1.0_real64,radial_values(peaks%indices(sample_index)))+sign(1.0_real64, &
                & radial_values(peaks%indices(sample_index-1))))
            if (absolute_sign_sum > working_tolerance) cycle
            node_count = node_count + 1
        end do
        first_extremum_sign = sign(1.0_real64,radial_values(peaks%indices(1)))
    end subroutine
end module radial_extrema

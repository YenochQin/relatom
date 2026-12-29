! Tabulate the radial Bessel functions for the selected transition multipole.
module build_transition_bessel_functions_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_transition_bessel_functions
contains

    ! Tabulate spherical Bessel functions at w*r, using the signed frequency divided by the working speed of light for w.
    ! Electric multipoles use orders L-1, L and L+1 in columns 1, 2 and 3. Magnetic multipoles use column 2.
    subroutine build_transition_bessel_functions(radial_wave_number)
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: int64, real64
        use transition_bessel_workspace, only: transition_spherical_bessel_values
        use debug_output_settings, only: rmcdhf_debug_flags
        use radial_grid_state, only: radial_point_count, radial_grid
        use transition_matrix_workspace, only: transition_multipole_type, transition_multipole_rank
        use atomic_calculation_state, only: speed_of_light_au, vacuum_speed_of_light_au
        implicit none (type, external)

        ! Arguments
        integer :: series_term_index, asymptotic_term_index
        real(real64) :: asymptotic_argument
        real(real64), intent(in) :: radial_wave_number

        ! Local declarations
        ! E9 needs j_10, whose series denominator 21!! exceeds int32.
        integer(int64) :: odd_factor_product
        integer :: first_column, last_column
        integer :: first_asymptotic_term, bessel_column, bessel_order, double_factorial_limit, &
            factor_index, asymptotic_start_index, radial_index, swap_sine_and_cosine, modnn4, &
            bessel_output_column, bessel_output_order, trace_radial_index
        real(real64) :: epsi, odd_double_factorial, radial_argument, series_factor, series_term, bessel_sum, ssn, scn, &
            sine_phase_term, cosine_phase_term, asymptotic_coefficient, previous_sine_term

        epsi = 1.0e-5_real64
        ! Leave inactive magnetic columns untouched, including in diagnostics.
        if (transition_multipole_type == 0) then
            first_column = 1
            last_column = 3
        else
            first_column = 2
            last_column = 2
        end if
        do bessel_column = first_column, last_column
            bessel_order = transition_multipole_rank - 2 + bessel_column
            double_factorial_limit = 2*bessel_order + 1
            odd_factor_product = 1_int64
            do factor_index = 1, double_factorial_limit, 2
                odd_factor_product = odd_factor_product*int(factor_index,int64)
            end do
            odd_double_factorial = real(odd_factor_product,real64)
            ! Use a past-the-end index when the series covers the entire grid.
            asymptotic_start_index = radial_point_count + 1
            transition_spherical_bessel_values(1,bessel_column) = merge(1.0_real64,0.0_real64,bessel_order == 0)
            do radial_index = 2, radial_point_count
                radial_argument = radial_wave_number*radial_grid(radial_index)
                series_factor = -radial_argument*radial_argument*0.5_real64
                series_term = 1.0_real64
                bessel_sum = 1.0_real64
                do series_term_index = 1, 4
                    series_term = series_term*series_factor/real(series_term_index*(2*(bessel_order + series_term_index) + 1), &
                        kind=real64)
                    bessel_sum = bessel_sum + series_term
                    if (abs(series_term) < abs(bessel_sum)*epsi) exit
                end do
                if (series_term_index > 4) then
                    asymptotic_start_index = radial_index
                    exit
                end if
                transition_spherical_bessel_values(radial_index,bessel_column) = bessel_sum*radial_argument**bessel_order/ &
                    odd_double_factorial
            end do
            ! Use the sine/cosine expansion beyond the power-series region.
            if (asymptotic_start_index <= radial_point_count) then
                swap_sine_and_cosine = 0
                ! MODULO maps order zero to case 4, giving j_0(x) = sin(x)/x.
                modnn4 = modulo(bessel_order - 1,4) + 1
                select case (modnn4)
                case default
                    ssn = -1.0_real64
                    scn = 1.0_real64
                    swap_sine_and_cosine = 1
                case (2)
                    ssn = -1.0_real64
                    scn = -1.0_real64
                case (3)
                    ssn = 1.0_real64
                    scn = -1.0_real64
                    swap_sine_and_cosine = 1
                case (4)
                    ssn = 1.0_real64
                    scn = 1.0_real64
                end select
                do radial_index = asymptotic_start_index, radial_point_count
                    asymptotic_argument = radial_wave_number*radial_grid(radial_index)
                    if (swap_sine_and_cosine <= 0) then
                        sine_phase_term = ssn*sin(asymptotic_argument)
                        cosine_phase_term = scn*cos(asymptotic_argument)
                    else
                        sine_phase_term = ssn*cos(asymptotic_argument)
                        cosine_phase_term = scn*sin(asymptotic_argument)
                    end if
                    asymptotic_term_index = -1
                    bessel_sum = 0.0_real64
                    asymptotic_term_index = asymptotic_term_index + 1
                    first_asymptotic_term = asymptotic_term_index
                    do asymptotic_term_index = first_asymptotic_term, bessel_order
                        if (asymptotic_term_index == 0) then
                            asymptotic_coefficient = 1.0_real64/asymptotic_argument
                        else
                            asymptotic_coefficient = asymptotic_coefficient*real((bessel_order + asymptotic_term_index)* &
                                (bessel_order - asymptotic_term_index + 1), kind=real64)/real(2*asymptotic_term_index, &
                                    kind=real64)/asymptotic_argument
                        end if
                        bessel_sum = bessel_sum + asymptotic_coefficient*sine_phase_term
                        previous_sine_term = sine_phase_term
                        sine_phase_term = cosine_phase_term
                        cosine_phase_term = -previous_sine_term
                    end do
                    transition_spherical_bessel_values(radial_index,bessel_column) = bessel_sum
                end do
            end if
        end do
        if (rmcdhf_debug_flags(16)) then
            do bessel_output_column = first_column, last_column
                bessel_output_order = transition_multipole_rank - 2 + bessel_output_column
                call ensure_debug_output()
                write (angular_debug_unit, '(/," Bessel function of order ",i3,/(7es18.10e3))') &
                    bessel_output_order, (transition_spherical_bessel_values(trace_radial_index,bessel_output_column), &
                        trace_radial_index=1,radial_point_count)
            end do
        end if
        ! Apply the working-to-vacuum speed-of-light ratio raised to each order.
        do bessel_output_column = first_column, last_column
            bessel_output_order = transition_multipole_rank - 2 + bessel_output_column
            transition_spherical_bessel_values(:radial_point_count,bessel_output_column) = &
                transition_spherical_bessel_values(:radial_point_count,bessel_output_column)* &
                    (speed_of_light_au/vacuum_speed_of_light_au)**bessel_output_order
        end do

        return
    end subroutine build_transition_bessel_functions
end module build_transition_bessel_functions_interface

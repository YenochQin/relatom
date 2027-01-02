module transition_bessel_table
    use transition_radial_factors, only: multipole_factors, odd_double_factorial, series_terms
    implicit none (type, external)
    private
    public :: tabulate, scale_columns
contains
    ! Tabulate spherical Bessel functions at w*r, using the signed frequency divided by the working speed of light for w.
    ! Electric multipoles use orders L-1, L and L+1 in columns 1, 2 and 3. Magnetic multipoles use column 2.
    subroutine tabulate(radial_wave_number,factors)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use transition_bessel_workspace, only: transition_spherical_bessel_values
        use radial_grid_state, only: radial_point_count, radial_grid
        implicit none (type, external)

        real(real64), intent(in) :: radial_wave_number
        type(multipole_factors), intent(in) :: factors
        integer :: series_term_index, asymptotic_term_index, bessel_column, bessel_order, &
            asymptotic_start_index, radial_index, swap_sine_and_cosine, modnn4
        real(real64), parameter :: epsi = 1.0e-5_real64
        real(real64) :: asymptotic_argument, radial_argument, series_factor, series_term, bessel_sum, ssn, scn, &
            sine_phase_term, cosine_phase_term, asymptotic_coefficient, previous_sine_term

        ! Leave inactive magnetic columns untouched.
        do bessel_column = factors%first_column,factors%last_column
            bessel_order = factors%rank - 2 + bessel_column
            ! Use a past-the-end index when the series covers the entire grid.
            asymptotic_start_index = radial_point_count + 1
            transition_spherical_bessel_values(1,bessel_column) = merge(1.0_real64,0.0_real64,bessel_order == 0)
            do radial_index = 2, radial_point_count
                radial_argument = radial_wave_number*radial_grid(radial_index)
                series_factor = -radial_argument*radial_argument*0.5_real64
                series_term = 1.0_real64
                bessel_sum = 1.0_real64
                do series_term_index = 1,series_terms
                    ! Keep the division before the convergence decision.
                    series_term = series_term*series_factor/factors%series_denominator(series_term_index,bessel_column)
                    bessel_sum = bessel_sum + series_term
                    if (abs(series_term) < abs(bessel_sum)*epsi) exit
                end do
                if (series_term_index > series_terms) then
                    asymptotic_start_index = radial_index
                    exit
                end if
                transition_spherical_bessel_values(radial_index,bessel_column) = bessel_sum*radial_argument**bessel_order/ &
                    odd_double_factorial(bessel_order)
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
                    ! Each point starts a new expansion, independent of the rejected series.
                    bessel_sum = 0.0_real64
                    do asymptotic_term_index = 0,bessel_order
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
    end subroutine tabulate

    subroutine scale_columns(factors)
        use transition_bessel_workspace, only: transition_spherical_bessel_values
        use radial_grid_state, only: radial_point_count
        type(multipole_factors), intent(in) :: factors
        integer :: column

        do column = factors%first_column,factors%last_column
            transition_spherical_bessel_values(:radial_point_count,column) = &
                transition_spherical_bessel_values(:radial_point_count,column)*factors%column_scale(column)
        end do
    end subroutine scale_columns
end module transition_bessel_table

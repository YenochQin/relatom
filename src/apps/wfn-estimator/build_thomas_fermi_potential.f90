! Tabulate the Thomas–Fermi potential for initial orbital estimates.
module build_thomas_fermi_potential_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: build_thomas_fermi_potential
contains

    subroutine build_thomas_fermi_potential
        ! Module dependencies
        use debug_output_settings, only: angular_debug_unit, ensure_debug_output
        use, intrinsic :: iso_fortran_env, only: real64
        use debug_output_settings, only: rmcdhf_debug_flags
        use atomic_calculation_state, only: nuclear_charge, electron_count
        use radial_grid_state, only: radial_point_count, radial_grid
        use nuclear_potential_state, only: negative_radius_times_potential
        use scf_radial_potentials, only: orbital_y_potential
        use radial_ascii_plot, only: plot_radial_orbital_ascii
        implicit none (type, external)

        ! Local declarations
        integer :: radial_index, complete_output_rows, output_row_count, output_row
        integer :: first_column_grid_index, second_column_grid_index, third_column_grid_index
        real(real64) :: screening_electron_count
        real(real64) :: one_third, residual_charge, inverse_screening_length, sqrt_scaled_radius, screening_numerator, &
            & screening_denominator, screening_amplitude

        one_third = 1.0_real64/3.0_real64
        residual_charge = nuclear_charge - real(electron_count - 1, kind=real64)
        screening_electron_count = max(nuclear_charge - residual_charge,0.0_real64)
        inverse_screening_length = screening_electron_count**one_third/0.8853_real64
        do radial_index = 1, radial_point_count
            ! Interpolate -r*V between the nuclear potential and residual charge with the squared screening amplitude.
            sqrt_scaled_radius = sqrt(inverse_screening_length*radial_grid(radial_index))
            screening_numerator = sqrt_scaled_radius*(0.60112_real64*sqrt_scaled_radius + 1.81061_real64) + 1.0_real64
            screening_denominator = sqrt_scaled_radius*(sqrt_scaled_radius*(sqrt_scaled_radius*(sqrt_scaled_radius* &
                & (0.04793_real64*sqrt_scaled_radius + 0.21465_real64) + 0.77112_real64) + &
                1.39515_real64) + 1.81061_real64) + 1.0_real64
            screening_amplitude = screening_numerator/screening_denominator
            orbital_y_potential(radial_index) = (negative_radius_times_potential(radial_index)-residual_charge)* &
                & screening_amplitude*screening_amplitude + residual_charge
        end do

        if (rmcdhf_debug_flags(26)) then
            call ensure_debug_output()
            write (angular_debug_unit, '(/,/,/," Thomas-Fermi potential"/,/,3(" --------- r --------- ------ -r*V(r) ------"))')
            complete_output_rows = radial_point_count/3
            if (3*complete_output_rows == radial_point_count) then
                output_row_count = complete_output_rows
            else
                output_row_count = complete_output_rows + 1
            end if
            do output_row = 1, output_row_count
                first_column_grid_index = output_row
                second_column_grid_index = first_column_grid_index + output_row_count
                third_column_grid_index = second_column_grid_index + output_row_count
                if (third_column_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') &
                        radial_grid(first_column_grid_index), orbital_y_potential(first_column_grid_index), &
                            & radial_grid(second_column_grid_index), orbital_y_potential(second_column_grid_index), &
                            radial_grid(third_column_grid_index), orbital_y_potential(third_column_grid_index)
                else if (second_column_grid_index <= radial_point_count) then
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_column_grid_index), &
                        & orbital_y_potential(first_column_grid_index), &
                        radial_grid(second_column_grid_index), orbital_y_potential(second_column_grid_index)
                else
                    call ensure_debug_output()
                    write (angular_debug_unit, '(6(1x,1es22.14e3))') radial_grid(first_column_grid_index), &
                        & orbital_y_potential(first_column_grid_index)
                end if
            end do
            call plot_radial_orbital_ascii (orbital_y_potential, 1.0_real64, orbital_y_potential, 1.0_real64, radial_point_count)
        end if
        return
        return
    end subroutine build_thomas_fermi_potential
end module build_thomas_fermi_potential_interface

! Continue a radial solution into its outer tail.
module integrate_radial_tail_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: integrate_radial_tail
contains

    ! Seed inward integration with the asymptotic series adapted from
    ! Sienkiewicz and Baylis, J. Phys. B 20 (1987), 5145–5156, p. 5155.
    subroutine integrate_radial_tail(orbital_index, large_component_values, small_component_values, &
        matching_grid_index, inward_start_grid_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use coulomb_parameters, only: nuclear_coupling
        use grasp_parameters, only: max_radial_points
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: working_tolerance, maximum_exp_argument
        use radial_grid_state, only: radial_point_count, radial_grid
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_kappa
        use radial_potential, only: orbital_y_potential
        implicit none (type, external)

        ! Arguments
        integer , intent(in) :: orbital_index
        integer , intent(in) :: matching_grid_index
        integer , intent(out) :: inward_start_grid_index
        real(real64) , intent(inout) :: large_component_values(max_radial_points)
        real(real64) , intent(out) :: small_component_values(max_radial_points)

        ! Local declarations
        integer :: radial_index, outermost_inward_start_index, series_order, first_zeroed_tail_index
        real(real64) :: relative_series_tolerance, orbital_energy_relative_to_rest, energy_over_speed_of_light, &
            energy_over_speed_of_light_squared, tail_decay_constant, kappa, matching_radius, tail_start_exponent_threshold
        real(real64) :: tail_exponential_offset, twice_scaled_radius, local_effective_charge, local_coulomb_exponent_squared, &
            charge_over_decay_constant, tail_power_exponent, kappa_minus_charge_over_decay
        real(real64) :: large_component_series_sum, small_component_series_sum, series_order_as_real, &
            series_coefficient_product, series_order_factorial, common_series_term, large_component_term, &
            small_component_term, tail_exponential_factor
        relative_series_tolerance = working_tolerance*0.1_real64
        orbital_energy_relative_to_rest = -orbital_energy_parameters(orbital_index)
        energy_over_speed_of_light = orbital_energy_relative_to_rest/relativity%speed_of_light_au
        energy_over_speed_of_light_squared = energy_over_speed_of_light/relativity%speed_of_light_au
        tail_decay_constant = sqrt((-orbital_energy_relative_to_rest*(2.0_real64 + energy_over_speed_of_light_squared)))
        kappa = real(orbital_kappa(orbital_index), kind=real64)
        ! Search beyond the matching radius for the decay threshold and reserve four outer samples for the inward stencil.
        radial_index = matching_grid_index
        outermost_inward_start_index = radial_point_count - 4
        matching_radius = radial_grid(matching_grid_index)
        tail_start_exponent_threshold = 0.25_real64*maximum_exp_argument
        do
            radial_index = radial_index + 1
            if (radial_index <= outermost_inward_start_index) then
                if (.not.(tail_decay_constant*(radial_grid(radial_index)-matching_radius) > tail_start_exponent_threshold)) cycle
                inward_start_grid_index = radial_index
            else
                write (error_unit, '("integrate_radial_tail: Grid may be of insufficient extent")')
                inward_start_grid_index = outermost_inward_start_index
            end if
            exit
        end do
        ! Normalize the exponential factor to one at the start of the inward segment.
        tail_exponential_offset = tail_decay_constant*radial_grid(inward_start_grid_index)
        first_zeroed_tail_index = radial_point_count + 1
        do radial_index = inward_start_grid_index, radial_point_count
            twice_scaled_radius = 2.0_real64*tail_decay_constant*radial_grid(radial_index)
            local_effective_charge = orbital_y_potential(radial_index)
            local_coulomb_exponent_squared = kappa**2 - (nuclear_coupling(local_effective_charge, relativity))**2
            charge_over_decay_constant = local_effective_charge/tail_decay_constant
            tail_power_exponent = charge_over_decay_constant*(1.0_real64 + energy_over_speed_of_light_squared)
            kappa_minus_charge_over_decay = kappa - charge_over_decay_constant
            series_order = -1
            large_component_series_sum = 0.0_real64
            small_component_series_sum = 0.0_real64
            series_order = series_order + 1
            series_order_as_real = real(series_order, kind=real64)
            if (series_order == 0) then
                series_coefficient_product = 1.0_real64
                series_order_factorial = 1.0_real64
            else
                series_coefficient_product = series_coefficient_product* &
                    (local_coulomb_exponent_squared - (tail_power_exponent - series_order_as_real)**2)
                series_order_factorial = series_order_factorial*series_order_as_real
            end if
            common_series_term = series_coefficient_product* &
                (twice_scaled_radius**(tail_power_exponent - series_order_as_real)/series_order_factorial)
            large_component_term = common_series_term*(kappa_minus_charge_over_decay + series_order_as_real)*tail_decay_constant
            small_component_term = common_series_term*(kappa_minus_charge_over_decay - series_order_as_real)* &
                energy_over_speed_of_light
            large_component_series_sum = large_component_series_sum + large_component_term
            small_component_series_sum = small_component_series_sum + small_component_term
            do while (abs(large_component_term/large_component_series_sum) >= relative_series_tolerance .or. &
                abs(small_component_term/small_component_series_sum) >= relative_series_tolerance)
                series_order = series_order + 1
                series_order_as_real = real(series_order, kind=real64)
                if (series_order == 0) then
                    series_coefficient_product = 1.0_real64
                    series_order_factorial = 1.0_real64
                else
                    series_coefficient_product = series_coefficient_product* &
                        (local_coulomb_exponent_squared - (tail_power_exponent - series_order_as_real)**2)
                    series_order_factorial = series_order_factorial*series_order_as_real
                end if
                common_series_term = series_coefficient_product* &
                    (twice_scaled_radius**(tail_power_exponent - series_order_as_real)/series_order_factorial)
                large_component_term = common_series_term*(kappa_minus_charge_over_decay + series_order_as_real)*tail_decay_constant
                small_component_term = common_series_term*(kappa_minus_charge_over_decay - series_order_as_real)* &
                    energy_over_speed_of_light
                large_component_series_sum = large_component_series_sum + large_component_term
                small_component_series_sum = small_component_series_sum + small_component_term
            end do
            tail_exponential_factor = exp((-0.5_real64*twice_scaled_radius) + tail_exponential_offset)
            large_component_values(radial_index) = large_component_series_sum*tail_exponential_factor
            small_component_values(radial_index) = small_component_series_sum*tail_exponential_factor
            if (large_component_values(radial_index) /= 0.0_real64) cycle
            first_zeroed_tail_index = radial_index + 1
            exit
        end do
        large_component_values(first_zeroed_tail_index:radial_point_count) = 0.0_real64
        small_component_values(first_zeroed_tail_index:radial_point_count) = 0.0_real64
        return
        return
    end subroutine integrate_radial_tail
end module integrate_radial_tail_interface

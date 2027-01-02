! Tabulate -r*V(r) for a point nucleus or a two-parameter Fermi charge distribution.
module nuclear_coulomb_potential
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_nuclear_coulomb_potential
contains
    subroutine calculate_nuclear_coulomb_potential
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use radial_grid_factors, only: invalidate_nuclear_potential, publish_nuclear_potential
        use atomic_calculation_state, only: nuclear_charge
        use fermi_nucleus, only: fermi_profile_t, fermi_profile
        use mathematical_constants, only: pi_squared
        use radial_grid_state, only: radial_point_count, radial_grid
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count, nuclear_model_parameters
        use nuclear_potential_state,          only: negative_radius_times_potential, first_grid_index_beyond_fermi_c
        use alternating_exponential_series, only: evaluate_alternating_exponential_series
        implicit none (type, external)

        ! Local declarations
        type(fermi_profile_t) :: profile
        integer :: radial_index
        real(real64) :: half_density_radius, diffuseness, twice_a_over_c, &
            & three_a_over_c_squared, half_pi_squared_a_over_c_squared, &
            interior_linear_factor, six_a_over_c_cubed, &
            & origin_series_correction, fermi_normalization, normalized_nuclear_charge, radius, radius_from_half_density, &
            & scaled_radius_offset, radius_over_half_density, &
            radius_inverse_square_sum, radius_inverse_cube_sum
        logical :: found_first_exterior_point
        call invalidate_nuclear_potential()
        if (nuclear_model_parameter_count == 0) then
            negative_radius_times_potential(:radial_point_count) = nuclear_charge
        else if (nuclear_model_parameter_count == 2) then
            profile = fermi_profile(nuclear_model_parameters(1), nuclear_model_parameters(2))
            half_density_radius = profile%radius
            diffuseness = profile%diffuseness
            twice_a_over_c = 2.0_real64*profile%ratio
            three_a_over_c_squared = 3.0_real64*profile%ratio_squared
            half_pi_squared_a_over_c_squared = 0.5_real64*pi_squared*profile%ratio_squared
            interior_linear_factor = 1.5_real64 + half_pi_squared_a_over_c_squared
            call profile%potential_normalization(six_a_over_c_cubed, origin_series_correction, fermi_normalization)
            normalized_nuclear_charge = nuclear_charge/fermi_normalization
            found_first_exterior_point = .false.
            do radial_index = 1, radial_point_count
                radius = radial_grid(radial_index)
                radius_from_half_density = radius - half_density_radius
                scaled_radius_offset = radius_from_half_density/diffuseness
                radius_over_half_density = radius/half_density_radius
                ! Split at the half-density radius to keep the exponential-series argument nonpositive.
                if (radius_over_half_density <= 1.0_real64) then
                    call evaluate_alternating_exponential_series (scaled_radius_offset, radius_inverse_square_sum, &
                        & radius_inverse_cube_sum)
                    negative_radius_times_potential(radial_index) = normalized_nuclear_charge*(origin_series_correction + &
                        & six_a_over_c_cubed*radius_inverse_cube_sum + radius_over_half_density*(interior_linear_factor - &
                        & three_a_over_c_squared*radius_inverse_square_sum&
                        - 0.5_real64*radius_over_half_density*radius_over_half_density))
                else
                    if (.not.found_first_exterior_point) then
                        first_grid_index_beyond_fermi_c = radial_index
                        found_first_exterior_point = .true.
                    end if
                    call evaluate_alternating_exponential_series ((-scaled_radius_offset), radius_inverse_square_sum, &
                        & radius_inverse_cube_sum)
                    negative_radius_times_potential(radial_index) = nuclear_charge*(1.0_real64 + &
                        & three_a_over_c_squared*(radius_over_half_density*radius_inverse_square_sum + &
                        & twice_a_over_c*radius_inverse_cube_sum)/fermi_normalization)
                end if
            end do
        end if
        call publish_nuclear_potential()
    end subroutine calculate_nuclear_coulomb_potential
end module nuclear_coulomb_potential

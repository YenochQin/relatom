! Initialize the first six radial samples for the homogeneous, inhomogeneous, or variational Dirac equation.
module radial_origin_solution
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_radial_origin
contains
    subroutine solve_radial_origin(orbital_index, radial_equation_type, origin_slope_parameter, large_component_values, &
        & small_component_origin_coefficient, small_component_values, fallback, initial_estimate, &
        direct_coefficient_count, direct_orbital_indices, direct_coefficients, large_exchange_source, small_exchange_source)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use coulomb_parameters, only: coupling_from_inverse
        use grasp_parameters,   only: max_radial_points
        use radial_difference_coefficients, only: six_point_weights
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: nuclear_charge, working_tolerance
        use radial_grid_state, only: radial_grid, radial_grid_derivative
        use nuclear_model_parameters_state, only: nuclear_model_parameter_count
        use orbital_csf_basis, only: orbital_energy_parameters, orbital_kappa, orbital_origin_exponents
        use radial_potential, only: orbital_y_potential
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index
        integer, intent(in) :: radial_equation_type
        logical, optional, intent(out) :: fallback
        logical, optional, intent(in) :: initial_estimate
        ! Only the inhomogeneous equation needs the current orbital's sources.
        ! Empty tables may be unallocated, which passes absent optional arrays.
        integer, optional, intent(in) :: direct_coefficient_count, direct_orbital_indices(:)
        real(real64), optional, intent(in) :: direct_coefficients(:), large_exchange_source(:), small_exchange_source(:)
        real(real64), intent(in) :: origin_slope_parameter
        real(real64), intent(out) :: small_component_origin_coefficient
        real(real64), intent(inout) :: large_component_values(max_radial_points)
        real(real64), intent(inout) :: small_component_values(max_radial_points)

        ! Local declarations
        logical :: estimate, failed
        integer :: orbital_kappa_value, radial_index, direct_orbital_index
        real(real64) :: large_equation_coupling(6), small_equation_coupling(6), large_equation_source(6), small_equation_source(6)
        real(real64) :: inverse_speed_of_light, charge_over_c, origin_exponent, kappa_real, one_minus_origin_exponent, &
            one_minus_exponent_minus_kappa, one_minus_exponent_plus_kappa, large_origin_source_sum, small_origin_source_sum, &
            direct_orbital_origin_parameter, large_origin_value, small_origin_value, large_equation_sum, small_equation_sum, &
            direct_coefficient, twice_c_squared, binding_energy, twice_c_squared_minus_energy, radius, grid_derivative, &
            radius_times_derivative, potential_times_derivative
        integer :: direct_coefficient_index
        real(real64) :: origin_grid_derivative, exchange_source_scale, variational_source_scale, radius_power
        inverse_speed_of_light = relativity%inverse_speed_of_light_au()
        charge_over_c = coupling_from_inverse(nuclear_charge, inverse_speed_of_light)
        origin_exponent = orbital_origin_exponents(orbital_index)
        orbital_kappa_value = orbital_kappa(orbital_index)
        kappa_real = real(orbital_kappa_value, kind=real64)
        one_minus_origin_exponent = 1.0_real64 - origin_exponent
        one_minus_exponent_minus_kappa = one_minus_origin_exponent - kappa_real
        one_minus_exponent_plus_kappa = one_minus_origin_exponent + kappa_real
        ! The homogeneous and inhomogeneous modes use the point- or finite-nucleus origin coefficients.
        if (radial_equation_type==1 .or. radial_equation_type==2) then
            if (nuclear_model_parameter_count == 0) then
                large_component_values(1) = origin_slope_parameter
                if (orbital_kappa_value < 0) then
                    small_component_values(1) = -origin_slope_parameter*charge_over_c/(origin_exponent - kappa_real)
                else
                    small_component_values(1) = origin_slope_parameter*(origin_exponent + kappa_real)/charge_over_c
                end if
            else
                if (orbital_kappa_value < 0) then
                    large_component_values(1) = origin_slope_parameter
                    small_component_values(1) = 0.0_real64
                else
                    large_component_values(1) = 0.0_real64
                    small_component_values(1) = origin_slope_parameter*(origin_exponent + kappa_real)/charge_over_c
                end if
            end if
            if (radial_equation_type == 1) then
                large_equation_source = 0.0_real64
                small_equation_source = 0.0_real64
            else
                if (.not.present(direct_coefficient_count) .or. .not.present(large_exchange_source) .or. &
                    .not.present(small_exchange_source)) error stop "Missing inhomogeneous origin sources"
                if (direct_coefficient_count < 0 .or. min(size(large_exchange_source), size(small_exchange_source)) < 6) &
                    error stop "Invalid inhomogeneous origin source dimensions"
                if (direct_coefficient_count > 0) then
                    if (.not.present(direct_orbital_indices) .or. .not.present(direct_coefficients)) &
                        error stop "Missing direct origin partners"
                    if (direct_coefficient_count > min(size(direct_orbital_indices), size(direct_coefficients))) &
                        error stop "Invalid direct origin partner count"
                end if
                large_origin_source_sum = 0.0_real64
                small_origin_source_sum = 0.0_real64
                do direct_coefficient_index = 1, direct_coefficient_count
                    direct_orbital_index = direct_orbital_indices(direct_coefficient_index)
                    direct_orbital_origin_parameter = orbitals%origin_parameters(direct_orbital_index)
                    if (nuclear_model_parameter_count == 0) then
                        large_origin_value = direct_orbital_origin_parameter
                        if (orbital_kappa_value < 0) then
                            small_origin_value = -direct_orbital_origin_parameter*charge_over_c/(origin_exponent - kappa_real)
                        else
                            small_origin_value = direct_orbital_origin_parameter*(origin_exponent + kappa_real)/charge_over_c
                        end if
                        large_equation_sum = charge_over_c*small_origin_value
                        small_equation_sum = -charge_over_c*large_origin_value
                    else
                        if (orbital_kappa_value < 0) then
                            large_origin_value = direct_orbital_origin_parameter
                            small_origin_value = 0.0_real64
                        else
                            large_origin_value = 0.0_real64
                            small_origin_value = direct_orbital_origin_parameter*(origin_exponent + kappa_real)/charge_over_c
                        end if
                        large_equation_sum = 0.0_real64
                        small_equation_sum = 0.0_real64
                    end if
                    direct_coefficient = direct_coefficients(direct_coefficient_index)
                    large_origin_source_sum = large_origin_source_sum + direct_coefficient*(large_equation_sum + &
                        & one_minus_exponent_minus_kappa*large_origin_value)
                    small_origin_source_sum = small_origin_source_sum + direct_coefficient*(small_equation_sum + &
                        & one_minus_exponent_plus_kappa*small_origin_value)
                end do
                origin_grid_derivative = radial_grid_derivative(1)
                large_equation_source(1) = origin_grid_derivative*large_origin_source_sum
                small_equation_source(1) = origin_grid_derivative*small_origin_source_sum
                do radial_index = 2, 6
                    exchange_source_scale = -radial_grid_derivative(radial_index)*radial_grid(radial_index)**(- &
                        & origin_exponent)
                    large_equation_source(radial_index) = exchange_source_scale*large_exchange_source(radial_index)
                    small_equation_source(radial_index) = exchange_source_scale*small_exchange_source(radial_index)
                end do
            end if
        ! The variational mode starts at zero and builds its source from the current orbital.
        else if (radial_equation_type == 3) then
            large_component_values(1) = 0.0_real64
            small_component_values(1) = 0.0_real64
            large_equation_source(1) = 0.0_real64
            small_equation_source(1) = 0.0_real64
            do radial_index = 2, 6
                variational_source_scale = inverse_speed_of_light*radial_grid_derivative(radial_index)* &
                    & radial_grid(radial_index)**one_minus_origin_exponent
                large_equation_source(radial_index) = &
                    & -variational_source_scale*orbitals%small_components(radial_index,orbital_index)
                small_equation_source(radial_index) = variational_source_scale*orbitals%large_components(radial_index, &
                    & orbital_index)
            end do
        end if
        small_component_origin_coefficient = small_component_values(1)
        twice_c_squared = relativity%twice_speed_of_light_squared(square_first=.true.)
        binding_energy = orbital_energy_parameters(orbital_index)
        twice_c_squared_minus_energy = twice_c_squared - binding_energy
        do radial_index = 1, 6
            radius = radial_grid(radial_index)
            grid_derivative = radial_grid_derivative(radial_index)
            radius_times_derivative = radius*grid_derivative
            potential_times_derivative = orbital_y_potential(radial_index)*grid_derivative
            large_equation_coupling(radial_index) = &
                & -inverse_speed_of_light*(twice_c_squared_minus_energy*radius_times_derivative + potential_times_derivative)
            small_equation_coupling(radial_index) = &
                & -inverse_speed_of_light*(binding_energy*radius_times_derivative - potential_times_derivative)
        end do
        large_origin_value = large_component_values(1)
        small_origin_value = small_component_values(1)
        estimate = .false.
        if (present(initial_estimate)) estimate = initial_estimate
        if (estimate) then
            call estimate_samples()
        else
            call solve_start_panel()
        end if
        if (present(fallback)) fallback = failed
        if (failed .and. .not.estimate) then
            if (.not.present(fallback)) error stop "Unresolved SCF origin"
            return
        end if
        large_component_values(1) = 0.0_real64
        small_component_values(1) = 0.0_real64
        do radial_index = 2, 6
            radius_power = radial_grid(radial_index)**origin_exponent
            large_component_values(radial_index) = radius_power*large_component_values(radial_index)
            small_component_values(radial_index) = radius_power*small_component_values(radial_index)
        end do

    contains
        subroutine solve_start_panel()
            use radial_origin_blocks, only: solve_origin_blocks
            real(real64) :: matrix(10,10), rhs(10), solution(10), w(6)
            integer :: i, j

            ! Row i integrates from the origin to point i+1. Eliminate
            ! the known first sample and order the unknowns as P(2:6), Q(2:6).
            do i=1,5
                w = six_point_weights(:,i+1)/radial_grid(i+1)
                rhs(i) = w(1)*(one_minus_exponent_minus_kappa*radial_grid_derivative(1)*large_origin_value - &
                    large_equation_coupling(1)*small_origin_value) + dot_product(w,large_equation_source)
                rhs(i+5) = w(1)*(one_minus_exponent_plus_kappa*radial_grid_derivative(1)*small_origin_value - &
                    small_equation_coupling(1)*large_origin_value) + dot_product(w,small_equation_source)
                do j=1,5
                    matrix(i,j) = -w(j+1)*one_minus_exponent_minus_kappa*radial_grid_derivative(j+1)
                    matrix(i+5,j+5) = -w(j+1)*one_minus_exponent_plus_kappa*radial_grid_derivative(j+1)
                    matrix(i,j+5) = w(j+1)*large_equation_coupling(j+1)
                    matrix(i+5,j) = w(j+1)*small_equation_coupling(j+1)
                end do
                matrix(i,i) = matrix(i,i)+1
                matrix(i+5,i+5) = matrix(i+5,i+5)+1
            end do
            call solve_origin_blocks(matrix,rhs,[large_origin_value,small_origin_value],solution,failed)
            if (failed) return
            large_component_values(2:6) = solution(:5)
            small_component_values(2:6) = solution(6:)
        end subroutine solve_start_panel

        ! Keep the initial wavefunction estimator independent of the SCF solver.
        subroutine estimate_samples()
            integer, parameter :: maximum_iterations = 36
            integer :: iteration_count, start_grid_index
            real(real64) :: large_component_estimates(2:6), small_component_estimates(2:6)
            real(real64) :: maximum_change, start_grid_radius, outer_radius_power

            iteration_count = 0
            ! Iterate on P/r**gamma and Q/r**gamma using partial six-point Newton-Cotes integrals.
            large_component_values(2:6) = large_origin_value
            small_component_values(2:6) = small_origin_value
            ! Measure convergence in the scaled-back radial components at the edge of the starting interval.
            outer_radius_power = radial_grid(6)**origin_exponent
            do
                iteration_count = iteration_count + 1
                maximum_change = 0.0_real64
                do start_grid_index = 2, 6
                    large_equation_sum = sum(six_point_weights(:, &
                        & start_grid_index)*(one_minus_exponent_minus_kappa*radial_grid_derivative(:6)*large_component_values(:6)- &
                        & large_equation_coupling*small_component_values(:6)+large_equation_source))
                    small_equation_sum = sum(six_point_weights(:, &
                        & start_grid_index)*(one_minus_exponent_plus_kappa*radial_grid_derivative(:6)*small_component_values(:6)- &
                        & small_equation_coupling*large_component_values(:6)+small_equation_source))
                    start_grid_radius = radial_grid(start_grid_index)
                    large_equation_sum = large_equation_sum/start_grid_radius
                    small_equation_sum = small_equation_sum/start_grid_radius
                    large_component_estimates(start_grid_index) = large_equation_sum
                    small_component_estimates(start_grid_index) = small_equation_sum
                    maximum_change = max(maximum_change,abs(large_equation_sum - large_component_values(start_grid_index)))
                    maximum_change = max(maximum_change,abs(small_equation_sum - small_component_values(start_grid_index)))
                end do
                large_component_values(2:6) = large_component_estimates(:6)
                small_component_values(2:6) = small_component_estimates(:6)
                maximum_change = maximum_change*outer_radius_power
                if (.not.(maximum_change > working_tolerance)) exit
                if (iteration_count >= maximum_iterations) exit
            end do
            ! If iteration fails, use the leading origin coefficients throughout the start interval.
            failed = maximum_change > working_tolerance
            if (failed) then
                large_component_values(2:6) = large_origin_value
                small_component_values(2:6) = small_origin_value
            end if
        end subroutine estimate_samples
    end subroutine solve_radial_origin
end module radial_origin_solution

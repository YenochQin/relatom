! Tabulate a point-Coulomb Dirac bound orbital, its binding energy, and its leading origin coefficient.
module dirac_coulomb_radial_orbital
    implicit none (type, external)

    ! Module interface
    private
    public :: evaluate_dirac_coulomb_orbital
contains
    subroutine evaluate_dirac_coulomb_orbital(principal_n, kappa, effective_nuclear_charge, binding_energy, &
        & large_component_origin_coefficient, &
        & large_component, small_component, last_radial_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use coulomb_parameters, only: nuclear_coupling, coulomb_exponent
        use grasp_parameters, only: max_radial_points
        use relativistic_parameters, only: relativity
        use atomic_calculation_state, only: working_tolerance
        use radial_grid_state, only: radial_grid, radial_point_count
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: principal_n
        integer, intent(in) :: kappa
        integer, intent(out) :: last_radial_index
        real(real64), intent(in) :: effective_nuclear_charge
        real(real64), intent(out) :: binding_energy
        real(real64), intent(out) :: large_component_origin_coefficient
        real(real64), intent(inout) :: large_component(max_radial_points)
        real(real64), intent(out) :: small_component(max_radial_points)

        ! Local declarations
        integer :: order, sample_index, degree
        real(real64) :: n, k, t, alpha_z, gamma, b, effective_n, energy_ratio, radius_scale, x, &
            log_normalization, large_scale, small_scale, origin_difference, amplitude_cutoff, &
            polynomial, difference, log_envelope, envelope, denominator

        if (principal_n <= 0) error stop "Dirac orbital: invalid principal quantum number"
        if (kappa == 0 .or. kappa >= principal_n .or. kappa < -principal_n) error stop "Dirac orbital: invalid kappa"
        if (.not. ieee_is_finite(effective_nuclear_charge) .or. effective_nuclear_charge <= 0.0_real64 .or. &
            effective_nuclear_charge > relativity%speed_of_light_au) error stop "Dirac orbital: invalid effective charge"
        if (radial_point_count < 2 .or. radial_point_count > max_radial_points) error stop "Dirac orbital: invalid grid size"

        n = real(principal_n, real64)
        k = real(kappa, real64)
        order = principal_n - abs(kappa)
        t = real(order, real64)
        alpha_z = nuclear_coupling(effective_nuclear_charge, relativity)
        gamma = coulomb_exponent(k*k, alpha_z**2)
        b = 2.0_real64*gamma + 1.0_real64
        effective_n = sqrt((gamma+t)**2 + alpha_z**2)
        energy_ratio = (gamma+t)/effective_n
        ! Rationalize 1-E/(mc^2) and n-N to retain the small component and the positive-kappa origin.
        binding_energy = (effective_nuclear_charge/effective_n)**2/(1.0_real64+energy_ratio)
        origin_difference = 2.0_real64*t*alpha_z**2/((abs(k)+gamma)*(n+effective_n))
        if (kappa < 0) origin_difference = origin_difference + 2.0_real64*k
        radius_scale = 2.0_real64*effective_nuclear_charge/effective_n
        ! Keep the factorial, Gamma factors and radial envelope in logarithmic form.
        log_normalization = 0.5_real64*(log_gamma(b+t)-log_gamma(t+1.0_real64) + &
            log(effective_nuclear_charge/(2.0_real64*effective_n**2*(effective_n-k)))) - log_gamma(b)
        large_scale = sign(sqrt(1.0_real64+energy_ratio), k)
        small_scale = alpha_z/(effective_n*large_scale)
        large_component_origin_coefficient = large_scale*origin_difference*exp(log_normalization + gamma*log(radius_scale))
        large_component(1) = 0.0_real64
        small_component(1) = 0.0_real64
        do sample_index = 2, radial_point_count
            if (radial_grid(sample_index) > 1.0e50_real64) then
                large_component(sample_index) = 0.0_real64
                small_component(sample_index) = 0.0_real64
                cycle
            end if
            x = radius_scale*radial_grid(sample_index)
            if (x <= 0.0_real64) error stop "Dirac orbital: nonpositive radial grid point"
            log_envelope = log_normalization + gamma*log(x) - 0.5_real64*x
            ! F_j = 1F1(-j,b,x). Advance F_j and F_j-F_(j-1) together. Rescale both
            ! before the next step so that far-tail powers never have to be formed.
            polynomial = 1.0_real64
            difference = 0.0_real64
            do degree = 0, order-1
                denominator = real(degree,real64)+b
                difference = (real(degree,real64)*difference-x*polynomial)/denominator
                polynomial = polynomial+difference
                if (max(abs(polynomial),abs(difference)) > 1.0e100_real64) then
                    polynomial = polynomial*1.0e-100_real64
                    difference = difference*1.0e-100_real64
                    log_envelope = log_envelope + log(1.0e100_real64)
                end if
            end do
            envelope = exp(log_envelope)
            large_component(sample_index) = large_scale*envelope*(origin_difference*polynomial-t*difference)
            small_component(sample_index) = small_scale*envelope*((t+effective_n-k)*polynomial-t*difference)
        end do
        if (.not. ieee_is_finite(large_component_origin_coefficient) .or. &
            .not. all(ieee_is_finite(large_component(:radial_point_count))) .or. &
            .not. all(ieee_is_finite(small_component(:radial_point_count)))) error stop "Dirac orbital: nonfinite spinor"

        ! Trim only the outer tail. Never access index zero or return an empty estimate.
        amplitude_cutoff = working_tolerance*0.1_real64
        last_radial_index = radial_point_count
        do while (last_radial_index > 1)
            if (abs(large_component(last_radial_index)) >= amplitude_cutoff .and. &
                radial_grid(last_radial_index) <= 1.0e50_real64) exit
            large_component(last_radial_index) = 0.0_real64
            small_component(last_radial_index) = 0.0_real64
            last_radial_index = last_radial_index - 1
        end do
        if (last_radial_index == 1) error stop "Dirac orbital: empty radial support"
        if (last_radial_index == radial_point_count) write (error_unit, '(/,/,/, &
            &" ***** Warning in SUBROUTINE evaluate_dirac_coulomb_orbital *****"/,/&
            &," Radial grid of insufficient extent:"/," P(",1i4,") = ",1es11.3e3,", Exceeds cutoff (",1es11.3e3,")")') &
            radial_point_count, large_component(radial_point_count), &
            & amplitude_cutoff
    end subroutine evaluate_dirac_coulomb_orbital
end module dirac_coulomb_radial_orbital

program shared_physics
    use, intrinsic :: iso_fortran_env, only: real64, int64
    use physical_constants, only: vacuum_speed_of_light_au, electron_magnetic_anomaly
    use mathematical_constants, only: pi, pi_squared
    use relativistic_parameters, only: initialize_relativity, relativity
    use coulomb_parameters, only: asymptotic_charge, nuclear_coupling, coupling_from_inverse, &
        squared_nuclear_coupling, orbital_origin_exponent
    use fermi_nucleus, only: fermi_profile_t, fermi_profile, surface_thickness, &
        surface_diffuseness_from_thickness, half_surface_thickness
    use alternating_exponential_series, only: evaluate_alternating_exponential_series
    use lande_factors, only: calculate_lande_g_factor
    use qed_scaling, only: self_energy_integral, twice_vacuum_speed
    implicit none (type, external)

    real(real64), parameter :: c = 137.0_real64, z = 28.0_real64, radius = 4.1774940282010959_real64
    real(real64), parameter :: a = 0.52338755531043146_real64
    real(real64) :: g, delta, total, gamma, ratio, square, cube, s2, s3, six, correction, d, j, norm
    integer :: code
    logical :: valid
    type(fermi_profile_t) :: profile

    call initialize_relativity(c)
    call check(asymptotic_charge(z,28,.true.), 1.0_real64)
    call check(asymptotic_charge(z,28,.false.), 1.0_real64)
    call check(nuclear_coupling(z,relativity), z/c)
    call check(coupling_from_inverse(z,relativity%inverse_speed_of_light_au()), z*(1.0_real64/c))
    call check(squared_nuclear_coupling(z,relativity), (z/c)*(z/c))
    call orbital_origin_exponent(-1,.false.,1.0_real64,gamma,valid)
    if (.not. valid) error stop "critical point nucleus"
    call check(gamma,0.0_real64)
    call orbital_origin_exponent(1,.false.,nearest(1.0_real64,1.0_real64),gamma,valid)
    if (valid) error stop "supercritical point nucleus"
    call orbital_origin_exponent(-2,.true.,9.0_real64,gamma,valid)
    if (.not. valid) error stop "finite nucleus"
    call check(gamma,2.0_real64)

    profile = fermi_profile(radius,a)
    ratio = a/radius
    square = ratio*ratio
    cube = square*ratio
    call evaluate_alternating_exponential_series(-(radius/a),s2,s3)
    call check(profile%origin_square_sum,s2)
    call check(profile%origin_cube_sum,s3)
    call profile%potential_normalization(six,correction,d)
    call check(six,6.0_real64*cube)
    call check(correction,-six*s3)
    call check(d,1.0_real64+square*pi_squared+(-six*s3))
    call check(profile%density_normalization(),1.0_real64+pi_squared*square-6.0_real64*cube*s3)
    call check(surface_thickness(a),a*4.0_real64*log(3.0_real64))
    call check(half_surface_thickness(a),2.0_real64*log(3.0_real64)*a)
    call check(surface_diffuseness_from_thickness(radius),radius/(4.0_real64*log(3.0_real64)))

    do code = 1, 19
        j = 0.5_real64*real(code-1,real64)
        norm = 0.0_real64
        if (code > 1) norm = sqrt(1.0_real64/(j*(j+1.0_real64)))
        call calculate_lande_g_factor(code,a,radius,g,delta,total)
        call check(g,vacuum_speed_of_light_au*norm*a)
        call check(delta,electron_magnetic_anomaly*norm*radius)
        call check(total,g+delta)
    end do
    call check(twice_vacuum_speed,vacuum_speed_of_light_au+vacuum_speed_of_light_au)
    call check(self_energy_integral(a,z,relativity),a*z**4/(pi*c**3))
contains
    subroutine check(actual, expected)
        real(real64), intent(in) :: actual, expected

        if (transfer(actual,0_int64) /= transfer(expected,0_int64)) then
            write(*,'(2z18.16)') transfer(actual,0_int64), transfer(expected,0_int64)
            error stop "shared formula differs from original expression"
        end if
    end subroutine
end program shared_physics

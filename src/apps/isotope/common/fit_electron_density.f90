! Fit the near-origin electron density for the field-shift expansion.
module fit_electron_density_interface
    implicit none (type, external)

    ! Module interface
    private
    integer, parameter :: first_fit_point = 10
    public :: fit_electron_density, density_fit_point_count
contains

    integer function density_fit_point_count(active_radial_grid, nuclear_parameter_count, fermi_parameters) result(fit_point_count)
        use, intrinsic :: iso_fortran_env, only: real64
        use fermi_nucleus, only: half_surface_thickness
        real(real64), intent(in) :: active_radial_grid(:), fermi_parameters(2)
        integer, intent(in) :: nuclear_parameter_count
        real(real64) :: fit_outer_radius

        if (nuclear_parameter_count /= 2) error stop "Higher order field shift requires a Fermi nucleus"
        fit_outer_radius = fermi_parameters(1) + half_surface_thickness(fermi_parameters(2))
        do fit_point_count = 2, size(active_radial_grid)
            if (active_radial_grid(fit_point_count-1) <= fit_outer_radius .and. fit_outer_radius < &
                & active_radial_grid(fit_point_count)) then
                if (fit_point_count < first_fit_point+4) error stop "Too few active radial points for the field shift density fit"
                return
            end if
        end do
        error stop "Field shift density fit radius is outside the active radial grid"
    end function density_fit_point_count

    ! Fit the near-origin density and convert its expansion coefficients to electronic field-shift factors.
    subroutine fit_electron_density(sample_radii_bohr,sample_densities_au,nuclear_charge,fermi_parameters_bohr, &
        & nuclear_density_point_count,field_shift_factors,density_at_origin,relative_rms_per_mille)

        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_unit_conversions, only: bohr_to_fm, bohr_volume_fm3, hz_to_ghz, hartree_to_wavenumber_cm
        use physical_constants, only: speed_of_light_cm_per_s
        use mathematical_constants, only: pi
        use grasp_parameters,    only: radial_workspace_capacity
        implicit none (type, external)

        ! Arguments and local declarations
        integer, intent(in) :: nuclear_density_point_count
        real(real64) :: sample_radii_bohr(radial_workspace_capacity)
        real(real64) :: sample_densities_au(nuclear_density_point_count)
        real(real64) :: density_expansion_coefficients(5)
        real(real64) :: field_shift_factors(6)
        real(real64) :: fermi_parameters_bohr(2)
        real(real64) :: nuclear_charge, density_at_origin, relative_rms_per_mille
        real(real64) :: fit_radii(radial_workspace_capacity)
        real(real64) :: fit_density_samples(nuclear_density_point_count), sample_weights(nuclear_density_point_count)
        real(real64)  :: interp_matrix(3, 3), interp_inverse(3, 3), normal_matrix(3, 3), normal_matrix_inverse(3, 3)
        real(real64)    :: linear_moment_weights(4)
        real(real64) :: quadratic_moment_weights(4)
        real(real64)    :: interp_density_samples(3), interp_coefficients(3), normal_rhs(3)
        real(real64)    :: fermi_parameters_fm(2)
        real(real64) :: interp_determinant, normal_matrix_determinant, density_difference_scale, field_factor_conversion
        real(real64) :: linear_field_factor
        real(real64) :: quadratic_field_factor
        integer :: radial_index, first_fit_index, last_fit_index
        integer :: moment_index

        field_factor_conversion = hz_to_ghz*speed_of_light_cm_per_s*hartree_to_wavenumber_cm*bohr_to_fm
        ! To get electronic factors in GHz

        ! COPY ARRAYS
        fit_radii(:) = sample_radii_bohr(:)
        fit_density_samples(:) = sample_densities_au(:)

        ! Start the fit at the first reliable sample. Division by r^2 makes earlier samples sensitive to roundoff.

        first_fit_index = first_fit_point

        ! End the fit at the last point of the nuclear density grid.
        last_fit_index = nuclear_density_point_count

        ! Interpolate rho(0) with an even quartic through every second point starting at the first fit point.

        interp_density_samples(1) = fit_density_samples(first_fit_index)
        interp_density_samples(2) = fit_density_samples(first_fit_index+2)
        interp_density_samples(3) = fit_density_samples(first_fit_index+4)

        interp_matrix(1,1) = 1.0_real64
        interp_matrix(1,2) = fit_radii(first_fit_index)**2.0_real64
        interp_matrix(1,3) = fit_radii(first_fit_index)**4.0_real64
        interp_matrix(2,1) = 1.0_real64
        interp_matrix(2,2) = fit_radii(first_fit_index+2)**2.0_real64
        interp_matrix(2,3) = fit_radii(first_fit_index+2)**4.0_real64
        interp_matrix(3,1) = 1.0_real64
        interp_matrix(3,2) = fit_radii(first_fit_index+4)**2.0_real64
        interp_matrix(3,3) = fit_radii(first_fit_index+4)**4.0_real64
        interp_determinant = interp_matrix(1,1)*interp_matrix(2,2)*interp_matrix(3,3)-interp_matrix(1,1)*interp_matrix(2, &
            & 3)*interp_matrix(3,2)- &
            interp_matrix(1,2)*interp_matrix(2,1)*interp_matrix(3,3)+interp_matrix(1,2)*interp_matrix(2,3)*interp_matrix(3,1)+ &
            interp_matrix(1,3)*interp_matrix(2,1)*interp_matrix(3,2)-interp_matrix(1,3)*interp_matrix(2,2)*interp_matrix(3,1)

        ! Invert the interpolation matrix.
        interp_inverse(1,1) = (interp_matrix(2,2)*interp_matrix(3,3)-interp_matrix(2,3)*interp_matrix(3,2))/interp_determinant
        interp_inverse(1,2) = (interp_matrix(1,3)*interp_matrix(3,2)-interp_matrix(1,2)*interp_matrix(3,3))/interp_determinant
        interp_inverse(1,3) = (interp_matrix(1,2)*interp_matrix(2,3)-interp_matrix(1,3)*interp_matrix(2,2))/interp_determinant

        interp_inverse(2,1) = (interp_matrix(2,3)*interp_matrix(3,1)-interp_matrix(2,1)*interp_matrix(3,3))/interp_determinant
        interp_inverse(2,2) = (interp_matrix(1,1)*interp_matrix(3,3)-interp_matrix(1,3)*interp_matrix(3,1))/interp_determinant
        interp_inverse(2,3) = (interp_matrix(1,3)*interp_matrix(2,1)-interp_matrix(1,1)*interp_matrix(2,3))/interp_determinant

        interp_inverse(3,1) = (interp_matrix(2,1)*interp_matrix(3,2)-interp_matrix(2,2)*interp_matrix(3,1))/interp_determinant
        interp_inverse(3,2) = (interp_matrix(1,2)*interp_matrix(3,1)-interp_matrix(1,1)*interp_matrix(3,2))/interp_determinant
        interp_inverse(3,3) = (interp_matrix(1,1)*interp_matrix(2,2)-interp_matrix(1,2)*interp_matrix(2,1))/interp_determinant

        ! Recover the polynomial coefficients.
        interp_coefficients(1) = interp_inverse(1,1)*interp_density_samples(1)+interp_inverse(1, &
            & 2)*interp_density_samples(2)+interp_inverse(1,3)*interp_density_samples(3)
        interp_coefficients(2) = interp_inverse(2,1)*interp_density_samples(1)+interp_inverse(2, &
            & 2)*interp_density_samples(2)+interp_inverse(2,3)*interp_density_samples(3)
        interp_coefficients(3) = interp_inverse(3,1)*interp_density_samples(1)+interp_inverse(3, &
            & 2)*interp_density_samples(2)+interp_inverse(3,3)*interp_density_samples(3)

        ! Extract the density at the origin in atomic units.
        density_at_origin = interp_coefficients(1)

        ! Normalize the density relative to rho(0) and fit all samples in the selected interval.

        density_difference_scale = -(fit_density_samples(last_fit_index)-density_at_origin)/bohr_volume_fm3

        do radial_index=first_fit_index,last_fit_index
            fit_radii(radial_index) = bohr_to_fm*fit_radii(radial_index)
            fit_density_samples(radial_index) = (fit_density_samples(radial_index)-density_at_origin)/bohr_volume_fm3
            fit_density_samples(radial_index) = fit_density_samples(radial_index)/density_difference_scale
            sample_weights(radial_index) = fit_radii(radial_index)
            ! WEIGHTS SET TO R(I) TO COMPENSATE FOR EXPONENTIAL GRID DENSITY
        end do

        ! Fit the normalized density difference with powers r^2, r^4, and r^6.
        ! P(2)*X(I)**2 + P(3)*X(I)**4 + P(4)*X(I)**6
        ! DETERMINE B_l AND C_{kl} MATRIX ELEMENTS
        normal_rhs(:) = 0.0_real64
        normal_matrix(:,:) = 0.0_real64
        do radial_index=first_fit_index,last_fit_index
            normal_rhs(1) = normal_rhs(1) + &
                & fit_density_samples(radial_index)*fit_radii(radial_index)**2.0_real64*sample_weights(radial_index)
            normal_rhs(2) = normal_rhs(2) + &
                & fit_density_samples(radial_index)*fit_radii(radial_index)**4.0_real64*sample_weights(radial_index)
            normal_rhs(3) = normal_rhs(3) + &
                & fit_density_samples(radial_index)*fit_radii(radial_index)**6.0_real64*sample_weights(radial_index)
            normal_matrix(1,1) = normal_matrix(1,1) + fit_radii(radial_index)**4.0_real64*sample_weights(radial_index)
            normal_matrix(2,2) = normal_matrix(2,2) + fit_radii(radial_index)**8.0_real64*sample_weights(radial_index)
            normal_matrix(3,3) = normal_matrix(3,3) + fit_radii(radial_index)**12.0_real64*sample_weights(radial_index)
            normal_matrix(1,2) = normal_matrix(1,2) + fit_radii(radial_index)**6.0_real64*sample_weights(radial_index)
            normal_matrix(1,3) = normal_matrix(1,3) + fit_radii(radial_index)**8.0_real64*sample_weights(radial_index)
            normal_matrix(2,3) = normal_matrix(2,3) + fit_radii(radial_index)**10.0_real64*sample_weights(radial_index)
        end do
        normal_matrix(2,1) = normal_matrix(1,2)
        normal_matrix(3,1) = normal_matrix(1,3)
        normal_matrix(3,2) = normal_matrix(2,3)

        ! COMPUTE DETERMINANT
        normal_matrix_determinant = normal_matrix(1,1)*normal_matrix(2,2)*normal_matrix(3,3)-normal_matrix(1, &
            & 1)*normal_matrix(2,3)*normal_matrix(3,2)- &
            normal_matrix(1,2)*normal_matrix(2,1)*normal_matrix(3,3)+normal_matrix(1,2)*normal_matrix(2,3)*normal_matrix(3,1)+ &
            normal_matrix(1,3)*normal_matrix(2,1)*normal_matrix(3,2)-normal_matrix(1,3)*normal_matrix(2,2)*normal_matrix(3,1)

        ! COMPUTE INVERSE OF C MATRIX
        normal_matrix_inverse(1,1) = (normal_matrix(2,2)*normal_matrix(3,3)-normal_matrix(2,3)*normal_matrix(3, &
            & 2))/normal_matrix_determinant
        normal_matrix_inverse(1,2) = (normal_matrix(1,3)*normal_matrix(3,2)-normal_matrix(1,2)*normal_matrix(3, &
            & 3))/normal_matrix_determinant
        normal_matrix_inverse(1,3) = (normal_matrix(1,2)*normal_matrix(2,3)-normal_matrix(1,3)*normal_matrix(2, &
            & 2))/normal_matrix_determinant

        normal_matrix_inverse(2,1) = (normal_matrix(2,3)*normal_matrix(3,1)-normal_matrix(2,1)*normal_matrix(3, &
            & 3))/normal_matrix_determinant
        normal_matrix_inverse(2,2) = (normal_matrix(1,1)*normal_matrix(3,3)-normal_matrix(1,3)*normal_matrix(3, &
            & 1))/normal_matrix_determinant
        normal_matrix_inverse(2,3) = (normal_matrix(1,3)*normal_matrix(2,1)-normal_matrix(1,1)*normal_matrix(2, &
            & 3))/normal_matrix_determinant

        normal_matrix_inverse(3,1) = (normal_matrix(2,1)*normal_matrix(3,2)-normal_matrix(2,2)*normal_matrix(3, &
            & 1))/normal_matrix_determinant
        normal_matrix_inverse(3,2) = (normal_matrix(1,2)*normal_matrix(3,1)-normal_matrix(1,1)*normal_matrix(3, &
            & 2))/normal_matrix_determinant
        normal_matrix_inverse(3,3) = (normal_matrix(1,1)*normal_matrix(2,2)-normal_matrix(1,2)*normal_matrix(2, &
            & 1))/normal_matrix_determinant

        ! DETERMINE FITTING PARAMETERS
        density_expansion_coefficients(2) = normal_matrix_inverse(1,1)*normal_rhs(1)+normal_matrix_inverse(1, &
            & 2)*normal_rhs(2)+normal_matrix_inverse(1,3)*normal_rhs(3)
        density_expansion_coefficients(3) = normal_matrix_inverse(2,1)*normal_rhs(1)+normal_matrix_inverse(2, &
            & 2)*normal_rhs(2)+normal_matrix_inverse(2,3)*normal_rhs(3)
        density_expansion_coefficients(4) = normal_matrix_inverse(3,1)*normal_rhs(1)+normal_matrix_inverse(3, &
            & 2)*normal_rhs(2)+normal_matrix_inverse(3,3)*normal_rhs(3)

        density_expansion_coefficients(1) = density_at_origin/bohr_volume_fm3
        density_expansion_coefficients(2) = density_expansion_coefficients(2)*density_difference_scale
        density_expansion_coefficients(3) = density_expansion_coefficients(3)*density_difference_scale
        density_expansion_coefficients(4) = density_expansion_coefficients(4)*density_difference_scale

        ! RESULTING ELECTRONIC FACTORS F(N) IN GHZ fm^{-2N}
        field_shift_factors(1) = 2.0_real64*pi/3.0_real64*nuclear_charge*density_expansion_coefficients(1)*field_factor_conversion
        field_shift_factors(2) = 2.0_real64*pi/10.0_real64*nuclear_charge*density_expansion_coefficients(2)*field_factor_conversion
        field_shift_factors(3) = 2.0_real64*pi/21.0_real64*nuclear_charge*density_expansion_coefficients(3)*field_factor_conversion
        field_shift_factors(4) = 2.0_real64*pi/36.0_real64*nuclear_charge*density_expansion_coefficients(4)*field_factor_conversion

        ! Compute the root-mean-square residual of the density fit.
        relative_rms_per_mille = 0.0_real64
        do radial_index=first_fit_index,last_fit_index
            fit_density_samples(radial_index) = &
                & fit_density_samples(radial_index)*bohr_volume_fm3*density_difference_scale+density_at_origin
            relative_rms_per_mille = relative_rms_per_mille + (fit_density_samples(radial_index)-density_at_origin &
                -bohr_volume_fm3*(density_expansion_coefficients(2)*fit_radii(radial_index) &
                    & **2.0_real64+density_expansion_coefficients(3)*fit_radii(radial_index)**4.0_real64 &
                +density_expansion_coefficients(4)*fit_radii(radial_index)**6.0_real64))**2.0_real64
        end do

        relative_rms_per_mille = sqrt(relative_rms_per_mille/(last_fit_index-first_fit_index+1))
        relative_rms_per_mille = relative_rms_per_mille/density_at_origin*1000.0_real64    ! In per mille of RHO

        ! Use Fermi-distribution moment derivatives to form the effective field-shift factors.

        fermi_parameters_fm(1) = fermi_parameters_bohr(1)*bohr_to_fm    ! 50% FALL OFF RADIUS C
        fermi_parameters_fm(2) = fermi_parameters_bohr(2)*bohr_to_fm
        ! SKIN THICKNESS a. 10% TO 90% FALL OFF DISTANCE t = 4.0*ln(3)*a

        linear_moment_weights(2) = 10.0_real64/7.0_real64*fermi_parameters_fm(1)**2.0_real64 + &
            & 30.0_real64/7.0_real64*(pi*fermi_parameters_fm(2))**2.0_real64
        linear_moment_weights(3) = 5.0_real64/3.0_real64*fermi_parameters_fm(1)**4.0_real64 + &
            110.0_real64/9.0_real64*(pi*fermi_parameters_fm(2)*fermi_parameters_fm(1))**2.0_real64 + &
            239.0_real64/9.0_real64*(pi*fermi_parameters_fm(2))**4.0_real64
        linear_moment_weights(4) = 20.0_real64/11.0_real64*fermi_parameters_fm(1)**6.0_real64 + &
            780.0_real64/33.0_real64*(pi*fermi_parameters_fm(2))**2.0_real64*fermi_parameters_fm(1)**4.0_real64 + &
            4100.0_real64/33.0_real64*(pi*fermi_parameters_fm(2))**4.0_real64*fermi_parameters_fm(1)**2.0_real64 + &
            8180.0_real64/33.0_real64*(pi*fermi_parameters_fm(2))**6.0_real64

        linear_field_factor = field_shift_factors(1)
        do moment_index=2,4
            linear_field_factor = linear_field_factor + field_shift_factors(moment_index)*linear_moment_weights(moment_index)
        end do
        field_shift_factors(5) = linear_field_factor              ! IS ENERGY IN GHZ / FM^2

        quadratic_moment_weights(2) = 25.0_real64/21.0_real64
        quadratic_moment_weights(3) = 25.0_real64/9.0_real64*fermi_parameters_fm(1)**2.0_real64 + &
            275.0_real64/27.0_real64*(pi*fermi_parameters_fm(2))**2.0_real64
        quadratic_moment_weights(4) = 50.0_real64/11.0_real64*fermi_parameters_fm(1)**4.0_real64 + &
            1300.0_real64/33.0_real64*(pi*fermi_parameters_fm(2)*fermi_parameters_fm(1))**2.0_real64 + &
            10250.0_real64/99.0_real64*(pi*fermi_parameters_fm(2))**4.0_real64

        quadratic_field_factor = 0.0_real64
        do moment_index=2,4
            quadratic_field_factor = quadratic_field_factor + &
                & field_shift_factors(moment_index)*quadratic_moment_weights(moment_index)
        end do
        field_shift_factors(6) = quadratic_field_factor              ! IS ENERGY IN GHZ / FM^2

        return

    end subroutine fit_electron_density
end module fit_electron_density_interface

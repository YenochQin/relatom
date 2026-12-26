! Interpolate the electron density used for field-shift factors.
module interpolate_electron_density_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: interpolate_electron_density
contains

    ! Interpolate the three density samples with d0 + d2*r^2 + d4*r^4 and return d0.
    subroutine interpolate_electron_density(sample_radii,sample_densities,density_at_origin)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        implicit none (type, external)

        ! Arguments
        real(real64), intent(out) :: density_at_origin
        real(real64),  intent(in) :: sample_radii(3), sample_densities(3)

        ! Local declarations
        real(real64) :: interp_matrix(3, 3), interp_inverse(3, 3)
        real(real64) :: interp_density_samples(3), interp_coefficients(3)

        real(real64) :: interp_determinant

        interp_density_samples(1) = sample_densities(1)
        interp_density_samples(2) = sample_densities(2)
        interp_density_samples(3) = sample_densities(3)

        interp_matrix(1,1) = 1.0_real64
        interp_matrix(1,2) = sample_radii(1)**2.0_real64
        interp_matrix(1,3) = sample_radii(1)**4.0_real64
        interp_matrix(2,1) = 1.0_real64
        interp_matrix(2,2) = sample_radii(2)**2.0_real64
        interp_matrix(2,3) = sample_radii(2)**4.0_real64
        interp_matrix(3,1) = 1.0_real64
        interp_matrix(3,2) = sample_radii(3)**2.0_real64
        interp_matrix(3,3) = sample_radii(3)**4.0_real64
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

        ! Return the density at the origin in atomic units.
        density_at_origin = interp_coefficients(1)

        return
    end subroutine interpolate_electron_density
end module interpolate_electron_density_interface

! Evaluate the near-origin radial density contribution used in the field shift.
module field_shift_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: field_shift_radial_integral
contains

    ! Use (P_a P_b + Q_a Q_b) / (4 pi r^2) for the orbital-pair density.
    ! Extrapolate to r = 0 using three samples at positive radii.
    real(real64) function field_shift_radial_integral (bra_orbital_index,ket_orbital_index,density_area)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use isotope_radial_factors, only: contact_samples, pair_density
        use radial_grid_state, only: radial_grid

        ! Procedure interfaces
        use interpolate_electron_density_interface, only: interpolate_electron_density
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: bra_orbital_index, ket_orbital_index
        real(real64), intent(in) :: density_area(2:)
        integer :: i, sample
        real(real64) :: sample_radii(size(contact_samples)), sample_densities(size(contact_samples))
        real(real64) :: density_at_origin

        do sample = 1,size(contact_samples)
            i = contact_samples(sample)
            sample_radii(sample) = radial_grid(i)
            sample_densities(sample) = pair_density(bra_orbital_index,ket_orbital_index,i,density_area(i))
        end do
        call interpolate_electron_density (sample_radii,sample_densities,density_at_origin)
        field_shift_radial_integral = density_at_origin
        return
    end function field_shift_radial_integral
end module field_shift_radial_integral_interface

! Evaluate the near-origin radial density contribution used in the field shift.
module field_shift_radial_integral_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: field_shift_radial_integral
contains

    ! Use (P_a P_b + Q_a Q_b) / (4 pi r^2) for the orbital-pair density.
    ! Extrapolate to r = 0 using three samples at positive radii.
    real(real64) function field_shift_radial_integral (bra_orbital_index, ket_orbital_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: pi
        use radial_grid_state, only: radial_grid
        use radial_wavefunctions, only: orbitals => current_radial_orbitals

        ! Procedure interfaces
        use interpolate_electron_density_interface, only: interpolate_electron_density
        implicit none (type, external)

        ! Arguments
        integer  :: bra_orbital_index, ket_orbital_index

        ! Local declarations
        integer :: radial_index, sample_index, first_grid_index
        real(real64) :: sample_radii(3), sample_densities(3)
        real(real64) :: density_at_origin

        first_grid_index = 10

        sample_index = 1
        do radial_index = first_grid_index,first_grid_index+4,2
            sample_radii(sample_index) = radial_grid(radial_index)
            sample_densities(sample_index) = (orbitals%large_components(radial_index,bra_orbital_index)* &
                & orbitals%large_components(radial_index, &
                & ket_orbital_index) + orbitals%small_components(radial_index,bra_orbital_index)* &
                & orbitals%small_components(radial_index,ket_orbital_index))/(4.0_real64*pi*radial_grid(radial_index)* &
                    & radial_grid(radial_index))
            sample_index = sample_index + 1
        end do
        call interpolate_electron_density (sample_radii,sample_densities,density_at_origin)
        field_shift_radial_integral = density_at_origin
        return
    end function field_shift_radial_integral
end module field_shift_radial_integral_interface

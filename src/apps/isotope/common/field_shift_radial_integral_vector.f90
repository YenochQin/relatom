! Tabulate the radial density contribution used to fit field-shift factors.
module field_shift_radial_integral_vector_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: field_shift_radial_integral_vector
contains

    ! Use (P_a P_b + Q_a Q_b) / (4 pi r^2) for the orbital-pair density.
    subroutine field_shift_radial_integral_vector (bra_orbital_index,ket_orbital_index,orbital_density_profiles, &
        & nuclear_grid_point_count,density_area)
        !  Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use grasp_parameters,    only: max_orbitals
        use isotope_radial_factors, only: pair_density
        implicit none (type, external)

        ! Arguments and local declarations
        integer, intent(in) :: bra_orbital_index, ket_orbital_index
        real(real64), intent(in) :: density_area(2:)
        integer :: radial_index
        integer, intent(in) :: nuclear_grid_point_count
        real(real64), intent(inout) :: orbital_density_profiles(max_orbitals, max_orbitals, nuclear_grid_point_count)

        do radial_index = 2, nuclear_grid_point_count
            orbital_density_profiles(bra_orbital_index,ket_orbital_index,radial_index) = &
                pair_density(bra_orbital_index,ket_orbital_index,radial_index,density_area(radial_index))
        end do
        return
    end subroutine field_shift_radial_integral_vector
end module field_shift_radial_integral_vector_interface

! Form finite-difference deferred corrections for the radial integration source.
module calculate_deferred_corrections_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: calculate_deferred_corrections
contains

    subroutine calculate_deferred_corrections(orbital_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use atomic_calculation_state, only: large_deferred_correction, small_deferred_correction
        use radial_grid_state, only: radial_point_count
        use radial_difference_coefficients, only: scf_origin_last, deferred_correction
        use radial_wavefunctions, only: orbitals => current_radial_orbitals
        implicit none (type, external)

        ! Arguments
        integer, intent(in) :: orbital_index

        integer :: i, last

        last = orbitals%last_grid_index(orbital_index)
        large_deferred_correction(:radial_point_count) = 0
        small_deferred_correction(:radial_point_count) = 0
        do i=scf_origin_last,last-3
            large_deferred_correction(i) = deferred_correction(orbitals%large_components(:last,orbital_index),i)
            small_deferred_correction(i) = deferred_correction(orbitals%small_components(:last,orbital_index),i)
        end do
    end subroutine calculate_deferred_corrections
end module calculate_deferred_corrections_interface

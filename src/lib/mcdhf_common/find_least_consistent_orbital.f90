! Select the orbital with the largest radial self-consistency error.
module find_least_consistent_orbital_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: find_least_consistent_orbital
contains

    ! Choose the varied orbital with the largest positive error. Return zero if no orbital qualifies.
    ! A negative index identifies an invalid varied orbital before any comparison.
    subroutine find_least_consistent_orbital(orbital_index)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: real64
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use fixed_orbital_flags, only: is_orbital_fixed
        use orbital_csf_basis, only: orbital_count
        use scf_iteration_state, only: orbital_self_consistency_errors
        implicit none (type, external)

        ! Arguments
        integer , intent(out) :: orbital_index

        ! Local declarations
        integer :: candidate_orbital_index
        real(real64) :: largest_self_consistency_error

        orbital_index = 0
        largest_self_consistency_error = 0.0_real64
        do candidate_orbital_index = 1, orbital_count
            if (is_orbital_fixed(candidate_orbital_index)) cycle
            if (.not. ieee_is_finite(orbital_self_consistency_errors(candidate_orbital_index))) then
                orbital_index = -candidate_orbital_index
                return
            end if
            if (orbital_self_consistency_errors(candidate_orbital_index) <= largest_self_consistency_error) cycle
            largest_self_consistency_error = orbital_self_consistency_errors(candidate_orbital_index)
            orbital_index = candidate_orbital_index
        end do
        return
    end subroutine find_least_consistent_orbital
end module find_least_consistent_orbital_interface

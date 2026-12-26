module transition_matrix_workspace
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    integer :: transition_matrix_capacity
    ! The legacy cache stored both directions of each ordered orbital pair.
    real(real64), allocatable :: cached_forward_babushkin_elements(:), cached_reverse_babushkin_elements(:), &
        cached_forward_coulomb_elements(:), cached_reverse_coulomb_elements(:), &
        cached_forward_magnetic_elements(:), cached_reverse_magnetic_elements(:)
    integer, allocatable :: cached_first_orbital_indices(:), cached_second_orbital_indices(:)
    integer :: transition_multipole_rank, transition_multipole_type
    integer :: transition_coefficient_capacity
    real(real64), allocatable :: transition_angular_coefficients(:)
    integer, allocatable :: transition_bra_csf_indices(:), transition_ket_csf_indices(:)
    integer :: stored_transition_integral_count, transition_integral_count
    integer, allocatable :: transition_integral_coefficient_offsets(:), packed_transition_integral_labels(:)
    integer :: requested_multipole_count
    integer, allocatable :: requested_multipole_codes(:)
    logical :: transition_option_flags(10)
    integer :: initial_mixing_unit, final_mixing_unit
contains
    subroutine resize_multipole_codes(new_size, used)
        integer, intent(in) :: new_size, used
        integer, allocatable :: resized(:)

        allocate(resized(new_size))
        if (used > 0) resized(:used) = requested_multipole_codes(:used)
        call move_alloc(resized, requested_multipole_codes)
    end subroutine resize_multipole_codes
end module transition_matrix_workspace

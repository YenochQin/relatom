module transition_matrix_workspace
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: real64
    implicit none (type, external)

    ! Module interface
    private :: real64

    ! Module state
    integer :: transition_multipole_rank, transition_multipole_type
    integer :: transition_coefficient_capacity
    real(real64), allocatable :: transition_angular_coefficients(:)
    integer, allocatable :: transition_bra_csf_indices(:), transition_ket_csf_indices(:)
    integer :: transition_integral_count
    integer, allocatable :: transition_integral_coefficient_offsets(:), packed_transition_integral_labels(:)
    integer :: requested_multipole_count
    integer, allocatable :: requested_multipole_codes(:)
    logical :: transition_option_flags(10)
    integer :: initial_mixing_unit, final_mixing_unit
contains
    ! The group count is known before any labels are read. Only the offsets
    ! need an extra element, including the zero sentinel for an empty block.
    subroutine reserve_transition_groups(groups, status)
        integer, intent(in) :: groups
        integer, intent(out) :: status

        status = 0
        if (allocated(packed_transition_integral_labels)) then
            if (size(packed_transition_integral_labels) >= groups) return
            deallocate(packed_transition_integral_labels, transition_integral_coefficient_offsets)
        end if
        allocate(packed_transition_integral_labels(groups), transition_integral_coefficient_offsets(groups+1), stat=status)
    end subroutine reserve_transition_groups

    subroutine resize_multipole_codes(new_size, used)
        integer, intent(in) :: new_size, used
        integer, allocatable :: resized(:)

        allocate(resized(new_size))
        if (used > 0) resized(:used) = requested_multipole_codes(:used)
        call move_alloc(resized, requested_multipole_codes)
    end subroutine resize_multipole_codes
end module transition_matrix_workspace

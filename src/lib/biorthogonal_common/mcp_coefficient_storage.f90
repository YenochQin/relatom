module mcp_coefficient_storage
    ! Module dependencies
    use, intrinsic :: iso_fortran_env, only: int32, real64
    implicit none (type, external)

    ! Module interface
    private :: int32, real64

    ! Module state
    integer(int32) :: mcp_coefficient_count, mcp_integral_count
    ! Consecutive end offsets delimit the coefficients for each packed orbital pair.
    ! Each coefficient has one bra CSF index and one ket CSF index.
    integer(int32), pointer :: mcp_bra_csf_indices(:), mcp_ket_csf_indices(:), &
        mcp_packed_orbital_pairs(:), mcp_coefficient_end_offsets(:)
    real(real64), pointer :: mcp_coefficient_values(:)
contains
    subroutine read_transfer_group(unit)
        integer, intent(in) :: unit
        integer :: i

        read(unit) mcp_integral_count, mcp_coefficient_count
        allocate(mcp_bra_csf_indices(mcp_coefficient_count), mcp_ket_csf_indices(mcp_coefficient_count), &
            mcp_coefficient_values(mcp_coefficient_count), mcp_packed_orbital_pairs(mcp_integral_count), &
            mcp_coefficient_end_offsets(mcp_integral_count))
        do i = 1,mcp_integral_count
            read(unit) mcp_packed_orbital_pairs(i), mcp_coefficient_end_offsets(i)
        end do
        do i = 1,mcp_coefficient_count
            read(unit) mcp_coefficient_values(i), mcp_bra_csf_indices(i), mcp_ket_csf_indices(i)
        end do
    end subroutine

    subroutine release_transfer_group()
        deallocate(mcp_bra_csf_indices, mcp_ket_csf_indices, mcp_coefficient_values, &
            mcp_packed_orbital_pairs, mcp_coefficient_end_offsets)
    end subroutine
end module mcp_coefficient_storage

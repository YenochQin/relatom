module sort_biorthogonal_mcp_interface
    implicit none (type, external)

    ! Module interface
    private
    public :: sort_biorthogonal_mcp
contains

    ! Sort one kappa group's contributions by packed orbital pair.
    ! Write each unique pair with its inclusive end offset, then each coefficient with its bra and ket CSF indices.
    subroutine sort_biorthogonal_mcp(nfile, number, kstart, name, kamax, process_layout)
        ! Module dependencies
        use biorthogonal_subshell_layout, only: kappa_coefficient_units
        use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        use grasp_parameters,   only: orbital_index_radix
        use orbital_csf_basis, only: csf_count, orbital_count
        use mcp_coefficient_storage, only: mcp_coefficient_values, mcp_packed_orbital_pairs, mcp_coefficient_end_offsets, &
            mcp_bra_csf_indices, mcp_ket_csf_indices, mcp_coefficient_count, mcp_integral_count
        implicit none (type, external)

        ! Arguments
        integer :: heap_slot, integral_index
        integer, intent(in) :: nfile
        integer, intent(in) :: number
        integer  :: kstart
        integer, intent(in) :: kamax
        integer, optional, intent(in) :: process_layout(2)  ! MPI process count and rank
        character(*), intent(in) :: name

        ! Local declarations
        integer :: storage_status
        integer :: mcp_record_index, heap_root, heap_end, held_bra_csf_index, held_ket_csf_index, held_packed_orbital_pair, &
            heap_child, &
            & current_packed_orbital_pair
        real(real64) :: held_coefficient

        rewind (kappa_coefficient_units(nfile))

        mcp_coefficient_count = number
        allocate(mcp_bra_csf_indices(mcp_coefficient_count), stat=storage_status)
        if (storage_status /= 0) error stop "sort_biorthogonal_mcp: cannot allocate mcp_bra_csf_indices"
        allocate(mcp_ket_csf_indices(mcp_coefficient_count), stat=storage_status)
        if (storage_status /= 0) error stop "sort_biorthogonal_mcp: cannot allocate mcp_ket_csf_indices"
        allocate(mcp_packed_orbital_pairs(mcp_coefficient_count), stat=storage_status)
        if (storage_status /= 0) error stop "sort_biorthogonal_mcp: cannot allocate mcp_packed_orbital_pairs"
        allocate(mcp_coefficient_values(mcp_coefficient_count), stat=storage_status)
        if (storage_status /= 0) error stop "sort_biorthogonal_mcp: cannot allocate mcp_coefficient_values"
        allocate(mcp_coefficient_end_offsets(mcp_coefficient_count), stat=storage_status)
        if (storage_status /= 0) error stop "sort_biorthogonal_mcp: cannot allocate mcp_coefficient_end_offsets"
        ! Read the unsorted records from this kappa group's scratch unit.
        do mcp_record_index = 1, mcp_coefficient_count
            read (kappa_coefficient_units(nfile)) mcp_bra_csf_indices(mcp_record_index), mcp_ket_csf_indices(mcp_record_index), &
                mcp_packed_orbital_pairs(mcp_record_index), mcp_coefficient_values(mcp_record_index)
        end do
        ! Heapsort the packed pair labels, carrying the coefficient and both CSF indices with each label.
        if (mcp_coefficient_count > 1) then
            heap_root = mcp_coefficient_count/2 + 1
            heap_end = mcp_coefficient_count
            do
                if (heap_root > 1) then
                    heap_root = heap_root - 1
                    held_bra_csf_index = mcp_bra_csf_indices(heap_root)
                    held_ket_csf_index = mcp_ket_csf_indices(heap_root)
                    held_packed_orbital_pair = mcp_packed_orbital_pairs(heap_root)
                    held_coefficient = mcp_coefficient_values(heap_root)
                else
                    held_bra_csf_index = mcp_bra_csf_indices(heap_end)
                    held_ket_csf_index = mcp_ket_csf_indices(heap_end)
                    held_packed_orbital_pair = mcp_packed_orbital_pairs(heap_end)
                    held_coefficient = mcp_coefficient_values(heap_end)
                    mcp_bra_csf_indices(heap_end) = mcp_bra_csf_indices(1)
                    mcp_ket_csf_indices(heap_end) = mcp_ket_csf_indices(1)
                    mcp_packed_orbital_pairs(heap_end) = mcp_packed_orbital_pairs(1)
                    mcp_coefficient_values(heap_end) = mcp_coefficient_values(1)
                    heap_end = heap_end - 1
                    if (heap_end == 1) then
                        mcp_bra_csf_indices(1) = held_bra_csf_index
                        mcp_ket_csf_indices(1) = held_ket_csf_index
                        mcp_packed_orbital_pairs(1) = held_packed_orbital_pair
                        mcp_coefficient_values(1) = held_coefficient
                        exit
                    end if
                end if
                heap_slot = heap_root
                heap_child = heap_root + heap_root
                do while (heap_child <= heap_end)
                    if (heap_child < heap_end) then
                        if (mcp_packed_orbital_pairs(heap_child) < mcp_packed_orbital_pairs(heap_child+1)) heap_child = &
                            & heap_child + 1
                    end if
                    if (held_packed_orbital_pair < mcp_packed_orbital_pairs(heap_child)) then
                        mcp_bra_csf_indices(heap_slot) = mcp_bra_csf_indices(heap_child)
                        mcp_ket_csf_indices(heap_slot) = mcp_ket_csf_indices(heap_child)
                        mcp_packed_orbital_pairs(heap_slot) = mcp_packed_orbital_pairs(heap_child)
                        mcp_coefficient_values(heap_slot) = mcp_coefficient_values(heap_child)
                        heap_slot = heap_child
                        heap_child = heap_child + heap_child
                    else
                        heap_child = heap_end + 1
                    end if
                end do
                mcp_bra_csf_indices(heap_slot) = held_bra_csf_index
                mcp_ket_csf_indices(heap_slot) = held_ket_csf_index
                mcp_packed_orbital_pairs(heap_slot) = held_packed_orbital_pair
                mcp_coefficient_values(heap_slot) = held_coefficient
            end do
        end if
        ! Find the last coefficient index for each run of equal pair labels.
        mcp_integral_count = 1
        current_packed_orbital_pair = mcp_packed_orbital_pairs(1)
        do mcp_record_index = 1, mcp_coefficient_count
            if (mcp_packed_orbital_pairs(mcp_record_index) == current_packed_orbital_pair) cycle
            mcp_coefficient_end_offsets(mcp_integral_count) = mcp_record_index - 1
            mcp_integral_count = mcp_integral_count + 1
            current_packed_orbital_pair = mcp_packed_orbital_pairs(mcp_record_index)
        end do

        mcp_coefficient_end_offsets(mcp_integral_count) = mcp_coefficient_count
        do integral_index = 1, mcp_integral_count
            mcp_packed_orbital_pairs(integral_index) = mcp_packed_orbital_pairs(mcp_coefficient_end_offsets(integral_index))
        end do
        ! The first kappa group starts the block record sequence. MPI also records the process count and rank.
        if (nfile == 1) then
            if (present(process_layout)) then
                write (biorthogonal_angular_unit) csf_count, orbital_count, kamax, process_layout
            else
                write (biorthogonal_angular_unit) csf_count, orbital_count, kamax
            end if
        end if
        ! Write this group's counts, pair index and coefficient records.
        write (biorthogonal_angular_unit) mcp_integral_count, mcp_coefficient_count
        do integral_index = 1, mcp_integral_count
            write (biorthogonal_angular_unit) mcp_packed_orbital_pairs(integral_index), mcp_coefficient_end_offsets(integral_index)
        end do
        do mcp_record_index = 1, mcp_coefficient_count
            write (biorthogonal_angular_unit) mcp_coefficient_values(mcp_record_index), mcp_bra_csf_indices(mcp_record_index), &
                mcp_ket_csf_indices(mcp_record_index)
        end do
        if (associated(mcp_bra_csf_indices)) then
            deallocate(mcp_bra_csf_indices)
        else
            write(error_unit,'(a)') "sort_biorthogonal_mcp: mcp_bra_csf_indices is not allocated"
        end if
        if (associated(mcp_ket_csf_indices)) then
            deallocate(mcp_ket_csf_indices)
        else
            write(error_unit,'(a)') "sort_biorthogonal_mcp: mcp_ket_csf_indices is not allocated"
        end if
        if (associated(mcp_packed_orbital_pairs)) then
            deallocate(mcp_packed_orbital_pairs)
        else
            write(error_unit,'(a)') "sort_biorthogonal_mcp: mcp_packed_orbital_pairs is not allocated"
        end if
        if (associated(mcp_coefficient_values)) then
            deallocate(mcp_coefficient_values)
        else
            write(error_unit,'(a)') "sort_biorthogonal_mcp: mcp_coefficient_values is not allocated"
        end if
        if (associated(mcp_coefficient_end_offsets)) then
            deallocate(mcp_coefficient_end_offsets)
        else
            write(error_unit,'(a)') "sort_biorthogonal_mcp: mcp_coefficient_end_offsets is not allocated"
        end if
        return
        return
    end subroutine sort_biorthogonal_mcp
end module sort_biorthogonal_mcp_interface

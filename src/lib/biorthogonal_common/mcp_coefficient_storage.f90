! A group owns its directory and one reusable window into the three payload columns.
module mcp_coefficient_storage
    use iso_fortran_env, only: int32, int64, real64
    use biorthogonal_profile, only: profile_enabled, report_window
    use biorthogonal_staging, only: segment_capacity
    use biorthogonal_subshell_mapping, only: active_orbital_positions_by_group, active_kappa_group_capacity
    use grasp_parameters, only: orbital_index_radix
    implicit none (type, external)
    private
    public :: read_transfer_group, release_transfer_group, apply_subshell_transfer
    integer(int32), protected, public :: mcp_integral_count, mcp_coefficient_count
    integer :: head(active_kappa_group_capacity), stream, first, last
    integer, allocatable :: next_pair(:), source_shell(:)
    integer(int32), allocatable :: starts(:), bra(:), ket(:)
    real(real64), allocatable :: weights(:)
    integer(int64) :: payload, loads, loaded_records
contains
    subroutine read_transfer_group(unit, group)
        integer, intent(in) :: unit, group
        integer :: i, p, q, target, capacity
        integer(int32), allocatable :: labels(:)

        loads = 0
        loaded_records = 0
        stream = unit
        read(unit) mcp_integral_count, mcp_coefficient_count
        allocate(labels(mcp_integral_count),starts(0:mcp_integral_count), &
            next_pair(mcp_integral_count),source_shell(mcp_integral_count))
        read(unit) labels, starts
        inquire(unit=unit,pos=payload)
        head = 0
        ! Prepend in reverse order to preserve increasing packed labels for each target.
        do i = mcp_integral_count,1,-1
            p = labels(i)/orbital_index_radix
            q = mod(labels(i),orbital_index_radix)
            source_shell(i) = active_orbital_positions_by_group(group,p)
            target = active_orbital_positions_by_group(group,q)
            if (min(source_shell(i),target) < 1 .or. max(source_shell(i),target) > size(head)) &
                error stop "Invalid transfer directory mapping"
            if (source_shell(i) >= target) cycle
            next_pair(i) = head(target)
            head(target) = i
        end do
        capacity = min(mcp_coefficient_count,segment_capacity())
        allocate(bra(capacity),ket(capacity),weights(capacity))
        first = 1
        last = 0
        if (capacity > 0 .and. capacity == mcp_coefficient_count) call load_window(1,capacity)
    end subroutine

    subroutine load_window(begin_index, end_index)
        integer, intent(in) :: begin_index, end_index
        integer(int64) :: column
        integer :: n
        first = begin_index
        n = min(size(weights),end_index-first+1)
        last = first-1+n
        loads = loads+1
        loaded_records = loaded_records+n
        column = 4_int64*mcp_coefficient_count
        read(stream,pos=payload+4_int64*(first-1)) bra(:n)
        read(stream,pos=payload+column+4_int64*(first-1)) ket(:n)
        read(stream,pos=payload+2*column+8_int64*(first-1)) weights(:n)
    end subroutine

    ! Complete every segment in this power before the caller reduces the vector.
    subroutine apply_subshell_transfer(input, shell, column, output)
        real(real64), intent(in) :: input(:,:), column(:)
        integer, intent(in) :: shell
        real(real64), intent(out) :: output(:,:)
        integer :: pair, row, i, level
        real(real64) :: factor

        output = 0.0_real64
        pair = head(shell)
        do while (pair /= 0)
            row = starts(pair-1)+1
            do while (row <= starts(pair))
                if (row < first .or. row > last) call load_window(row,starts(pair))
                do i = row-first+1,min(last,starts(pair))-first+1
                    factor = column(source_shell(pair))*weights(i)
                    do level = 1,size(input,2)
                        output(bra(i),level) = output(bra(i),level) + factor*input(ket(i),level)
                    end do
                end do
                row = min(last,starts(pair))+1
            end do
            pair = next_pair(pair)
        end do
    end subroutine

    subroutine release_transfer_group()
        ! Indexed reads need not end at the final contribution.
        read(stream,pos=payload+16_int64*mcp_coefficient_count)
        if (profile_enabled) call report_window(size(weights),loads,loaded_records)
        deallocate(bra,ket,weights,starts,next_pair,source_shell)
    end subroutine
end module mcp_coefficient_storage

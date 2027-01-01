! Read-only ranges into the original f-shell coefficient tables, keyed by (w,2Q,2L,2S,2J).
module jj2lsj_f_ranges
    ! Module dependencies
    use iso_fortran_env, only: error_unit
    use ls_jj_subshell_terms, only: ls_jj_me
    use ls_jj_coefficients_low_j, only: ls_jj_f_5
    use ls_jj_coefficients_f6, only: ls_jj_f_6
    use ls_jj_coefficients_f7, only: ls_jj_f_7
    implicit none (type, external)

    ! Module interface
    private
    public :: prepare_f_index, find_f_record, indexes

    ! Derived types
    type :: prefix_range
        ! Components
        integer :: key(5), first, last
    end type

    type :: table_index
        ! Components
        logical :: attempted = .false.
        type(prefix_range), allocatable :: ranges(:)
    end type

    ! Module state
    type(table_index), protected, save :: indexes(5:7)
contains
    ! Called only by the serial LS basis builder, once per needed effective occupation.
    subroutine prepare_f_index(occupation)
        ! Arguments
        integer, intent(in) :: occupation

        ! Local declarations
        character(64) :: reason

        if (occupation < 5 .or. occupation > 7) return
        if (indexes(occupation)%attempted) return
        indexes(occupation)%attempted = .true.
        select case (occupation)
        case (5)
            call build_ranges(ls_jj_f_5,indexes(5)%ranges,reason)
        case (6)
            call build_ranges(ls_jj_f_6,indexes(6)%ranges,reason)
        case (7)
            call build_ranges(ls_jj_f_7,indexes(7)%ranges,reason)
        end select
        if (reason /= "") write(error_unit,"(a,i0,3a)") "Warning [jj2lsj] f",occupation,": ",trim(reason), &
            ". Using linear lookup."
    end subroutine prepare_f_index

    pure function prefix(entry) result(key)
        ! Arguments
        type(ls_jj_me), intent(in) :: entry

        ! Function result
        integer :: key(5)

        key = [entry%ls_term_index,entry%ls_two_quasispin,entry%ls_two_l,entry%ls_two_s,entry%ls_two_j]
    end function prefix

    pure function partners(entry) result(key)
        ! Arguments
        type(ls_jj_me), intent(in) :: entry

        ! Function result
        integer :: key(5)

        key = [entry%lower_j_occupation,entry%lower_two_quasispin,entry%lower_term_two_j, &
            entry%upper_two_quasispin,entry%upper_term_two_j]
    end function partners

    ! A negative result gives the insertion position for a missing prefix.
    pure integer function locate(ranges, key) result(position)
        ! Arguments
        type(prefix_range), intent(in) :: ranges(:)
        integer, intent(in) :: key(5)

        ! Local declarations
        integer :: low, high, mid, field

        low = 1
        high = size(ranges)
        do while (low <= high)
            mid = low+(high-low)/2
            do field = 1,5
                if (key(field) < ranges(mid)%key(field)) then
                    high = mid-1
                    exit
                else if (key(field) > ranges(mid)%key(field)) then
                    low = mid+1
                    exit
                end if
            end do
            if (field > 5) then
                position = mid
                return
            end if
        end do
        position = -low
    end function locate

    subroutine build_ranges(table, ranges, reason)
        ! Arguments
        type(ls_jj_me), contiguous, intent(in) :: table(:)
        type(prefix_range), allocatable, intent(out) :: ranges(:)
        character(*), intent(out) :: reason

        ! Local declarations
        type(prefix_range), allocatable :: pending(:)
        integer :: i, j, count, first, last, pos, status, key(5)

        if (size(table) == 0) then
            reason = "empty coefficient table"
            return
        end if
        reason = ""
        count = 1
        do i = 2,size(table)
            if (any(prefix(table(i)) /= prefix(table(i-1)))) count = count+1
        end do
        allocate(pending(count),stat=status)
        if (status /= 0) then
            reason = "cannot allocate coefficient index"
            return
        end if

        ! Sort only the directory. Publish it after validating every run and full key.
        first = 1
        count = 0
        do while (first <= size(table))
            key = prefix(table(first))
            pos = -locate(pending(:count),key)
            if (pos < 1) then
                reason = "noncontiguous coefficient prefix"
                return
            end if
            last = first
            do while (last < size(table))
                if (any(prefix(table(last+1)) /= key)) exit
                last = last+1
                do j = first,last-1
                    if (all(partners(table(j)) == partners(table(last)))) then
                        reason = "duplicate coefficient key"
                        return
                    end if
                end do
            end do
            do i = count,pos,-1
                pending(i+1) = pending(i)
            end do
            pending(pos) = prefix_range(key,first,last)
            count = count+1
            first = last+1
        end do
        call move_alloc(pending,ranges)
    end subroutine build_ranges

    pure subroutine find_f_record(occupation, key, jj, position, entry)
        ! Arguments
        integer, intent(in) :: occupation, key(5), jj(5)
        integer, intent(out) :: position
        type(ls_jj_me), intent(out) :: entry

        select case (occupation)
        case (5)
            call search(ls_jj_f_5,indexes(5),key,jj,position,entry)
        case (6)
            call search(ls_jj_f_6,indexes(6),key,jj,position,entry)
        case (7)
            call search(ls_jj_f_7,indexes(7),key,jj,position,entry)
        case default
            error stop "JJ2LSJ invalid effective f occupation"
        end select
    end subroutine find_f_record

    pure subroutine search(table, index, key, jj, position, entry)
        ! Arguments
        type(ls_jj_me), contiguous, intent(in) :: table(:)
        type(table_index), intent(in) :: index
        integer, intent(in) :: key(5), jj(5)
        integer, intent(out) :: position
        type(ls_jj_me), intent(out) :: entry

        ! Local declarations
        integer :: i, slot

        position = 0
        if (allocated(index%ranges)) then
            slot = locate(index%ranges,key)
            if (slot < 1) return
            do i = index%ranges(slot)%first,index%ranges(slot)%last
                if (all(partners(table(i)) == jj)) then
                    position = i
                    exit
                end if
            end do
        else
            ! Preserve first-match semantics for unavailable or invalid directories.
            do i = 1,size(table)
                if (table(i)%ls_term_index /= key(1)) cycle
                if (table(i)%ls_two_quasispin /= key(2)) cycle
                if (table(i)%ls_two_l /= key(3)) cycle
                if (table(i)%ls_two_s /= key(4)) cycle
                if (table(i)%ls_two_j /= key(5)) cycle
                if (all(partners(table(i)) == jj)) then
                    position = i
                    exit
                end if
            end do
        end if
        if (position /= 0) entry = table(position)
    end subroutine search
end module jj2lsj_f_ranges

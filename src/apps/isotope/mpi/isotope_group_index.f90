! One representative names the complete key in the immutable V3 descriptor pool.
module isotope_group_index
    use iso_fortran_env, only: int64, int8
    use memory_budget, only: checked_product,checked_add,invalid
    use orbital_csf_basis, only: csf_count, orbital_count, max_orbitals
    use csf_quantum_queries, only: csf_total_j_code, csf_parity_code, csf_occupation
    use isotope_pair_filter, only: occupation_change, screen_isotope_pair, scalar_transfer, one_body, two_body
    implicit none (type, external)
    private
    public :: group_builder, group_table, heap_entry, integer_bytes

    integer(int64), parameter :: modulus = 2147483647_int64
    integer, parameter :: integer_bytes = storage_size(0)/8
    type :: heap_entry
        integer :: position, last
    end type

    ! All offsets are one based. Each neighbor interval starts with the
    ! group itself, then one-body links, then the remaining SMS links.
    type :: group_table
        integer, pointer, contiguous :: group_of(:) => null(), members(:) => null(), starts(:) => null()
        integer, pointer, contiguous :: offsets(:) => null(), one_end(:) => null(), neighbors(:) => null()
    contains
        procedure :: bind
    end type

    ! Construction scratch (including D2 deletions and the old edge
    ! allocation) is gone when the shared window and private heaps coexist.
    type, public :: index_layout
        integer(int64) :: construction=0, publish_private=0, shared=0, heap=0, peak=invalid
    end type

    type :: group_builder
        integer :: groups = 0, edges = 0, max_degree = 0, split_groups = 0, largest = 0
        integer(int64) :: construction = 0, publish_private = 0
        integer(int64) :: words = 0, peak = 0, deletions = 0, comparisons = 0
        integer, allocatable :: group_of(:), representative(:), counts(:), degrees(:), links(:,:), scratch(:)
    contains
        procedure :: build
        procedure :: publish
        procedure :: layout
    end type
contains
    pure function layout(builder,ranks) result(cost)
        class(group_builder), intent(in) :: builder
        integer, intent(in) :: ranks
        type(index_layout) :: cost
        integer(int64) :: publish

        if (ranks < 1 .or. builder%words <= 0) return
        cost%construction = builder%construction
        cost%publish_private = builder%publish_private
        cost%shared = checked_product(builder%words,int(integer_bytes,int64))
        cost%heap = checked_product(int(builder%max_degree,int64),storage_size(heap_entry(0,0),kind=int64)/8)
        publish = checked_add(checked_add(cost%publish_private,cost%shared),checked_product(cost%heap,int(ranks,int64)))
        if (min(publish,cost%construction) >= 0) cost%peak = max(cost%construction,publish)
    end function

    subroutine bind(table, storage, groups)
        class(group_table), intent(out) :: table
        integer, contiguous, target, intent(inout) :: storage(:)
        integer, intent(in) :: groups
        integer :: first

        table%group_of => storage(:csf_count)
        table%members => storage(csf_count+1:2*csf_count)
        first = 2*csf_count+1
        table%starts => storage(first:first+groups)
        first = first+groups+1
        table%offsets => storage(first:first+groups)
        first = first+groups+1
        table%one_end => storage(first:first+groups-1)
        table%neighbors => storage(first+groups:)
    end subroutine

    logical function same_key(left,right)
        integer, intent(in) :: left,right
        integer :: orbital
        same_key = .false.
        if (csf_total_j_code(left) /= csf_total_j_code(right)) return
        if (csf_parity_code(left) /= csf_parity_code(right)) return
        do orbital = 1, orbital_count
            if (csf_occupation(orbital,left) /= csf_occupation(orbital,right)) return
        end do
        same_key = .true.
    end function

    subroutine build(builder, need_one, need_sms, budget, use_deletions)
        class(group_builder), intent(out) :: builder
        logical, intent(in) :: need_one, need_sms
        integer(int64), intent(in) :: budget
        logical, optional, intent(in) :: use_deletions
        integer, allocatable :: buckets(:)
        integer :: csf, orbital, group, other, slot, status, capacity, order
        integer :: head(-huge(0_int8):huge(0_int8)), symmetry
        integer(int64) :: hash, work, required
        logical :: indexed, ok

        ! Bound every packed index including the final end sentinel. All size
        ! arithmetic below is linear in default integers widened before use.
        if (csf_count < 2 .or. csf_count >= huge(0)/2) return
        work = 6_int64*csf_count*integer_bytes
        if (work > budget) return
        builder%peak = work
        allocate(buckets(csf_count), builder%group_of(csf_count), builder%representative(csf_count), &
            builder%counts(csf_count), builder%degrees(csf_count), builder%scratch(csf_count), stat=status)
        if (status /= 0) return
        buckets = 0
        builder%counts = 0
        do csf = 1, csf_count
            hash = csf_total_j_code(csf)*csf_parity_code(csf)
            do orbital = 1, orbital_count
                hash = modulo(131*hash + csf_occupation(orbital,csf),modulus)
            end do
            slot = 1 + int(modulo(hash,int(csf_count,int64)))
            group = buckets(slot)
            do while (group /= 0)
                if (same_key(csf,builder%representative(group))) exit
                group = builder%scratch(group)
            end do
            if (group == 0) then
                builder%groups = builder%groups + 1
                group = builder%groups
                builder%representative(group) = csf
                builder%scratch(group) = buckets(slot)
                buckets(slot) = group
            end if
            builder%group_of(csf) = group
            builder%counts(group) = builder%counts(group)+1
        end do
        builder%largest = maxval(builder%counts(:builder%groups))
        indexed = .false.
        if (present(use_deletions)) indexed = use_deletions
        if (builder%groups == csf_count .and. .not. indexed) return
        deallocate(buckets)
        work = 5_int64*csf_count*integer_bytes

        ! Each noncontiguous group ends later than its first row + size - 1.
        do csf = 1,csf_count
            builder%scratch(builder%group_of(csf)) = csf
        end do
        do group = 1,builder%groups
            if (builder%scratch(group)-builder%representative(group)+1 > builder%counts(group)) &
                builder%split_groups = builder%split_groups+1
        end do

        builder%degrees = 1
        capacity = 0
        order = merge(two_body,one_body,need_sms)
        if (indexed) then
            call deletion_links(ok)
            if (.not. ok) return
        else
            ! D1: reuse hash chains for same-symmetry groups, including split blocks.
            head = 0
            do group = 1,builder%groups
                csf = builder%representative(group)
                symmetry = csf_total_j_code(csf)*csf_parity_code(csf)
                if (symmetry == 0 .or. abs(symmetry) > ubound(head,1)) return
                other = head(symmetry)
                builder%scratch(group) = other
                head(symmetry) = group
                do while (other /= 0)
                    if (.not. consider_pair(group,other,work)) return
                    other = builder%scratch(other)
                end do
            end do
        end if

        builder%max_degree = maxval(builder%degrees(:builder%groups))
        required = 2_int64*csf_count + 4_int64*builder%groups + 2 + 2_int64*builder%edges
        if (required >= huge(0)) return
        builder%construction = builder%peak
        builder%publish_private = work + 2_int64*capacity*integer_bytes
        work = builder%publish_private + required*integer_bytes
        builder%peak = max(builder%peak,work)
        if (builder%peak > budget) return
        builder%words = required
    contains
        ! Both enumerators use the same exact occupation test and edge storage.
        ! Return false only when no further construction is safe.
        logical function consider_pair(left,right,live_bytes) result(success)
            integer, intent(in) :: left,right
            integer(int64), intent(in) :: live_bytes
            integer, allocatable :: larger(:,:)
            integer :: next_capacity, allocation_status
            integer(int64) :: peak
            type(occupation_change) :: change
            logical :: scalar_link

            success = .true.
            builder%comparisons = builder%comparisons+1
            if (.not. screen_isotope_pair(builder%representative(left),builder%representative(right),order,change)) return
            scalar_link = need_one .and. scalar_transfer(change)
            if (builder%edges == capacity) then
                success = .false.
                next_capacity = int(min(max(16_int64,2_int64*capacity),int(huge(0),int64)/2))
                if (next_capacity <= capacity) return
                peak = live_bytes + 2_int64*integer_bytes*(int(capacity,int64)+next_capacity)
                if (peak > budget) return
                builder%peak = max(builder%peak,peak)
                allocate(larger(2,next_capacity),stat=allocation_status)
                if (allocation_status /= 0) return
                if (capacity > 0) larger(:,:capacity) = builder%links
                call move_alloc(larger,builder%links)
                capacity = next_capacity
                success = .true.
            end if
            builder%edges = builder%edges+1
            builder%links(:,builder%edges) = [left,merge(right,-right,scalar_link)]
            builder%degrees(left) = builder%degrees(left)+1
            builder%degrees(right) = builder%degrees(right)+1
        end function

        subroutine deletion_links(success)
            logical, intent(out) :: success
            integer, allocatable :: heads(:), entries(:,:)
            integer :: occupied(max_orbitals), q(max_orbitals), n, electrons, remove_count
            integer :: left, right, rep, candidate, i, j, k, first, last, key, bucket, entry, used, alloc_status
            integer(int64) :: weight(max_orbitals), fingerprint, residual, live_bytes

            success = .false.
            ! For a joint build, a single transfer can delete the same spectator
            ! on both sides. With only one electron the common remainder is empty.
            electrons = 0
            do k = 1,orbital_count
                electrons = electrons + csf_occupation(k,builder%representative(1))
            end do
            if (electrons < 1) return
            remove_count = min(order,electrons)
            do left = 1,builder%groups
                n = 0
                do k = 1,orbital_count
                    i = csf_occupation(k,builder%representative(left))
                    if (i > 0) n = n+1
                    if (remove_count == 2 .and. i >= 2) builder%deletions = builder%deletions+1
                end do
                if (remove_count == 1) then
                    builder%deletions = builder%deletions+n
                else
                    builder%deletions = builder%deletions+int(n,int64)*(n-1)/2
                end if
                if (builder%deletions >= huge(0)) return
            end do
            if (builder%deletions == 0) return
            live_bytes = work + 4_int64*integer_bytes*builder%deletions
            if (live_bytes > budget) return
            builder%peak = max(builder%peak,live_bytes)
            allocate(heads(builder%deletions),entries(3,builder%deletions),stat=alloc_status)
            if (alloc_status /= 0) return
            heads = 0
            used = 0
            builder%scratch = 0
            ! Removing one electron subtracts its orbital's polynomial weight.
            weight(orbital_count) = 1
            do k = orbital_count-1,1,-1
                weight(k) = modulo(131*weight(k+1),modulus)
            end do
            do left = 1,builder%groups
                rep = builder%representative(left)
                fingerprint = csf_total_j_code(rep)*csf_parity_code(rep)
                n = 0
                do k = 1,orbital_count
                    q(k) = csf_occupation(k,rep)
                    fingerprint = modulo(131*fingerprint+q(k),modulus)
                    if (q(k) == 0) cycle
                    n = n+1
                    occupied(n) = k
                end do
                do i = 1,n
                    first = i
                    last = i
                    if (remove_count == 2) then
                        if (q(occupied(i)) < 2) first = i+1
                        last = n
                    end if
                    do j = first,last
                        residual = fingerprint-weight(occupied(i))
                        if (remove_count == 2) residual = residual-weight(occupied(j))
                        key = int(modulo(residual,modulus))
                        bucket = 1+mod(key,size(heads))
                        entry = heads(bucket)
                        do while (entry /= 0)
                            right = entries(1,entry)
                            if (entries(2,entry) == key .and. right /= left .and. builder%scratch(right) /= left) then
                                ! A stamp deduplicates group pairs only. Even a full
                                ! fingerprint collision must pass J, parity and C1.
                                builder%scratch(right) = left
                                candidate = builder%representative(right)
                                if (csf_total_j_code(rep) == csf_total_j_code(candidate) .and. &
                                    csf_parity_code(rep) == csf_parity_code(candidate)) then
                                    if (.not. consider_pair(left,right,live_bytes)) return
                                end if
                            end if
                            entry = entries(3,entry)
                        end do
                        used = used+1
                        entries(:,used) = [left,key,heads(bucket)]
                        heads(bucket) = used
                    end do
                end do
            end do
            success = used == builder%deletions
        end subroutine deletion_links
    end subroutine

    subroutine publish(builder,table)
        class(group_builder), intent(inout) :: builder
        type(group_table), intent(inout) :: table
        integer :: group, csf, edge, left, right, pass

        table%group_of = builder%group_of
        table%starts(1) = 1
        table%offsets(1) = 1
        do group = 1,builder%groups
            table%starts(group+1) = table%starts(group)+builder%counts(group)
            table%offsets(group+1) = table%offsets(group)+builder%degrees(group)
            table%neighbors(table%offsets(group)) = group
        end do
        builder%scratch(:builder%groups) = table%starts(:builder%groups)
        do csf = 1,csf_count
            group = table%group_of(csf)
            table%members(builder%scratch(group)) = csf
            builder%scratch(group) = builder%scratch(group)+1
        end do

        builder%scratch(:builder%groups) = table%offsets(:builder%groups)+1
        do pass = 1,2
            do edge = 1,builder%edges
                if ((builder%links(2,edge) > 0) .neqv. (pass == 1)) cycle
                left = builder%links(1,edge)
                right = abs(builder%links(2,edge))
                table%neighbors(builder%scratch(left)) = right
                table%neighbors(builder%scratch(right)) = left
                builder%scratch(left) = builder%scratch(left)+1
                builder%scratch(right) = builder%scratch(right)+1
            end do
            if (pass == 1) table%one_end = builder%scratch(:builder%groups)-1
        end do
    end subroutine
end module isotope_group_index

module sort_biorthogonal_mcp_interface
    use iso_fortran_env, only: int32, int64, real64, error_unit
    use biorthogonal_subshell_layout, only: biorthogonal_angular_unit
    use biorthogonal_staging, only: collect_transfers, staging_bytes, segment_capacity, drain_staging
    use biorthogonal_profile, only: profile_enabled, profile_start, profile_stop, scratch_read, counting_sort, &
        sorted_write, replay_scratch, trace_enabled, trace_records, report_group
    use grasp_parameters, only: orbital_index_radix
    use memory_budget, only: unlimited
    use memory_settings, only: memory_policy, read_memory_policy, observed_room, auto_policy
    implicit none (type, external)
    private
    public :: sort_biorthogonal_mcp

    integer(int64), parameter :: integer_bytes = storage_size(0)/8
    ! Three input indices, one real weight and one permutation index per contribution.
    integer(int64), parameter :: record_bytes = 4*integer_bytes + storage_size(0.0_real64)/8
    integer(int64), parameter :: label_limit = int(orbital_index_radix,int64)*orbital_index_radix
contains
    ! Only one kappa group is resident at a time. Never change ordering under memory pressure.
    subroutine sort_biorthogonal_mcp(counts, block_index)
        integer, intent(in) :: counts(:), block_index
        type(memory_policy) :: policy
        integer(int64) :: budget, available
        integer :: group

        policy = read_memory_policy("RELATOM_ANGULAR_SORT_MIB", .false.)
        budget = policy%cap
        if (policy%mode == auto_policy .and. any(counts > 0)) then
            available = observed_room()
            if (available >= 0 .and. (budget == unlimited .or. available < budget)) budget = available
        end if
        do group = 1,size(counts)
            if (counts(group) == 0) then
                write(biorthogonal_angular_unit) 0_int32, 0_int32, 0_int32
                if (profile_enabled) call report_group(block_index,group,0,0_int64)
            else
                call sort_group(group,counts(group),block_index,budget)
            end if
        end do
    end subroutine

    subroutine sort_group(group, n, block_index, budget)
        integer, intent(in) :: group, n, block_index
        integer(int64), intent(in) :: budget
        integer(int32), allocatable :: bra(:), ket(:), labels(:), source(:), ends(:)
        real(real64), allocatable :: weights(:), weight_batch(:)
        integer :: i, label, first_label, last_label, pair_count, frequency, previous, status
        integer(int64) :: bytes, peak
        integer :: last, batch, j

        if (n < 1 .or. n == huge(n)) error stop "Invalid biorthogonal transfer count"
        bytes = record_bytes*n
        if (budget >= 0 .and. staging_bytes+bytes > budget) call drain_staging()
        peak = staging_bytes + (record_bytes-integer_bytes)*n
        call check_budget(max(bytes,peak),budget,block_index,group)
        if (profile_enabled) call profile_start(scratch_read)
        allocate(bra(n),ket(n),labels(n),weights(n),stat=status)
        if (status /= 0) error stop "Cannot allocate biorthogonal transfer records"
        call collect_transfers(group,bra,ket,labels,weights)
        if (profile_enabled) then
            call profile_stop(scratch_read)
            if (trace_enabled) call trace_records(block_index,group,bra,ket,labels,weights)
            call replay_scratch(block_index,group,bra,ket,labels,weights)
            call profile_start(counting_sort)
        end if

        ! Bound the histogram by the occupied label range rather than the full radix squared.
        first_label = minval(labels)
        last_label = maxval(labels)
        if (first_label <= 0 .or. last_label >= label_limit) error stop "Invalid biorthogonal transfer label"
        bytes = bytes + integer_bytes*(int(last_label,int64)-first_label+1)
        if (budget >= 0 .and. staging_bytes+bytes > budget) call drain_staging()
        bytes = bytes + staging_bytes
        call check_budget(bytes,budget,block_index,group)
        allocate(ends(first_label:last_label),source(n),stat=status)
        if (status /= 0) error stop "Cannot allocate biorthogonal counting sort workspace"
        ends = 0
        do i = 1,n
            label = labels(i)
            ends(label) = ends(label) + 1
        end do

        ! Exclusive prefixes become inclusive ends as indices are scattered in emission order.
        previous = 0
        pair_count = 0
        do label = first_label,last_label
            if (ends(label) > 0) pair_count = pair_count + 1
            frequency = ends(label)
            ends(label) = previous
            previous = previous + frequency
        end do
        do i = 1,n
            label = labels(i)
            ends(label) = ends(label) + 1
            source(ends(label)) = i
        end do
        if (profile_enabled) then
            call profile_stop(counting_sort)
            call report_group(block_index,group,n,max(peak,bytes))
            call profile_start(sorted_write)
        end if

        ! Reuse the label array for the directory once the stable permutation is complete.
        write(biorthogonal_angular_unit) int(pair_count,int32), int(n,int32)
        previous = 0
        i = 0
        do label = first_label,last_label
            if (ends(label) == previous) cycle
            i = i+1
            labels(i) = label
            previous = ends(label)
        end do
        write(biorthogonal_angular_unit) labels(:pair_count), 0_int32, (ends(labels(i)),i=1,pair_count)
        deallocate(ends)
        batch = min(segment_capacity(),n)
        do j = 1,n
            labels(j) = bra(source(j))
        end do
        write(biorthogonal_angular_unit) labels
        do j = 1,n
            labels(j) = ket(source(j))
        end do
        write(biorthogonal_angular_unit) labels
        deallocate(bra,ket,labels)
        allocate(weight_batch(batch))
        i = 1
        do while (i <= n)
            last = i-1 + min(batch,n-i+1)
            do j = i,last
                weight_batch(j-i+1) = weights(source(j))
            end do
            write(biorthogonal_angular_unit) weight_batch(:last-i+1)
            i = last+1
        end do
        if (profile_enabled) call profile_stop(sorted_write)
    end subroutine

    subroutine check_budget(bytes, budget, block_index, group)
        integer(int64), intent(in) :: bytes, budget
        integer, intent(in) :: block_index, group
        if (budget == unlimited .or. bytes <= budget) return
        write(error_unit,'(*(g0))') "Biorthogonal sort block=",block_index," group=",group, &
            " required_B=",bytes," budget_B=",budget
        error stop "Insufficient biorthogonal counting sort budget"
    end subroutine
end module sort_biorthogonal_mcp_interface

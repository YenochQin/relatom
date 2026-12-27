module sort_biorthogonal_mcp_interface
    use iso_fortran_env, only: int32, int64, real64, error_unit
    use binary_stream_writer, only: stream_writer, require_stream
    use biorthogonal_angular_cache, only: fail_cache_output
    use biorthogonal_staging, only: collect_transfers, staging_bytes, segment_capacity, drain_staging
    use biorthogonal_staging, only: staging_peak,scratch_live,scratch_peak,scratch_written
    use biorthogonal_budget, only: transfer_budget,transfer_cost,group_cost,serial_budget
    use memory_snapshot, only: observation
    use biorthogonal_profile, only: profile_enabled, profile_start, profile_stop, scratch_read, counting_sort, &
        sorted_write, replay_scratch, trace_enabled, trace_records, report_group
    use grasp_parameters, only: orbital_index_radix
    use memory_budget, only: unlimited,checked_add
    use memory_settings, only: observed_room, auto_policy
    implicit none (type, external)
    private
    public :: sort_biorthogonal_mcp

    integer(int64), parameter :: integer_bytes = storage_size(0)/8
    ! Three input indices, one real weight and one permutation index per contribution.
    integer(int64), parameter :: record_bytes = 3*integer_bytes + 16
    integer(int64), parameter :: label_limit = int(orbital_index_radix,int64)*orbital_index_radix
contains
    ! Only one kappa group is resident at a time. Never change ordering under memory pressure.
    subroutine sort_biorthogonal_mcp(counts, block_index, output, offsets, state_plan)
        integer(int64), intent(in) :: counts(:)
        integer, intent(in) :: block_index
        type(stream_writer), intent(inout) :: output
        integer(int64), intent(out) :: offsets(:)
        type(transfer_budget), optional, intent(in) :: state_plan
        type(transfer_budget) :: plan
        integer(int64) :: budget, available,initial,peak_disk
        integer :: group

        if (present(state_plan)) then
            plan = state_plan
        else
            plan = serial_budget(0,.false.)
            call plan%begin_block()
        end if
        budget = plan%limit
        if (.not. plan%coordinated .and. plan%policy%mode == auto_policy .and. any(counts > 0)) then
            available = observed_room()
            if (available >= 0 .and. (budget == unlimited .or. available < budget)) budget = available
        end if
        initial = output%tell()
        peak_disk = checked_add(initial,scratch_peak)
        if (peak_disk < 0) call fail_cache_output("Biorthogonal file size overflow")
        do group = 1,size(counts)
            offsets(group) = output%tell()
            if (counts(group) == 0) then
                call output%append([0_int64,0_int64,0_int64])
                if (profile_enabled) call report_group(block_index,group,0_int64,0_int64)
            else
                call sort_group(group,counts(group),block_index,budget,output,plan,peak_disk)
            end if
            call require_stream(output)
            call update_peak(peak_disk,output%tell())
        end do
        if (scratch_live /= 0 .or. staging_bytes /= 0) call fail_cache_output("Incomplete biorthogonal staging")
        if (plan%detail) write(error_unit,'(*(g0))') "biorth block rank=",plan%rank," side=",plan%side, &
            " block=",block_index," budget_B=",trim(observation(budget))," staging_peak_B=",staging_peak, &
            " scratch_written_B=",scratch_written," scratch_peak_B=",scratch_peak," output_B=",output%tell()-initial, &
            " simultaneous_B=",peak_disk," empty_groups=",count(counts==0)
    end subroutine

    subroutine update_peak(peak,output_bytes)
        integer(int64), intent(inout) :: peak
        integer(int64), intent(in) :: output_bytes
        integer(int64) :: total
        total = checked_add(output_bytes,scratch_live)
        if (total < 0) call fail_cache_output("Biorthogonal file size overflow")
        peak = max(peak,total)
    end subroutine

    subroutine sort_group(group, n, block_index, budget, output, plan, peak_disk)
        type(transfer_budget), intent(in) :: plan
        integer(int64), intent(inout) :: peak_disk
        type(transfer_cost) :: cost
        type(stream_writer), intent(inout) :: output
        integer, intent(in) :: group, block_index
        integer(int64), intent(in) :: n
        integer(int64), intent(in) :: budget
        integer(int32), allocatable :: bra(:), ket(:), labels(:)
        integer(int64), allocatable :: source(:), ends(:)
        real(real64), allocatable :: weights(:), weight_batch(:)
        integer :: label, first_label, last_label, status
        integer(int64) :: i, pair_count, frequency, previous
        integer(int64) :: bytes, peak, staged,span
        integer(int64) :: last, batch, j

        if (n < 1 .or. n > (huge(n)-staging_bytes-8*label_limit)/record_bytes) &
            call fail_cache_output("Invalid biorthogonal transfer count")
        bytes = record_bytes*n
        ! A whole group and at least one counter are unavoidable. Under
        ! the coordinated grant only the 20-byte input coexists with this
        ! group's buffer. Collection releases it before the permutation.
        if (plan%coordinated) then
            call check_budget(bytes+8,budget,block_index,group)
            if (staging_bytes+(record_bytes-8)*n > budget) call drain_staging()
        else if (budget >= 0 .and. staging_bytes+bytes > budget) then
            call drain_staging()
        end if
        staged = staging_bytes
        call update_peak(peak_disk,output%tell())
        peak = staged + (record_bytes-8)*n
        call check_budget(max(bytes,peak),budget,block_index,group)
        if (profile_enabled) call profile_start(scratch_read)
        allocate(bra(n),ket(n),labels(n),weights(n),stat=status)
        if (status /= 0) call fail_cache_output("Cannot allocate biorthogonal transfer records")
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
        if (first_label <= 0 .or. last_label >= label_limit) call fail_cache_output("Invalid biorthogonal transfer label")
        span = int(last_label,int64)-first_label+1
        batch = min(int(segment_capacity(),int64),n)
        cost = group_cost(n,span,batch,staged,staging_bytes)
        if (cost%peak < 0) call fail_cache_output("Biorthogonal group size overflow")
        if (plan%coordinated) call check_budget(cost%scatter-staging_bytes,budget,block_index,group)
        if (budget >= 0 .and. cost%scatter > budget) then
            call drain_staging()
            call update_peak(peak_disk,output%tell())
            cost = group_cost(n,span,batch,staged,staging_bytes)
        end if
        if (plan%detail) write(error_unit,'(*(g0))') "biorth group rank=",plan%rank," side=",plan%side, &
            " block=",block_index," group=",group," records=",n," span=",span, &
            " collect_B=",cost%collect," scatter_B=",cost%scatter," output_B=",cost%output, &
            " peak_B=",cost%peak," budget_B=",trim(observation(budget))
        call check_budget(cost%peak,budget,block_index,group)
        allocate(ends(first_label:last_label),source(n),stat=status)
        if (status /= 0) call fail_cache_output("Cannot allocate biorthogonal counting sort workspace")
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
            call report_group(block_index,group,n,cost%peak)
            call profile_start(sorted_write)
        end if

        ! Reuse the label array for the directory once the stable permutation is complete.
        call output%append([pair_count,n])
        previous = 0
        i = 0
        do label = first_label,last_label
            if (ends(label) == previous) cycle
            i = i+1
            labels(i) = label
            previous = ends(label)
        end do
        call output%append(labels(:pair_count))
        call output%pad_align8()
        call output%append(0_int64)
        ! The kth occupied label is at least first_label+k-1, so compact in place.
        do i=1,pair_count
            ends(first_label+i-1) = ends(labels(i))
        end do
        call output%append(ends(first_label:first_label+pair_count-1))
        deallocate(ends)
        do j = 1,n
            labels(j) = bra(source(j))
        end do
        call output%append(labels)
        do j = 1,n
            labels(j) = ket(source(j))
        end do
        call output%append(labels)
        deallocate(bra,ket,labels)
        allocate(weight_batch(batch),stat=status)
        if (status /= 0) call fail_cache_output("Cannot allocate biorthogonal weight batch",status)
        i = 1
        do while (i <= n)
            last = i-1 + min(batch,n-i+1)
            do j = i,last
                weight_batch(j-i+1) = weights(source(j))
            end do
            call output%append(weight_batch(:last-i+1))
            call require_stream(output)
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
        call fail_cache_output("Insufficient biorthogonal counting sort budget")
    end subroutine
end module sort_biorthogonal_mcp_interface

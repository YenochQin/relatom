! Size the private T/V sort buffers once per block, after loading the CSFs.
! The directory, CSFs, physical segments and solver have separate lifetimes.
module angular_sort_budget
    use iso_fortran_env, only: int64, error_unit
    use memory_snapshot, only: snapshot, sample_memory, legacy_sort_headroom, observation
    use memory_budget, only: memory_decision, sort_advice, remaining, unlimited, mib, checked_product, fits_count
    use input_error_handling, only: fail_file_io
    use angular_staging_config, only: batch_capacity
    use rangular_profile, only: record_stage,stage_clock
    implicit none (type, external)
    private
    public :: channel_capacity
contains
    integer function channel_capacity(channels,local_ranks,rank,block_index,parallel) result(capacity)
        integer, intent(in) :: channels,local_ranks,rank,block_index
        logical, intent(in) :: parallel
        integer(int64) :: started,available,budget,amount,bytes_per_slot,slots
        integer :: status
        logical :: explicit_limit
        character(32) :: value
        character(24) :: source

        started = stage_clock()
        call get_environment_variable("RELATOM_ANGULAR_SORT_MIB",value,status=status)
        explicit_limit = status == 0
        if (status == 1) value = "64"
        if ((status /= 0 .and. status /= 1) .or. len_trim(value) == 0 .or. verify(trim(value),"0123456789") /= 0) &
            call fail_file_io("RELATOM_ANGULAR_SORT_MIB",status,"Expected positive integer MiB per rank")
        read(value,*,iostat=status) amount
        if (status /= 0) call fail_file_io("RELATOM_ANGULAR_SORT_MIB",status,"Invalid MiB")
        if (amount < 1 .or. amount > shiftr(huge(amount),20)) &
            call fail_file_io("RELATOM_ANGULAR_SORT_MIB",0,"Sort budget outside supported range")

        ! Allow one buffer per channel, plus the final child frame, a parent
        ! conversion batch and the three frames of its two-way merge.
        bytes_per_slot = checked_product(20_int64,int(channels,int64)+5)
        budget = amount*mib
        source = "rank_limit"
        available = legacy_sort_headroom()
        if (available < 0) then
            budget = min(budget,checked_product(bytes_per_slot,int(batch_capacity,int64)))
            source = "unknown_headroom"
        else if (available/local_ranks/2 < budget) then
            budget = available/local_ranks/2
            source = "shared_headroom"
        end if
        if (bytes_per_slot <= 0) call fail_file_io("Angular sort",0,"Invalid slot size")
        slots = min(shiftr(int(huge(0),int64),1),budget/bytes_per_slot)
        if (.not. fits_count(slots,int(huge(capacity),int64))) call fail_file_io("Angular sort",0,"Invalid capacity")
        capacity = int(slots)
        if (capacity < 1) call fail_file_io("Angular sort",0,"Insufficient memory for minimum merge buffers",block_index)
        if (source /= "rank_limit") write(error_unit,'(a,i0,a,i0,2a,i0)') &
            "Angular sort rank=",rank," block=",block_index," "//trim(source)," channel_capacity=",capacity
        call record_stage("sort_channel_capacity",block_index,started,int(capacity,int64),storage=source)
        call report_advice(rank,block_index,local_ranks,available,budget,merge(amount*mib,unlimited,explicit_limit),source,parallel)
    end function

    subroutine report_advice(rank,block_index,ranks,legacy,budget,cap,source,parallel)
        integer, intent(in) :: rank,block_index,ranks
        integer(int64), intent(in) :: legacy,budget,cap
        character(*), intent(in) :: source
        logical, intent(in) :: parallel
        type(snapshot) :: data
        type(memory_decision) :: advice
        character(16) :: mode
        integer :: status
        integer(int64) :: address
        call get_environment_variable('RELATOM_MEMORY_REPORT',mode,status=status)
        if (status /= 0 .or. (mode /= 'summary' .and. mode /= 'detail')) return
        if (.not. parallel) then
            write(error_unit,'(*(g0))') 'memory stage=sort serial block=',block_index,' applied_B=',budget, &
                ' applied_source=',trim(source),' suggested=memory_first cap_B=',trim(observation(cap))
            return
        end if
        call sample_memory(data,detail=mode == 'detail')
        address = remaining(data%address_limit,data%virtual_size)
        advice = sort_advice(data%available,data%cgroup,address,ranks,cap,data%scheduled)
        write(error_unit,'(*(g0))') 'memory stage=sort rank=',rank,' block=',block_index,' local_ranks=',ranks, &
            ' legacy_headroom_B=',trim(observation(legacy)),' applied_B=',budget,' applied_source=',trim(source), &
            ' host_B=',trim(observation(data%available)),' cgroup_B=',trim(observation(data%cgroup)), &
            ' address_B=',trim(observation(address)),' slurm_quota_B=',trim(observation(data%quota)), &
            ' slurm_scope=',trim(data%quota_scope),' shared_reserve_B=',trim(observation(advice%reserve)), &
            ' quota_usage=unknown',' cap_B=',trim(observation(cap)), &
            ' suggested_ceiling_B=',trim(observation(advice%elastic)),' source=',trim(advice%source)
        if (mode == 'detail') write(error_unit,'(*(g0))') 'memory detail rank=',rank,' block=',block_index, &
            ' ticks=',data%ticks,' total_B=',trim(observation(data%total)),' VmSize_B=',trim(observation(data%virtual_size)), &
            ' limit_B=',trim(observation(data%address_limit)),' RSS_B=',trim(observation(data%rss)), &
            ' peak_RSS_B=',trim(observation(data%peak_rss)),' PSS_B=',trim(observation(data%pss)), &
            ' high_remaining_B=',trim(observation(data%high)),' high_events=',trim(observation(data%high_events)), &
            ' oom_events=',trim(observation(data%oom_events))
    end subroutine
end module angular_sort_budget

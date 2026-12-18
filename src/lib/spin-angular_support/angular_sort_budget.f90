! Size the private T/V sort buffers once per block, after loading the CSFs.
! The directory, CSFs, physical segments and solver have separate lifetimes.
module angular_sort_budget
    use iso_fortran_env, only: int64, error_unit
    use memory_snapshot, only: legacy_sort_headroom, observation
    use memory_budget, only: unlimited, mib, checked_product, fits_count
    use input_error_handling, only: fail_file_io
    use angular_staging_config, only: batch_capacity
    use rangular_profile, only: record_stage,stage_clock
    implicit none (type, external)
    private
    public :: channel_capacity
    type, public :: sort_limits
        integer(int64) :: applied, cap, legacy
        character(24) :: source
    end type
contains
    integer function channel_capacity(channels,local_ranks,rank,block_index,limits) result(capacity)
        integer, intent(in) :: channels,local_ranks,rank,block_index
        type(sort_limits), optional, intent(out) :: limits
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
        if (present(limits)) then
            limits = sort_limits(budget,merge(amount*mib,unlimited,explicit_limit),available,source)
            return
        end if
        call get_environment_variable('RELATOM_MEMORY_REPORT',value,status=status)
        if (status == 0 .and. (value == 'summary' .or. value == 'detail')) &
            write(error_unit,'(*(g0))') 'memory stage=sort serial block=',block_index,' applied_B=',budget, &
                ' applied_source=',trim(source),' suggested=memory_first cap_B=', &
                trim(observation(merge(amount*mib,unlimited,explicit_limit)))
    end function
end module angular_sort_budget

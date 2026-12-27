! Budget private T/V arrays independently of the mandatory block structure.
module angular_sort_budget
    use iso_fortran_env, only: int64, error_unit
    use memory_snapshot, only: legacy_sort_headroom, observation, snapshot, sample_memory
    use memory_settings, only: sort_policy => memory_policy, read_memory_policy, growth_room, &
        memory_report_mode, report_snapshot, observed_room, &
        report_policy, fixed_policy, auto_policy
    use memory_budget, only: unlimited, unknown, mib, remaining
    use input_error_handling, only: fail_file_io
    use angular_staging_config, only: batch_capacity, segment_capacity
    use rangular_profile, only: record_stage,stage_clock
    implicit none (type, external)
    private
    public :: read_sort_policy, channel_capacity, slot_bytes, capacity_for_bytes, growth_room, block_workspace
    public :: sort_policy,auto_policy,fixed_policy,report_policy,read_seal_mode
    integer, parameter, public :: baseline_seal=0, release_seal=1, hybrid_seal=2
    type, public :: sort_limits
        integer(int64) :: applied = unknown, legacy = unknown
        character(24) :: source = 'unknown_headroom'
    end type
contains
    integer function read_seal_mode(policy) result(mode)
        type(sort_policy), intent(in) :: policy
        character(16) :: setting
        integer :: status
        mode = baseline_seal
        call get_environment_variable('RELATOM_ANGULAR_SEAL',setting,status=status)
        if (status == 1) return
        if (status /= 0) call fail_file_io('RELATOM_ANGULAR_SEAL',status,'Invalid seal mode')
        select case(setting)
        case('baseline')
            return
        case('release')
            mode = release_seal
        case('hybrid')
            mode = hybrid_seal
        case default
            call fail_file_io('RELATOM_ANGULAR_SEAL',0,'Expected baseline, release or hybrid')
        end select
        if (policy%mode /= auto_policy) call fail_file_io('RELATOM_ANGULAR_SEAL',0,'Experiment requires auto sort policy')
    end function

    function read_sort_policy() result(policy)
        type(sort_policy) :: policy
        policy = read_memory_policy('RELATOM_ANGULAR_SORT_MIB',.false.)
    end function

    pure integer(int64) function slot_bytes(channels)
        integer, intent(in) :: channels
        ! Keep the full-frame allowance for child output, parent conversion
        ! and three merge buffers. Windowing does not increase the spill limit.
        slot_bytes = 20_int64*(int(channels,int64)+5)
    end function

    pure integer function capacity_for_bytes(channels,bytes) result(capacity)
        integer, intent(in) :: channels
        integer(int64), intent(in) :: bytes
        capacity = 0
        if (channels < 1 .or. bytes < 0) return
        capacity = int(min(shiftr(int(huge(0),int64),1),bytes/slot_bytes(channels)))
    end function

    pure integer(int64) function block_workspace(columns) result(bytes)
        integer, intent(in) :: columns
        ! The row encoder and column replacement do not overlap. The segment
        ! arrays are allocated but not touched yet. Their payload and the
        ! final copy window also have disjoint lifetimes.
        integer(int64) :: rows,ends,output
        rows = 8_int64*batch_capacity+4_int64*columns+320
        ends = 4_int64*batch_capacity+12_int64*(columns+1_int64)
        output = 4_int64*(columns+1_int64)+max(12_int64*segment_capacity+4,mib)
        bytes = 12_int64*segment_capacity+max(rows,ends,output)
    end function

    integer function channel_capacity(channels,local_ranks,rank,block_index,policy,limits,grant,source,columns) &
        result(capacity)
        integer, intent(in) :: channels,local_ranks,rank,block_index
        type(sort_policy), intent(in) :: policy
        type(sort_limits), intent(out) :: limits
        integer(int64), optional, intent(in) :: grant
        character(*), optional, intent(in) :: source
        integer, optional, intent(in) :: columns
        integer(int64) :: started,available,budget,workspace
        integer :: mode
        type(snapshot) :: data

        mode = memory_report_mode()
        started = stage_clock()
        budget = policy%cap
        if (policy%mode == fixed_policy .and. budget == unlimited) budget = 64*mib
        if (policy%mode /= report_policy) then
            available = unknown
            if (present(grant)) then
                available = grant
                if (present(source)) limits%source = source
            else
                workspace = 0
                if (present(columns)) workspace = block_workspace(columns)
                if (policy%mode == auto_policy) then
                    available = observed_room(operation='sort',block=block_index,source=limits%source, &
                        cache_workspace=workspace)
                else
                    available = observed_room(operation='sort',block=block_index)
                end if
                available = remaining(available,workspace)
                if (limits%source /= 'slurm_baseline') limits%source = 'memory_first'
            end if
            if (available < 0) then
                available = slot_bytes(channels)*batch_capacity
                limits%source = 'unknown_headroom'
            end if
            if (budget == unlimited .or. available < budget) then
                budget = available
            else
                limits%source = 'rank_limit'
            end if
        else
            if (budget == unlimited) budget = 64*mib
            limits%source = 'rank_limit'
            limits%legacy = legacy_sort_headroom()
            if (limits%legacy < 0) then
                budget = min(budget,slot_bytes(channels)*batch_capacity)
                limits%source = 'unknown_headroom'
            else if (limits%legacy/local_ranks/2 < budget) then
                budget = limits%legacy/local_ranks/2
                limits%source = 'shared_headroom'
            end if
        end if
        limits%applied = budget
        capacity = capacity_for_bytes(channels,budget)
        if (capacity < 1) then
            write(error_unit,'(*(g0))') 'Angular sort rank=',rank,' block=',block_index,' deficit_B=',slot_bytes(channels)-budget
            call fail_file_io('Angular sort',0,'Insufficient memory for minimum merge buffers',block_index)
        end if
        call record_stage('sort_channel_capacity',block_index,started,int(capacity,int64),storage=limits%source)
        if (present(grant)) return
        if (mode == 2 .and. policy%mode == report_policy) then
            call sample_memory(data,detail=.true.)
            call report_snapshot(data,'sort',rank,block_index)
        end if
        if (mode > 0) &
            write(error_unit,'(*(g0))') 'memory stage=sort serial block=',block_index,' applied_B=',budget, &
                ' applied_source=',trim(limits%source),' channel_capacity=',capacity,' cap_B=',trim(observation(policy%cap))
    end function
end module angular_sort_budget

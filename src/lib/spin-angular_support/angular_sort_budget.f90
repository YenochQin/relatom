! Budget private T/V arrays independently of the mandatory block structure.
module angular_sort_budget
    use iso_fortran_env, only: int64, error_unit
    use memory_snapshot, only: snapshot, sample_memory, legacy_sort_headroom, observation, parse_size
    use memory_budget, only: unlimited, unknown, mib, checked_product, remaining
    use input_error_handling, only: fail_file_io
    use angular_staging_config, only: batch_capacity, segment_capacity
    use rangular_profile, only: record_stage,stage_clock
    implicit none (type, external)
    private
    public :: read_sort_policy, channel_capacity, slot_bytes, capacity_for_bytes, growth_room, block_workspace
    integer, parameter, public :: report_policy=0, fixed_policy=1, auto_policy=2
    type, public :: sort_policy
        integer :: mode = report_policy
        integer(int64) :: cap = unlimited
    end type
    type, public :: sort_limits
        integer(int64) :: applied = unknown, legacy = unknown
        character(24) :: source = 'unknown_headroom'
    end type
contains
    function read_sort_policy(parallel) result(policy)
        logical, intent(in) :: parallel
        type(sort_policy) :: policy
        integer :: status
        character(32) :: value
        call get_environment_variable('RELATOM_MEMORY_POLICY',value,status=status)
        if (status == 1) value = merge('report','auto  ',parallel)
        if (status /= 0 .and. status /= 1) call fail_file_io('RELATOM_MEMORY_POLICY',status,'Invalid policy')
        select case(value)
        case('auto')
            policy%mode = auto_policy
        case('fixed')
            policy%mode = fixed_policy
        case('report')
            policy%mode = report_policy
        case default
            call fail_file_io('RELATOM_MEMORY_POLICY',0,'Expected report, fixed or auto')
        end select
        call get_environment_variable('RELATOM_ANGULAR_SORT_MIB',value,status=status)
        if (status == 1) return
        policy%cap = checked_product(parse_size(value),mib)
        if (status /= 0 .or. policy%cap <= 0 .or. verify(trim(value),'0123456789') /= 0) &
            call fail_file_io('RELATOM_ANGULAR_SORT_MIB',status,'Expected positive integer MiB per rank')
    end function

    pure integer(int64) function slot_bytes(channels)
        integer, intent(in) :: channels
        ! Child output, parent conversion and the three simultaneous merge frames.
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

    ! A fresh local sample can only reduce a grant, never enlarge it.
    integer(int64) function growth_room(pressure) result(bytes)
        logical, optional, intent(in) :: pressure
        type(snapshot) :: data
        integer(int64) :: address
        call sample_memory(data)
        address = remaining(data%address_limit,data%virtual_size)
        bytes = data%available
        if (data%cgroup >= 0) bytes = min(bytes,data%cgroup)
        if (address >= 0) bytes = min(bytes,address)
        if (any([data%available,data%cgroup,address] == 0)) bytes = 0
        if (present(pressure)) then
            if (pressure .and. data%high >= 0) bytes = min(bytes,data%high)
        end if
        if (bytes > 0) then
            if ((data%cgroup < 0 .and. data%cgroup /= unlimited) .or. &
                (address < 0 .and. address /= unlimited)) bytes = unknown
        end if
        if (bytes > 0) bytes = bytes/2
    end function

    integer function channel_capacity(channels,local_ranks,rank,block_index,policy,limits,grant,source,columns) &
        result(capacity)
        integer, intent(in) :: channels,local_ranks,rank,block_index
        type(sort_policy), intent(in) :: policy
        type(sort_limits), intent(out) :: limits
        integer(int64), optional, intent(in) :: grant
        character(*), optional, intent(in) :: source
        integer, optional, intent(in) :: columns
        integer(int64) :: started,available,budget
        integer :: status
        character(16) :: mode

        started = stage_clock()
        budget = policy%cap
        if (policy%mode == fixed_policy .and. budget == unlimited) budget = 64*mib
        if (policy%mode /= report_policy) then
            available = unknown
            if (present(grant)) then
                available = grant
                if (present(source)) limits%source = source
            else
                available = growth_room()
                if (present(columns)) available = remaining(available,block_workspace(columns))
                limits%source = 'memory_first'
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
        call get_environment_variable('RELATOM_MEMORY_REPORT',mode,status=status)
        if (status == 0 .and. (mode == 'summary' .or. mode == 'detail')) &
            write(error_unit,'(*(g0))') 'memory stage=sort serial block=',block_index,' applied_B=',budget, &
                ' applied_source=',trim(limits%source),' channel_capacity=',capacity,' cap_B=',trim(observation(policy%cap))
    end function
end module angular_sort_budget

! Budget the rank-local position window independently of the mandatory block structure.
module angular_sort_policy
    use iso_fortran_env, only: int64, error_unit
    use memory_settings, only: sort_policy => memory_policy, read_memory_policy, &
        report_policy, fixed_policy, auto_policy
    use memory_budget, only: unlimited, mib
    use input_error_handling, only: fail_file_io
    use angular_staging_config, only: batch_capacity, segment_capacity
    implicit none (type, external)
    private
    public :: read_sort_policy, slot_bytes, capacity_for_bytes, block_workspace
    public :: sort_policy,auto_policy,fixed_policy,report_policy
    public :: choose_budget
    integer, parameter, public :: measured=1, rank_cap=2, shared_limit=3, fallback=4
    type, public :: channel_budget
        integer(int64) :: bytes
        integer :: binding
    end type
contains
    function read_sort_policy() result(policy)
        type(sort_policy) :: policy
        policy = read_memory_policy('RELATOM_ANGULAR_SORT_MIB',.false.)
    end function

    pure integer(int64) function slot_bytes(channels)
        integer, intent(in) :: channels
        ! Conservative reservation per budget unit. The writer checks actual
        ! window, dictionary and LBL scratch bytes against limits%applied.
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
        ! Conservative preflight for column ends, segment encoding and the
        ! final patch. The window builder checks its separate byte grant.
        integer(int64) :: rows,ends,output
        rows = 8_int64*batch_capacity+4_int64*columns+320
        ends = 4_int64*batch_capacity+12_int64*(columns+1_int64)
        output = 4_int64*(columns+1_int64)+max(12_int64*segment_capacity+4,mib)
        bytes = 12_int64*segment_capacity+max(rows,ends,output)
    end function

    ! Report mode uses the historical headroom sample. Fixed and automatic
    ! mode take an already discounted grant after mandatory storage.
    function choose_budget(channels,local_ranks,rank,block_index,policy,available) result(choice)
        integer, intent(in) :: channels,local_ranks,rank,block_index
        type(sort_policy), intent(in) :: policy
        integer(int64), intent(in) :: available
        type(channel_budget) :: choice
        integer(int64) :: budget,ceiling
        budget = policy%cap
        if (policy%mode /= auto_policy .and. budget == unlimited) budget = 64*mib
        choice%binding = measured
        ceiling = available
        if (available < 0) then
            ceiling = slot_bytes(channels)*batch_capacity
            choice%binding = fallback
        else if (policy%mode == report_policy) then
            ceiling = available/local_ranks/2
            choice%binding = shared_limit
        end if
        if (budget == unlimited .or. ceiling < budget) then
            budget = ceiling
        else if (policy%mode /= report_policy .or. available >= 0) then
            choice%binding = rank_cap
        end if
        choice%bytes = budget
        if (capacity_for_bytes(channels,budget) < 1) then
            write(error_unit,'(*(g0))') 'Angular sort rank=',rank,' block=',block_index,' deficit_B=',slot_bytes(channels)-budget
            call fail_file_io('Angular sort',0,'Insufficient memory for angular window',block_index)
        end if
    end function
end module angular_sort_policy

module angular_block_request
    use iso_fortran_env, only: int64, error_unit
    use angular_sort_policy, only: slot_bytes, block_workspace, sort_policy, report_policy
    use mpi_io_errors, only: fail_input_io_mpi
    use memory_budget, only: remaining, unlimited, unknown
    use memory_settings, only: auto_policy, slurm_baseline
    use mpi_memory_budget, only: memory_request, memory_grant
    implicit none (type, external)
    private
    public :: request_block, granted_bytes
contains
    subroutine request_block(policy,channels,rank,ranks,csfs,request,minimum)
        type(sort_policy), intent(in) :: policy
        integer, intent(in) :: channels,rank,ranks,csfs
        type(memory_request), intent(out) :: request
        integer(int64), intent(out) :: minimum
        integer :: columns
        columns = 0
        if (csfs > rank) columns = 1+(csfs-rank-1)/ranks

        minimum = merge(slot_bytes(channels),0_int64,columns > 0)
        request%mandatory = block_workspace(columns)+minimum
        if (policy%mode == auto_policy) request%baseline = remaining(slurm_baseline,minimum)
        if (columns > 0) then
            request%demand = huge(0_int64)-minimum
            if (policy%cap /= unlimited) request%demand = policy%cap-minimum
        end if
    end subroutine

    function granted_bytes(policy,block_index,channels,rank,minimum,advice) result(grant)
        type(sort_policy), intent(in) :: policy
        integer, intent(in) :: block_index,channels,rank
        integer(int64), intent(in) :: minimum
        type(memory_grant), intent(in) :: advice
        integer(int64) :: grant
        grant = unknown
        if (advice%job_ready) grant = advice%elastic+minimum
        if (advice%deficit > 0 .and. policy%mode /= report_policy) then
            write(error_unit,'(*(g0))') 'Angular sort rank=',rank,' block=',block_index, &
                ' job_max_deficit_B=',advice%deficit,' source=',trim(advice%source)
            call fail_input_io_mpi(0,-1,'Insufficient memory for angular block')
        end if
        ! Empty ranks participate in all collectives but never allocate a T/V batch.
        if (minimum == 0) grant = slot_bytes(channels)
    end function
end module angular_block_request

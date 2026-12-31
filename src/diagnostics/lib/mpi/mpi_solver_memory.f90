! Called only at collective solver boundaries. The existing node budget
! charges shared descriptors once and process address space on each rank.
module mpi_solver_memory
    use iso_fortran_env, only: int64
    use mpi_f08, only: mpi_comm, mpi_comm_null, operator(==)
    use mpi_state, only: mpi_rank
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory, open_memory_domain, close_memory_domain
    use memory_snapshot, only: snapshot, group_identity, sample_memory
    use memory_settings, only: report_policy
    use memory_budget, only: unknown, checked_add
    use solver_memory, only: solver_requirements, solver_policy, report_solver
    implicit none (type, external)
    private
    public :: check_mpi_solver
contains
    subroutine check_mpi_solver(plan,block,prefix)
        type(solver_requirements), intent(in) :: plan
        integer, intent(in) :: block
        character(*), optional, intent(in) :: prefix
        type(mpi_comm) :: domain
        type(snapshot) :: data
        type(group_identity) :: identity
        type(memory_request) :: request
        type(memory_grant) :: grant
        integer :: policy,mode
        integer(int64) :: available,deficit
        request%mandatory = plan%peak()
        request%shared = plan%shared
        if (request%mandatory < 0) call fail_input_io_mpi(0,-1,'Invalid solver dimensions or workspace overflow')
        policy = solver_policy()
        call open_memory_domain(domain,mode,policy)
        if (domain == mpi_comm_null) return
        call sample_memory(data,prefix=prefix,detail=mode == 2,identity=identity)
        ! Query slack to identify the limiting scope; never allocate the slack.
        request%demand = huge(0_int64)
        call coordinate_memory(domain,data,identity,request,grant,plan%stage,block)
        call close_memory_domain(domain)
        deficit = grant%deficit
        available = unknown
        if (grant%job_ready) then
            available = checked_add(request%mandatory,grant%elastic)
        else if (deficit == 0) then
            deficit = unknown
        end if
        if (mode > 0 .or. .not. grant%job_ready) call report_solver(plan,block,mpi_rank,available,deficit, &
            trim(grant%source)//' scope='//trim(grant%scope))
        if (deficit > 0 .and. policy /= report_policy) &
            call fail_input_io_mpi(0,-1,'Insufficient memory for '//trim(plan%stage))
    end subroutine
end module mpi_solver_memory

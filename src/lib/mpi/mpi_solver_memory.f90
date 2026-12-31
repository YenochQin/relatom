module mpi_solver_memory
    use iso_fortran_env, only: int64, error_unit
    use mpi_f08, only: mpi_comm, mpi_comm_null, operator(==)
    use mpi_state, only: mpi_rank
    use mpi_io_errors, only: fail_input_io_mpi
    use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory, open_memory_domain, close_memory_domain
    use memory_snapshot, only: snapshot, group_identity, sample_memory
    use memory_budget, only: unlimited
    use solver_memory, only: solver_requirements, solver_policy
    implicit none (type, external)
    private
    public :: check_mpi_solver
contains
    subroutine check_mpi_solver(plan,block)
        type(solver_requirements), intent(in) :: plan
        integer, intent(in) :: block
        type(mpi_comm) :: domain
        type(snapshot) :: data
        type(group_identity) :: identity
        type(memory_request) :: request
        type(memory_grant) :: grant
        request%mandatory=plan%peak()
        request%shared=plan%shared
        if (request%mandatory<0) call fail_input_io_mpi(0,-1,'Invalid solver dimensions or workspace overflow')
        call open_memory_domain(domain,solver_policy(),unlimited)
        if (domain==mpi_comm_null) return
        call sample_memory(data,identity=identity)
        call coordinate_memory(domain,data,identity,request,grant)
        call close_memory_domain(domain)
        if (grant%deficit>0) then
            write(error_unit,'(*(g0))') 'Solver block=',block,' rank=',mpi_rank,' job_max_deficit_B=',grant%deficit
            call fail_input_io_mpi(0,-1,'Insufficient memory for '//trim(plan%stage))
        end if
    end subroutine
end module mpi_solver_memory

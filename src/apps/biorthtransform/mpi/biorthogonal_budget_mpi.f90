! All ranks enter once per state, after cache generation agreement and
! before any cache hit can proceed to the existing result reduction.
module biorthogonal_budget_mpi
    use iso_fortran_env, only: int64
    use mpi_f08
    use mpi_state, only: mpi_rank
    use mpi_io_errors, only: fail_input_io_mpi
    use memory_budget, only: unlimited
    use memory_settings, only: report_policy
    use memory_snapshot, only: snapshot,group_identity,sample_memory
    use mpi_memory_budget, only: memory_request,memory_grant,open_memory_domain,coordinate_memory,close_memory_domain
    use biorthogonal_budget, only: transfer_budget,read_biorthogonal_budget,report_budget
    implicit none (type,external)
    private
    public :: plan_transfers
contains
    subroutine plan_transfers(plan,side,hit,prefix)
        type(transfer_budget), intent(out) :: plan
        integer, intent(in) :: side
        logical, intent(in) :: hit
        character(*), optional, intent(in) :: prefix
        type(mpi_comm) :: domain
        type(memory_request) :: request
        type(memory_grant) :: grant
        type(snapshot) :: data
        type(group_identity) :: identity
        integer :: local,status,mode,variant

        plan = read_biorthogonal_budget(side,mpi_rank)
        variant = 8*side+2*plan%policy%mode+merge(1,0,plan%coordinated)
        ! When diagnostics and the experiment are both off, agree on
        ! settings but avoid creating a shared-memory communicator.
        call open_memory_domain(domain,mode,merge(plan%policy%mode,report_policy,plan%coordinated), &
            plan%policy%cap,variant)
        if (mode == 2 .or. plan%coordinated) then
            local = merge(0,1,hit)
            call mpi_allreduce(local,plan%rebuilders,1,mpi_integer,mpi_sum,domain,status)
            if (status /= mpi_success) call fail_input_io_mpi(status,-1,"Count biorthogonal cache rebuilders")
            if (.not. hit) then
                request%demand = plan%policy%cap
                if (request%demand == unlimited) request%demand = huge(0_int64)
            end if
            call sample_memory(data,prefix=prefix,detail=plan%detail,identity=identity)
            call coordinate_memory(domain,data,identity,request,grant,"biorth",side)
            if (grant%job_ready) plan%grant = grant%elastic
            if (hit) plan%grant = 0
            call report_budget(plan,hit)
        end if
        call close_memory_domain(domain)
    end subroutine
end module biorthogonal_budget_mpi

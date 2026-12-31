module mcp_density_contractions
    use angular_solver_input, only: angular_input
    use angular_contractions, only: prepare_group_table
    use mpi_io_errors, only: fail_input_io_mpi
    use rmcdhf_mcp_io, only: read_batch_records
    implicit none (type, external)
    private
    public :: plan_density_epoch, prepare_contractions
contains
    subroutine plan_density_epoch(domain)
        use mpi_f08, only: mpi_comm, mpi_comm_null, operator(==)
        use memory_snapshot, only: snapshot, group_identity, sample_memory
        use memory_settings, only: report_policy, auto_policy, slurm_baseline
        use mpi_memory_budget, only: memory_request, memory_grant, coordinate_memory
        use contraction_budget, only: cache_requirements, measure_cache, apply_cache_grant, policy
        use iso_fortran_env, only: error_unit
        type(mpi_comm), intent(in) :: domain
        type(snapshot) :: data
        type(group_identity) :: identity
        type(memory_request) :: request
        type(memory_grant) :: grant
        type(cache_requirements) :: needs
        if (domain == mpi_comm_null) return
        call measure_cache(needs)
        request%mandatory = needs%workspace
        request%demand = needs%demand
        if (policy%mode == auto_policy) request%baseline = slurm_baseline
        call sample_memory(data,identity=identity)
        call coordinate_memory(domain,data,identity,request,grant)
        if (grant%deficit > 0 .and. policy%mode /= report_policy) then
            write(error_unit,'(*(g0))') 'Angular contraction rank=',angular_input%file%header%rank, &
                ' job_max_deficit_B=',grant%deficit,' source=',trim(grant%source)
            call fail_input_io_mpi(0,-1,'Insufficient workspace for angular replay')
        end if
        call apply_cache_grant(needs,grant%elastic)
    end subroutine

    subroutine prepare_contractions(extended_optimal_level,orbital)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital
        call prepare_group_table(extended_optimal_level,orbital,.false.,read_batch_records)
    end subroutine
end module mcp_density_contractions

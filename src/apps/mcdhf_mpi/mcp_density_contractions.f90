! MPI owns the policy and diagnostics. The local group table is shared with serial MCDHF.
module mcp_density_contractions
    use iso_fortran_env, only: int64, real64
    use solver_dimensions, only: davidson_options, davidson_workspace_size
    use debug_output_settings, only: rmcdhf_debug_flags
    use angular_solver_input, only: angular_input
    use angular_contractions, only: prepare_group_table, table_bytes, density_peak_bytes, workspace_peak_bytes
    use mpi_io_errors, only: fail_input_io_mpi
    use rmcdhf_mcp_io, only: profile_channel, profile_cache, mcp_now, profile_stage, read_batch_records, logging_enabled
    implicit none (type, external)
    private
    public :: plan_density_epoch
    public :: prepare_contractions, record_solver_workspace, print_multiplier_potentials
    integer(int64) :: solver_workspace_reserve_bytes = 0
contains
    logical function print_multiplier_potentials()
        print_multiplier_potentials = any(rmcdhf_debug_flags(27:30))
    end function

    subroutine record_solver_workspace(csf_count, row_count, highest_root, mixing_size, options)
        type(davidson_options), intent(in) :: options
        integer, intent(in) :: csf_count, highest_root, mixing_size
        integer(int64), intent(in) :: row_count
        integer :: limit, workspace_elements
        integer(int64) :: csf_count_wide, highest_root_wide, packed_submatrix_order, solver_workspace_bytes
        csf_count_wide = csf_count
        highest_root_wide = highest_root
        limit = options%subspace_limit(csf_count,highest_root)
        workspace_elements = davidson_workspace_size(csf_count,highest_root,limit)
        if (workspace_elements == 0) call fail_input_io_mpi(0,-1,"Invalid MCDHF solver workspace")
        packed_submatrix_order = options%initial_order(csf_count)
        ! Sparse matrix, mixing vectors, Davidson work arrays and packed LAPACK initialization.
        solver_workspace_bytes = 12*row_count + 8*(csf_count_wide+1) + 16_int64*mixing_size
        if (csf_count_wide > 1) solver_workspace_bytes = solver_workspace_bytes + &
            8_int64*workspace_elements + 24*csf_count_wide + 4*(7_int64*limit+highest_root_wide) + &
            4*packed_submatrix_order*(packed_submatrix_order+1) + 8*packed_submatrix_order*min(highest_root_wide, &
                & packed_submatrix_order) + 96*packed_submatrix_order
        solver_workspace_reserve_bytes = max(solver_workspace_reserve_bytes,solver_workspace_bytes)
    end subroutine record_solver_workspace

    ! Called once at a common SCF boundary, never from orbital or group loops.
    subroutine plan_density_epoch(domain)
        use mpi_f08, only: mpi_comm, mpi_comm_null, operator(==)
        use memory_snapshot, only: snapshot, group_identity, sample_memory
        use memory_settings, only: report_policy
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
        call measure_cache(read_batch_records,needs)
        request%mandatory = needs%workspace
        request%demand = needs%demand
        call sample_memory(data,identity=identity)
        call coordinate_memory(domain,data,identity,request,grant)
        if (grant%deficit > 0 .and. policy%mode /= report_policy) then
            write(error_unit,'(*(g0))') 'Angular contraction rank=',angular_input%file%header%rank, &
                ' job_max_deficit_B=',grant%deficit,' source=',trim(grant%source)
            call fail_input_io_mpi(0,-1,'Insufficient workspace for angular replay')
        end if
        call apply_cache_grant(needs,grant%elastic,grant%source)
    end subroutine

    subroutine prepare_contractions(extended_optimal_level,orbital)
        logical, intent(in) :: extended_optimal_level
        integer, intent(in) :: orbital
        integer(int64) :: structure_bytes,peak_bytes,stored,bounds_bytes
        real(real64) :: started
        logical :: rebuilt

        started = mcp_now()
        call prepare_group_table(extended_optimal_level,orbital,print_multiplier_potentials(),read_batch_records, &
            mcp_now,profile_channel,rebuilt,stored)
        if (.not. rebuilt .or. .not. logging_enabled) return
        associate(b=>angular_input%file%blocks,h=>angular_input%file%header)
            bounds_bytes = 16_int64*(h%max_multipole_rank+2)*h%block_count
            structure_bytes = maxval(b%data_offset-b%sparse_offset)
            peak_bytes = max(solver_workspace_reserve_bytes,workspace_peak_bytes+table_bytes+density_peak_bytes)
        end associate
        call profile_cache(structure_bytes,table_bytes,solver_workspace_reserve_bytes,peak_bytes,"allocated peak bounds")
        call profile_cache(structure_bytes,12*stored+bounds_bytes,solver_workspace_reserve_bytes,peak_bytes,"used")
        call profile_stage("contraction_scan",0,0,started)
    end subroutine
end module mcp_density_contractions

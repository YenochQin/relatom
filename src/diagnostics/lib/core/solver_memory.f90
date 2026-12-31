module solver_memory
    use iso_fortran_env, only: int64,error_unit
    use solver_dimensions, only: davidson_options
    use memory_budget, only: checked_add, remaining
    use memory_settings, only: report_policy, observed_room
    use input_error_handling, only: fail_file_io
    use memory_settings, only: memory_report_mode
    use memory_snapshot, only: observation
    use solver_allocations, only: solver_layout, solve_shape, prepare_solver, finish_solver, solver_policy, &
        mixing_write_bytes, local_packed_count, assembly=>ci_assembly_plan, mcdhf_sparse, ci_direct, ci_disk, ci_sparse, ci_dense
    implicit none (type, external)
    private
    public :: solver_requirements, solver_policy, mixing_write_bytes, local_packed_count
    public :: eigensolver_plan, ci_assembly_plan, check_serial_solver
    public :: mcdhf_sparse, ci_direct, ci_disk, ci_sparse, ci_dense
    public :: report_solver
    type, extends(solver_layout) :: solver_requirements
        integer(int64) :: diagnostics = 0
    end type
contains
    pure function ci_assembly_plan(n,levels,orbitals,parallel) result(plan)
        integer, intent(in) :: n,levels,orbitals
        logical, intent(in) :: parallel
        type(solver_requirements) :: plan
        plan%solver_layout=assembly(n,levels,orbitals,parallel)
    end function

    pure function eigensolver_plan(n,roots,levels,storage,entries,options,parallel,owner,checks,warm,report) result(plan)
        integer, intent(in) :: n,roots,levels,storage
        integer(int64), intent(in) :: entries
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: parallel,owner,checks,warm,report
        type(solver_requirements) :: plan
        type(solve_shape) :: shape
        integer :: checked_columns
        integer(int64) :: delta,gram

        call prepare_solver(plan%solver_layout,shape,n,roots,levels,storage,entries,options,parallel,owner,warm)
        if (.not.shape%active) return
        if (shape%limit>0 .and. parallel .and. checks) then
            plan%diagnostics=shape%session
            shape%retained_session=shape%retained_session+shape%session
            if (owner) then
                checked_columns=merge(shape%limit,shape%width,shape%limit<n)
                delta=8_int64*n*checked_columns
                gram=8_int64*checked_columns*(checked_columns+4_int64)
                if (checked_columns==1) gram=0
                shape%iteration_extra=delta+max(gram,shape%iteration_extra)
            end if
        end if
        if (owner .and. (report .or. checks)) shape%iteration_extra=max(shape%iteration_extra,16_int64*n)
        call finish_solver(plan%solver_layout,shape)
    end function

    subroutine report_solver(plan,block,rank,available,deficit,source)
        type(solver_requirements), intent(in) :: plan
        integer, intent(in) :: block,rank
        integer(int64), intent(in) :: available,deficit
        character(*), intent(in) :: source
        write(error_unit,'(*(g0))') 'memory stage=',trim(plan%stage),' rank=',rank,' block=',block, &
            ' roots=',plan%roots,' limit=',plan%limit,' warm=',plan%warm,' matrix_B=',plan%matrix, &
            ' workspace_B=',plan%workspace,' integers_B=',plan%integers,' batches_B=',plan%batches, &
            ' diagnostic_B=',plan%diagnostics,' packed_B=',plan%packed,' lapack_B=',plan%lapack, &
            ' assembly_B=',plan%assembly,' initial_B=',plan%initial,' iteration_B=',plan%iteration, &
            ' results_B=',plan%results,' private_peak_B=',plan%peak(),' shared_B=',plan%shared, &
            ' available_B=',trim(observation(available)),' deficit_B=',trim(observation(deficit)),' source=',trim(source)
        flush(error_unit)
    end subroutine

    subroutine check_serial_solver(plan,block,prefix)
        type(solver_requirements), intent(in) :: plan
        integer, intent(in) :: block
        character(*), optional, intent(in) :: prefix
        integer :: policy,mode
        integer(int64) :: room,needed,deficit
        character(24) :: source
        needed = checked_add(plan%peak(),plan%shared)
        if (needed < 0) call fail_file_io('Solver preflight',0,'Invalid dimensions or workspace overflow',block)
        policy = solver_policy()
        mode = memory_report_mode()
        if (policy == report_policy .and. mode == 0) return
        room = observed_room(source=source,prefix=prefix,operation=plan%stage,block=block,mandatory=needed)
        deficit = remaining(needed,room)
        if (mode > 0 .or. deficit /= 0) call report_solver(plan,block,0,room,deficit,source)
        if (deficit > 0 .and. policy /= report_policy) &
            call fail_file_io('Solver preflight',0,'Insufficient memory for '//trim(plan%stage),block)
    end subroutine
end module solver_memory

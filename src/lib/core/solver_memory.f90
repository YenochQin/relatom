module solver_memory
    use iso_fortran_env, only: int64,error_unit
    use solver_dimensions, only: davidson_options
    use memory_budget, only: checked_add, remaining
    use memory_settings, only: report_policy, observed_room
    use input_error_handling, only: fail_file_io
    use solver_allocations, only: solver_requirements=>solver_layout, solve_shape, prepare_solver, finish_solver, &
        solver_policy, mixing_write_bytes, local_packed_count, ci_assembly_plan, mcdhf_sparse, ci_direct, ci_disk, &
        ci_sparse, ci_dense
    implicit none (type, external)
    private
    public :: solver_requirements, solver_policy, mixing_write_bytes, local_packed_count
    public :: eigensolver_plan, ci_assembly_plan, check_serial_solver
    public :: mcdhf_sparse, ci_direct, ci_disk, ci_sparse, ci_dense
contains
    pure function eigensolver_plan(n,roots,levels,storage,entries,options,parallel,owner,warm) result(plan)
        integer, intent(in) :: n,roots,levels,storage
        integer(int64), intent(in) :: entries
        type(davidson_options), intent(in) :: options
        logical, intent(in) :: parallel,owner,warm
        type(solver_requirements) :: plan
        type(solve_shape) :: shape
        call prepare_solver(plan,shape,n,roots,levels,storage,entries,options,parallel,owner,warm)
        if (.not.shape%active) return
        ! CI reports the physical residual of the selected roots.
        if (shape%ci .and. owner) shape%iteration_extra=max(shape%iteration_extra,16_int64*n)
        call finish_solver(plan,shape)
    end function

    subroutine check_serial_solver(plan,block)
        type(solver_requirements), intent(in) :: plan
        integer, intent(in) :: block
        integer(int64) :: room,needed,deficit
        needed=checked_add(plan%peak(),plan%shared)
        if (needed<0) call fail_file_io('Solver preflight',0,'Invalid dimensions or workspace overflow',block)
        if (solver_policy()==report_policy) return
        room=observed_room()
        deficit=remaining(needed,room)
        if (deficit>0) then
            write(error_unit,'(*(g0))') 'Solver block=',block,' deficit_B=',deficit
            call fail_file_io('Solver preflight',0,'Insufficient memory for '//trim(plan%stage),block)
        end if
    end subroutine
end module solver_memory

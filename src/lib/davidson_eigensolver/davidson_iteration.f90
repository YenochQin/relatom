module davidson_iteration
    use davidson_steps
    implicit none (type, external)
    private
    public :: iterate_davidson_solver
contains
    recursive subroutine iterate_davidson_solver(q)
        type(davidson_state), intent(inout) :: q

        call prepare_basis(q)
        if (q%operation==3) return
        if (.not.q%exhausted) then
            call solve_projection(q)
            if (q%status/=0) return
            if (q%subspace_size<q%order) then
                call select_corrections(q)
                if (q%restarted) call compress_basis(q)
                call expand_residuals(q)
                if (.not.q%converged) then
                    call request_corrections(q)
                    return
                end if
            end if
        end if
        call form_results(q)
    end subroutine iterate_davidson_solver
end module davidson_iteration

module davidson_iteration
    use davidson_steps
    use iso_fortran_env, only: real64, output_unit
    use blas_lapack_interfaces, only: daxpy, dcopy, ddot, dgemv
    implicit none (type, external)
    private
    public :: iterate_davidson_solver
contains
    recursive subroutine iterate_davidson_solver(q)
        type(davidson_state), intent(inout) :: q

        logical :: checking, report
        integer, parameter :: check_iteration_limit = 100
        character(14) :: check_stage
        integer :: first_checked_column, position

        report = .true.
        if (associated(q%context)) report = q%context%report
        call prepare_basis(q)
        if (q%operation==3) return
        if (.not.q%exhausted) then
            checking = associated(q%context)
            if (checking) checking = q%context%checks .and. q%iteration <= check_iteration_limit
            if (checking) then
                first_checked_column = 1
                if (q%restarted) then
                    check_stage = "before_restart"
                else if (q%iteration == 1) then
                    check_stage = "initial"
                else
                    check_stage = "expand"
                    first_checked_column = q%subspace_size - q%added_columns + 1
                end if
                call inspect_current_basis(trim(check_stage), first_checked_column)
                if (q%status /= 0) return
            end if
            call solve_projection(q)
            if (q%status/=0) return
            if (checking .and. report) call report_ritz_values()
            if (q%subspace_size<q%order) then
                call select_corrections(q)
                if (q%restarted) then
                    call compress_basis(q)
                    if (checking) call inspect_current_basis("after_restart",1)
                    if (q%status/=0) return
                end if
                call expand_residuals(q)
                if (.not.q%converged) then
                    if (report .and. q%iteration < q%budget) then
                        if (q%restarted) then
                            call report_current_residuals("restart")
                        else if (q%iteration == 1) then
                            call report_current_residuals("initial")
                        else if (checking) then
                            call report_current_residuals("expand")
                        end if
                    end if
                    call request_corrections(q)
                    return
                end if
            end if
        end if
        call form_results(q)
        if (report.and.(q%status==0.or.q%status==2048)) then
            do position=1,q%selected_count
                call write_root_residual(q,"final",q%selected(position),q%scratch(q%selected(position)))
            end do
            flush(output_unit)
        end if
    contains
        subroutine inspect_current_basis(stage, first)
            character(*), intent(in) :: stage
            integer, intent(in) :: first
            call q%context%inspect(q%multiply, stage, q%iteration, q%order, q%subspace_size, first, &
                q%high, q%basis, q%images)
            if (q%context%product_status/=0) then
                q%status = q%context%product_status
                q%operation = 0
            end if
        end subroutine

        subroutine report_ritz_values()
            integer :: position, root, original_root
            real(real64) :: value

            do position = 1, q%selected_count
                root = q%selected(position)
                original_root = merge(q%order-root+1, root, q%high)
                value = merge(-q%values(root), q%values(root), q%high)
                if (q%iteration == 1) then
                    write(output_unit, '(a,i0,a,i0,a,es23.14e3,a)') "Davidson Ritz iter=", q%iteration, &
                        " root=", original_root, " value=", value, " abs_delta=NA"
                else
                    write(output_unit, '(a,i0,a,i0,2(a,es23.14e3))') "Davidson Ritz iter=", q%iteration, &
                        " root=", original_root, " value=", value, " abs_delta=", abs(q%values(root)-q%previous(root))
                end if
            end do
        end subroutine report_ritz_values

        subroutine report_current_residuals(stage)
            character(*), intent(in) :: stage
            integer :: position, root, column_start
            real(real64), allocatable :: vector(:), residual(:)

            ! Expansion may stop after just one correction. Form every requested residual
            ! from the cached products, leaving all correction columns and flags untouched.
            allocate(residual(q%order))
            if (.not. q%restarted) allocate(vector(q%order))
            do position = 1, q%selected_count
                root = q%selected(position)
                if (q%restarted) then
                    ! The retained columns are already Ritz vectors and their products.
                    column_start = (root-1)*q%order + 1
                    call dcopy(q%order, q%images(column_start:), 1, residual, 1)
                    call daxpy(q%order, -q%values(root), q%basis(column_start:), 1, residual, 1)
                else
                    column_start = (root-1)*q%subspace_size + 1
                    call dgemv("N", q%order, q%subspace_size, 1.0_real64, q%basis, q%order, &
                        q%coefficients(column_start:), 1, 0.0_real64, vector, 1)
                    call dgemv("N", q%order, q%subspace_size, 1.0_real64, q%images, q%order, &
                        q%coefficients(column_start:), 1, 0.0_real64, residual, 1)
                    call daxpy(q%order, -q%values(root), vector, 1, residual, 1)
                end if
                call write_root_residual(q,stage, root, sqrt(ddot(q%order, residual, 1, residual, 1)))
            end do
            flush(output_unit)
        end subroutine report_current_residuals
    end subroutine iterate_davidson_solver

    subroutine write_root_residual(q, stage, root, residual_norm)
        type(davidson_state), intent(in) :: q
        character(*), intent(in) :: stage
        integer, intent(in) :: root
        real(real64), intent(in) :: residual_norm
        integer :: original_root

        original_root = merge(q%order-root+1, root, q%high)
        write(output_unit, '(a,a,3(a,i0),a,es23.14e3,a,es12.4e3,a,l1)') &
            "Davidson ", stage, " iter=", q%iteration, " subspace=", q%subspace_size, " root=", original_root, &
            " residual=", residual_norm, " tol=", q%residual_tol, " below_tol=", residual_norm < q%residual_tol
    end subroutine write_root_residual
end module davidson_iteration

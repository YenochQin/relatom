module davidson_iteration
    implicit none (type, external)

    ! Module interface
    private
    public :: iterate_davidson_solver
contains
    ! Solve the projected problem, test full residuals, and expand or restart the trial subspace.
    subroutine iterate_davidson_solver(operation_code, request_slots, matrix_order, solve_high_end, subspace_limit, &
        expansion_block_size, constraint_count, spectrum_end_pair_count, initial_vector_count, selected_pair_count, &
        selected_pair_indices, eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
        iteration_limit, ritz_values, basis_vectors, basis_with_constraints, operator_basis, projected_matrix, &
        lapack_packed_copy, ritz_coefficients, real_scratch, integer_scratch, pending_pair_indices, &
        convergence_flags, previous_ritz_values, iteration_count, solver_status, report_residuals, &
        matrix_vector_callback, check_basis, context)
        ! Module dependencies
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use davidson_callbacks, only: davidson_matrix_vector_operator, davidson_basis_check, davidson_context
        use, intrinsic :: iso_fortran_env, only: real64, output_unit
        use blas_lapack_interfaces, only: slamch
        use davidson_subspace_restart, only: restart_davidson_subspace
        use davidson_convergence, only: check_davidson_convergence
        use davidson_residual_expansion, only: expand_davidson_residuals
        use davidson_orthonormalization, only: orthonormalize_davidson_vectors
        use davidson_projected_matrix, only: update_davidson_projected_matrix
        use davidson_basis_transform, only: transform_davidson_basis
        use blas_lapack_interfaces, only: daxpy, dcopy, ddot, dgemv, dscal, dspevx
        implicit none (type, external)

        ! Arguments
        procedure(davidson_matrix_vector_operator) :: matrix_vector_callback
        procedure(davidson_basis_check), optional :: check_basis
        class(davidson_context), optional, intent(inout) :: context
        integer, intent(inout) :: operation_code
        integer, intent(in) :: matrix_order
        integer, intent(in) :: subspace_limit
        integer  :: expansion_block_size
        integer, intent(in) :: constraint_count
        integer, intent(in) :: spectrum_end_pair_count
        integer, intent(in) :: initial_vector_count
        integer, intent(in) :: selected_pair_count
        integer, intent(in) :: iteration_limit
        integer, intent(inout) :: iteration_count
        integer, intent(inout) :: solver_status
        real(real64)  :: eigenvalue_tolerance
        real(real64)  :: coefficient_tolerance
        real(real64)  :: residual_tolerance
        logical, intent(in) :: solve_high_end
        logical, intent(in) :: report_residuals
        integer, intent(out) :: request_slots(*)
        integer  :: selected_pair_indices(selected_pair_count)
        integer  :: integer_scratch(5*subspace_limit)
        integer, intent(inout) :: pending_pair_indices(subspace_limit)
        integer, intent(inout) :: convergence_flags(spectrum_end_pair_count)
        real(real64), intent(inout) :: ritz_values(subspace_limit)
        real(real64)  :: basis_vectors(matrix_order*subspace_limit)
        real(real64)  :: basis_with_constraints(matrix_order*subspace_limit + constraint_count*matrix_order)
        real(real64)  :: operator_basis(matrix_order*subspace_limit)
        real(real64)  :: projected_matrix(subspace_limit*(subspace_limit + 1)/2)
        real(real64)  :: lapack_packed_copy(subspace_limit*(subspace_limit + 1)/2)
        real(real64)  :: ritz_coefficients(subspace_limit*subspace_limit)
        real(real64), intent(inout) :: real_scratch(8*subspace_limit)
        real(real64), intent(inout) :: previous_ritz_values(spectrum_end_pair_count)

        ! Local declarations
        integer :: retained_ritz_count, pair_position, subspace_size, added_basis_column_count, requested_ritz_count, &
            computed_ritz_count, lapack_status, expansion_workspace_start
        integer :: convergence_screen_count, residual_candidate_count
        real(real64) :: lapack_abs_tolerance, vector_norm
        logical :: first_iteration, screening_passed, iteration_limit_reached
        logical :: residuals_converged, restarted, checking
        integer, parameter :: check_iteration_limit = 100
        character(14) :: check_stage
        integer :: first_checked_column

        save first_iteration, screening_passed, retained_ritz_count, pair_position, subspace_size, added_basis_column_count, &
            requested_ritz_count, lapack_abs_tolerance, computed_ritz_count, lapack_status, expansion_workspace_start
        iteration_limit_reached = .false.
        select case (operation_code)
        case (1)
            ! Restore the working Ritz values, then orthonormalize the correction vectors.
            if (solve_high_end) call dscal (spectrum_end_pair_count, -1.0_real64, ritz_values, 1)
            do pair_position = 1, added_basis_column_count
                ritz_values(pending_pair_indices(pair_position)) = ritz_values(pending_pair_indices(pair_position)) &
                    + real_scratch(subspace_limit+pending_pair_indices(pair_position))
            end do
            expansion_workspace_start = subspace_size*matrix_order + 1

            call orthonormalize_davidson_vectors (matrix_order, constraint_count + subspace_size, added_basis_column_count, &
                real_scratch(subspace_limit+1), basis_with_constraints)
            request_slots(1) = added_basis_column_count
            request_slots(2) = subspace_size + 1
            request_slots(3) = subspace_size + 1
            operation_code = 3
            return
        case (3)
            ! Apply the spectral sign to the new products and append the projection columns.
            if (solve_high_end) call dscal (matrix_order*added_basis_column_count, -1.0_real64, &
                operator_basis(expansion_workspace_start), 1)
            call update_davidson_projected_matrix (matrix_order, subspace_limit, subspace_size, added_basis_column_count, &
                basis_vectors, operator_basis, projected_matrix)

            subspace_size = subspace_size + added_basis_column_count
            iteration_count = iteration_count + 1

            iteration_limit_reached = iteration_count > iteration_limit
            if (iteration_limit_reached) then
                ! Discard this expansion and return the last solved Ritz approximation with status 2048.
                solver_status = solver_status + 2048
                iteration_count = iteration_count - 1
                subspace_size = subspace_size - added_basis_column_count
            end if
        case default
            pair_position = 1
            if (spectrum_end_pair_count > 0) then
                ritz_values(:spectrum_end_pair_count) = 1.0e30_real64
                convergence_flags(:spectrum_end_pair_count) = 0
                pair_position = spectrum_end_pair_count + 1
            end if
            first_iteration = .true.
            subspace_size = initial_vector_count
            added_basis_column_count = subspace_size
            ! Prefer three expansion slots, but never discard a requested root.
            retained_ritz_count = max(subspace_limit/2,2*spectrum_end_pair_count)
            retained_ritz_count = max(spectrum_end_pair_count,min(retained_ritz_count,subspace_limit-3))
        end select

        if (.not. iteration_limit_reached) then
            checking = present(check_basis) .and. iteration_count <= check_iteration_limit
            if (present(context)) checking = context%checks .and. iteration_count <= check_iteration_limit
            restarted = subspace_size == subspace_limit .and. subspace_size < matrix_order
            if (checking) then
                first_checked_column = 1
                if (restarted) then
                    check_stage = "before_restart"
                else if (iteration_count == 1) then
                    check_stage = "initial"
                else
                    check_stage = "expand"
                    first_checked_column = subspace_size - added_basis_column_count + 1
                end if
                call inspect_current_basis(check_basis, trim(check_stage), first_checked_column)
                if (solver_status /= 0) return
            end if
            ! Request the lowest working Ritz roots, including neighbors needed by the correction step.
            requested_ritz_count = min(subspace_size,retained_ritz_count)
            ! A correction for the last target reads the next Ritz value, even
            ! when restart retains only the target columns. A full basis needs no correction.
            if (subspace_size < matrix_order) requested_ritz_count = max(requested_ritz_count,spectrum_end_pair_count+1)
            if (requested_ritz_count > subspace_size .or. requested_ritz_count < spectrum_end_pair_count) then
                solver_status = -1001
                operation_code = 0
                return
            end if
            lapack_abs_tolerance = slamch("S")
            ! Only the target span has a previous value. Extra Ritz pairs serve the restart.
            previous_ritz_values = ritz_values(:spectrum_end_pair_count)
            ! DSPEVX overwrites its packed input, so solve on a copy of the projection.
            call dcopy ((subspace_size*(subspace_size + 1))/2, projected_matrix, 1, lapack_packed_copy, 1)
            call dspevx ("Vectors also", "In a range", "Upper triangular", subspace_size, lapack_packed_copy, &
                -1.0_real64, -1.0_real64, 1, requested_ritz_count, lapack_abs_tolerance, computed_ritz_count, &
                ritz_values, ritz_coefficients, subspace_size, real_scratch, integer_scratch, pending_pair_indices, &
                lapack_status)
            solver_status = -abs(lapack_status)
            if (solver_status == 0 .and. computed_ritz_count /= requested_ritz_count) solver_status = -1001
            if (solver_status == 0) then
                if (.not. all(ieee_is_finite(ritz_values(:requested_ritz_count))) .or. &
                    .not. all(ieee_is_finite(ritz_coefficients(:subspace_size*requested_ritz_count)))) solver_status = -1002
            end if
            if (solver_status /= 0) then
                operation_code = 0
                return
            end if
            if (checking .and. report_residuals) call report_ritz_values()
            convergence_screen_count = added_basis_column_count
            screening_passed = check_davidson_convergence(subspace_size, spectrum_end_pair_count, selected_pair_count, &
                selected_pair_indices, ritz_coefficients, ritz_values, convergence_flags, eigenvalue_tolerance, &
                coefficient_tolerance, &
                real_scratch, integer_scratch, previous_ritz_values, convergence_screen_count, pending_pair_indices)
            if (subspace_size < matrix_order) then
                ! Test every target's actual residual before acceptance. If the convergence
                ! screen produced a priority list, append the remaining targets after it.
                if (screening_passed) then
                    residual_candidate_count = selected_pair_count
                    pending_pair_indices(:selected_pair_count) = selected_pair_indices(:selected_pair_count)
                else
                    residual_candidate_count = convergence_screen_count
                    do pair_position = 1, selected_pair_count
                        if (convergence_flags(selected_pair_indices(pair_position)) == 0) cycle
                        residual_candidate_count = residual_candidate_count + 1
                        pending_pair_indices(residual_candidate_count) = selected_pair_indices(pair_position)
                    end do
                end if
                if (restarted) then
                    call restart_davidson_subspace (matrix_order, retained_ritz_count, subspace_size, real_scratch, basis_vectors, &
                        operator_basis, projected_matrix, ritz_coefficients, ritz_values)
                    if (checking) call inspect_current_basis(check_basis, "after_restart", 1)
                    if (solver_status /= 0) return
                end if
                call expand_davidson_residuals (matrix_order, spectrum_end_pair_count, subspace_limit, expansion_block_size, &
                    subspace_size, residual_tolerance, residual_candidate_count, pending_pair_indices, &
                    ritz_coefficients, ritz_values, &
                    previous_ritz_values, operator_basis, basis_vectors, convergence_flags, real_scratch, &
                    real_scratch(subspace_limit+1), residuals_converged)

                if (.not. residuals_converged) then
                    added_basis_column_count = residual_candidate_count
                    if (report_residuals .and. iteration_count < iteration_limit) then
                        if (restarted) then
                            call report_current_residuals("restart")
                        else if (iteration_count == 1) then
                            call report_current_residuals("initial")
                        else if (checking) then
                            call report_current_residuals("expand")
                        end if
                    end if
                    ! Prepare the Ritz values used by the preconditioner for the original matrix.
                    do pair_position = 1, added_basis_column_count
                        ritz_values(pending_pair_indices(pair_position)) = &
                            ritz_values(pending_pair_indices(pair_position)) &
                            - real_scratch(subspace_limit+pending_pair_indices(pair_position))
                    end do
                    if (solve_high_end) call dscal (spectrum_end_pair_count, -1.0_real64, ritz_values, 1)

                    request_slots(1) = added_basis_column_count
                    request_slots(2) = subspace_size + 1
                    request_slots(3) = subspace_size + 1
                    operation_code = 1
                    return
                end if
            end if
        end if

        do pair_position = 1, spectrum_end_pair_count
            previous_ritz_values(pair_position) = abs(previous_ritz_values(pair_position) &
                - ritz_values(pair_position))
        end do

        ! Form full-space Ritz vectors and their images with the same coefficients.
        call transform_davidson_basis (matrix_order, subspace_size, spectrum_end_pair_count, ritz_coefficients, real_scratch, &
            basis_vectors)
        call transform_davidson_basis (matrix_order, subspace_size, spectrum_end_pair_count, ritz_coefficients, real_scratch, &
            operator_basis)
        ! The transformed products are no longer needed. Reuse each in place,
        ! including when the requested span fills the entire workspace.
        do pair_position = 1, spectrum_end_pair_count
            associate (vector => basis_vectors((pair_position-1)*matrix_order+1:pair_position*matrix_order), &
                residual => operator_basis((pair_position-1)*matrix_order+1:pair_position*matrix_order))
                vector_norm = norm2(vector)
                call daxpy(matrix_order,-ritz_values(pair_position),vector,1,residual,1)
                real_scratch(pair_position) = sqrt(ddot(matrix_order,residual,1,residual,1))
            end associate
            ! A zero vector has zero residual for every eigenvalue.
            if (.not. ieee_is_finite(vector_norm) .or. vector_norm <= tiny(vector_norm) .or. &
                .not. ieee_is_finite(real_scratch(pair_position))) then
                solver_status = -1002
                operation_code = 0
                return
            end if
        end do
        if (report_residuals) then
            do pair_position = 1, selected_pair_count
                call write_root_residual("final", selected_pair_indices(pair_position), &
                    real_scratch(selected_pair_indices(pair_position)))
            end do
            flush(output_unit)
        end if
        operation_code = 0
    contains
        subroutine inspect_current_basis(inspect, stage, first)
            procedure(davidson_basis_check), optional :: inspect
            character(*), intent(in) :: stage
            integer, intent(in) :: first
            if (present(context)) then
                call context%inspect(matrix_vector_callback, stage, iteration_count, matrix_order, subspace_size, &
                    first, solve_high_end, basis_vectors, operator_basis)
                if (context%product_status /= 0) then
                    solver_status = context%product_status
                    operation_code = 0
                end if
            else
                call inspect(matrix_vector_callback, stage, iteration_count, matrix_order, subspace_size, &
                    first, solve_high_end, basis_vectors, operator_basis)
            end if
        end subroutine

        subroutine report_ritz_values()
            integer :: position, root, original_root
            real(real64) :: value

            do position = 1, selected_pair_count
                root = selected_pair_indices(position)
                original_root = merge(matrix_order-root+1, root, solve_high_end)
                value = merge(-ritz_values(root), ritz_values(root), solve_high_end)
                if (iteration_count == 1) then
                    write(output_unit, '(a,i0,a,i0,a,es23.14e3,a)') "Davidson Ritz iter=", iteration_count, &
                        " root=", original_root, " value=", value, " abs_delta=NA"
                else
                    write(output_unit, '(a,i0,a,i0,2(a,es23.14e3))') "Davidson Ritz iter=", iteration_count, &
                        " root=", original_root, " value=", value, " abs_delta=", abs(ritz_values(root)-previous_ritz_values(root))
                end if
            end do
        end subroutine report_ritz_values

        subroutine report_current_residuals(stage)
            character(*), intent(in) :: stage
            integer :: position, root, column_start
            real(real64), allocatable :: vector(:), residual(:)

            ! Expansion may stop after just one correction. Form every requested residual
            ! from the cached products, leaving all correction columns and flags untouched.
            allocate(residual(matrix_order))
            if (.not. restarted) allocate(vector(matrix_order))
            do position = 1, selected_pair_count
                root = selected_pair_indices(position)
                if (restarted) then
                    ! The retained columns are already Ritz vectors and their products.
                    column_start = (root-1)*matrix_order + 1
                    call dcopy(matrix_order, operator_basis(column_start), 1, residual, 1)
                    call daxpy(matrix_order, -ritz_values(root), basis_vectors(column_start), 1, residual, 1)
                else
                    column_start = (root-1)*subspace_size + 1
                    call dgemv("N", matrix_order, subspace_size, 1.0_real64, basis_vectors, matrix_order, &
                        ritz_coefficients(column_start), 1, 0.0_real64, vector, 1)
                    call dgemv("N", matrix_order, subspace_size, 1.0_real64, operator_basis, matrix_order, &
                        ritz_coefficients(column_start), 1, 0.0_real64, residual, 1)
                    call daxpy(matrix_order, -ritz_values(root), vector, 1, residual, 1)
                end if
                call write_root_residual(stage, root, sqrt(ddot(matrix_order, residual, 1, residual, 1)))
            end do
            flush(output_unit)
        end subroutine report_current_residuals

        subroutine write_root_residual(stage, root, residual_norm)
            character(*), intent(in) :: stage
            integer, intent(in) :: root
            real(real64), intent(in) :: residual_norm
            integer :: original_root

            original_root = merge(matrix_order-root+1, root, solve_high_end)
            write(output_unit, '(a,a,3(a,i0),a,es23.14e3,a,es12.4e3,a,l1)') &
                "Davidson ", stage, " iter=", iteration_count, " subspace=", subspace_size, " root=", original_root, &
                " residual=", residual_norm, " tol=", residual_tolerance, " below_tol=", residual_norm < residual_tolerance
        end subroutine write_root_residual
    end subroutine iterate_davidson_solver
end module davidson_iteration

! Non-owning views into the validated caller workspace. All mutable state
! belongs to one invocation, including the matrix product transport.
module davidson_steps
    use iso_fortran_env, only: real64
    use ieee_arithmetic, only: ieee_is_finite
    use blas_lapack_interfaces, only: slamch, daxpy, dcopy, ddot, dscal, dspevx
    use davidson_callbacks, only: davidson_matrix_vector_operator, davidson_context
    use davidson_subspace_restart, only: restart_davidson_subspace
    use davidson_convergence, only: check_davidson_convergence
    use davidson_residual_expansion, only: expand_davidson_residuals
    use davidson_orthonormalization, only: orthonormalize_davidson_vectors
    use davidson_projected_matrix, only: update_davidson_projected_matrix
    use davidson_basis_transform, only: transform_davidson_basis
    implicit none (type, external)
    private
    public :: prepare_basis, solve_projection, select_corrections, compress_basis
    public :: expand_residuals, request_corrections, form_results

    type, public :: davidson_state
        procedure(davidson_matrix_vector_operator), pointer, nopass :: multiply => null()
        class(davidson_context), pointer :: context => null()
        integer :: selected_count = 0, root_span = 0
        integer :: first_initial_column = 0, last_initial_column = 0
        integer :: subspace_size = 0, added_columns = 0
        integer :: order, limit, constraints, initial, width, budget
        integer :: operation, slots(7), iteration, status, retained, candidates
        logical :: high, restarted, converged, exhausted
        real(real64) :: energy_tol, coefficient_tol, residual_tol
        integer, contiguous, pointer :: selected(:), indices(:), pending(:), flags(:)
        real(real64), contiguous, pointer :: basis(:), constrained(:), values(:), images(:)
        real(real64), contiguous, pointer :: projected(:), packed(:), coefficients(:), scratch(:), previous(:)
    end type
contains
    subroutine prepare_basis(q)
        type(davidson_state), intent(inout) :: q
        integer :: pair_position, expansion_workspace_start

        q%slots = 0
        ! Prefer three expansion slots, but never discard a requested root.
        q%retained = max(q%limit/2,2*q%root_span)
        q%retained = max(q%root_span,min(q%retained,q%limit-3))
        q%exhausted = .false.
        select case (q%operation)
        case (1)
            ! Restore the working Ritz values, then orthonormalize the correction vectors.
            if (q%high) call dscal (q%root_span, -1.0_real64, q%values, 1)
            do pair_position = 1, q%added_columns
                q%values(q%pending(pair_position)) = q%values(q%pending(pair_position)) &
                    + q%scratch(q%limit+q%pending(pair_position))
            end do
            call orthonormalize_davidson_vectors (q%order, q%constraints + q%subspace_size, q%added_columns, &
                q%scratch(q%limit+1:), q%constrained)
            q%slots(1) = q%added_columns
            q%slots(2) = q%subspace_size + 1
            q%slots(3) = q%subspace_size + 1
            q%operation = 3
            return
        case (3)
            q%operation = 0
            expansion_workspace_start = q%subspace_size*q%order + 1
            ! Apply the spectral sign to the new products and append the projection columns.
            if (q%high) call dscal (q%order*q%added_columns, -1.0_real64, &
                q%images(expansion_workspace_start:), 1)
            call update_davidson_projected_matrix (q%order, q%limit, q%subspace_size, q%added_columns, &
                q%basis, q%images, q%projected)

            q%subspace_size = q%subspace_size + q%added_columns
            q%iteration = q%iteration + 1

            q%exhausted = q%iteration > q%budget
            if (q%exhausted) then
                ! Discard this expansion and return the last solved Ritz approximation with status 2048.
                q%status = q%status + 2048
                q%iteration = q%iteration - 1
                q%subspace_size = q%subspace_size - q%added_columns
            end if
        case default
            if (q%root_span > 0) then
                q%values(:q%root_span) = 1.0e30_real64
                q%flags(:q%root_span) = 0
            end if
            q%subspace_size = q%initial
            q%added_columns = q%subspace_size
        end select

        q%restarted = q%subspace_size == q%limit .and. q%subspace_size < q%order
    end subroutine prepare_basis

    subroutine solve_projection(q)
        type(davidson_state), intent(inout) :: q
        integer :: requested_ritz_count, computed_ritz_count, lapack_status
        real(real64) :: lapack_abs_tolerance

        ! Request the lowest working Ritz roots, including neighbors needed by the correction step.
        requested_ritz_count = min(q%subspace_size,q%retained)
        ! A correction for the last target reads the next Ritz value, even
        ! when restart retains only the target columns. A full basis needs no correction.
        if (q%subspace_size < q%order) requested_ritz_count = max(requested_ritz_count,q%root_span+1)
        if (requested_ritz_count > q%subspace_size .or. requested_ritz_count < q%root_span) then
            q%status = -1001
            q%operation = 0
            return
        end if
        lapack_abs_tolerance = slamch("S")
        ! Only the target span has a previous value. Extra Ritz pairs serve the restart.
        q%previous = q%values(:q%root_span)
        ! DSPEVX overwrites its packed input, so solve on a copy of the projection.
        call dcopy ((q%subspace_size*(q%subspace_size + 1))/2, q%projected, 1, q%packed, 1)
        call dspevx ("V", "I", "U", q%subspace_size, q%packed, &
            -1.0_real64, -1.0_real64, 1, requested_ritz_count, lapack_abs_tolerance, computed_ritz_count, &
            q%values, q%coefficients, q%subspace_size, q%scratch, q%indices, q%pending, &
            lapack_status)
        q%status = -abs(lapack_status)
        if (q%status == 0 .and. computed_ritz_count /= requested_ritz_count) q%status = -1001
        if (q%status == 0) then
            if (.not. all(ieee_is_finite(q%values(:requested_ritz_count))) .or. &
                .not. all(ieee_is_finite(q%coefficients(:q%subspace_size*requested_ritz_count)))) q%status = -1002
        end if
        if (q%status /= 0) then
            q%operation = 0
            return
        end if
    end subroutine solve_projection

    subroutine select_corrections(q)
        type(davidson_state), intent(inout) :: q
        integer :: convergence_screen_count, pair_position
        logical :: screening_passed

        convergence_screen_count = q%added_columns
        screening_passed = check_davidson_convergence(q%subspace_size, q%root_span, q%selected_count, &
            q%selected, q%coefficients, q%values, q%flags, q%energy_tol, &
            q%coefficient_tol, &
            q%scratch, q%indices, q%previous, convergence_screen_count, q%pending)
        ! Test every target's actual residual before acceptance. If the convergence
        ! screen produced a priority list, append the remaining targets after it.
        if (screening_passed) then
            q%candidates = q%selected_count
            q%pending(:q%selected_count) = q%selected(:q%selected_count)
        else
            q%candidates = convergence_screen_count
            do pair_position = 1, q%selected_count
                if (q%flags(q%selected(pair_position)) == 0) cycle
                q%candidates = q%candidates + 1
                q%pending(q%candidates) = q%selected(pair_position)
            end do
        end if
    end subroutine select_corrections

    subroutine compress_basis(q)
        type(davidson_state), intent(inout) :: q

        call restart_davidson_subspace (q%order, q%retained, q%subspace_size, q%scratch, q%basis, &
            q%images, q%projected, q%coefficients, q%values)
    end subroutine compress_basis

    subroutine expand_residuals(q)
        type(davidson_state), intent(inout) :: q

        call expand_davidson_residuals (q%order, q%root_span, q%limit, q%width, &
            q%subspace_size, q%residual_tol, q%candidates, q%pending, &
            q%coefficients, q%values, &
            q%previous, q%images, q%basis, q%flags, q%scratch, &
            q%scratch(q%limit+1:), q%converged)

        if (.not.q%converged) q%added_columns = q%candidates
    end subroutine expand_residuals

    subroutine request_corrections(q)
        type(davidson_state), intent(inout) :: q
        integer :: pair_position

        ! Prepare the Ritz values used by the preconditioner for the original matrix.
        do pair_position = 1, q%added_columns
            q%values(q%pending(pair_position)) = &
                q%values(q%pending(pair_position)) &
                - q%scratch(q%limit+q%pending(pair_position))
        end do
        if (q%high) call dscal (q%root_span, -1.0_real64, q%values, 1)

        q%slots(1) = q%added_columns
        q%slots(2) = q%subspace_size + 1
        q%slots(3) = q%subspace_size + 1
        q%operation = 1
    end subroutine request_corrections

    subroutine form_results(q)
        type(davidson_state), intent(inout) :: q
        integer :: pair_position
        real(real64) :: vector_norm

        do pair_position = 1, q%root_span
            q%previous(pair_position) = abs(q%previous(pair_position) &
                - q%values(pair_position))
        end do

        ! Form full-space Ritz vectors and their images with the same coefficients.
        call transform_davidson_basis (q%order, q%subspace_size, q%root_span, q%coefficients, q%scratch, &
            q%basis)
        call transform_davidson_basis (q%order, q%subspace_size, q%root_span, q%coefficients, q%scratch, &
            q%images)
        ! The transformed products are no longer needed. Reuse each in place,
        ! including when the requested span fills the entire workspace.
        do pair_position = 1, q%root_span
            associate (vector => q%basis((pair_position-1)*q%order+1:pair_position*q%order), &
                residual => q%images((pair_position-1)*q%order+1:pair_position*q%order))
                vector_norm = norm2(vector)
                call daxpy(q%order,-q%values(pair_position),vector,1,residual,1)
                q%scratch(pair_position) = sqrt(ddot(q%order,residual,1,residual,1))
            end associate
            ! A zero vector has zero residual for every eigenvalue.
            if (.not. ieee_is_finite(vector_norm) .or. vector_norm <= tiny(vector_norm) .or. &
                .not. ieee_is_finite(q%scratch(pair_position))) then
                q%status = -1002
                q%operation = 0
                return
            end if
        end do
        q%operation = 0
    end subroutine form_results

end module davidson_steps

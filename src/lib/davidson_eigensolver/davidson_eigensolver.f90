! Block Davidson driver for a real symmetric operator supplied by the caller.
module davidson_eigensolver
    use davidson_callbacks, only: davidson_matrix_vector_operator, davidson_context
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_davidson_eigenpairs, valid_root_residual
    public :: davidson_matrix_vector_operator

contains

    ! Supply orthonormal initial vectors in the leading workspace columns, the full diagonal of A,
    ! and a callback for A times a batch of vectors. The caller owns the matrix storage.
    recursive subroutine solve_davidson_eigenpairs(matrix_vector_callback, matrix_order, subspace_limit, matrix_diagonal, &
        lowest_pair_index, highest_pair_index, selected_pair_indices, initial_vector_count, expansion_block_size, &
        eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
        iteration_limit, real_workspace, real_workspace_size, integer_workspace, integer_workspace_size, &
        solve_high_end, iteration_count, matrix_vector_product_count, solver_status, context)
        ! Module dependencies
        use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64

        use davidson_solver_control, only: control_davidson_solver, davidson_state
        implicit none (type, external)

        ! Arguments
        procedure(davidson_matrix_vector_operator) :: matrix_vector_callback
        class(davidson_context), optional, target, intent(inout) :: context
        integer, intent(in) :: matrix_order
        integer, intent(in) :: subspace_limit
        integer  :: lowest_pair_index
        integer  :: highest_pair_index
        integer, intent(inout) :: initial_vector_count
        integer  :: expansion_block_size
        integer  :: iteration_limit
        integer, intent(in) :: real_workspace_size
        integer, intent(in) :: integer_workspace_size
        integer, intent(out) :: iteration_count
        integer, intent(out) :: matrix_vector_product_count
        integer, intent(out) :: solver_status
        real(real64)  :: eigenvalue_tolerance
        real(real64)  :: coefficient_tolerance
        real(real64)  :: residual_tolerance
        logical  :: solve_high_end
        integer, target :: selected_pair_indices(subspace_limit)
        integer, intent(inout), target :: integer_workspace(integer_workspace_size)
        real(real64), intent(in) :: matrix_diagonal(matrix_order)
        ! When results are packed, the leading workspace blocks hold Ritz vectors,
        ! eigenvalues, absolute eigenvalue changes, and residual norms in spectrum-end order.
        real(real64), intent(inout), target :: real_workspace(real_workspace_size)

        ! Local declarations
        type(davidson_state) :: state
        integer :: request_slots(7)
        integer :: constraint_count, operation_code, requested_vector_count, input_workspace_start, output_workspace_start, &
            preconditioning_values_start, pending_pair_indices_start, &
            batch_vector_offset, batch_vector_index, ritz_pair_offset, component_index
        real(real64) :: preconditioning_energy, denominator

        ! The session is local to this call, including nested solves.
        state%multiply => matrix_vector_callback
        if (present(context)) state%context => context

        ! The public wrapper requires a caller-supplied basis and uses no constraint columns.
        constraint_count = 0
        operation_code = 0

        iteration_count = 0
        matrix_vector_product_count = 0
        solve_high_end = .false.
        if (initial_vector_count <= 0) then
            write (error_unit, *) "Davidson eigensolver requires an initial estimate."
            solver_status = -1000
            return
        end if

        ! Reject invalid inputs before projecting or applying the preconditioner.
        if (.not. all(ieee_is_finite(matrix_diagonal)) .or. &
            .not. all(ieee_is_finite([eigenvalue_tolerance,coefficient_tolerance,residual_tolerance]))) then
            solver_status = 8192
            return
        end if

        do
            call control_davidson_solver (state, operation_code, request_slots, matrix_order, subspace_limit, constraint_count, &
                lowest_pair_index, highest_pair_index, selected_pair_indices, initial_vector_count, &
                expansion_block_size, eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
                iteration_limit, real_workspace, real_workspace_size, integer_workspace, integer_workspace_size, &
                solve_high_end, iteration_count, solver_status)
            if (operation_code == 0) exit
            requested_vector_count = request_slots(1)
            input_workspace_start = request_slots(2)
            output_workspace_start = request_slots(3)

            ! Divide each corrected residual by diag(A) minus the supplied Ritz value.
            if (operation_code == 1) then
                preconditioning_values_start = request_slots(4)
                pending_pair_indices_start = request_slots(5)
                batch_vector_offset = 0
                do batch_vector_index = 1, requested_vector_count
                    ritz_pair_offset = integer_workspace(pending_pair_indices_start+batch_vector_index-1) - 1
                    preconditioning_energy = real_workspace(preconditioning_values_start+ritz_pair_offset)
                    ! For a near-zero denominator, scale the component by +1e6.
                    do component_index = 1, matrix_order
                        denominator = matrix_diagonal(component_index) - preconditioning_energy
                        if (abs(denominator) > 1.0e-6_real64) then
                            real_workspace(output_workspace_start + batch_vector_offset + component_index - 1) = &
                                real_workspace(input_workspace_start + batch_vector_offset + component_index - 1) &
                                / denominator
                        else
                            real_workspace(output_workspace_start + batch_vector_offset + component_index - 1) = &
                                real_workspace(input_workspace_start + batch_vector_offset + component_index - 1)*1.0e6_real64
                        end if
                    end do
                    batch_vector_offset = batch_vector_offset + matrix_order
                end do

            ! Initialization and iteration share the same matrix-vector callback.
            else if (operation_code==2 .or. operation_code==3) then
                if (associated(state%context)) then
                    call state%context%apply(state%multiply, operation_code, matrix_order, requested_vector_count, &
                        real_workspace(input_workspace_start), real_workspace(output_workspace_start))
                    if (state%context%product_status /= 0) then
                        solver_status = state%context%product_status
                        return
                    end if
                else
                    ! Offsets are safe only after the control layer has validated
                    ! the workspace. MPI validates its input at session preparation.
                    if (operation_code == 2 .and. input_workspace_start == 1) then
                        if (.not. all(ieee_is_finite(real_workspace(:matrix_order*requested_vector_count)))) then
                            solver_status = 8192
                            return
                        end if
                    end if
                    call state%multiply(matrix_order, requested_vector_count, real_workspace(input_workspace_start), &
                        real_workspace(output_workspace_start))
                    ! A failed batch contributes no completed columns. In particular,
                    ! never send a nonfinite projection to LAPACK.
                    if (.not. all(ieee_is_finite(real_workspace(output_workspace_start: &
                        output_workspace_start+matrix_order*requested_vector_count-1)))) then
                        solver_status = -1002
                        return
                    end if
                end if
                matrix_vector_product_count = matrix_vector_product_count + requested_vector_count
            else
                exit
            end if
        end do
        ! MPI verifies through its own request protocol before publishing results.
        if (solver_status == 0 .and. .not. associated(state%context)) then
            call verify_serial_roots(state%multiply,matrix_order,state%root_span, &
                selected_pair_indices(:state%selected_count),real_workspace,residual_tolerance,solver_status)
        end if
    end subroutine solve_davidson_eigenpairs

    ! Serial and distributed solves use the same independent check against
    ! the physical operator, regardless of how the Ritz iteration ended.
    pure logical function valid_root_residual(residual,tolerance)
        use iso_fortran_env, only: real64
        use ieee_arithmetic, only: ieee_is_finite
        real(real64), intent(in) :: residual,tolerance

        valid_root_residual = ieee_is_finite(residual).and.residual<tolerance
    end function valid_root_residual

    recursive subroutine verify_serial_roots(multiply,n,span,selected,workspace,tolerance,status)
        use, intrinsic :: iso_fortran_env, only: real64, error_unit
        procedure(davidson_matrix_vector_operator) :: multiply
        integer, intent(in) :: n, span, selected(:)
        real(real64), intent(inout) :: workspace(*)
        real(real64), intent(in) :: tolerance
        integer, intent(out) :: status
        integer :: images_start, position, root, vector_start, image_start
        real(real64) :: residual

        ! Preserve the packed vectors, energies, changes and cached residuals.
        ! One extra batch also limits disk-backed operators to one extra scan.
        images_start = (n+3)*span+1
        call multiply(n,span,workspace(1),workspace(images_start))
        status = 0
        do position = 1,size(selected)
            root = selected(position)
            vector_start = (root-1)*n+1
            image_start = images_start+vector_start-1
            workspace(image_start:image_start+n-1) = workspace(image_start:image_start+n-1) - &
                workspace(n*span+root)*workspace(vector_start:vector_start+n-1)
            residual = norm2(workspace(image_start:image_start+n-1))
            if (.not.valid_root_residual(residual,tolerance)) then
                write(error_unit,'(a,i0,a,es23.14e3)') "Davidson verification failed at spectral index ",root, &
                    " residual=",residual
                status = -1004
                return
            end if
        end do
    end subroutine verify_serial_roots
end module davidson_eigensolver

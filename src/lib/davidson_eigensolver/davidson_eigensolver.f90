! Block Davidson driver for a real symmetric operator supplied by the caller.
module davidson_eigensolver
    use davidson_callbacks, only: davidson_matrix_vector_operator, davidson_basis_check, davidson_context
    implicit none (type, external)

    ! Module interface
    private
    public :: solve_davidson_eigenpairs
    public :: davidson_matrix_vector_operator, davidson_basis_check

contains

    ! Supply orthonormal initial vectors in the leading workspace columns, the full diagonal of A,
    ! and a callback for A times a batch of vectors. The caller owns the matrix storage.
    subroutine solve_davidson_eigenpairs(matrix_vector_callback, matrix_order, subspace_limit, matrix_diagonal, lowest_pair_index, &
        highest_pair_index, selected_pair_indices, initial_vector_count, expansion_block_size, &
        eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
        iteration_limit, real_workspace, real_workspace_size, integer_workspace, integer_workspace_size, &
        solve_high_end, iteration_count, matrix_vector_product_count, solver_status, report_residuals, check_basis, context)
        ! Module dependencies
        use, intrinsic :: iso_fortran_env, only: error_unit
        use, intrinsic :: iso_fortran_env, only: real64

        use davidson_solver_control, only: control_davidson_solver
        implicit none (type, external)

        ! Arguments
        procedure(davidson_matrix_vector_operator) :: matrix_vector_callback
        procedure(davidson_basis_check), optional :: check_basis
        class(davidson_context), optional, intent(inout) :: context
        integer, intent(in) :: matrix_order
        integer, intent(in) :: subspace_limit
        integer  :: lowest_pair_index
        integer  :: highest_pair_index
        integer, intent(inout) :: initial_vector_count
        integer  :: expansion_block_size
        integer  :: iteration_limit
        integer, intent(in) :: real_workspace_size
        integer, intent(in) :: integer_workspace_size
        integer  :: iteration_count
        integer, intent(out) :: matrix_vector_product_count
        integer, intent(out) :: solver_status
        logical, optional, intent(in) :: report_residuals
        real(real64)  :: eigenvalue_tolerance
        real(real64)  :: coefficient_tolerance
        real(real64)  :: residual_tolerance
        logical  :: solve_high_end
        integer  :: selected_pair_indices(subspace_limit)
        integer, intent(inout) :: integer_workspace(integer_workspace_size)
        real(real64), intent(inout) :: matrix_diagonal(matrix_order)
        ! When results are packed, the leading workspace blocks hold Ritz vectors,
        ! eigenvalues, absolute eigenvalue changes, and residual norms in spectrum-end order.
        real(real64), intent(inout) :: real_workspace(real_workspace_size)

        ! Local declarations
        integer :: request_slots(7)
        logical :: show_residuals
        integer :: constraint_count, operation_code, requested_vector_count, input_workspace_start, output_workspace_start, &
            preconditioning_values_start, pending_pair_indices_start, residual_norms_start, preconditioner_shifts_start, &
            batch_vector_offset, batch_vector_index, ritz_pair_offset, component_index
        real(real64) :: preconditioning_energy, requested_preconditioner_shift, residual_norm, residual_workspace_shift

        ! The public wrapper requires a caller-supplied basis and uses no constraint columns.
        constraint_count = 0
        operation_code = 0
        show_residuals = .false.
        if (present(report_residuals)) show_residuals = report_residuals

        if (initial_vector_count == 0) then
            write (error_unit, *) "Davidson eigensolver requires an initial estimate."
            solver_status = -1000
            return
        end if

        matrix_vector_product_count = 0
        do
            call control_davidson_solver (operation_code, request_slots, matrix_order, subspace_limit, constraint_count, &
                lowest_pair_index, highest_pair_index, selected_pair_indices, initial_vector_count, &
                expansion_block_size, eigenvalue_tolerance, coefficient_tolerance, residual_tolerance, &
                iteration_limit, real_workspace, real_workspace_size, integer_workspace, integer_workspace_size, &
                solve_high_end, iteration_count, solver_status, show_residuals, matrix_vector_callback, check_basis, context)
            requested_vector_count = request_slots(1)
            input_workspace_start = request_slots(2)
            output_workspace_start = request_slots(3)
            preconditioning_values_start = request_slots(4)
            pending_pair_indices_start = request_slots(5)
            residual_norms_start = request_slots(6)
            preconditioner_shifts_start = request_slots(7)

            ! Divide each corrected residual by diag(A) minus the supplied Ritz value.
            if (operation_code == 1) then
                batch_vector_offset = 0
                do batch_vector_index = 1, requested_vector_count
                    ritz_pair_offset = integer_workspace(pending_pair_indices_start+batch_vector_index-1) - 1
                    preconditioning_energy = real_workspace(preconditioning_values_start+ritz_pair_offset)
                    requested_preconditioner_shift = real_workspace(preconditioner_shifts_start+ritz_pair_offset)
                    residual_norm = real_workspace(residual_norms_start+ritz_pair_offset)
                    residual_workspace_shift = real_workspace(residual_norms_start+subspace_limit+ritz_pair_offset)
                    matrix_diagonal(:matrix_order) = matrix_diagonal(:matrix_order) - preconditioning_energy
                    ! For a near-zero denominator, scale the component by +1e6.
                    do component_index = 1, matrix_order
                        if (abs(matrix_diagonal(component_index)) > 1.0e-6_real64) then
                            real_workspace(output_workspace_start + batch_vector_offset + component_index - 1) = &
                                real_workspace(input_workspace_start + batch_vector_offset + component_index - 1) &
                                / matrix_diagonal(component_index)
                        else
                            real_workspace(output_workspace_start + batch_vector_offset + component_index - 1) = &
                                real_workspace(input_workspace_start + batch_vector_offset + component_index - 1)*1.0e6_real64
                        end if
                    end do
                    matrix_diagonal(:matrix_order) = matrix_diagonal(:matrix_order) + preconditioning_energy

                    batch_vector_offset = batch_vector_offset + matrix_order
                end do

            ! Initialization and iteration share the same matrix-vector callback.
            else if (operation_code==2 .or. operation_code==3) then
                if (present(context)) then
                    call context%apply(matrix_vector_callback, operation_code, matrix_order, requested_vector_count, &
                        real_workspace(input_workspace_start), real_workspace(output_workspace_start))
                    if (context%product_status /= 0) then
                        solver_status = context%product_status
                        return
                    end if
                else
                    call matrix_vector_callback(matrix_order, requested_vector_count, real_workspace(input_workspace_start), &
                        real_workspace(output_workspace_start))
                end if
                matrix_vector_product_count = matrix_vector_product_count + requested_vector_count
            else
                exit
            end if
        end do
    end subroutine solve_davidson_eigenpairs
end module davidson_eigensolver
